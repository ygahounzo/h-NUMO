! ===============================================================================================
! Barotropic RHS by GLL collocation (btp_collocation, default off).
!
!   Fluxes and sources at the N+1 GLL nodes instead of the over-integration points.
!   Time averages are accumulated at the nodes and interpolated to the quadrature points
!   (btp_colloc_to_quad); the handed-over mass flux is matched to the GLL sums
!   (btp_colloc_flux_match) and eta_cor drives p_b to the layer sum.
!   Notes: docs/redesign/btp_collocation_*.
!   Date: November 20, 2026
! ===============================================================================================

module mod_btp_colloc

   implicit none

   private

   public :: btp_colloc_check, btp_colloc_begin, create_rhs_btp_colloc, &
             btp_colloc_to_quad, btp_colloc_set_etacor, btp_colloc_flux_match, &
             btp_colloc_flux_match_quad, btp_colloc_rk_stage

   real    :: colloc_ninv     = 1.0      ! 1/(number of sub-stages): sums -> averages
   real    :: wst             = 1.0      ! SSPRK weight of the current stage
   logical :: colloc_geom_set = .false.  ! GPU pair geometry is set
   logical :: colloc_gather_set = .false. ! GPU face-gather table is set

   ! SSPRK update fused into the GPU volume kernel (set per stage by btp_colloc_rk_stage)
   logical :: rk_fused  = .false.        ! volume kernel also updates qb_df
   real    :: rk_a0     = 0.0            ! stage coefficients of qb0, qb, qb2
   real    :: rk_a1     = 1.0
   real    :: rk_a2     = 0.0
   real    :: rk_dtt    = 0.0            ! stage time step
   logical :: rk_use_q0 = .false.        ! a0 /= 0
   logical :: rk_use_q2 = .false.        ! a2 /= 0
   logical :: rk_save0  = .false.        ! store qb0 (stage-start state of the sub-step)
   logical :: rk_save2  = .false.        ! store qb2 (state after stage 2, 5-stage SSPRK)

   ! MPI-face fluxes, added at each node in a fixed order (no atomics, run-to-run
   ! reproducible) with the gather table of mod_mpi_face_gather
   logical :: mpi_flux_set = .false.
   real, allocatable :: mpi_flux(:,:,:)  ! (4,ngl,nboun_valid) MPI-face flux (mass, u, v, w) x J_f

contains

   subroutine btp_colloc_check(inp)

      ! Stop on options not supported with btp_collocation

      use mod_input,         only: input
      use mod_mpi_utilities, only: irank, irank0, exit_all
      use mpi

      implicit none

      type(input), intent(in) :: inp

      character(len=100) :: msg
      integer            :: ierr

      if (.not. inp%btp_collocation) return

      msg = ''
      if (inp%lgpu_kernels .and. inp%c_APE > 0.0) msg = 'APE term not available with lgpu_kernels'
      if (trim(inp%bcl_time_method) /= 'lsrk3' .and. trim(inp%bcl_time_method) /= 'rk3' .and. &
          trim(inp%bcl_time_method) /= '2levels') &
         msg = "needs bcl_time_method = 'lsrk3', 'rk3' or '2levels'"

      ! Barrier so rank 0 prints before the abort
      if (len_trim(msg) > 0) then
         if (irank == irank0) then
            print *, 'ERROR btp_collocation: ', trim(msg)
            flush(6)
         end if
         call mpi_barrier(mpi_comm_world, ierr)
         call exit_all(1)
      end if

   end subroutine btp_colloc_check

   subroutine btp_colloc_begin(G, inp, b, init, btp, qprime_df)

      ! Start of a sub-cycle: zero the accumulators, build the nodal layer coefficients

      use mod_grid,      only: grid
      use mod_input,     only: input
      use mod_basis,     only: basis
      use mod_initial,   only: initial
      use mod_constants, only: gravity
      use mod_variables, only: btp_CS
      use mod_openacc_utilities, only: acc_scale_slice, acc_nchunk

      implicit none

      type(grid),    intent(in)    :: G
      type(input),   intent(in)    :: inp
      type(basis),   intent(in)    :: b
      type(initial), intent(in)    :: init
      type(btp_CS),  intent(inout) :: btp

      real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(in) :: qprime_df

      integer :: I, k, nv, npoin_l, nlayers_l, iarr, ichk
      real    :: pp_k, up_k, vp_k, wp_k, pprime_k, pprime_k1, H_b, flux(3,3), g_l, dry_l
      real    :: pbl_l, dbot, wbl, ubl, vbl, wwbl, pk, uk, vk, wk   ! bottom-boundary-layer drag average
      logical :: has_w, bbl_l

      nv        = inp%nvar_btp - 2
      has_w     = (inp%nvar_bcl == 4)
      npoin_l   = G%npoin
      nlayers_l = inp%nlayers
      g_l       = gravity
      dry_l     = inp%dry_cutoff
      ! Bottom boundary layer (hbbl_mlswe) in pressure, as the layer split of the stress
      ! (tempbot, mod_create_rhs_mlswe)
      bbl_l     = (inp%botfr /= 0)
      pbl_l     = (gravity/init%alpha_mlswe(nlayers_l)) * inp%hbbl_mlswe

      ! Zero the accumulators (ope2_ave_df, uvb_ave_df: mod_rk_mlswe):
      ! one kernel, one gang per (array, chunk)
      !$acc parallel loop gang collapse(2) async(1) default(present)
      do iarr = 1, 14
         do ichk = 1, acc_nchunk
            select case (iarr)
            case ( 1); call acc_scale_slice(btp%ope_ave_df, size(btp%ope_ave_df), 0.0, ichk, acc_nchunk)
            case ( 2); call acc_scale_slice(btp%Qu_ave_df, size(btp%Qu_ave_df), 0.0, ichk, acc_nchunk)
            case ( 3); call acc_scale_slice(btp%Qv_ave_df, size(btp%Qv_ave_df), 0.0, ichk, acc_nchunk)
            case ( 4); call acc_scale_slice(btp%Qw_ave_df, size(btp%Qw_ave_df), 0.0, ichk, acc_nchunk)
            case ( 5); call acc_scale_slice(btp%tau_bot_ave_df, size(btp%tau_bot_ave_df), 0.0, ichk, acc_nchunk)
            case ( 6); call acc_scale_slice(btp%btp_mass_flux_ave_df, size(btp%btp_mass_flux_ave_df), 0.0, ichk, acc_nchunk)
            case ( 7); call acc_scale_slice(btp%btp_mass_flux_face_ave_df, size(btp%btp_mass_flux_face_ave_df), 0.0, ichk, acc_nchunk)
            case ( 8); call acc_scale_slice(btp%one_plus_eta_edge_2_ave_df, size(btp%one_plus_eta_edge_2_ave_df), 0.0, ichk, acc_nchunk)
            case ( 9); call acc_scale_slice(btp%Qu_face_ave_df, size(btp%Qu_face_ave_df), 0.0, ichk, acc_nchunk)
            case (10); call acc_scale_slice(btp%Qv_face_ave_df, size(btp%Qv_face_ave_df), 0.0, ichk, acc_nchunk)
            case (11); call acc_scale_slice(btp%Qw_face_ave_df, size(btp%Qw_face_ave_df), 0.0, ichk, acc_nchunk)
            case (12); call acc_scale_slice(btp%uvb_face_ave_df, size(btp%uvb_face_ave_df), 0.0, ichk, acc_nchunk)
            case (13); call acc_scale_slice(btp%ope_face_ave_df, size(btp%ope_face_ave_df), 0.0, ichk, acc_nchunk)
            case (14); call acc_scale_slice(btp%ope2_face_ave_df, size(btp%ope2_face_ave_df), 0.0, ichk, acc_nchunk)
            end select
         end do
      end do

      colloc_ninv = 1.0 / real(inp%kstages * init%N_btp)

      ! Split-form pressure weights beta_m/2, H_b = sum_m (beta_m/2) A_m^2
      do k = 1, inp%nlayers - 1
         btp%bcl_dalpha(k) = 0.5 * (init%alpha_mlswe(k) - init%alpha_mlswe(k+1))
      end do
      btp%bcl_dalpha(inp%nlayers) = 0.5 * init%alpha_mlswe(inp%nlayers)
      !$acc update device(btp%bcl_dalpha) async(1)

      ! Layer coefficients at the nodes
      !$acc parallel loop default(present) gang vector async(1)                             &
      !$acc    present(qprime_df, init%alpha_mlswe, btp%bcl_H_df, btp%bcl_flux_df,          &
      !$acc            btp%bcl_btp_flux_df, btp%bcl_pprime_df)                              &
      !$acc    private(k, pp_k, up_k, vp_k, wp_k, pprime_k, pprime_k1, H_b, flux,           &
      !$acc            dbot, wbl, ubl, vbl, wwbl, pk, uk, vk, wk)                           &
      !$acc    firstprivate(nlayers_l, has_w, nv, g_l, dry_l, bbl_l, pbl_l)
      do I = 1, npoin_l

         H_b      = 0.0
         pprime_k = 0.0
         flux     = 0.0
         pp_k     = 0.0
         up_k     = 0.0
         vp_k     = 0.0
         wp_k     = 0.0

         !$acc loop seq
         do k = 1, nlayers_l

            pp_k = qprime_df(1,I,k)
            up_k = qprime_df(2,I,k)
            vp_k = qprime_df(3,I,k)
            wp_k = 0.0
            if (has_w) wp_k = qprime_df(4,I,k)

            ! Dry layer: floor thickness, zero velocity
            if (pp_k < (g_l/init%alpha_mlswe(k)) * dry_l) then
               pp_k = (g_l/init%alpha_mlswe(k)) * dry_l
               up_k = 0.0
               vp_k = 0.0
               wp_k = 0.0
            end if

            pprime_k1 = pprime_k + pp_k
            H_b = H_b + 0.5 * init%alpha_mlswe(k) * (pprime_k1**2 - pprime_k**2)
            btp%bcl_pprime_df(k,I) = pprime_k1

            flux(1,1) = flux(1,1) + up_k*(pp_k*up_k)
            flux(2,1) = flux(2,1) + vp_k*(pp_k*up_k)
            flux(1,2) = flux(1,2) + up_k*(pp_k*vp_k)
            flux(2,2) = flux(2,2) + vp_k*(pp_k*vp_k)
            if (has_w) then
               flux(3,1) = flux(3,1) + wp_k*(pp_k*up_k)
               flux(3,2) = flux(3,2) + wp_k*(pp_k*vp_k)
               flux(1,3) = flux(1,3) + up_k*(pp_k*wp_k)
               flux(2,3) = flux(2,3) + vp_k*(pp_k*wp_k)
               flux(3,3) = flux(3,3) + wp_k*(pp_k*wp_k)
            end if

            pprime_k = pprime_k1

         end do

         ! pp_k, up_k, vp_k, wp_k: bottom layer

         ! Bottom layer thinner than the bottom boundary layer (a film on a shelf, held at
         ! rest): drag over the bottom boundary layer, the layers that feel the stress.
         ! Velocity = its thickness-weighted average, thickness (botfr 1) = its thickness.
         if (bbl_l .and. pp_k < pbl_l) then
            dbot = 0.0;  ubl = 0.0;  vbl = 0.0;  wwbl = 0.0
            !$acc loop seq
            do k = nlayers_l, 1, -1
               pk = qprime_df(1,I,k);  uk = qprime_df(2,I,k);  vk = qprime_df(3,I,k)
               wk = 0.0
               if (has_w) wk = qprime_df(4,I,k)
               if (pk < (g_l/init%alpha_mlswe(k)) * dry_l) then
                  pk = (g_l/init%alpha_mlswe(k)) * dry_l
                  uk = 0.0;  vk = 0.0;  wk = 0.0
               end if
               wbl  = min(pbl_l, dbot + pk) - dbot
               dbot = dbot + wbl
               ubl  = ubl  + wbl * uk
               vbl  = vbl  + wbl * vk
               wwbl = wwbl + wbl * wk
            end do
            pp_k = dbot
            up_k = ubl / dbot;  vp_k = vbl / dbot;  wp_k = wwbl / dbot
         end if

         btp%bcl_H_df(I)          = H_b
         btp%bcl_flux_df(:,:,I)   = flux(1:nv,1:nv)
         btp%bcl_btp_flux_df(1,I) = pp_k
         btp%bcl_btp_flux_df(2,I) = up_k
         btp%bcl_btp_flux_df(3,I) = vp_k
         if (has_w) btp%bcl_btp_flux_df(4,I) = wp_k

      end do
      !$acc end parallel loop

   end subroutine btp_colloc_begin

   subroutine btp_colloc_rk_stage(fused, a0, a1, a2, dtt, use_q0, use_q2, save0, save2)

      ! SSPRK stage for the update fused into the GPU volume kernel. With fused = .false.
      ! the volume kernel stores rhs_btp and ti_barotropic_ssprk_mlswe does the update.

      implicit none

      logical, intent(in) :: fused, use_q0, use_q2, save0, save2
      real,    intent(in) :: a0, a1, a2, dtt

      rk_fused  = fused
      rk_a0     = a0
      rk_a1     = a1
      rk_a2     = a2
      rk_dtt    = dtt
      rk_use_q0 = use_q0
      rk_use_q2 = use_q2
      rk_save0  = save0
      rk_save2  = save2

   end subroutine btp_colloc_rk_stage

   subroutine create_rhs_btp_colloc(G, inp, b, mf, par, btp, init, ref, mpic, tsp, mt, ik, &
                                    rhs_btp, qb_df, qprime_df)

      ! Collocated barotropic RHS of stage ik

      use mod_grid,             only: grid
      use mod_input,            only: input
      use mod_basis,            only: basis
      use mod_face,             only: face_CS
      use mod_parallel,         only: parallel_CS
      use mod_variables,        only: btp_CS
      use mod_initial,          only: initial
      use mod_ref,              only: mref
      use mod_mpi_communicator, only: mpi_communicator
      use mod_tensor,           only: tensor_CS
      use mod_metrics,          only: metrics

      implicit none

      type(grid),             intent(in)    :: G
      type(input),            intent(in)    :: inp
      type(basis),            intent(in)    :: b
      type(face_CS),          intent(in)    :: mf
      type(parallel_CS),      intent(in)    :: par
      type(btp_CS),           intent(inout) :: btp
      type(initial),          intent(in)    :: init
      type(mref),             intent(inout) :: ref
      type(mpi_communicator), intent(inout) :: mpic
      type(tensor_CS),        intent(in)    :: tsp
      type(metrics),          intent(in)    :: mt
      integer,                intent(in)    :: ik

      real, dimension(inp%nvar_btp-1,G%npoin),           intent(out)   :: rhs_btp
      real, dimension(inp%nvar_btp,G%npoin),             intent(inout) :: qb_df   ! updated when rk_fused
      real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(in)    :: qprime_df

      ! Stage weight in the time averages
      wst = real(inp%kstages) * init%ssprk_w(ik)

      ! 1. MPI halo exchange
      if (par%num_nbh > 0) &
         call btp_create_precommunicator(G, inp, b, mf, init, par, ref, mpic, qb_df, qprime_df, inp%nvar_btp)

      ! 2. Volume terms, 3. local face fluxes
      if (inp%lgpu_kernels) then
         ! GPU: the face kernel stores the face fluxes; the volume kernel then adds them
         ! at each node in a fixed order (no atomics, run-to-run reproducible). With
         ! rk_fused it also does the SSPRK update of the node instead of storing rhs_btp.
         if (.not. colloc_gather_set) then
            call btp_colloc_gather_setup(G, b, mf, btp)
            colloc_gather_set = .true.
         end if
         call btp_colloc_faces(G, b, inp, mf, init, btp, rhs_btp, qb_df, qprime_df)
         call btp_colloc_volume_gpu(G, b, inp, init, btp, tsp, mt, rhs_btp, qb_df)
      else
         call btp_colloc_volume_cpu(G, b, inp, init, btp, tsp, mt, rhs_btp, qb_df)
         call btp_colloc_faces(G, b, inp, mf, init, btp, rhs_btp, qb_df, qprime_df)
      end if

      ! 4. Receive the neighbour states, 5. MPI face fluxes, added at each node in a
      ! fixed order (with rk_fused: as a correction of the fused update)
      ! (the eta_cor source is added in the SSPRK update)
      if (par%num_nbh > 0) then

         if (.not. mpi_flux_set) then
            call btp_colloc_mpi_setup(G, b, mf, ref, inp%nlayers)
            mpi_flux_set = .true.
         end if

         call mpi_waitall(mpic%nreq, mpic%ireq, mpic%status, mpic%ierr)
         call unpack_data_dg_general_df(G, b, par, ref%q_send, ref%q_recv, ref%send_data_dg, ref%recv_data_dg, &
                                        ref%nbtp_var, ref%nboun_valid)
         call btp_colloc_nbhs_faces(G, inp, b, mf, par, btp, init, ref)
         call btp_colloc_mpi_apply(G, inp, init, mt, rhs_btp, qb_df)

      end if

   end subroutine create_rhs_btp_colloc

   subroutine btp_colloc_to_quad(G, inp, b, tsp, btp)

      ! Interpolate the nodal accumulators to the quadrature points

      use mod_grid,      only: grid
      use mod_input,     only: input
      use mod_basis,     only: basis
      use mod_tensor,    only: tensor_CS
      use mod_variables, only: btp_CS

      implicit none

      type(grid),      intent(in)    :: G
      type(input),     intent(in)    :: inp
      type(basis),     intent(in)    :: b
      type(tensor_CS), intent(in)    :: tsp
      type(btp_CS),    intent(inout) :: btp

      if (inp%lgpu_kernels) then
         call btp_colloc_to_quad_gpu(G, inp, b, btp)
      else
         call btp_colloc_to_quad_cpu(G, inp, b, tsp, btp)
      end if

   end subroutine btp_colloc_to_quad

   subroutine btp_colloc_to_quad_cpu(G, inp, b, tsp, btp)

      ! Interpolation to the quadrature points (CPU): volume x then y, faces along the face

      use mod_grid,      only: grid
      use mod_input,     only: input
      use mod_basis,     only: basis
      use mod_tensor,    only: tensor_CS
      use mod_variables, only: btp_CS

      implicit none

      type(grid),      intent(in)    :: G
      type(input),     intent(in)    :: inp
      type(basis),     intent(in)    :: b
      type(tensor_CS), intent(in)    :: tsp
      type(btp_CS),    intent(inout) :: btp

      real :: Ws(2, b%nglx, b%ngly), Wv(inp%nvar_btp-2, 6, b%nglx, b%ngly)   ! nodes: (ope, ope2), (Qu, Qv, Qw, tau_bot, mass flux, uvb)
      real :: Ts(2, b%nqx,  b%ngly), Tv(inp%nvar_btp-2, 6, b%nqx,  b%ngly)   ! after x
      real :: Qs(2, b%nqx,  b%nqy),  Qv(inp%nvar_btp-2, 6, b%nqx,  b%nqy)    ! quadrature points
      real :: Vp(inp%nlayers, b%nglx, b%ngly), Tp(inp%nlayers, b%nqx, b%ngly), Qp(inp%nlayers, b%nqx, b%nqy)   ! interface pressures A_m
      real :: pprime_ql(inp%nlayers), pprime_qr(inp%nlayers)

      integer :: Iq, I, iface, iquad, n, m, ie, kq, lq
      real    :: hi

      do ie = 1, G%nelem

         ! Nodal values of the element
         do m = 1, b%ngly
            do n = 1, b%nglx
               I = G%intma(n, m, 1, ie)
               Ws(1, n, m)   = btp%ope_ave_df(I)
               Ws(2, n, m)   = btp%ope2_ave_df(I)
               Wv(:, 1, n, m) = btp%Qu_ave_df(:,I)
               Wv(:, 2, n, m) = btp%Qv_ave_df(:,I)
               Wv(:, 3, n, m) = btp%Qw_ave_df(:,I)
               Wv(:, 4, n, m) = btp%tau_bot_ave_df(:,I)
               Wv(:, 5, n, m) = btp%btp_mass_flux_ave_df(:,I)
               Wv(:, 6, n, m) = btp%uvb_ave_df(:,I)
               Vp(:, n, m)    = btp%bcl_pprime_df(:,I)
            end do
         end do

         ! Interpolate in x
         Ts = 0.0
         Tv = 0.0
         Tp = 0.0
         do m = 1, b%ngly
            do kq = 1, b%nqx
               do n = 1, b%nglx
                  Ts(:, kq, m)    = Ts(:, kq, m)    + b%psiqx(n, kq) * Ws(:, n, m)
                  Tv(:, :, kq, m) = Tv(:, :, kq, m) + b%psiqx(n, kq) * Wv(:, :, n, m)
                  Tp(:, kq, m)    = Tp(:, kq, m)    + b%psiqx(n, kq) * Vp(:, n, m)
               end do
            end do
         end do

         ! Interpolate in y
         Qs = 0.0
         Qv = 0.0
         Qp = 0.0
         do lq = 1, b%nqy
            do m = 1, b%ngly
               Qs(:, :, lq)    = Qs(:, :, lq)    + b%psiqy(m, lq) * Ts(:, :, m)
               Qv(:, :, :, lq) = Qv(:, :, :, lq) + b%psiqy(m, lq) * Tv(:, :, :, m)
               Qp(:, :, lq)    = Qp(:, :, lq)    + b%psiqy(m, lq) * Tp(:, :, m)
            end do
         end do

         ! Store at the quadrature points
         do lq = 1, b%nqy
            do kq = 1, b%nqx
               Iq = G%intma_dg_quad(kq, lq, 1, ie)
               ! H_ave = ope2_ave * H_b, H_b from the interpolated A_m
               btp%H_ave(Iq)               = Qs(2, kq, lq) * sum(btp%bcl_dalpha(:) * Qp(:, kq, lq)**2)
               btp%ope_ave(Iq)             = Qs(1, kq, lq)
               btp%ope2_ave(Iq)            = Qs(2, kq, lq)
               btp%Qu_ave(:,Iq)            = Qv(:, 1, kq, lq)
               btp%Qv_ave(:,Iq)            = Qv(:, 2, kq, lq)
               btp%Qw_ave(:,Iq)            = Qv(:, 3, kq, lq)
               btp%tau_bot_ave(:,Iq)       = Qv(:, 4, kq, lq)
               btp%btp_mass_flux_ave(:,Iq) = Qv(:, 5, kq, lq)
               btp%uvb_ave(:,Iq)           = Qv(:, 6, kq, lq)
            end do
         end do

      end do

      ! Faces
      btp%btp_mass_flux_face_ave  = 0.0
      btp%H_face_ave              = 0.0
      btp%Qu_face_ave             = 0.0
      btp%Qv_face_ave             = 0.0
      btp%Qw_face_ave             = 0.0
      btp%ope_face_ave            = 0.0
      btp%ope2_face_ave           = 0.0
      btp%one_plus_eta_edge_2_ave = 0.0
      btp%uvb_face_ave            = 0.0

      do iface = 1, G%nface
         do iquad = 1, b%nq
            do n = 1, b%ngl

               hi = b%psiq(n, iquad)

               btp%btp_mass_flux_face_ave(:,iquad,iface) = btp%btp_mass_flux_face_ave(:,iquad,iface) &
                                                         + hi * btp%btp_mass_flux_face_ave_df(:,n,iface)
               btp%Qu_face_ave(:,iquad,iface)   = btp%Qu_face_ave(:,iquad,iface)   + hi * btp%Qu_face_ave_df(:,n,iface)
               btp%Qv_face_ave(:,iquad,iface)   = btp%Qv_face_ave(:,iquad,iface)   + hi * btp%Qv_face_ave_df(:,n,iface)
               btp%Qw_face_ave(:,iquad,iface)   = btp%Qw_face_ave(:,iquad,iface)   + hi * btp%Qw_face_ave_df(:,n,iface)
               btp%ope_face_ave(:,iquad,iface)  = btp%ope_face_ave(:,iquad,iface)  + hi * btp%ope_face_ave_df(:,n,iface)
               btp%ope2_face_ave(:,iquad,iface) = btp%ope2_face_ave(:,iquad,iface) + hi * btp%ope2_face_ave_df(:,n,iface)
               btp%one_plus_eta_edge_2_ave(iquad,iface) = btp%one_plus_eta_edge_2_ave(iquad,iface) &
                                                        + hi * btp%one_plus_eta_edge_2_ave_df(n,iface)
               btp%uvb_face_ave(:,:,iquad,iface) = btp%uvb_face_ave(:,:,iquad,iface) &
                                                 + hi * btp%uvb_face_ave_df(:,:,n,iface)

            end do
         end do
      end do

      ! H_face_ave from the interpolated A_m of each side
      do iface = 1, G%nface
         do iquad = 1, b%nq

            pprime_ql = 0.0
            pprime_qr = 0.0
            do n = 1, b%ngl
               hi = b%psiq(n, iquad)
               pprime_ql = pprime_ql + hi * btp%bcl_pprime_face_df(:,1,n,iface)
               pprime_qr = pprime_qr + hi * btp%bcl_pprime_face_df(:,2,n,iface)
            end do

            btp%H_face_ave(iquad,iface) = btp%one_plus_eta_edge_2_ave(iquad,iface) &
                                        * 0.5 * sum(btp%bcl_dalpha(:) * (pprime_ql**2 + pprime_qr**2))

         end do
      end do

   end subroutine btp_colloc_to_quad_cpu

   subroutine btp_colloc_to_quad_gpu(G, inp, b, btp)

      ! Interpolation to the quadrature points (GPU), as btp_colloc_to_quad_cpu

      use mod_grid,      only: grid
      use mod_input,     only: input
      use mod_basis,     only: basis
      use mod_variables, only: btp_CS

      implicit none

      type(grid),   intent(in)    :: G
      type(input),  intent(in)    :: inp
      type(basis),  intent(in)    :: b
      type(btp_CS), intent(inout) :: btp

      integer :: ie, kq, lq, n, m, iv, k, I, Iq, iface, iquad, nv
      integer :: nelem_l, nglx_l, ngly_l, nqx_l, nqy_l, nlayers_l, nface_l, nq_l, ngl_l
      real    :: hi, s_ope, s_ope2, s_H, p_k, pl, pr
      real    :: s_qu(3), s_qv(3), s_qw(3), s_tb(3), s_mf(3), s_uv(3)
      real    :: s_mff(3), s_quf(3), s_qvf(3), s_qwf(3), s_opef(2), s_ope2f(2), s_oe2, s_uvf(3,2)

      nv        = inp%nvar_btp - 2
      nelem_l   = G%nelem
      nglx_l    = b%nglx
      ngly_l    = b%ngly
      nqx_l     = b%nqx
      nqy_l     = b%nqy
      nlayers_l = inp%nlayers
      nface_l   = G%nface
      nq_l      = b%nq
      ngl_l     = b%ngl

      ! Volume quadrature points
      !$acc parallel loop default(present) gang vector collapse(3) async(1)                    &
      !$acc    present(G%intma, G%intma_dg_quad, b%psiqx, b%psiqy, btp%ope_ave_df,             &
      !$acc            btp%ope2_ave_df, btp%Qu_ave_df, btp%Qv_ave_df, btp%Qw_ave_df,           &
      !$acc            btp%tau_bot_ave_df, btp%btp_mass_flux_ave_df, btp%uvb_ave_df,           &
      !$acc            btp%bcl_pprime_df, btp%bcl_dalpha,                                      &
      !$acc            btp%H_ave, btp%ope_ave, btp%ope2_ave, btp%Qu_ave, btp%Qv_ave,           &
      !$acc            btp%Qw_ave, btp%tau_bot_ave, btp%btp_mass_flux_ave, btp%uvb_ave)        &
      !$acc    private(Iq, I, n, m, iv, k, hi, s_ope, s_ope2, s_H, p_k,                        &
      !$acc            s_qu, s_qv, s_qw, s_tb, s_mf, s_uv)                                     &
      !$acc    firstprivate(nv, nglx_l, ngly_l, nlayers_l)
      do ie = 1, nelem_l
         do lq = 1, nqy_l
            do kq = 1, nqx_l

               s_ope  = 0.0
               s_ope2 = 0.0
               s_qu = 0.0;  s_qv = 0.0;  s_qw = 0.0;  s_tb = 0.0;  s_mf = 0.0;  s_uv = 0.0
               !$acc loop seq
               do m = 1, ngly_l
                  !$acc loop seq
                  do n = 1, nglx_l
                     I  = G%intma(n, m, 1, ie)
                     hi = b%psiqx(n, kq) * b%psiqy(m, lq)
                     s_ope  = s_ope  + hi * btp%ope_ave_df(I)
                     s_ope2 = s_ope2 + hi * btp%ope2_ave_df(I)
                     !$acc loop seq
                     do iv = 1, nv
                        s_qu(iv) = s_qu(iv) + hi * btp%Qu_ave_df(iv,I)
                        s_qv(iv) = s_qv(iv) + hi * btp%Qv_ave_df(iv,I)
                        s_qw(iv) = s_qw(iv) + hi * btp%Qw_ave_df(iv,I)
                        s_tb(iv) = s_tb(iv) + hi * btp%tau_bot_ave_df(iv,I)
                        s_mf(iv) = s_mf(iv) + hi * btp%btp_mass_flux_ave_df(iv,I)
                        s_uv(iv) = s_uv(iv) + hi * btp%uvb_ave_df(iv,I)
                     end do
                  end do
               end do

               ! H_b from the interpolated A_m
               s_H = 0.0
               !$acc loop seq
               do k = 1, nlayers_l
                  p_k = 0.0
                  !$acc loop seq
                  do m = 1, ngly_l
                     !$acc loop seq
                     do n = 1, nglx_l
                        p_k = p_k + b%psiqx(n, kq) * b%psiqy(m, lq) * btp%bcl_pprime_df(k, G%intma(n, m, 1, ie))
                     end do
                  end do
                  s_H = s_H + btp%bcl_dalpha(k) * p_k * p_k
               end do

               Iq = G%intma_dg_quad(kq, lq, 1, ie)
               btp%H_ave(Iq)    = s_ope2 * s_H
               btp%ope_ave(Iq)  = s_ope
               btp%ope2_ave(Iq) = s_ope2
               !$acc loop seq
               do iv = 1, nv
                  btp%Qu_ave(iv,Iq)            = s_qu(iv)
                  btp%Qv_ave(iv,Iq)            = s_qv(iv)
                  btp%Qw_ave(iv,Iq)            = s_qw(iv)
                  btp%tau_bot_ave(iv,Iq)       = s_tb(iv)
                  btp%btp_mass_flux_ave(iv,Iq) = s_mf(iv)
                  btp%uvb_ave(iv,Iq)           = s_uv(iv)
               end do

            end do
         end do
      end do
      !$acc end parallel loop

      ! Face quadrature points
      !$acc parallel loop default(present) gang vector collapse(2) async(1)                    &
      !$acc    present(b%psiq, btp%btp_mass_flux_face_ave_df, btp%Qu_face_ave_df,              &
      !$acc            btp%Qv_face_ave_df, btp%Qw_face_ave_df, btp%ope_face_ave_df,            &
      !$acc            btp%ope2_face_ave_df, btp%one_plus_eta_edge_2_ave_df,                   &
      !$acc            btp%uvb_face_ave_df, btp%bcl_pprime_face_df, btp%bcl_dalpha,            &
      !$acc            btp%btp_mass_flux_face_ave, btp%H_face_ave, btp%Qu_face_ave,            &
      !$acc            btp%Qv_face_ave, btp%Qw_face_ave, btp%ope_face_ave, btp%ope2_face_ave,  &
      !$acc            btp%one_plus_eta_edge_2_ave, btp%uvb_face_ave)                          &
      !$acc    private(n, iv, k, hi, s_mff, s_quf, s_qvf, s_qwf, s_opef, s_ope2f, s_oe2,       &
      !$acc            s_uvf, s_H, pl, pr)                                                     &
      !$acc    firstprivate(nv, ngl_l, nlayers_l)
      do iface = 1, nface_l
         do iquad = 1, nq_l

            s_mff = 0.0;  s_quf = 0.0;  s_qvf = 0.0;  s_qwf = 0.0
            s_opef = 0.0;  s_ope2f = 0.0;  s_oe2 = 0.0;  s_uvf = 0.0
            !$acc loop seq
            do n = 1, ngl_l
               hi = b%psiq(n, iquad)
               !$acc loop seq
               do iv = 1, nv
                  s_mff(iv)    = s_mff(iv)    + hi * btp%btp_mass_flux_face_ave_df(iv,n,iface)
                  s_quf(iv)    = s_quf(iv)    + hi * btp%Qu_face_ave_df(iv,n,iface)
                  s_qvf(iv)    = s_qvf(iv)    + hi * btp%Qv_face_ave_df(iv,n,iface)
                  s_qwf(iv)    = s_qwf(iv)    + hi * btp%Qw_face_ave_df(iv,n,iface)
                  s_uvf(iv,1)  = s_uvf(iv,1)  + hi * btp%uvb_face_ave_df(iv,1,n,iface)
                  s_uvf(iv,2)  = s_uvf(iv,2)  + hi * btp%uvb_face_ave_df(iv,2,n,iface)
               end do
               s_opef(1)  = s_opef(1)  + hi * btp%ope_face_ave_df(1,n,iface)
               s_opef(2)  = s_opef(2)  + hi * btp%ope_face_ave_df(2,n,iface)
               s_ope2f(1) = s_ope2f(1) + hi * btp%ope2_face_ave_df(1,n,iface)
               s_ope2f(2) = s_ope2f(2) + hi * btp%ope2_face_ave_df(2,n,iface)
               s_oe2      = s_oe2      + hi * btp%one_plus_eta_edge_2_ave_df(n,iface)
            end do

            ! H_face_ave from the interpolated A_m of each side
            s_H = 0.0
            !$acc loop seq
            do k = 1, nlayers_l
               pl = 0.0
               pr = 0.0
               !$acc loop seq
               do n = 1, ngl_l
                  pl = pl + b%psiq(n, iquad) * btp%bcl_pprime_face_df(k,1,n,iface)
                  pr = pr + b%psiq(n, iquad) * btp%bcl_pprime_face_df(k,2,n,iface)
               end do
               s_H = s_H + btp%bcl_dalpha(k) * (pl*pl + pr*pr)
            end do

            !$acc loop seq
            do iv = 1, nv
               btp%btp_mass_flux_face_ave(iv,iquad,iface) = s_mff(iv)
               btp%Qu_face_ave(iv,iquad,iface)            = s_quf(iv)
               btp%Qv_face_ave(iv,iquad,iface)            = s_qvf(iv)
               btp%Qw_face_ave(iv,iquad,iface)            = s_qwf(iv)
               btp%uvb_face_ave(iv,1,iquad,iface)         = s_uvf(iv,1)
               btp%uvb_face_ave(iv,2,iquad,iface)         = s_uvf(iv,2)
            end do
            btp%ope_face_ave(1,iquad,iface)          = s_opef(1)
            btp%ope_face_ave(2,iquad,iface)          = s_opef(2)
            btp%ope2_face_ave(1,iquad,iface)         = s_ope2f(1)
            btp%ope2_face_ave(2,iquad,iface)         = s_ope2f(2)
            btp%one_plus_eta_edge_2_ave(iquad,iface) = s_oe2
            btp%H_face_ave(iquad,iface)              = s_oe2 * 0.5 * s_H

         end do
      end do
      !$acc end parallel loop

   end subroutine btp_colloc_to_quad_gpu

   subroutine btp_colloc_flux_match(G, inp, b, mf, mt, tsp, btp)

      ! Flux match, nodal step: scale the degree-N mode of the handed-over mass flux by
      ! (2N+1)/N so the layers' exact integrals equal the GLL sums
      ! (docs/redesign/btp_collocation_fluxmatch).
      ! Cartesian: in place. Sphere: contravariant fluxes into btp%flux_match_df, _face_df.

      use mod_grid,      only: grid
      use mod_input,     only: input, is_sphere_geometry
      use mod_basis,     only: basis
      use mod_face,      only: face_CS
      use mod_metrics,   only: metrics
      use mod_tensor,    only: tensor_CS
      use mod_variables, only: btp_CS

      implicit none

      type(grid),      intent(in)    :: G
      type(input),     intent(in)    :: inp
      type(basis),     intent(in)    :: b
      type(face_CS),   intent(in)    :: mf
      type(metrics),   intent(in)    :: mt
      type(tensor_CS), intent(in)    :: tsp
      type(btp_CS),    intent(inout) :: btp

      real    :: pn(b%ngl), pw(b%ngl), wg(b%ngl)
      real    :: fac, a, jac, f1, f2, f3
      integer :: ie, iface, iv, n, m, I, ngl_l, nelem_l, nface_l

      ngl_l   = b%ngl
      nelem_l = G%nelem
      nface_l = G%nface
      wg      = b%wgl(:)

      call flux_match_weights(b, pn, pw, fac)

      if (.not. is_sphere_geometry(inp%geometry_type)) then

         ! Volume: x-flux along eta, y-flux along xi
         !$acc parallel loop async(1) default(present) gang vector present(G%intma, btp%btp_mass_flux_ave_df) &
         !$acc    copyin(pn, pw) private(a, I, n, m)
         do ie = 1, nelem_l
            do n = 1, ngl_l
               a = 0.0
               do m = 1, ngl_l
                  I = G%intma(n, m, 1, ie)
                  a = a + pw(m) * btp%btp_mass_flux_ave_df(1, I)
               end do
               do m = 1, ngl_l
                  I = G%intma(n, m, 1, ie)
                  btp%btp_mass_flux_ave_df(1, I) = btp%btp_mass_flux_ave_df(1, I) + fac * a * pn(m)
               end do
            end do
            do m = 1, ngl_l
               a = 0.0
               do n = 1, ngl_l
                  I = G%intma(n, m, 1, ie)
                  a = a + pw(n) * btp%btp_mass_flux_ave_df(2, I)
               end do
               do n = 1, ngl_l
                  I = G%intma(n, m, 1, ie)
                  btp%btp_mass_flux_ave_df(2, I) = btp%btp_mass_flux_ave_df(2, I) + fac * a * pn(n)
               end do
            end do
         end do
         !$acc end parallel loop

         ! Faces: along the face
         !$acc parallel loop async(1) default(present) gang vector collapse(2) present(btp%btp_mass_flux_face_ave_df) &
         !$acc    copyin(pn, pw) private(a, n)
         do iface = 1, nface_l
            do iv = 1, 2
               a = 0.0
               do n = 1, ngl_l
                  a = a + pw(n) * btp%btp_mass_flux_face_ave_df(iv, n, iface)
               end do
               do n = 1, ngl_l
                  btp%btp_mass_flux_face_ave_df(iv, n, iface) = btp%btp_mass_flux_face_ave_df(iv, n, iface) &
                                                              + fac * a * pn(n)
               end do
            end do
         end do
         !$acc end parallel loop

         !$acc wait(1)   ! queue 1 work of this routine done before returning
         return
      end if

      ! Sphere
      ! Contravariant fluxes J grad(xi,eta,zeta).F
      !$acc parallel loop async(1) default(present) gang vector collapse(3)                                    &
      !$acc    present(G%intma, tsp%wjac_df, mt%ksi_x, mt%ksi_y, mt%ksi_z, mt%eta_x, mt%eta_y,                 &
      !$acc            mt%eta_z, mt%zeta_x, mt%zeta_y, mt%zeta_z, btp%btp_mass_flux_ave_df, btp%flux_match_df) &
      !$acc    copyin(wg) private(I, jac, f1, f2, f3)
      do ie = 1, nelem_l
         do m = 1, ngl_l
            do n = 1, ngl_l
               I   = G%intma(n, m, 1, ie)
               jac = tsp%wjac_df(I) / (wg(n) * wg(m))
               f1  = btp%btp_mass_flux_ave_df(1, I)
               f2  = btp%btp_mass_flux_ave_df(2, I)
               f3  = btp%btp_mass_flux_ave_df(3, I)
               btp%flux_match_df(1, I) = jac * (mt%ksi_x(n,m,1,ie)*f1  + mt%ksi_y(n,m,1,ie)*f2  + mt%ksi_z(n,m,1,ie)*f3)
               btp%flux_match_df(2, I) = jac * (mt%eta_x(n,m,1,ie)*f1  + mt%eta_y(n,m,1,ie)*f2  + mt%eta_z(n,m,1,ie)*f3)
               btp%flux_match_df(3, I) = jac * (mt%zeta_x(n,m,1,ie)*f1 + mt%zeta_y(n,m,1,ie)*f2 + mt%zeta_z(n,m,1,ie)*f3)
            end do
         end do
      end do
      !$acc end parallel loop

      ! Scale: xi-term along eta, eta-term along xi, zeta-term along both
      !$acc parallel loop async(1) default(present) gang vector             &
      !$acc    present(G%intma, btp%flux_match_df)                          &
      !$acc    copyin(pn, pw) private(a, I, n, m)
      do ie = 1, nelem_l
         do n = 1, ngl_l
            a = 0.0
            do m = 1, ngl_l
               a = a + pw(m) * btp%flux_match_df(1, G%intma(n, m, 1, ie))
            end do
            do m = 1, ngl_l
               I = G%intma(n, m, 1, ie)
               btp%flux_match_df(1, I) = btp%flux_match_df(1, I) + fac * a * pn(m)
            end do
         end do
         do m = 1, ngl_l
            a = 0.0
            do n = 1, ngl_l
               a = a + pw(n) * btp%flux_match_df(2, G%intma(n, m, 1, ie))
            end do
            do n = 1, ngl_l
               I = G%intma(n, m, 1, ie)
               btp%flux_match_df(2, I) = btp%flux_match_df(2, I) + fac * a * pn(n)
            end do
         end do
         do m = 1, ngl_l
            a = 0.0
            do n = 1, ngl_l
               a = a + pw(n) * btp%flux_match_df(3, G%intma(n, m, 1, ie))
            end do
            do n = 1, ngl_l
               I = G%intma(n, m, 1, ie)
               btp%flux_match_df(3, I) = btp%flux_match_df(3, I) + fac * a * pn(n)
            end do
         end do
         do n = 1, ngl_l
            a = 0.0
            do m = 1, ngl_l
               a = a + pw(m) * btp%flux_match_df(3, G%intma(n, m, 1, ie))
            end do
            do m = 1, ngl_l
               I = G%intma(n, m, 1, ie)
               btp%flux_match_df(3, I) = btp%flux_match_df(3, I) + fac * a * pn(m)
            end do
         end do
      end do
      !$acc end parallel loop

      ! Faces: J_f n.F*, scaled along the face
      !$acc parallel loop async(1) default(present) gang vector                                &
      !$acc    present(mf%normal_vector, mf%jac_face, btp%btp_mass_flux_face_ave_df,           &
      !$acc            btp%flux_match_face_df)                                                 &
      !$acc    copyin(pn, pw, wg) private(a, n)
      do iface = 1, nface_l
         do n = 1, ngl_l
            btp%flux_match_face_df(n, iface) = mf%jac_face(n, 1, iface) / wg(n) *                                       &
                              ( mf%normal_vector(1, n, 1, iface) * btp%btp_mass_flux_face_ave_df(1, n, iface) &
                              + mf%normal_vector(2, n, 1, iface) * btp%btp_mass_flux_face_ave_df(2, n, iface) &
                              + mf%normal_vector(3, n, 1, iface) * btp%btp_mass_flux_face_ave_df(3, n, iface) )
         end do
         a = 0.0
         do n = 1, ngl_l
            a = a + pw(n) * btp%flux_match_face_df(n, iface)
         end do
         do n = 1, ngl_l
            btp%flux_match_face_df(n, iface) = btp%flux_match_face_df(n, iface) + fac * a * pn(n)
         end do
      end do
      !$acc end parallel loop

      !$acc wait(1)   ! queue 1 work of this routine done before returning

   end subroutine btp_colloc_flux_match

   subroutine btp_colloc_flux_match_quad(G, inp, b, mf, mt, tsp, btp)

      ! Flux match, quadrature step (sphere): solve J_q grad(xi,eta,zeta)_q . F = I(flux_match_df);
      ! on faces reset the normal part to I(flux_match_face_df)/J_fq

      use mod_grid,      only: grid
      use mod_input,     only: input, is_sphere_geometry
      use mod_basis,     only: basis
      use mod_face,      only: face_CS
      use mod_metrics,   only: metrics
      use mod_tensor,    only: tensor_CS
      use mod_variables, only: btp_CS

      implicit none

      type(grid),      intent(in)    :: G
      type(input),     intent(in)    :: inp
      type(basis),     intent(in)    :: b
      type(face_CS),   intent(in)    :: mf
      type(metrics),   intent(in)    :: mt
      type(tensor_CS), intent(in)    :: tsp
      type(btp_CS),    intent(inout) :: btp

      real    :: t1, t2, t3, hi, jac, det, a11, a12, a13, a21, a22, a23, a31, a32, a33, gq, un, d
      real    :: wqx(b%nqx), wqy(b%nqy), wqf(b%nq)   ! quadrature weights
      integer :: ie, iqx, iqy, iquad, iface, n, m, I, Iq, ngl_l, nqx_l, nqy_l, nq_l, nelem_l, nface_l

      if (.not. is_sphere_geometry(inp%geometry_type)) return

      ngl_l   = b%ngl
      nqx_l   = b%nqx
      nqy_l   = b%nqy
      nq_l    = b%nq
      nelem_l = G%nelem
      nface_l = G%nface
      wqx     = b%wnqx(:)
      wqy     = b%wnqy(:)
      wqf     = b%wnq(:)

      !$acc parallel loop async(1) default(present) gang vector collapse(3)                          &
      !$acc    present(G%intma, G%intma_dg_quad, b%psiqx, b%psiqy, tsp%wjac,                         &
      !$acc            mt%ksiq_x, mt%ksiq_y, mt%ksiq_z, mt%etaq_x, mt%etaq_y, mt%etaq_z,             &
      !$acc            mt%zetaq_x, mt%zetaq_y, mt%zetaq_z, btp%flux_match_df, btp%btp_mass_flux_ave) &
      !$acc    copyin(wqx, wqy) private(Iq, I, n, m, hi, t1, t2, t3, jac, det, a11, a12, a13, a21, a22, a23, a31, a32, a33)
      do ie = 1, nelem_l
         do iqy = 1, nqy_l
            do iqx = 1, nqx_l

               Iq = G%intma_dg_quad(iqx, iqy, 1, ie)

               t1 = 0.0;  t2 = 0.0;  t3 = 0.0
               do m = 1, ngl_l
                  do n = 1, ngl_l
                     I  = G%intma(n, m, 1, ie)
                     hi = b%psiqx(n, iqx) * b%psiqy(m, iqy)
                     t1 = t1 + hi * btp%flux_match_df(1, I)
                     t2 = t2 + hi * btp%flux_match_df(2, I)
                     t3 = t3 + hi * btp%flux_match_df(3, I)
                  end do
               end do

               jac = tsp%wjac(Iq) / (wqx(iqx) * wqy(iqy))
               a11 = jac*mt%ksiq_x(iqx,iqy,1,ie);   a12 = jac*mt%ksiq_y(iqx,iqy,1,ie);   a13 = jac*mt%ksiq_z(iqx,iqy,1,ie)
               a21 = jac*mt%etaq_x(iqx,iqy,1,ie);   a22 = jac*mt%etaq_y(iqx,iqy,1,ie);   a23 = jac*mt%etaq_z(iqx,iqy,1,ie)
               a31 = jac*mt%zetaq_x(iqx,iqy,1,ie);  a32 = jac*mt%zetaq_y(iqx,iqy,1,ie);  a33 = jac*mt%zetaq_z(iqx,iqy,1,ie)

               det = a11*(a22*a33 - a23*a32) - a12*(a21*a33 - a23*a31) + a13*(a21*a32 - a22*a31)

               btp%btp_mass_flux_ave(1, Iq) = ( t1*(a22*a33 - a23*a32) - a12*(t2*a33 - a23*t3)   &
                                              + a13*(t2*a32 - a22*t3) ) / det
               btp%btp_mass_flux_ave(2, Iq) = ( a11*(t2*a33 - a23*t3) - t1*(a21*a33 - a23*a31)   &
                                              + a13*(a21*t3 - t2*a31) ) / det
               btp%btp_mass_flux_ave(3, Iq) = ( a11*(a22*t3 - t2*a32) - a12*(a21*t3 - t2*a31)    &
                                              + t1*(a21*a32 - a22*a31) ) / det
            end do
         end do
      end do
      !$acc end parallel loop

      !$acc parallel loop async(1) default(present) gang vector collapse(2)                                          &
      !$acc    present(b%psiq, mf%normal_vector_q, mf%jac_faceq, btp%flux_match_face_df, btp%btp_mass_flux_face_ave) &
      !$acc    copyin(wqf) private(n, gq, un, d)
      do iface = 1, nface_l
         do iquad = 1, nq_l
            gq = 0.0
            do n = 1, ngl_l
               gq = gq + b%psiq(n, iquad) * btp%flux_match_face_df(n, iface)
            end do
            un = mf%normal_vector_q(1, iquad, 1, iface) * btp%btp_mass_flux_face_ave(1, iquad, iface) &
               + mf%normal_vector_q(2, iquad, 1, iface) * btp%btp_mass_flux_face_ave(2, iquad, iface) &
               + mf%normal_vector_q(3, iquad, 1, iface) * btp%btp_mass_flux_face_ave(3, iquad, iface)
            d  = gq * wqf(iquad) / mf%jac_faceq(iquad, 1, iface) - un
            btp%btp_mass_flux_face_ave(1, iquad, iface) = btp%btp_mass_flux_face_ave(1, iquad, iface) &
                                                        + d * mf%normal_vector_q(1, iquad, 1, iface)
            btp%btp_mass_flux_face_ave(2, iquad, iface) = btp%btp_mass_flux_face_ave(2, iquad, iface) &
                                                        + d * mf%normal_vector_q(2, iquad, 1, iface)
            btp%btp_mass_flux_face_ave(3, iquad, iface) = btp%btp_mass_flux_face_ave(3, iquad, iface) &
                                                        + d * mf%normal_vector_q(3, iquad, 1, iface)
         end do
      end do
      !$acc end parallel loop

      !$acc wait(1)   ! queue 1 work of this routine done before returning

   end subroutine btp_colloc_flux_match_quad

   subroutine flux_match_weights(b, pn, pw, fac)

      ! P_N at the GLL nodes, its projection weights, and (2N+1)/N - 1

      use mod_basis, only: basis

      implicit none

      type(basis), intent(in)  :: b
      real,        intent(out) :: pn(b%ngl), pw(b%ngl), fac

      real    :: p0, p1, p2, x, nrm
      integer :: n, j

      do n = 1, b%ngl
         x  = b%xgl(n)
         p0 = 1.0
         p1 = x
         do j = 1, b%ngl - 2
            p2 = (real(2*j+1)*x*p1 - real(j)*p0) / real(j+1)
            p0 = p1
            p1 = p2
         end do
         pn(n) = p1
      end do
      nrm = sum(b%wgl(:) * pn(:)**2)
      pw  = b%wgl(:) * pn(:) / nrm
      fac = real(b%ngl) / real(b%ngl - 1)

   end subroutine flux_match_weights

   subroutine btp_colloc_set_etacor(G, inp, mt, btp, q_df, qb_df)

      ! eta_cor: d = sum dp_k - p_b becomes a mass source d/dt for this step
      ! (stored before M^-1)

      use mod_grid,      only: grid
      use mod_input,     only: input
      use mod_metrics,   only: metrics
      use mod_variables, only: btp_CS

      implicit none

      type(grid),    intent(in)    :: G
      type(input),   intent(in)    :: inp
      type(metrics), intent(in)    :: mt
      type(btp_CS),  intent(inout) :: btp

      real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(in) :: q_df
      real, dimension(inp%nvar_btp,G%npoin),             intent(in) :: qb_df

      integer :: I, npoin_l
      real    :: dt_l

      npoin_l = G%npoin
      dt_l    = inp%dt

      !$acc parallel loop default(present) gang vector async(1) present(q_df, qb_df, mt%massinv, btp%etacor_src_df) &
      !$acc    firstprivate(dt_l)
      do I = 1, npoin_l
         btp%etacor_src_df(I) = (sum(q_df(1,I,:)) - qb_df(1,I)) / (dt_l * mt%massinv(I))
      end do
      !$acc end parallel loop

   end subroutine btp_colloc_set_etacor

   subroutine btp_colloc_volume_cpu(G, b, inp, init, btp, tsp, mt, rhs_btp, qb_df)
      ! Collocated volume term (CPU): physics of create_rhs_btp_volume_qdf_qp at the
      ! GLL nodes, projected onto the test functions by sum factorisation
      use mod_grid,      only: grid
      use mod_basis,     only: basis
      use mod_constants, only: gravity
      use mod_initial,   only: initial
      use mod_variables, only: btp_CS
      use mod_input,     only: input
      use mod_tensor,    only: tensor_CS
      ! use mod_initial_mlswe, only: check_btp_thickness   ! check off for now (host sync each substep)
      use mod_ape,       only: ape_on, ape_force_btp_df
      use mod_metrics,   only: metrics

      implicit none

      type(grid),      intent(in)    :: G
      type(basis),     intent(in)    :: b
      type(input),     intent(in)    :: inp
      type(initial),   intent(in)    :: init
      type(btp_CS),    intent(inout) :: btp
      type(tensor_CS), intent(in)    :: tsp
      type(metrics),   intent(in)    :: mt

      real, dimension(inp%nvar_btp,G%npoin),   intent(in)  :: qb_df
      real, dimension(inp%nvar_btp-1,G%npoin), intent(out) :: rhs_btp

      real :: sc_x, sc_y, sc_z, Hq, qu, quv, qvu, qv, quz, qvz, qwu, qwv, qw, H_b
      real :: wq, hi, dhdx, dhdy, dhdz, tb_u, tb_v, tb_w, ope, ope2
      real :: dp, dpp, udp, vdp, wdp, ub, vb, wb, ubot, vbot, wbot, spd, pbq
      real :: pp_k, up_k, vp_k, wp_k
      real :: sum_up2, sum_uv, sum_vu, sum_vp2, sum_uw, sum_vw, sum_ww, sum_wu, sum_wv
      real :: cfx, cfy, cfz
      integer :: I, Iq, ie, kx, ky, l, neq
      real    :: e_x, e_y, e_z, n_x, n_y, n_z, c_x, c_y, c_z
      real    :: F(3,4), S(4), Fe(4), Fn(4), Fc(4)
      real    :: ope_pp_e(inp%nlayers, b%nglx, b%ngly)   ! split form: ope*A_m, J grad xi, J grad eta
      real    :: jac_e(3, b%nglx, b%ngly), jac_n(3, b%nglx, b%ngly)   ! split form: ope*A_m, J grad xi, J grad eta
      real    :: h_e(b%nglx, b%nglx), h_n(b%ngly, b%ngly)   ! pair weights w_j D_ji - w_i D_ij
      real    :: H_bcl_qij, f_ij, t_ij, jac
      integer :: nv, m, ic, Il
      integer :: npts_l, botfr_l
      real    :: cd_l, alpha_bot_l
      logical :: has_w, ape_l

      npts_l      = b%npts
      botfr_l     = inp%botfr
      cd_l        = real(inp%cd_mlswe)
      alpha_bot_l = real(init%alpha_mlswe(inp%nlayers))
      has_w       = (inp%nvar_btp == 5) ! sphere: w carried
      ape_l       = ape_on              ! Chen APE


      rhs_btp = 0.0

      ! Thickness check (off: host sync each substep)
      ! call check_btp_thickness(b, G, inp, qb_df, 'btp_colloc_volume_cpu')

      neq = 3
      if (has_w) neq = 4

      ! Momentum components of the split-form pressure (u, v; and w on the sphere).
      ! Restored: this line was lost in e2276ca, leaving nv unset on the CPU path
      nv = neq - 1

      ! Split-form pair weights, h(j,i) = -h(i,j)
      do kx = 1, b%nglx
         do l = 1, b%nglx
            h_e(kx,l) = b%wglx(l)*b%dpsix(kx,l) - b%wglx(kx)*b%dpsix(l,kx)
         end do
      end do
      do ky = 1, b%ngly
         do l = 1, b%ngly
            h_n(ky,l) = b%wgly(l)*b%dpsiy(ky,l) - b%wgly(ky)*b%dpsiy(l,ky)
         end do
      end do

      do ie = 1, G%nelem
         do ky = 1, b%ngly
            do kx = 1, b%nglx
               Iq = G%intma(kx, ky, 1, ie)

               dp = 0.0;  dpp = 0.0;  udp = 0.0;  vdp = 0.0;  wdp = 0.0

               ! Barotropic state at the node
               dp  = qb_df(1, Iq);  dpp = qb_df(2, Iq)
               udp = qb_df(3, Iq);  vdp = qb_df(4, Iq)
               if (has_w) wdp = qb_df(5, Iq)

               ! Layer coefficients of this sub-cycle
               H_b     = btp%bcl_H_df(Iq)
               sum_up2 = btp%bcl_flux_df(1,1,Iq)
               sum_uv  = btp%bcl_flux_df(1,2,Iq)
               sum_vu  = btp%bcl_flux_df(2,1,Iq)
               sum_vp2 = btp%bcl_flux_df(2,2,Iq)
               pp_k    = btp%bcl_btp_flux_df(1,Iq)
               up_k    = btp%bcl_btp_flux_df(2,Iq)
               vp_k    = btp%bcl_btp_flux_df(3,Iq)
               pbq     = init%pbprime_df(Iq)

               sum_uw = 0.0;  sum_vw = 0.0;  sum_ww = 0.0;  wp_k = 0.0
               sum_wu = 0.0;  sum_wv = 0.0
               if (has_w) then
                  sum_uw = btp%bcl_flux_df(3,1,Iq)
                  sum_vw = btp%bcl_flux_df(3,2,Iq)
                  sum_wu = btp%bcl_flux_df(1,3,Iq)
                  sum_wv = btp%bcl_flux_df(2,3,Iq)
                  sum_ww = btp%bcl_flux_df(3,3,Iq)
                  wp_k   = btp%bcl_btp_flux_df(4,Iq)
               end if

               wq = tsp%wjac_df(Iq)
               ub = udp / dp;  vb = vdp / dp;  wb = wdp / dp

               ! Coriolis vector f r_hat ((0,0,f) on Cartesian)
               cfx = init%coriolis_df(Iq)*init%kvector(1, Iq)
               cfy = init%coriolis_df(Iq)*init%kvector(2, Iq)
               cfz = init%coriolis_df(Iq)*init%kvector(3, Iq)

               tb_u = 0.0;  tb_v = 0.0;  tb_w = 0.0
               if (botfr_l == 1) then
                  ubot = up_k + ub;  vbot = vp_k + vb;  wbot = wp_k + wb
                  spd  = (cd_l / gravity) * pp_k
                  tb_u = spd * ubot;  tb_v = spd * vbot;  tb_w = spd * wbot
               elseif (botfr_l == 2) then
                  ubot = up_k + ub;  vbot = vp_k + vb;  wbot = wp_k + wb
                  spd  = (cd_l / alpha_bot_l) * sqrt(ubot**2 + vbot**2 + wbot**2)
                  tb_u = spd * ubot;  tb_v = spd * vbot;  tb_w = spd * wbot
               elseif (botfr_l == 3) then
                  ! Linear stress rho cd u_bot, cd [m s-1]
                  ubot = up_k + ub;  vbot = vp_k + vb;  wbot = wp_k + wb
                  spd  = cd_l / alpha_bot_l
                  tb_u = spd * ubot;  tb_v = spd * vbot;  tb_w = spd * wbot
               end if

               ! Sources: Coriolis -f x (p u), wind, bottom stress, bottom slope
               sc_x = -(cfy*wdp - cfz*vdp)                                  &
                  + gravity * (init%tau_wind_df(1, Iq) - tb_u)                 &
                  - gravity * dp * init%grad_zbot_df(1, Iq)
               sc_y = -(cfz*udp - cfx*wdp)                                  &
                  + gravity * (init%tau_wind_df(2, Iq) - tb_v)                 &
                  - gravity * dp * init%grad_zbot_df(2, Iq)

               ope  = 1.0 + (dpp / pbq)
               ope2 = ope * ope
               Hq   = ope2 * H_b

               qu  = ub * udp + ope * sum_up2
               quv = vb * udp + ope * sum_uv
               qvu = ub * vdp + ope * sum_vu
               qv  = vb * vdp + ope * sum_vp2

               ! Time-average accumulators
               btp%Qu_ave_df(1,Iq) = btp%Qu_ave_df(1,Iq) + wst*(qu)
               btp%Qu_ave_df(2,Iq) = btp%Qu_ave_df(2,Iq) + wst*(quv)
               btp%Qv_ave_df(1,Iq) = btp%Qv_ave_df(1,Iq) + wst*(qvu)
               btp%Qv_ave_df(2,Iq) = btp%Qv_ave_df(2,Iq) + wst*(qv)
               btp%tau_bot_ave_df(1,Iq) = btp%tau_bot_ave_df(1,Iq) + wst*(tb_u)
               btp%tau_bot_ave_df(2,Iq) = btp%tau_bot_ave_df(2,Iq) + wst*(tb_v)
               btp%ope_ave_df(Iq) = btp%ope_ave_df(Iq) + wst*(ope)
               btp%btp_mass_flux_ave_df(1,Iq) = btp%btp_mass_flux_ave_df(1,Iq) + wst*(udp)
               btp%btp_mass_flux_ave_df(2,Iq) = btp%btp_mass_flux_ave_df(2,Iq) + wst*(vdp)
               ! Sphere: z-momentum fluxes and sources
               sc_z = 0.0;  quz = 0.0;  qvz = 0.0;  qwu = 0.0;  qwv = 0.0;  qw = 0.0
               if (has_w) then
                  sc_z = -(cfx*vdp - cfy*udp)                                &
                       - gravity * tb_w                                        &
                       - gravity * dp * init%grad_zbot_df(3, Iq)

                  quz = wb * udp + ope * sum_uw
                  qvz = wb * vdp + ope * sum_vw
                  qwu = ub * wdp + ope * sum_wu
                  qwv = vb * wdp + ope * sum_wv
                  qw  = wb * wdp + ope * sum_ww

                  btp%Qu_ave_df(3,Iq) = btp%Qu_ave_df(3,Iq) + wst*(quz)
                  btp%Qv_ave_df(3,Iq) = btp%Qv_ave_df(3,Iq) + wst*(qvz)
                  btp%Qw_ave_df(1,Iq) = btp%Qw_ave_df(1,Iq) + wst*(qwu)
                  btp%Qw_ave_df(2,Iq) = btp%Qw_ave_df(2,Iq) + wst*(qwv)
                  btp%Qw_ave_df(3,Iq) = btp%Qw_ave_df(3,Iq) + wst*(qw)
                  btp%tau_bot_ave_df(3,Iq) = btp%tau_bot_ave_df(3,Iq) + wst*(tb_w)
                  btp%btp_mass_flux_ave_df(3,Iq) = btp%btp_mass_flux_ave_df(3,Iq) + wst*(wdp)
               end if

               if (ape_l) then
                  sc_x = sc_x + ape_force_btp_df(1, Iq)
                  sc_y = sc_y + ape_force_btp_df(2, Iq)
                  sc_z = sc_z + ape_force_btp_df(3, Iq)
               end if

               ! Projection: xi term on this node's row, eta term on its column, rest at the node

               ! Nodal metrics
               e_x = mt%ksi_x(kx,ky,1,ie);  e_y = mt%ksi_y(kx,ky,1,ie);  e_z = mt%ksi_z(kx,ky,1,ie)
               n_x = mt%eta_x(kx,ky,1,ie);  n_y = mt%eta_y(kx,ky,1,ie);  n_z = mt%eta_z(kx,ky,1,ie)

               ! Split-form pressure: ope*A_m, J grad xi, J grad eta
               jac = wq / (b%wglx(kx) * b%wgly(ky))
               do m = 1, inp%nlayers
                  ope_pp_e(m,kx,ky) = ope * btp%bcl_pprime_df(m,Iq)
               end do
               jac_e(1,kx,ky) = jac * e_x;  jac_e(2,kx,ky) = jac * e_y;  jac_e(3,kx,ky) = jac * e_z
               jac_n(1,kx,ky) = jac * n_x;  jac_n(2,kx,ky) = jac * n_y;  jac_n(3,kx,ky) = jac * n_z

               ! F(direction, equation), S(equation): mass, u, v, w; pressure in split form below
               F(1,1) = udp;       F(2,1) = vdp;       F(3,1) = wdp
               F(1,2) = qu;        F(2,2) = quv;       F(3,2) = quz
               F(1,3) = qvu;       F(2,3) = qv;        F(3,3) = qvz
               F(1,4) = qwu;       F(2,4) = qwv;       F(3,4) = qw

               S(1) = 0.0;  S(2) = sc_x;  S(3) = sc_y;  S(4) = sc_z

               ! Weighted contravariant fluxes
               if (has_w) then
                  c_x = mt%zeta_x(kx,ky,1,ie);  c_y = mt%zeta_y(kx,ky,1,ie);  c_z = mt%zeta_z(kx,ky,1,ie)
                  Fe(1:neq) = wq * (e_x*F(1,1:neq) + e_y*F(2,1:neq) + e_z*F(3,1:neq))
                  Fn(1:neq) = wq * (n_x*F(1,1:neq) + n_y*F(2,1:neq) + n_z*F(3,1:neq))
                  Fc(1:neq) = wq * (c_x*F(1,1:neq) + c_y*F(2,1:neq) + c_z*F(3,1:neq) + S(1:neq))
                  Fc(2) = Fc(2) + wq * c_x * Hq
                  Fc(3) = Fc(3) + wq * c_y * Hq
                  Fc(4) = Fc(4) + wq * c_z * Hq
               else
                  Fe(1:neq) = wq * (e_x*F(1,1:neq) + e_y*F(2,1:neq))
                  Fn(1:neq) = wq * (n_x*F(1,1:neq) + n_y*F(2,1:neq))
                  Fc(1:neq) = wq * S(1:neq)
               end if

               ! dHde Terms: nodes on the xi line through this node
               do l = 1, b%nglx
                  I = G%intma(l, ky, 1, ie)
                  rhs_btp(1:neq, I) = rhs_btp(1:neq, I) + b%dpsix(l, kx) * Fe(1:neq)
               end do

               ! dHdn Terms: nodes on the eta line through this node
               do l = 1, b%ngly
                  I = G%intma(kx, l, 1, ie)
                  rhs_btp(1:neq, I) = rhs_btp(1:neq, I) + b%dpsiy(l, ky) * Fn(1:neq)
               end do

               ! dHdc Terms and sources: this node only
               rhs_btp(1:neq, Iq) = rhs_btp(1:neq, Iq) + Fc(1:neq)

            end do
         end do

         ! Split-form pressure (well-balanced): each pair once, + to node i, - to node j
         ! (docs/redesign/btp_collocation_wellbalanced)

         ! dHde Terms: pairs on each xi line
         do ky = 1, b%ngly
            do kx = 1, b%nglx - 1
               I = G%intma(kx, ky, 1, ie)
               do l = kx + 1, b%nglx
                  Il = G%intma(l, ky, 1, ie)

                  H_bcl_qij = 0.0
                  do m = 1, inp%nlayers
                     H_bcl_qij = H_bcl_qij + btp%bcl_dalpha(m) * ope_pp_e(m,kx,ky) * ope_pp_e(m,l,ky)
                  end do
                  f_ij = 0.5 * b%wgly(ky) * h_e(kx,l) * H_bcl_qij

                  do ic = 1, nv
                     t_ij = f_ij * (jac_e(ic,kx,ky) + jac_e(ic,l,ky))
                     rhs_btp(ic+1, I)  = rhs_btp(ic+1, I)  + t_ij
                     rhs_btp(ic+1, Il) = rhs_btp(ic+1, Il) - t_ij
                  end do


               end do
            end do
         end do

         ! dHdn Terms: pairs on each eta line
         do kx = 1, b%nglx
            do ky = 1, b%ngly - 1
               I = G%intma(kx, ky, 1, ie)
               do l = ky + 1, b%ngly
                  Il = G%intma(kx, l, 1, ie)

                  H_bcl_qij = 0.0
                  do m = 1, inp%nlayers
                     H_bcl_qij = H_bcl_qij + btp%bcl_dalpha(m) * ope_pp_e(m,kx,ky) * ope_pp_e(m,kx,l)
                  end do
                  f_ij = 0.5 * b%wglx(kx) * h_n(ky,l) * H_bcl_qij

                  do ic = 1, nv
                     t_ij = f_ij * (jac_n(ic,kx,ky) + jac_n(ic,kx,l))
                     rhs_btp(ic+1, I)  = rhs_btp(ic+1, I)  + t_ij
                     rhs_btp(ic+1, Il) = rhs_btp(ic+1, Il) - t_ij
                  end do


               end do
            end do
         end do

      end do

   end subroutine btp_colloc_volume_cpu

   subroutine btp_colloc_volume_gpu(G, b, inp, init, btp, tsp, mt, rhs_btp, qb_df)

      ! Collocated volume term (GPU), one gang per element:
      ! 1. node physics, averages and fluxes; 2. each node sums its row, column and pairs

      use mod_grid,          only: grid
      use mod_basis,         only: basis
      use mod_constants,     only: gravity
      use mod_initial,       only: initial
      use mod_variables,     only: btp_CS
      use mod_input,         only: input
      use mod_tensor,        only: tensor_CS
      ! use mod_initial_mlswe, only: check_btp_thickness   ! check off for now (host sync each substep)
      use mod_metrics,       only: metrics

      implicit none

      type(grid),      intent(in)    :: G
      type(basis),     intent(in)    :: b
      type(input),     intent(in)    :: inp
      type(initial),   intent(in)    :: init
      type(btp_CS),    intent(inout) :: btp
      type(tensor_CS), intent(in)    :: tsp
      type(metrics),   intent(in)    :: mt

      real, dimension(inp%nvar_btp,G%npoin),   intent(inout) :: qb_df     ! updated when rk_fused
      real, dimension(inp%nvar_btp-1,G%npoin), intent(out)   :: rhs_btp   ! not stored when rk_fused

      real    :: sc_x, sc_y, sc_z, Hq, qu, quv, qvu, qv, quz, qvz, qwu, qwv, qw, H_b
      real    :: wq, tb_u, tb_v, tb_w, ope, ope2, g_l, wst_l
      real    :: dp, dpp, udp, vdp, wdp, ub, vb, wb, ubot, vbot, wbot, spd, pbq
      real    :: pp_k, up_k, vp_k, wp_k
      real    :: sum_up2, sum_uv, sum_vu, sum_vp2, sum_uw, sum_vw, sum_ww, sum_wu, sum_wv
      real    :: cfx, cfy, cfz
      real    :: e_x, e_y, e_z, n_x, n_y, n_z, c_x, c_y, c_z
      real    :: r1, r2, r3, r4               ! RHS of mass, u, v, w at the node
      real    :: ji1, ji2, ji3                ! Jacobian factors of the node in a pressure pair
      real    :: H_bcl_qij, f_ij
      integer :: I, Iq, ie, kx, ky, l, m, ieq, neq, nelem_l, nglx_l, ngly_l, nlayers_l
      integer :: fi, iqf, ifc, ngl_l
      integer :: botfr_l
      real    :: cd_l, alpha_bot_l
      logical :: has_w

      ! Fused SSPRK update (rk_fused)
      real    :: a0_l, a1_l, a2_l, dtt_l, inv_qb1, qnew, unl, nx, ny, nz
      integer :: iv, nvar_l
      logical :: fuse_l, use_q0_l, use_q2_l, save0_l, save2_l

      botfr_l     = inp%botfr
      cd_l        = real(inp%cd_mlswe)
      alpha_bot_l = real(init%alpha_mlswe(inp%nlayers))
      has_w       = (inp%nvar_btp == 5) ! sphere: w carried
      g_l         = gravity
      wst_l       = wst
      nelem_l     = G%nelem
      nglx_l      = b%nglx
      ngly_l      = b%ngly
      ngl_l       = b%ngl
      nlayers_l   = inp%nlayers
      neq = 3
      if (has_w) neq = 4

      nvar_l   = inp%nvar_btp
      fuse_l   = rk_fused
      a0_l     = rk_a0
      a1_l     = rk_a1
      a2_l     = rk_a2
      dtt_l    = rk_dtt
      use_q0_l = rk_use_q0
      use_q2_l = rk_use_q2
      save0_l  = rk_save0
      save2_l  = rk_save2

      ! Thickness check (off: host sync each substep)
      ! call check_btp_thickness(b, G, inp, qb_df, 'btp_colloc_volume_gpu')

      ! Pair geometry: first call only
      if (.not. colloc_geom_set) then
         call btp_colloc_geom_gpu(G, b, btp, tsp, mt)
         colloc_geom_set = .true.
      end if

      ! 1. Node physics, averages and fluxes (one thread per node)
      !$acc parallel loop default(present) gang vector collapse(3) async(1)                      &
      !$acc    present(G%intma, qb_df, init%pbprime_df, init%coriolis_df, init%kvector,          &
      !$acc            init%tau_wind_df, init%grad_zbot_df, tsp%wjac_df,                         &
      !$acc            mt%ksi_x, mt%ksi_y, mt%ksi_z, mt%eta_x, mt%eta_y, mt%eta_z,               &
      !$acc            mt%zeta_x, mt%zeta_y, mt%zeta_z,                                          &
      !$acc            btp%bcl_H_df, btp%bcl_flux_df, btp%bcl_btp_flux_df, btp%bcl_pprime_df,    &
      !$acc            btp%ope_ave_df, btp%Qu_ave_df, btp%Qv_ave_df, btp%Qw_ave_df,              &
      !$acc            btp%tau_bot_ave_df, btp%btp_mass_flux_ave_df,                             &
      !$acc            btp%colloc_flux_df, btp%ope_pp_df)                                        &
      !$acc    private(Iq, m, dp, dpp, udp, vdp, wdp, ub, vb, wb, ubot, vbot, wbot, spd, pbq,    &
      !$acc            pp_k, up_k, vp_k, wp_k, H_b, Hq, ope, ope2, wq,                           &
      !$acc            sum_up2, sum_uv, sum_vu, sum_vp2, sum_uw, sum_vw, sum_ww, sum_wu,         &
      !$acc            sum_wv, cfx, cfy, cfz, tb_u, tb_v, tb_w, sc_x, sc_y, sc_z,                &
      !$acc            qu, quv, qvu, qv, quz, qvz, qwu, qwv, qw,                                 &
      !$acc            e_x, e_y, e_z, n_x, n_y, n_z, c_x, c_y, c_z)                              &
      !$acc    firstprivate(has_w, neq, botfr_l, cd_l, alpha_bot_l, g_l, wst_l,                  &
      !$acc                 nglx_l, ngly_l, nlayers_l)
      do ie = 1, nelem_l
         do ky = 1, ngly_l
            do kx = 1, nglx_l

               Iq = G%intma(kx, ky, 1, ie)

               ! Barotropic state at the node
               dp  = qb_df(1, Iq);  dpp = qb_df(2, Iq)
               udp = qb_df(3, Iq);  vdp = qb_df(4, Iq)
               wdp = 0.0
               if (has_w) wdp = qb_df(5, Iq)

               ! Layer coefficients of this barotropic sub-cycle
               H_b     = btp%bcl_H_df(Iq)
               sum_up2 = btp%bcl_flux_df(1,1,Iq)
               sum_uv  = btp%bcl_flux_df(1,2,Iq)
               sum_vu  = btp%bcl_flux_df(2,1,Iq)
               sum_vp2 = btp%bcl_flux_df(2,2,Iq)
               pp_k    = btp%bcl_btp_flux_df(1,Iq)
               up_k    = btp%bcl_btp_flux_df(2,Iq)
               vp_k    = btp%bcl_btp_flux_df(3,Iq)
               pbq     = init%pbprime_df(Iq)

               sum_uw = 0.0;  sum_vw = 0.0;  sum_ww = 0.0;  wp_k = 0.0
               sum_wu = 0.0;  sum_wv = 0.0
               if (has_w) then
                  sum_uw = btp%bcl_flux_df(3,1,Iq)
                  sum_vw = btp%bcl_flux_df(3,2,Iq)
                  sum_wu = btp%bcl_flux_df(1,3,Iq)
                  sum_wv = btp%bcl_flux_df(2,3,Iq)
                  sum_ww = btp%bcl_flux_df(3,3,Iq)
                  wp_k   = btp%bcl_btp_flux_df(4,Iq)
               end if

               wq = tsp%wjac_df(Iq)
               ub = udp / dp;  vb = vdp / dp;  wb = wdp / dp

               ! Coriolis vector f r_hat
               cfx = init%coriolis_df(Iq)*init%kvector(1, Iq)
               cfy = init%coriolis_df(Iq)*init%kvector(2, Iq)
               cfz = init%coriolis_df(Iq)*init%kvector(3, Iq)

               tb_u = 0.0;  tb_v = 0.0;  tb_w = 0.0
               if (botfr_l == 1) then
                  ubot = up_k + ub;  vbot = vp_k + vb;  wbot = wp_k + wb
                  spd  = (cd_l / g_l) * pp_k
                  tb_u = spd * ubot;  tb_v = spd * vbot;  tb_w = spd * wbot
               elseif (botfr_l == 2) then
                  ubot = up_k + ub;  vbot = vp_k + vb;  wbot = wp_k + wb
                  spd  = (cd_l / alpha_bot_l) * sqrt(ubot**2 + vbot**2 + wbot**2)
                  tb_u = spd * ubot;  tb_v = spd * vbot;  tb_w = spd * wbot
               elseif (botfr_l == 3) then
                  ! Linear stress rho cd u_bot, cd [m s-1]
                  ubot = up_k + ub;  vbot = vp_k + vb;  wbot = wp_k + wb
                  spd  = cd_l / alpha_bot_l
                  tb_u = spd * ubot;  tb_v = spd * vbot;  tb_w = spd * wbot
               end if

               ! Sources: Coriolis, wind, bottom stress, bottom slope
               sc_x = -(cfy*wdp - cfz*vdp)                                  &
                  + g_l * (init%tau_wind_df(1, Iq) - tb_u)                  &
                  - g_l * dp * init%grad_zbot_df(1, Iq)
               sc_y = -(cfz*udp - cfx*wdp)                                  &
                  + g_l * (init%tau_wind_df(2, Iq) - tb_v)                  &
                  - g_l * dp * init%grad_zbot_df(2, Iq)

               ope  = 1.0 + (dpp / pbq)
               ope2 = ope * ope
               Hq   = ope2 * H_b

               qu  = ub * udp + ope * sum_up2
               quv = vb * udp + ope * sum_uv
               qvu = ub * vdp + ope * sum_vu
               qv  = vb * vdp + ope * sum_vp2

               ! Time-average accumulators
               btp%Qu_ave_df(1,Iq) = btp%Qu_ave_df(1,Iq) + wst_l*(qu)
               btp%Qu_ave_df(2,Iq) = btp%Qu_ave_df(2,Iq) + wst_l*(quv)
               btp%Qv_ave_df(1,Iq) = btp%Qv_ave_df(1,Iq) + wst_l*(qvu)
               btp%Qv_ave_df(2,Iq) = btp%Qv_ave_df(2,Iq) + wst_l*(qv)
               btp%tau_bot_ave_df(1,Iq) = btp%tau_bot_ave_df(1,Iq) + wst_l*(tb_u)
               btp%tau_bot_ave_df(2,Iq) = btp%tau_bot_ave_df(2,Iq) + wst_l*(tb_v)
               btp%ope_ave_df(Iq) = btp%ope_ave_df(Iq) + wst_l*(ope)
               btp%btp_mass_flux_ave_df(1,Iq) = btp%btp_mass_flux_ave_df(1,Iq) + wst_l*(udp)
               btp%btp_mass_flux_ave_df(2,Iq) = btp%btp_mass_flux_ave_df(2,Iq) + wst_l*(vdp)

               ! Sphere: z-momentum fluxes and sources
               sc_z = 0.0;  quz = 0.0;  qvz = 0.0;  qwu = 0.0;  qwv = 0.0;  qw = 0.0
               if (has_w) then
                  sc_z = -(cfx*vdp - cfy*udp)                                &
                       - g_l * tb_w                                          &
                       - g_l * dp * init%grad_zbot_df(3, Iq)

                  quz = wb * udp + ope * sum_uw
                  qvz = wb * vdp + ope * sum_vw
                  qwu = ub * wdp + ope * sum_wu
                  qwv = vb * wdp + ope * sum_wv
                  qw  = wb * wdp + ope * sum_ww

                  btp%Qu_ave_df(3,Iq) = btp%Qu_ave_df(3,Iq) + wst_l*(quz)
                  btp%Qv_ave_df(3,Iq) = btp%Qv_ave_df(3,Iq) + wst_l*(qvz)
                  btp%Qw_ave_df(1,Iq) = btp%Qw_ave_df(1,Iq) + wst_l*(qwu)
                  btp%Qw_ave_df(2,Iq) = btp%Qw_ave_df(2,Iq) + wst_l*(qwv)
                  btp%Qw_ave_df(3,Iq) = btp%Qw_ave_df(3,Iq) + wst_l*(qw)
                  btp%tau_bot_ave_df(3,Iq) = btp%tau_bot_ave_df(3,Iq) + wst_l*(tb_w)
                  btp%btp_mass_flux_ave_df(3,Iq) = btp%btp_mass_flux_ave_df(3,Iq) + wst_l*(wdp)
               end if

               ! ope*A_m for the split-form pressure
               !$acc loop seq
               do m = 1, nlayers_l
                  btp%ope_pp_df(m,Iq) = ope * btp%bcl_pprime_df(m,Iq)
               end do

               ! Nodal metrics
               e_x = mt%ksi_x(kx,ky,1,ie);  e_y = mt%ksi_y(kx,ky,1,ie);  e_z = mt%ksi_z(kx,ky,1,ie)
               n_x = mt%eta_x(kx,ky,1,ie);  n_y = mt%eta_y(kx,ky,1,ie);  n_z = mt%eta_z(kx,ky,1,ie)

               ! Weighted contravariant fluxes, written per equation with scalars: arrays
               ! indexed by the run-time equation count were kept in local memory.
               ! Fluxes: mass (udp, vdp, wdp), u (qu, quv, quz), v (qvu, qv, qvz), w (qwu, qwv, qw);
               ! sources: none, sc_x, sc_y, sc_z
               if (has_w) then
                  c_x = mt%zeta_x(kx,ky,1,ie);  c_y = mt%zeta_y(kx,ky,1,ie);  c_z = mt%zeta_z(kx,ky,1,ie)
                  btp%colloc_flux_df(1,1,Iq) = wq * (e_x*udp + e_y*vdp + e_z*wdp)
                  btp%colloc_flux_df(2,1,Iq) = wq * (n_x*udp + n_y*vdp + n_z*wdp)
                  btp%colloc_flux_df(3,1,Iq) = wq * (c_x*udp + c_y*vdp + c_z*wdp)
                  btp%colloc_flux_df(1,2,Iq) = wq * (e_x*qu + e_y*quv + e_z*quz)
                  btp%colloc_flux_df(2,2,Iq) = wq * (n_x*qu + n_y*quv + n_z*quz)
                  btp%colloc_flux_df(3,2,Iq) = wq * (c_x*qu + c_y*quv + c_z*quz + sc_x)
                  btp%colloc_flux_df(1,3,Iq) = wq * (e_x*qvu + e_y*qv + e_z*qvz)
                  btp%colloc_flux_df(2,3,Iq) = wq * (n_x*qvu + n_y*qv + n_z*qvz)
                  btp%colloc_flux_df(3,3,Iq) = wq * (c_x*qvu + c_y*qv + c_z*qvz + sc_y)
                  btp%colloc_flux_df(1,4,Iq) = wq * (e_x*qwu + e_y*qwv + e_z*qw)
                  btp%colloc_flux_df(2,4,Iq) = wq * (n_x*qwu + n_y*qwv + n_z*qw)
                  btp%colloc_flux_df(3,4,Iq) = wq * (c_x*qwu + c_y*qwv + c_z*qw + sc_z)
                  btp%colloc_flux_df(3,2,Iq) = btp%colloc_flux_df(3,2,Iq) + wq * c_x * Hq
                  btp%colloc_flux_df(3,3,Iq) = btp%colloc_flux_df(3,3,Iq) + wq * c_y * Hq
                  btp%colloc_flux_df(3,4,Iq) = btp%colloc_flux_df(3,4,Iq) + wq * c_z * Hq
               else
                  btp%colloc_flux_df(1,1,Iq) = wq * (e_x*udp + e_y*vdp)
                  btp%colloc_flux_df(2,1,Iq) = wq * (n_x*udp + n_y*vdp)
                  btp%colloc_flux_df(3,1,Iq) = 0.0
                  btp%colloc_flux_df(1,2,Iq) = wq * (e_x*qu + e_y*quv)
                  btp%colloc_flux_df(2,2,Iq) = wq * (n_x*qu + n_y*quv)
                  btp%colloc_flux_df(3,2,Iq) = wq * sc_x
                  btp%colloc_flux_df(1,3,Iq) = wq * (e_x*qvu + e_y*qv)
                  btp%colloc_flux_df(2,3,Iq) = wq * (n_x*qvu + n_y*qv)
                  btp%colloc_flux_df(3,3,Iq) = wq * sc_y
               end if

            end do
         end do
      end do
      !$acc end parallel loop

      ! 2. Each node: own term, row, column and pressure pairs (one thread per node)
      !    unroll(1) on the seq loops: unrolling the layer sum inside the pair loops took
      !    186 registers per thread (2 blocks/SM); without it 100 (no spills), 27% faster
      !$acc parallel loop default(present) gang vector collapse(3) async(1)                       &
      !$acc    present(G%intma, b%dpsix, b%dpsiy, b%wglx, b%wgly, btp%colloc_flux_df,             &
      !$acc            btp%ope_pp_df, btp%bcl_dalpha, btp%colloc_jac_df, btp%colloc_h_e,          &
      !$acc            btp%colloc_h_n, rhs_btp, btp%colloc_gather_df, btp%colloc_face_flux_df,    &
      !$acc            qb_df, btp%qb0_df, btp%qb2_df, btp%ope2_ave_df, btp%uvb_ave_df,            &
      !$acc            btp%etacor_src_df, init%pbprime_df, init%kvector, mt%massinv)             &
      !$acc    private(Iq, I, l, m, r1, r2, r3, r4, ji1, ji2, ji3, H_bcl_qij, f_ij, fi, iqf, ifc, &
      !$acc            iv, inv_qb1, qnew, unl, nx, ny, nz)                                       &
      !$acc    firstprivate(has_w, nglx_l, ngly_l, nlayers_l, ngl_l, nvar_l, fuse_l, wst_l,      &
      !$acc                 a0_l, a1_l, a2_l, dtt_l, use_q0_l, use_q2_l, save0_l, save2_l)
      do ie = 1, nelem_l
         do ky = 1, ngly_l
            do kx = 1, nglx_l

               Iq = G%intma(kx, ky, 1, ie)

               ! dHdc Terms and sources: this node
               r1 = btp%colloc_flux_df(3,1,Iq)
               r2 = btp%colloc_flux_df(3,2,Iq)
               r3 = btp%colloc_flux_df(3,3,Iq)
               r4 = 0.0
               if (has_w) r4 = btp%colloc_flux_df(3,4,Iq)

               ! dHde Terms
               !$acc loop seq unroll(1)
               do l = 1, nglx_l
                  I  = G%intma(l, ky, 1, ie)
                  r1 = r1 + b%dpsix(kx, l) * btp%colloc_flux_df(1,1,I)
                  r2 = r2 + b%dpsix(kx, l) * btp%colloc_flux_df(1,2,I)
                  r3 = r3 + b%dpsix(kx, l) * btp%colloc_flux_df(1,3,I)
                  if (has_w) r4 = r4 + b%dpsix(kx, l) * btp%colloc_flux_df(1,4,I)
               end do

               ! dHdn Terms
               !$acc loop seq unroll(1)
               do l = 1, ngly_l
                  I  = G%intma(kx, l, 1, ie)
                  r1 = r1 + b%dpsiy(ky, l) * btp%colloc_flux_df(2,1,I)
                  r2 = r2 + b%dpsiy(ky, l) * btp%colloc_flux_df(2,2,I)
                  r3 = r3 + b%dpsiy(ky, l) * btp%colloc_flux_df(2,3,I)
                  if (has_w) r4 = r4 + b%dpsiy(ky, l) * btp%colloc_flux_df(2,4,I)
               end do

               ! Split-form pressure: pairs on the xi line
               ji1 = btp%colloc_jac_df(1,1,Iq)
               ji2 = btp%colloc_jac_df(2,1,Iq)
               ji3 = 0.0
               if (has_w) ji3 = btp%colloc_jac_df(3,1,Iq)

               !$acc loop seq unroll(1)
               do l = 1, nglx_l
                  if (l /= kx) then
                     I = G%intma(l, ky, 1, ie)
                     H_bcl_qij = 0.0
                     !$acc loop seq unroll(1)
                     do m = 1, nlayers_l
                        H_bcl_qij = H_bcl_qij + btp%bcl_dalpha(m) * btp%ope_pp_df(m,Iq) * btp%ope_pp_df(m,I)
                     end do
                     f_ij = 0.5 * b%wgly(ky) * btp%colloc_h_e(kx,l) * H_bcl_qij
                     r2   = r2 + f_ij * (ji1 + btp%colloc_jac_df(1,1,I))
                     r3   = r3 + f_ij * (ji2 + btp%colloc_jac_df(2,1,I))
                     if (has_w) r4 = r4 + f_ij * (ji3 + btp%colloc_jac_df(3,1,I))
                  end if
               end do

               ! Split-form pressure: pairs on the eta line
               ji1 = btp%colloc_jac_df(1,2,Iq)
               ji2 = btp%colloc_jac_df(2,2,Iq)
               ji3 = 0.0
               if (has_w) ji3 = btp%colloc_jac_df(3,2,Iq)

               !$acc loop seq unroll(1)
               do l = 1, ngly_l
                  if (l /= ky) then
                     I = G%intma(kx, l, 1, ie)
                     H_bcl_qij = 0.0
                     !$acc loop seq unroll(1)
                     do m = 1, nlayers_l
                        H_bcl_qij = H_bcl_qij + btp%bcl_dalpha(m) * btp%ope_pp_df(m,Iq) * btp%ope_pp_df(m,I)
                     end do
                     f_ij = 0.5 * b%wglx(kx) * btp%colloc_h_n(ky,l) * H_bcl_qij
                     r2   = r2 + f_ij * (ji1 + btp%colloc_jac_df(1,2,I))
                     r3   = r3 + f_ij * (ji2 + btp%colloc_jac_df(2,2,I))
                     if (has_w) r4 = r4 + f_ij * (ji3 + btp%colloc_jac_df(3,2,I))
                  end if
               end do

               ! Face terms (stored by btp_colloc_faces), added in a fixed order:
               ! xi-face, then eta-face. Left side subtracts, right side adds.
               !$acc loop seq unroll(1)
               do l = 1, 2

                  fi = btp%colloc_gather_df(l, Iq)

                  if (fi /= 0) then

                     iqf = mod(abs(fi) - 1, ngl_l) + 1      ! face point
                     ifc = (abs(fi) - 1) / ngl_l + 1        ! face

                     if (fi < 0) then
                        r1 = r1 - btp%colloc_face_flux_df(1,iqf,ifc)
                        r2 = r2 - btp%colloc_face_flux_df(2,iqf,ifc)
                        r3 = r3 - btp%colloc_face_flux_df(3,iqf,ifc)
                        if (has_w) r4 = r4 - btp%colloc_face_flux_df(4,iqf,ifc)
                     else
                        r1 = r1 + btp%colloc_face_flux_df(1,iqf,ifc)
                        r2 = r2 + btp%colloc_face_flux_df(2,iqf,ifc)
                        r3 = r3 + btp%colloc_face_flux_df(3,iqf,ifc)
                        if (has_w) r4 = r4 + btp%colloc_face_flux_df(4,iqf,ifc)
                     end if

                  end if

               end do

               if (.not. fuse_l) then

                  ! Store RHS
                  rhs_btp(1, Iq) = r1
                  rhs_btp(2, Iq) = r2
                  rhs_btp(3, Iq) = r3
                  if (has_w) rhs_btp(4, Iq) = r4

               else

                  ! SSPRK update of this node, as the update kernel in ti_barotropic_ssprk_mlswe
                  ! (mod_rk_mlswe): same operations in the same order. Keep the two in step.

                  ! Stage-start states: qb0 at stage 1, qb2 (after stage 2) at stage 3
                  if (save0_l) then
                     !$acc loop seq
                     do iv = 1, nvar_l
                        btp%qb0_df(iv,Iq) = qb_df(iv,Iq)
                     end do
                  end if

                  if (save2_l) then
                     !$acc loop seq
                     do iv = 1, nvar_l
                        btp%qb2_df(iv,Iq) = qb_df(iv,Iq)
                     end do
                  end if

                  btp%ope2_ave_df(Iq) = btp%ope2_ave_df(Iq) + wst_l*(1.0 + qb_df(2,Iq)/init%pbprime_df(Iq))**2

                  ! Momentum u, v (, w)
                  inv_qb1 = 1.0 / qb_df(1,Iq)

                  btp%uvb_ave_df(1,Iq) = btp%uvb_ave_df(1,Iq) + wst_l*(qb_df(3,Iq) * inv_qb1)
                  qnew = a1_l*qb_df(3,Iq)
                  if (use_q0_l) qnew = a0_l*btp%qb0_df(3,Iq) + qnew
                  if (use_q2_l) qnew = qnew + a2_l*btp%qb2_df(3,Iq)
                  qb_df(3,Iq) = qnew + dtt_l * (mt%massinv(Iq) * r2)

                  btp%uvb_ave_df(2,Iq) = btp%uvb_ave_df(2,Iq) + wst_l*(qb_df(4,Iq) * inv_qb1)
                  qnew = a1_l*qb_df(4,Iq)
                  if (use_q0_l) qnew = a0_l*btp%qb0_df(4,Iq) + qnew
                  if (use_q2_l) qnew = qnew + a2_l*btp%qb2_df(4,Iq)
                  qb_df(4,Iq) = qnew + dtt_l * (mt%massinv(Iq) * r3)

                  if (has_w) then
                     btp%uvb_ave_df(3,Iq) = btp%uvb_ave_df(3,Iq) + wst_l*(qb_df(5,Iq) * inv_qb1)
                     qnew = a1_l*qb_df(5,Iq)
                     if (use_q0_l) qnew = a0_l*btp%qb0_df(5,Iq) + qnew
                     if (use_q2_l) qnew = qnew + a2_l*btp%qb2_df(5,Iq)
                     qb_df(5,Iq) = qnew + dtt_l * (mt%massinv(Iq) * r4)
                  end if

                  ! Mass, with the eta_cor source
                  qnew = a1_l*qb_df(2,Iq)
                  if (use_q0_l) qnew = a0_l*btp%qb0_df(2,Iq) + qnew
                  if (use_q2_l) qnew = qnew + a2_l*btp%qb2_df(2,Iq)
                  qb_df(2,Iq) = qnew + dtt_l * (mt%massinv(Iq) * (r1 + btp%etacor_src_df(Iq)))
                  qb_df(1,Iq) = qb_df(2,Iq) + init%pbprime_df(Iq)

                  ! Sphere: remove the radial momentum
                  if (has_w) then
                     nx  = init%kvector(1,Iq)
                     ny  = init%kvector(2,Iq)
                     nz  = init%kvector(3,Iq)
                     unl = qb_df(3,Iq)*nx + qb_df(4,Iq)*ny + qb_df(5,Iq)*nz
                     qb_df(3,Iq) = qb_df(3,Iq) - unl*nx
                     qb_df(4,Iq) = qb_df(4,Iq) - unl*ny
                     qb_df(5,Iq) = qb_df(5,Iq) - unl*nz
                  end if

               end if

            end do
         end do

      end do
      !$acc end parallel loop

   end subroutine btp_colloc_volume_gpu

   subroutine btp_colloc_geom_gpu(G, b, btp, tsp, mt)

      ! GPU split-form pair geometry, set once: J grad xi, J grad eta and pair weights

      use mod_grid,      only: grid
      use mod_basis,     only: basis
      use mod_variables, only: btp_CS
      use mod_tensor,    only: tensor_CS
      use mod_metrics,   only: metrics

      implicit none

      type(grid),      intent(in)    :: G
      type(basis),     intent(in)    :: b
      type(btp_CS),    intent(inout) :: btp
      type(tensor_CS), intent(in)    :: tsp
      type(metrics),   intent(in)    :: mt

      integer :: Iq, ie, kx, ky, l, nelem_l, nglx_l, ngly_l

      nelem_l = G%nelem
      nglx_l  = b%nglx
      ngly_l  = b%ngly

      !$acc parallel loop default(present) gang vector collapse(3) async(1)                  &
      !$acc    present(G%intma, b%wglx, b%wgly, tsp%wjac_df, btp%colloc_jac_df,              &
      !$acc            mt%ksi_x, mt%ksi_y, mt%ksi_z, mt%eta_x, mt%eta_y, mt%eta_z)           &
      !$acc    private(Iq)
      do ie = 1, nelem_l
         do ky = 1, ngly_l
            do kx = 1, nglx_l

               Iq = G%intma(kx, ky, 1, ie)

               btp%colloc_jac_df(1,1,Iq) = tsp%wjac_df(Iq) / (b%wglx(kx) * b%wgly(ky)) * mt%ksi_x(kx,ky,1,ie)
               btp%colloc_jac_df(2,1,Iq) = tsp%wjac_df(Iq) / (b%wglx(kx) * b%wgly(ky)) * mt%ksi_y(kx,ky,1,ie)
               btp%colloc_jac_df(3,1,Iq) = tsp%wjac_df(Iq) / (b%wglx(kx) * b%wgly(ky)) * mt%ksi_z(kx,ky,1,ie)

               btp%colloc_jac_df(1,2,Iq) = tsp%wjac_df(Iq) / (b%wglx(kx) * b%wgly(ky)) * mt%eta_x(kx,ky,1,ie)
               btp%colloc_jac_df(2,2,Iq) = tsp%wjac_df(Iq) / (b%wglx(kx) * b%wgly(ky)) * mt%eta_y(kx,ky,1,ie)
               btp%colloc_jac_df(3,2,Iq) = tsp%wjac_df(Iq) / (b%wglx(kx) * b%wgly(ky)) * mt%eta_z(kx,ky,1,ie)

            end do
         end do
      end do
      !$acc end parallel loop

      !$acc parallel loop default(present) gang vector collapse(2) async(1) present(b%wglx, b%dpsix, btp%colloc_h_e)
      do kx = 1, nglx_l
         do l = 1, nglx_l
            btp%colloc_h_e(kx,l) = b%wglx(l)*b%dpsix(kx,l) - b%wglx(kx)*b%dpsix(l,kx)
         end do
      end do
      !$acc end parallel loop

      !$acc parallel loop default(present) gang vector collapse(2) async(1) present(b%wgly, b%dpsiy, btp%colloc_h_n)
      do ky = 1, ngly_l
         do l = 1, ngly_l
            btp%colloc_h_n(ky,l) = b%wgly(l)*b%dpsiy(ky,l) - b%wgly(ky)*b%dpsiy(l,ky)
         end do
      end do
      !$acc end parallel loop

   end subroutine btp_colloc_geom_gpu

   subroutine btp_colloc_faces(G, b, inp, mf, init, btp, rhs_btp, qb, qprime_df)
      ! Collocated face term: create_btp_fluxes_qdf at the GLL face nodes (CPU and GPU)
      use mod_basis,     only: basis
      use mod_grid,      only: grid
      use mod_face,      only: face_CS
      use mod_variables, only: btp_CS
      use mod_initial,   only: initial
      use mod_constants, only: gravity
      use mod_input,     only: input

      implicit none

      type(grid),    intent(in)    :: G
      type(basis),   intent(in)    :: b
      type(input),   intent(in)    :: inp
      type(face_CS), intent(in)    :: mf
      type(initial), intent(in)    :: init
      type(btp_CS),  intent(inout) :: btp

      real, dimension(inp%nvar_btp-1,G%npoin),             intent(inout) :: rhs_btp
      real, dimension(inp%nvar_btp,G%npoin),               intent(in)    :: qb
      real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers),   intent(in)    :: qprime_df

      integer :: iface, iquad, el, er, I_l, I_r, k
      real    :: wq, nxl, nyl, nzl, un
      real    :: pbl, pbr, clam, one_eta, one_eta2, half_clam, quarter_clam
      real    :: pU_L, pU_R, half_clam_dqb2, pbpert_edge
      real    :: qbl(5), qbr(5)
      real    :: c_minus, c_plus
      real    :: ul, ur, vl, vr, wl, wr, opl, opr
      real    :: oe2_Hql, oe2_Hqr
      real    :: H_bcl_qlr   ! split-form pressure: sum_m (beta_m/2) A_m,L A_m,R
      real    :: Qu_ql1, Qu_ql2, Qu_ql3, Qu_qr1, Qu_qr2, Qu_qr3
      real    :: Qv_ql1, Qv_ql2, Qv_ql3, Qv_qr1, Qv_qr2, Qv_qr3
      real    :: Qw_ql1, Qw_ql2, Qw_ql3, Qw_qr1, Qw_qr2, Qw_qr3
      real    :: flux_edge_x, flux_edge_y, flux_edge_z, flux_pb, flux_u, flux_v, flux_w
      real    :: pprime_lk, pprime_rk, pprime_lk1, pprime_rk1
      real    :: pkl, pkr, ukl, ukr, vkl, vkr, wkl, wkr
      real    :: ope_ppl_k, ope_ppr_k, uv_cross_l, uv_cross_r
      real    :: wq_flux_pb, wq_flux_u, wq_flux_v, wq_flux_w
      real    :: g_l, dry_l, wst_l
      integer :: ngl_f, nlayers_f, nface_f
      logical :: has_w, gather_l

      ! Scalar copies
      ngl_f     = b%ngl
      nlayers_f = inp%nlayers
      nface_f   = G%nface
      has_w     = (inp%nvar_btp == 5) ! sphere: w carried
      g_l       = gravity
      dry_l     = inp%dry_cutoff
      wst_l     = wst
      gather_l  = inp%lgpu_kernels   ! GPU: fluxes gathered by btp_colloc_volume_gpu

      !$acc parallel loop default(present) gang vector collapse(2) async(1)                      &
      !$acc    present(G%face, G%face_type, G%intma, mf%imapl, mf%imapr, mf%normal_vector,       &
      !$acc            mf%jac_face, qb, qprime_df, init%pbprime_df, init%alpha_mlswe,            &
      !$acc            btp%bcl_dalpha, btp%bcl_pprime_face_df, rhs_btp, btp%colloc_face_flux_df, &
      !$acc            btp%btp_mass_flux_face_ave_df, btp%Qu_face_ave_df, btp%Qv_face_ave_df,    &
      !$acc            btp%Qw_face_ave_df, btp%ope_face_ave_df, btp%ope2_face_ave_df,            &
      !$acc            btp%one_plus_eta_edge_2_ave_df, btp%uvb_face_ave_df)                      &
      !$acc    private(el, er, I_l, I_r, k, wq, nxl, nyl, nzl, un, pbl, pbr, clam,               &
      !$acc            one_eta, one_eta2, half_clam, quarter_clam, pU_L, pU_R, half_clam_dqb2,   &
      !$acc            pbpert_edge, qbl, qbr, c_minus, c_plus, ul, ur, vl, vr, wl, wr,           &
      !$acc            opl, opr, oe2_Hql, oe2_Hqr, H_bcl_qlr,                                    &
      !$acc            Qu_ql1, Qu_ql2, Qu_ql3, Qu_qr1, Qu_qr2, Qu_qr3,                           &
      !$acc            Qv_ql1, Qv_ql2, Qv_ql3, Qv_qr1, Qv_qr2, Qv_qr3,                           &
      !$acc            Qw_ql1, Qw_ql2, Qw_ql3, Qw_qr1, Qw_qr2, Qw_qr3,                           &
      !$acc            flux_edge_x, flux_edge_y, flux_edge_z, flux_pb, flux_u, flux_v, flux_w,   &
      !$acc            pprime_lk, pprime_rk, pprime_lk1, pprime_rk1,                             &
      !$acc            pkl, pkr, ukl, ukr, vkl, vkr, wkl, wkr,                                   &
      !$acc            ope_ppl_k, ope_ppr_k, uv_cross_l, uv_cross_r,                             &
      !$acc            wq_flux_pb, wq_flux_u, wq_flux_v, wq_flux_w)                              &
      !$acc    firstprivate(nlayers_f, has_w, g_l, dry_l, wst_l, gather_l)
      do iface = 1, nface_f
         do iquad = 1, ngl_f

            if (G%face_type(iface) /= 2) then

               el = G%face(7, iface)
               er = G%face(8, iface)

               nxl = mf%normal_vector(1, iquad, 1, iface)
               nyl = mf%normal_vector(2, iquad, 1, iface)
               nzl = mf%normal_vector(3, iquad, 1, iface)

               ! Left state
               I_l = G%intma(mf%imapl(1,iquad,1,iface), mf%imapl(2,iquad,1,iface), mf%imapl(3,iquad,1,iface), el)
               qbl(1) = qb(1,I_l);  qbl(2) = qb(2,I_l)
               qbl(3) = qb(3,I_l);  qbl(4) = qb(4,I_l)
               qbl(5) = 0.0
               if (has_w) qbl(5) = qb(5,I_l)
               pbl = init%pbprime_df(I_l)

               ! Right state or boundary condition
               I_r = I_l
               if (er > 0) then
                  I_r = G%intma(mf%imapr(1,iquad,1,iface), mf%imapr(2,iquad,1,iface), mf%imapr(3,iquad,1,iface), er)
                  qbr(1) = qb(1,I_r);  qbr(2) = qb(2,I_r)
                  qbr(3) = qb(3,I_r);  qbr(4) = qb(4,I_r)
                  qbr(5) = 0.0
                  if (has_w) qbr(5) = qb(5,I_r)
                  pbr = init%pbprime_df(I_r)
               else
                  qbr(1) = qbl(1);  qbr(2) = qbl(2)
                  qbr(3) = qbl(3);  qbr(4) = qbl(4);  qbr(5) = qbl(5)
                  pbr = pbl
                  if (er == -4) then          ! slip wall
                     un     = nxl*qbl(3) + nyl*qbl(4) + nzl*qbl(5)
                     qbr(3) = qbl(3) - 2.0*un*nxl
                     qbr(4) = qbl(4) - 2.0*un*nyl
                     if (has_w) qbr(5) = qbl(5) - 2.0*un*nzl
                  else if (er == -2) then     ! no-slip wall
                     qbr(3) = -qbl(3);  qbr(4) = -qbl(4)
                     if (has_w) qbr(5) = -qbl(5)
                  end if
               end if

               ! Wave speeds
               pU_L = nxl*qbl(3) + nyl*qbl(4) + nzl*qbl(5)
               pU_R = -(nxl*qbr(3) + nyl*qbr(4) + nzl*qbr(5))

               c_minus      = sqrt(init%alpha_mlswe(nlayers_f) * pbr)
               c_plus       = sqrt(init%alpha_mlswe(nlayers_f) * pbl)
               clam         = max(c_minus, c_plus)
               half_clam    = 0.5  * clam
               quarter_clam = 0.25 * clam

               pbpert_edge = 0.5*(qbl(2) + qbr(2)) + (0.5/clam)*(pU_L + pU_R)
               one_eta     = 1.0 + pbpert_edge / pbl
               one_eta2    = one_eta * one_eta

               ul = qbl(3) / qbl(1);  ur = qbr(3) / qbr(1)
               vl = qbl(4) / qbl(1);  vr = qbr(4) / qbr(1)
               wl = 0.0;  wr = 0.0
               if (has_w) then
                  wl = qbl(5) / qbl(1);  wr = qbr(5) / qbr(1)
               end if

               ! Initialise flux tensors from barotropic state
               Qu_ql1 = ul * qbl(3);  Qu_ql2 = vl * qbl(3);  Qu_ql3 = 0.0
               Qu_qr1 = ur * qbr(3);  Qu_qr2 = vr * qbr(3);  Qu_qr3 = 0.0
               Qv_ql1 = ul * qbl(4);  Qv_ql2 = vl * qbl(4);  Qv_ql3 = 0.0
               Qv_qr1 = ur * qbr(4);  Qv_qr2 = vr * qbr(4);  Qv_qr3 = 0.0
               Qw_ql1 = 0.0;  Qw_ql2 = 0.0;  Qw_ql3 = 0.0
               Qw_qr1 = 0.0;  Qw_qr2 = 0.0;  Qw_qr3 = 0.0
               if (has_w) then
                  Qu_ql3 = wl * qbl(3);  Qu_qr3 = wr * qbr(3)
                  Qv_ql3 = wl * qbl(4);  Qv_qr3 = wr * qbr(4)
                  Qw_ql1 = ul * qbl(5);  Qw_ql2 = vl * qbl(5);  Qw_ql3 = wl * qbl(5)
                  Qw_qr1 = ur * qbr(5);  Qw_qr2 = vr * qbr(5);  Qw_qr3 = wr * qbr(5)
               end if
               H_bcl_qlr = 0.0
               pprime_lk = 0.0;  pprime_rk = 0.0

               ! Layer contributions at the face node
               !$acc loop seq
               do k = 1, nlayers_f

                  pkl = qprime_df(1, I_l, k)
                  ukl = qprime_df(2, I_l, k)
                  vkl = qprime_df(3, I_l, k)
                  wkl = 0.0
                  if (has_w) wkl = qprime_df(4, I_l, k)

                  if (er > 0) then
                     pkr = qprime_df(1, I_r, k)
                     ukr = qprime_df(2, I_r, k)
                     vkr = qprime_df(3, I_r, k)
                     wkr = 0.0
                     if (has_w) wkr = qprime_df(4, I_r, k)
                  else
                     pkr = pkl
                     wkr = 0.0
                     if (er == -4) then
                        un  = nxl * ukl + nyl * vkl + nzl * wkl
                        ukr = ukl - 2.0 * un * nxl
                        vkr = vkl - 2.0 * un * nyl
                        if (has_w) wkr = wkl - 2.0 * un * nzl
                     else if (er == -2) then
                        ukr = -ukl;  vkr = -vkl
                        if (has_w) wkr = -wkl
                     else
                        ukr = ukl;  vkr = vkl;  wkr = wkl
                     end if
                  end if

                  ! Dry layer: floor thickness, zero velocity
                  if (pkl < (g_l/init%alpha_mlswe(k)) * dry_l) then
                     pkl = (g_l/init%alpha_mlswe(k)) * dry_l
                     ukl = 0.0;  vkl = 0.0;  wkl = 0.0
                  end if
                  if (pkr < (g_l/init%alpha_mlswe(k)) * dry_l) then
                     pkr = (g_l/init%alpha_mlswe(k)) * dry_l
                     ukr = 0.0;  vkr = 0.0;  wkr = 0.0
                  end if

                  ope_ppl_k  = one_eta * pkl
                  ope_ppr_k  = one_eta * pkr
                  uv_cross_l = ukl * vkl * ope_ppl_k
                  uv_cross_r = ukr * vkr * ope_ppr_k

                  Qu_ql1 = Qu_ql1 + ukl * ukl * ope_ppl_k
                  Qu_ql2 = Qu_ql2 + uv_cross_l
                  Qv_ql1 = Qv_ql1 + uv_cross_l
                  Qv_ql2 = Qv_ql2 + vkl * vkl * ope_ppl_k

                  Qu_qr1 = Qu_qr1 + ukr * ukr * ope_ppr_k
                  Qu_qr2 = Qu_qr2 + uv_cross_r
                  Qv_qr1 = Qv_qr1 + uv_cross_r
                  Qv_qr2 = Qv_qr2 + vkr * vkr * ope_ppr_k

                  if (has_w) then
                     Qu_ql3 = Qu_ql3 + ukl * wkl * ope_ppl_k;  Qu_qr3 = Qu_qr3 + ukr * wkr * ope_ppr_k
                     Qv_ql3 = Qv_ql3 + vkl * wkl * ope_ppl_k;  Qv_qr3 = Qv_qr3 + vkr * wkr * ope_ppr_k
                     Qw_ql1 = Qw_ql1 + ukl * wkl * ope_ppl_k;  Qw_qr1 = Qw_qr1 + ukr * wkr * ope_ppr_k
                     Qw_ql2 = Qw_ql2 + vkl * wkl * ope_ppl_k;  Qw_qr2 = Qw_qr2 + vkr * wkr * ope_ppr_k
                     Qw_ql3 = Qw_ql3 + wkl * wkl * ope_ppl_k;  Qw_qr3 = Qw_qr3 + wkr * wkr * ope_ppr_k
                  end if

                  pprime_lk1 = pprime_lk + pkl
                  pprime_rk1 = pprime_rk + pkr
                  H_bcl_qlr  = H_bcl_qlr + btp%bcl_dalpha(k) * pprime_lk1 * pprime_rk1
                  btp%bcl_pprime_face_df(k,1,iquad,iface) = pprime_lk1
                  btp%bcl_pprime_face_df(k,2,iquad,iface) = pprime_rk1
                  pprime_lk  = pprime_lk1
                  pprime_rk  = pprime_rk1

               end do  ! k

               half_clam_dqb2 = half_clam * (qbl(2) - qbr(2))
               flux_edge_x = 0.5*(qbl(3) + qbr(3)) + nxl * half_clam_dqb2
               flux_edge_y = 0.5*(qbl(4) + qbr(4)) + nyl * half_clam_dqb2
               flux_edge_z = 0.0
               if (has_w) flux_edge_z = 0.5*(qbl(5) + qbr(5)) + nzl * half_clam_dqb2
               flux_pb     = nxl*flux_edge_x + nyl*flux_edge_y + nzl*flux_edge_z

               ! Time-average accumulators
               btp%btp_mass_flux_face_ave_df(1,iquad,iface) = btp%btp_mass_flux_face_ave_df(1,iquad,iface) + wst_l*(flux_edge_x)
               btp%btp_mass_flux_face_ave_df(2,iquad,iface) = btp%btp_mass_flux_face_ave_df(2,iquad,iface) + wst_l*(flux_edge_y)
               btp%Qu_face_ave_df(1,iquad,iface) = btp%Qu_face_ave_df(1,iquad,iface) + wst_l*(0.5*(Qu_ql1 + Qu_qr1))
               btp%Qu_face_ave_df(2,iquad,iface) = btp%Qu_face_ave_df(2,iquad,iface) + wst_l*(0.5*(Qu_ql2 + Qu_qr2))
               btp%Qv_face_ave_df(1,iquad,iface) = btp%Qv_face_ave_df(1,iquad,iface) + wst_l*(0.5*(Qv_ql1 + Qv_qr1))
               btp%Qv_face_ave_df(2,iquad,iface) = btp%Qv_face_ave_df(2,iquad,iface) + wst_l*(0.5*(Qv_ql2 + Qv_qr2))
               opl = 1.0 + qbl(2)/pbl
               opr = 1.0 + qbr(2)/pbr
               btp%ope_face_ave_df(1,iquad,iface) = btp%ope_face_ave_df(1,iquad,iface) + wst_l*(opl)
               btp%ope_face_ave_df(2,iquad,iface) = btp%ope_face_ave_df(2,iquad,iface) + wst_l*(opr)
               btp%ope2_face_ave_df(1,iquad,iface) = btp%ope2_face_ave_df(1,iquad,iface) + wst_l*(opl*opl)
               btp%ope2_face_ave_df(2,iquad,iface) = btp%ope2_face_ave_df(2,iquad,iface) + wst_l*(opr*opr)
               btp%one_plus_eta_edge_2_ave_df(iquad,iface) = btp%one_plus_eta_edge_2_ave_df(iquad,iface) + wst_l*(one_eta2)
               btp%uvb_face_ave_df(1,1,iquad,iface) = btp%uvb_face_ave_df(1,1,iquad,iface) + wst_l*(ul)
               btp%uvb_face_ave_df(1,2,iquad,iface) = btp%uvb_face_ave_df(1,2,iquad,iface) + wst_l*(ur)
               btp%uvb_face_ave_df(2,1,iquad,iface) = btp%uvb_face_ave_df(2,1,iquad,iface) + wst_l*(vl)
               btp%uvb_face_ave_df(2,2,iquad,iface) = btp%uvb_face_ave_df(2,2,iquad,iface) + wst_l*(vr)
               if (has_w) then
                  btp%btp_mass_flux_face_ave_df(3,iquad,iface) = btp%btp_mass_flux_face_ave_df(3,iquad,iface) + wst_l*(flux_edge_z)
                  btp%Qu_face_ave_df(3,iquad,iface) = btp%Qu_face_ave_df(3,iquad,iface) + wst_l*(0.5*(Qu_ql3 + Qu_qr3))
                  btp%Qv_face_ave_df(3,iquad,iface) = btp%Qv_face_ave_df(3,iquad,iface) + wst_l*(0.5*(Qv_ql3 + Qv_qr3))
                  btp%Qw_face_ave_df(1,iquad,iface) = btp%Qw_face_ave_df(1,iquad,iface) + wst_l*(0.5*(Qw_ql1 + Qw_qr1))
                  btp%Qw_face_ave_df(2,iquad,iface) = btp%Qw_face_ave_df(2,iquad,iface) + wst_l*(0.5*(Qw_ql2 + Qw_qr2))
                  btp%Qw_face_ave_df(3,iquad,iface) = btp%Qw_face_ave_df(3,iquad,iface) + wst_l*(0.5*(Qw_ql3 + Qw_qr3))
                  btp%uvb_face_ave_df(3,1,iquad,iface) = btp%uvb_face_ave_df(3,1,iquad,iface) + wst_l*(wl)
                  btp%uvb_face_ave_df(3,2,iquad,iface) = btp%uvb_face_ave_df(3,2,iquad,iface) + wst_l*(wr)
               end if

               ! Momentum fluxes, pressure in split form
               oe2_Hql = one_eta2 * H_bcl_qlr
               oe2_Hqr = one_eta2 * H_bcl_qlr

               Qu_ql1 = Qu_ql1 + oe2_Hql
               Qu_qr1 = Qu_qr1 + oe2_Hqr
               Qv_ql2 = Qv_ql2 + oe2_Hql
               Qv_qr2 = Qv_qr2 + oe2_Hqr
               if (has_w) then
                  Qw_ql3 = Qw_ql3 + oe2_Hql
                  Qw_qr3 = Qw_qr3 + oe2_Hqr
               end if

               flux_u = 0.5 * (nxl*(Qu_ql1 + Qu_qr1) + nyl*(Qu_ql2 + Qu_qr2) + nzl*(Qu_ql3 + Qu_qr3)) &
                  - quarter_clam * (qbr(3) - qbl(3))
               flux_v = 0.5 * (nxl*(Qv_ql1 + Qv_qr1) + nyl*(Qv_ql2 + Qv_qr2) + nzl*(Qv_ql3 + Qv_qr3)) &
                  - quarter_clam * (qbr(4) - qbl(4))
               flux_w = 0.0
               if (has_w) flux_w = 0.5 * (nxl*(Qw_ql1 + Qw_qr1) + nyl*(Qw_ql2 + Qw_qr2) + nzl*(Qw_ql3 + Qw_qr3)) &
                  - quarter_clam * (qbr(5) - qbl(5))

               wq         = mf%jac_face(iquad, 1, iface)
               wq_flux_pb = wq * flux_pb
               wq_flux_u  = wq * flux_u
               wq_flux_v  = wq * flux_v
               wq_flux_w  = wq * flux_w

               ! GPU: store the face flux; btp_colloc_volume_gpu adds it to the RHS
               if (gather_l) then
                  btp%colloc_face_flux_df(1,iquad,iface) = wq_flux_pb
                  btp%colloc_face_flux_df(2,iquad,iface) = wq_flux_u
                  btp%colloc_face_flux_df(3,iquad,iface) = wq_flux_v
                  btp%colloc_face_flux_df(4,iquad,iface) = wq_flux_w
               else

                  ! Store RHS: left and right sides
                  !$acc atomic update
                  rhs_btp(1,I_l) = rhs_btp(1,I_l) - wq_flux_pb
                  !$acc atomic update
                  rhs_btp(2,I_l) = rhs_btp(2,I_l) - wq_flux_u
                  !$acc atomic update
                  rhs_btp(3,I_l) = rhs_btp(3,I_l) - wq_flux_v
                  if (has_w) then
                     !$acc atomic update
                     rhs_btp(4,I_l) = rhs_btp(4,I_l) - wq_flux_w
                  end if

                  if (er > 0) then
                     !$acc atomic update
                     rhs_btp(1,I_r) = rhs_btp(1,I_r) + wq_flux_pb
                     !$acc atomic update
                     rhs_btp(2,I_r) = rhs_btp(2,I_r) + wq_flux_u
                     !$acc atomic update
                     rhs_btp(3,I_r) = rhs_btp(3,I_r) + wq_flux_v
                     if (has_w) then
                        !$acc atomic update
                        rhs_btp(4,I_r) = rhs_btp(4,I_r) + wq_flux_w
                     end if
                  end if

               end if  ! gather_l

            end if

         end do  ! iquad
      end do  ! iface
      !$acc end parallel loop

   end subroutine btp_colloc_faces

   subroutine btp_colloc_gather_setup(G, b, mf, btp)

      ! GPU face gather table (set once): for each node, the face point of its xi-face
      ! (local faces 5, 6) and eta-face (local faces 3, 4), as idx = iquad + ngl*(iface-1);
      ! stored as -idx on the left side (flux subtracted), +idx on the right (added),
      ! 0 if the node is not on such a face. MPI faces (face_type 2) are added by
      ! btp_colloc_nbhs_faces and are left out.

      use mod_basis,     only: basis
      use mod_grid,      only: grid
      use mod_face,      only: face_CS
      use mod_variables, only: btp_CS

      implicit none

      type(grid),    intent(in)    :: G
      type(basis),   intent(in)    :: b
      type(face_CS), intent(in)    :: mf
      type(btp_CS),  intent(inout) :: btp

      integer :: iface, iquad, el, er, I, lface, slot, idx

      btp%colloc_gather_df = 0

      do iface = 1, G%nface

         if (G%face_type(iface) == 2) cycle

         do iquad = 1, b%ngl

            idx = iquad + b%ngl * (iface - 1)

            ! Left element
            el    = G%face(7, iface)
            lface = G%face(5, iface)
            slot  = 2
            if (lface == 5 .or. lface == 6) slot = 1

            I = G%intma(mf%imapl(1,iquad,1,iface), mf%imapl(2,iquad,1,iface), mf%imapl(3,iquad,1,iface), el)
            if (btp%colloc_gather_df(slot, I) /= 0) stop '** btp_colloc_gather_setup: node set twice'
            btp%colloc_gather_df(slot, I) = -idx

            ! Right element
            er = G%face(8, iface)
            if (er > 0) then

               lface = G%face(6, iface)
               slot  = 2
               if (lface == 5 .or. lface == 6) slot = 1

               I = G%intma(mf%imapr(1,iquad,1,iface), mf%imapr(2,iquad,1,iface), mf%imapr(3,iquad,1,iface), er)
               if (btp%colloc_gather_df(slot, I) /= 0) stop '** btp_colloc_gather_setup: node set twice'
               btp%colloc_gather_df(slot, I) = idx

            end if

         end do
      end do

      !$acc update device(btp%colloc_gather_df)

   end subroutine btp_colloc_gather_setup

   subroutine btp_colloc_mpi_setup(G, b, mf, ref, nlayers)

      ! First call: MPI-face gather table and flux storage

      use mod_basis,           only: basis
      use mod_grid,            only: grid
      use mod_face,            only: face_CS
      use mod_ref,             only: mref
      use mod_mpi_face_gather, only: mpi_face_gather_setup

      implicit none

      type(grid),    intent(in) :: G
      type(basis),   intent(in) :: b
      type(face_CS), intent(in) :: mf
      type(mref),    intent(in) :: ref
      integer,       intent(in) :: nlayers

      call mpi_face_gather_setup(G, b, mf, ref, nlayers)

      allocate(mpi_flux(4, b%ngl, max(ref%nboun_valid, 1)))
      mpi_flux = 0.0

      !$acc enter data copyin(mpi_flux)

   end subroutine btp_colloc_mpi_setup

   subroutine btp_colloc_mpi_apply(G, inp, init, mt, rhs_btp, qb_df)

      ! Adds the MPI-face fluxes to their nodes, xi-face then eta-face (fixed order).
      ! rk_fused: the volume kernel has already updated qb_df with the local RHS; the SSPRK
      ! update is linear in the RHS, so the MPI part is added as a correction:
      !    q += dtt * massinv * r_mpi,  then qb(1) = qb(2) + pbprime and the radial
      !    momentum removed again (a projection: removing it twice changes nothing).
      ! Otherwise: rhs_btp += r_mpi.

      use mod_grid,    only: grid
      use mod_input,   only: input
      use mod_initial, only: initial
      use mod_metrics,         only: metrics
      use mod_mpi_face_gather, only: mpi_nnode, mpi_node, mpi_gather_start, mpi_gather

      implicit none

      type(grid),    intent(in) :: G
      type(input),   intent(in) :: inp
      type(initial), intent(in) :: init
      type(metrics), intent(in) :: mt

      real, dimension(inp%nvar_btp-1,G%npoin), intent(inout) :: rhs_btp
      real, dimension(inp%nvar_btp,G%npoin),   intent(inout) :: qb_df

      integer :: n, l, I, fi, iqf, kk, ngl_l, nnode_l
      real    :: r1, r2, r3, r4, dtt_l, dm, unl, nx, ny, nz
      logical :: has_w, fuse_l

      has_w   = (inp%nvar_btp == 5)
      fuse_l  = rk_fused
      dtt_l   = rk_dtt
      ngl_l   = size(mpi_flux, 2)
      nnode_l = mpi_nnode

      if (nnode_l < 1) return

      !$acc parallel loop default(present) gang vector async(1)                       &
      !$acc    present(mpi_node, mpi_gather_start, mpi_gather, mpi_flux, rhs_btp, qb_df, mt%massinv, &
      !$acc            init%pbprime_df, init%kvector)                                  &
      !$acc    private(I, l, fi, iqf, kk, r1, r2, r3, r4, dm, unl, nx, ny, nz)          &
      !$acc    firstprivate(has_w, fuse_l, dtt_l, ngl_l)
      do n = 1, nnode_l

         I = mpi_node(n)

         ! Sum of the face fluxes (left side: subtracted)
         r1 = 0.0
         r2 = 0.0
         r3 = 0.0
         r4 = 0.0

         !$acc loop seq
         do l = mpi_gather_start(n), mpi_gather_start(n+1) - 1

            fi = mpi_gather(l)

            iqf = mod(fi - 1, ngl_l) + 1
            kk  = (fi - 1) / ngl_l + 1

            r1 = r1 - mpi_flux(1,iqf,kk)
            r2 = r2 - mpi_flux(2,iqf,kk)
            r3 = r3 - mpi_flux(3,iqf,kk)
            r4 = r4 - mpi_flux(4,iqf,kk)

         end do

         if (.not. fuse_l) then

            rhs_btp(1,I) = rhs_btp(1,I) + r1
            rhs_btp(2,I) = rhs_btp(2,I) + r2
            rhs_btp(3,I) = rhs_btp(3,I) + r3
            if (has_w) rhs_btp(4,I) = rhs_btp(4,I) + r4

         else

            ! Correction of the fused SSPRK update
            dm = dtt_l * mt%massinv(I)

            qb_df(3,I) = qb_df(3,I) + dm * r2
            qb_df(4,I) = qb_df(4,I) + dm * r3
            if (has_w) qb_df(5,I) = qb_df(5,I) + dm * r4

            qb_df(2,I) = qb_df(2,I) + dm * r1
            qb_df(1,I) = qb_df(2,I) + init%pbprime_df(I)

            ! Sphere: remove the radial momentum
            if (has_w) then
               nx  = init%kvector(1,I)
               ny  = init%kvector(2,I)
               nz  = init%kvector(3,I)
               unl = qb_df(3,I)*nx + qb_df(4,I)*ny + qb_df(5,I)*nz
               qb_df(3,I) = qb_df(3,I) - unl*nx
               qb_df(4,I) = qb_df(4,I) - unl*ny
               qb_df(5,I) = qb_df(5,I) - unl*nz
            end if

         end if

      end do
      !$acc end parallel loop

   end subroutine btp_colloc_mpi_apply

subroutine btp_colloc_nbhs_faces(G, inp, b, mf, par, btp, init, ref)

   ! Collocated MPI-face flux, left side; right state from ref%q_recv (CPU and GPU).
   ! Stored in mpi_flux, added to the nodes by btp_colloc_mpi_apply.

   use mod_grid,      only: grid
   use mod_input,     only: input
   use mod_basis,     only: basis
   use mod_face,      only: face_CS
   use mod_parallel,  only: parallel_CS
   use mod_variables, only: btp_CS
   use mod_initial,   only: initial
   use mod_ref,       only: mref
   use mod_constants, only: gravity

   implicit none

   type(grid),        intent(in)    :: G
   type(input),       intent(in)    :: inp
   type(basis),       intent(in)    :: b
   type(face_CS),     intent(in)    :: mf
   type(parallel_CS), intent(in)    :: par
   type(btp_CS),      intent(inout) :: btp
   type(initial),     intent(in)    :: init
   type(mref),        intent(in)    :: ref

   integer :: kk, iface, iquad, el, I, k, ii, iv, nboun_valid
   real :: wq, nxl, nyl, nzl, nxr, nyr, nzr
   real :: ul, ur, vl, vr, wl, wr, pbl, pbr, clam, one_eta
   real :: pU_L, pU_R, pbpert_edge, c_minus, c_plus
   real :: qbl(5), qbr(5)
   real :: ppl, ppr, upl, upr, vpl, vpr, wpl, wpr
   real :: pprime_lk, pprime_rk
   real :: flux_pb, flux_u, flux_v, flux_w, fxl, fxr
   real :: oe2_Hql, oe2_Hqr
   real :: H_bcl_qlr   ! split-form pressure: sum_m (beta_m/2) A_m,L A_m,R
   real :: flux_edge_x, flux_edge_y, flux_edge_z
   real, dimension(3) :: Qu_ql, Qu_qr, Qv_ql, Qv_qr, Qw_ql, Qw_qr
   integer :: ngl_f, nlayers_f, nvarb_f, bcl_stride_f, pb_idx_f
   real    :: dry_cutoff_f, g_l, wst_l
   logical :: has_w

   ngl_f        = b%ngl
   nlayers_f    = inp%nlayers
   nboun_valid  = ref%nboun_valid
   nvarb_f      = inp%nvar_btp
   bcl_stride_f = inp%nvar_bcl
   dry_cutoff_f = inp%dry_cutoff
   pb_idx_f     = inp%nvar_btp + 1    ! pbprime after the momentum block
   has_w        = (inp%nvar_btp == 5) ! sphere: w carried
   g_l          = gravity
   wst_l        = wst

   if (nboun_valid < 1) return

   ! Store RHS: left side only
   !$acc parallel loop default(present) gang vector collapse(2) async(1)                    &
   !$acc    present(ref%face_pack_list, ref%q_send, ref%q_recv, G%face, G%intma,            &
   !$acc            mf%imapl, mf%normal_vector, mf%jac_face, init%alpha_mlswe, mpi_flux,    &
   !$acc            btp%bcl_dalpha, btp%bcl_pprime_face_df,                                 &
   !$acc            btp%btp_mass_flux_face_ave_df, btp%Qu_face_ave_df, btp%Qv_face_ave_df,  &
   !$acc            btp%Qw_face_ave_df, btp%ope_face_ave_df, btp%ope2_face_ave_df,          &
   !$acc            btp%one_plus_eta_edge_2_ave_df, btp%uvb_face_ave_df)                    &
   !$acc    private(iface, el, I, k, ii, iv, wq, nxl, nyl, nzl, nxr, nyr, nzr,              &
   !$acc            ul, ur, vl, vr, wl, wr, pbl, pbr, clam, one_eta, pU_L, pU_R,            &
   !$acc            pbpert_edge, c_minus, c_plus, qbl, qbr,                                 &
   !$acc            ppl, ppr, upl, upr, vpl, vpr, wpl, wpr, pprime_lk, pprime_rk,           &
   !$acc            flux_pb, flux_u, flux_v, flux_w, fxl, fxr, oe2_Hql, oe2_Hqr, H_bcl_qlr, &
   !$acc            flux_edge_x, flux_edge_y, flux_edge_z,                                  &
   !$acc            Qu_ql, Qu_qr, Qv_ql, Qv_qr, Qw_ql, Qw_qr)                               &
   !$acc    firstprivate(nlayers_f, nvarb_f, bcl_stride_f, pb_idx_f, has_w, g_l,            &
   !$acc                 dry_cutoff_f, wst_l)
   do kk = 1, nboun_valid
      do iquad = 1, ngl_f

         iface = ref%face_pack_list(kk)
         el    = G%face(7, iface)

         nxl = mf%normal_vector(1,iquad,1,iface)
         nyl = mf%normal_vector(2,iquad,1,iface)
         nzl = 0.0
         if (has_w) nzl = mf%normal_vector(3,iquad,1,iface)
         nxr = -nxl; nyr = -nyl; nzr = -nzl

         ! Left (this rank) and right (neighbour) states
         qbl = 0.0; qbr = 0.0
         !$acc loop seq
         do iv = 1, nvarb_f
            qbl(iv) = ref%q_send(iv,iquad,kk)
            qbr(iv) = ref%q_recv(iv,iquad,kk)
         end do
         pbl = ref%q_send(pb_idx_f,iquad,kk)
         pbr = ref%q_recv(pb_idx_f,iquad,kk)

         pU_L = nxl*qbl(3) + nyl*qbl(4) + nzl*qbl(5)
         pU_R = nxr*qbr(3) + nyr*qbr(4) + nzr*qbr(5)

         c_minus = sqrt(init%alpha_mlswe(nlayers_f) * pbr)
         c_plus  = sqrt(init%alpha_mlswe(nlayers_f) * pbl)
         clam    = max(c_minus, c_plus)

         pbpert_edge = 0.5*(qbl(2) + qbr(2)) + (0.5/clam)*(pU_L + pU_R)
         one_eta     = 1.0 + (pbpert_edge/pbl)

         ul = qbl(3)/qbl(1); ur = qbr(3)/qbr(1)
         vl = qbl(4)/qbl(1); vr = qbr(4)/qbr(1)
         wl = 0.0; wr = 0.0
         if (has_w) then
            wl = qbl(5)/qbl(1); wr = qbr(5)/qbr(1)
         end if

         Qu_ql(1) = ul*qbl(3); Qu_ql(2) = vl*qbl(3); Qu_ql(3) = 0.0
         Qu_qr(1) = ur*qbr(3); Qu_qr(2) = vr*qbr(3); Qu_qr(3) = 0.0
         Qv_ql(1) = ul*qbl(4); Qv_ql(2) = vl*qbl(4); Qv_ql(3) = 0.0
         Qv_qr(1) = ur*qbr(4); Qv_qr(2) = vr*qbr(4); Qv_qr(3) = 0.0
         Qw_ql = 0.0; Qw_qr = 0.0
         if (has_w) then
            Qu_ql(3) = wl*qbl(3); Qu_qr(3) = wr*qbr(3)
            Qv_ql(3) = wl*qbl(4); Qv_qr(3) = wr*qbr(4)
            Qw_ql(1) = ul*qbl(5); Qw_ql(2) = vl*qbl(5); Qw_ql(3) = wl*qbl(5)
            Qw_qr(1) = ur*qbr(5); Qw_qr(2) = vr*qbr(5); Qw_qr(3) = wr*qbr(5)
         end if

         pprime_lk = 0.0; pprime_rk = 0.0
         H_bcl_qlr = 0.0

         !$acc loop seq
         do k = 1, nlayers_f
            ii = pb_idx_f + (k-1)*bcl_stride_f
            ppl = ref%q_send(ii+1,iquad,kk)
            ppr = ref%q_recv(ii+1,iquad,kk)
            upl = ref%q_send(ii+2,iquad,kk)
            upr = ref%q_recv(ii+2,iquad,kk)
            vpl = ref%q_send(ii+3,iquad,kk)
            vpr = ref%q_recv(ii+3,iquad,kk)
            wpl = 0.0; wpr = 0.0
            if (has_w) then
               wpl = ref%q_send(ii+4,iquad,kk)
               wpr = ref%q_recv(ii+4,iquad,kk)
            end if

            ! Dry layer: floor thickness, zero velocity
            if (ppl < (g_l/init%alpha_mlswe(k)) * dry_cutoff_f) then
               ppl = (g_l/init%alpha_mlswe(k)) * dry_cutoff_f
               upl = 0.0;  vpl = 0.0;  wpl = 0.0
            end if
            if (ppr < (g_l/init%alpha_mlswe(k)) * dry_cutoff_f) then
               ppr = (g_l/init%alpha_mlswe(k)) * dry_cutoff_f
               upr = 0.0;  vpr = 0.0;  wpr = 0.0
            end if

            Qu_ql(1) = Qu_ql(1) + upl*(upl*(one_eta*ppl))
            Qu_qr(1) = Qu_qr(1) + upr*(upr*(one_eta*ppr))
            Qu_ql(2) = Qu_ql(2) + vpl*(upl*(one_eta*ppl))
            Qu_qr(2) = Qu_qr(2) + vpr*(upr*(one_eta*ppr))
            Qv_ql(1) = Qv_ql(1) + upl*(vpl*(one_eta*ppl))
            Qv_qr(1) = Qv_qr(1) + upr*(vpr*(one_eta*ppr))
            Qv_ql(2) = Qv_ql(2) + vpl*(vpl*(one_eta*ppl))
            Qv_qr(2) = Qv_qr(2) + vpr*(vpr*(one_eta*ppr))

            if (has_w) then
               Qu_ql(3) = Qu_ql(3) + wpl*(upl*(one_eta*ppl));  Qu_qr(3) = Qu_qr(3) + wpr*(upr*(one_eta*ppr))
               Qv_ql(3) = Qv_ql(3) + wpl*(vpl*(one_eta*ppl));  Qv_qr(3) = Qv_qr(3) + wpr*(vpr*(one_eta*ppr))
               Qw_ql(1) = Qw_ql(1) + upl*(wpl*(one_eta*ppl));  Qw_qr(1) = Qw_qr(1) + upr*(wpr*(one_eta*ppr))
               Qw_ql(2) = Qw_ql(2) + vpl*(wpl*(one_eta*ppl));  Qw_qr(2) = Qw_qr(2) + vpr*(wpr*(one_eta*ppr))
               Qw_ql(3) = Qw_ql(3) + wpl*(wpl*(one_eta*ppl));  Qw_qr(3) = Qw_qr(3) + wpr*(wpr*(one_eta*ppr))
            end if

            pprime_lk = pprime_lk + ppl
            pprime_rk = pprime_rk + ppr

            H_bcl_qlr = H_bcl_qlr + btp%bcl_dalpha(k) * pprime_lk * pprime_rk
            btp%bcl_pprime_face_df(k,1,iquad,iface) = pprime_lk
            btp%bcl_pprime_face_df(k,2,iquad,iface) = pprime_rk
         end do

         flux_edge_x  = 0.5*(qbl(3)+qbr(3)) + (0.5*clam)*(nxl*qbl(2)+nxr*qbr(2))
         flux_edge_y  = 0.5*(qbl(4)+qbr(4)) + (0.5*clam)*(nyl*qbl(2)+nyr*qbr(2))
         flux_edge_z  = 0.0
         if (has_w) flux_edge_z = 0.5*(qbl(5)+qbr(5)) + (0.5*clam)*(nzl*qbl(2)+nzr*qbr(2))
         flux_pb = nxl*flux_edge_x + nyl*flux_edge_y + nzl*flux_edge_z

         ! Pressure in split form
         oe2_Hql = (one_eta**2) * H_bcl_qlr
         oe2_Hqr = (one_eta**2) * H_bcl_qlr

         ! Time-average accumulators
         btp%btp_mass_flux_face_ave_df(1,iquad,iface) = btp%btp_mass_flux_face_ave_df(1,iquad,iface) + wst_l*(flux_edge_x)
         btp%btp_mass_flux_face_ave_df(2,iquad,iface) = btp%btp_mass_flux_face_ave_df(2,iquad,iface) + wst_l*(flux_edge_y)
         btp%Qu_face_ave_df(1,iquad,iface)            = btp%Qu_face_ave_df(1,iquad,iface) + wst_l*(0.5*(Qu_ql(1)+Qu_qr(1)))
         btp%Qu_face_ave_df(2,iquad,iface)            = btp%Qu_face_ave_df(2,iquad,iface) + wst_l*(0.5*(Qu_ql(2)+Qu_qr(2)))
         btp%Qv_face_ave_df(1,iquad,iface)            = btp%Qv_face_ave_df(1,iquad,iface) + wst_l*(0.5*(Qv_ql(1)+Qv_qr(1)))
         btp%Qv_face_ave_df(2,iquad,iface)            = btp%Qv_face_ave_df(2,iquad,iface) + wst_l*(0.5*(Qv_ql(2)+Qv_qr(2)))
         btp%ope_face_ave_df(1,iquad,iface) = btp%ope_face_ave_df(1,iquad,iface) + wst_l*((1.0 + qbl(2)/pbl))
         btp%ope_face_ave_df(2,iquad,iface) = btp%ope_face_ave_df(2,iquad,iface) + wst_l*((1.0 + qbr(2)/pbr))
         btp%ope2_face_ave_df(1,iquad,iface) = btp%ope2_face_ave_df(1,iquad,iface) + wst_l*((1.0+qbl(2)/pbl)**2)
         btp%ope2_face_ave_df(2,iquad,iface) = btp%ope2_face_ave_df(2,iquad,iface) + wst_l*((1.0+qbr(2)/pbr)**2)
         btp%one_plus_eta_edge_2_ave_df(iquad,iface) = btp%one_plus_eta_edge_2_ave_df(iquad,iface) + wst_l*(one_eta**2)
         btp%uvb_face_ave_df(1,1,iquad,iface) = btp%uvb_face_ave_df(1,1,iquad,iface) + wst_l*(ul)
         btp%uvb_face_ave_df(1,2,iquad,iface) = btp%uvb_face_ave_df(1,2,iquad,iface) + wst_l*(ur)
         btp%uvb_face_ave_df(2,1,iquad,iface) = btp%uvb_face_ave_df(2,1,iquad,iface) + wst_l*(vl)
         btp%uvb_face_ave_df(2,2,iquad,iface) = btp%uvb_face_ave_df(2,2,iquad,iface) + wst_l*(vr)
         if (has_w) then
            btp%btp_mass_flux_face_ave_df(3,iquad,iface) = btp%btp_mass_flux_face_ave_df(3,iquad,iface) + wst_l*(flux_edge_z)
            btp%Qu_face_ave_df(3,iquad,iface) = btp%Qu_face_ave_df(3,iquad,iface) + wst_l*(0.5*(Qu_ql(3)+Qu_qr(3)))
            btp%Qv_face_ave_df(3,iquad,iface) = btp%Qv_face_ave_df(3,iquad,iface) + wst_l*(0.5*(Qv_ql(3)+Qv_qr(3)))
            btp%Qw_face_ave_df(1,iquad,iface) = btp%Qw_face_ave_df(1,iquad,iface) + wst_l*(0.5*(Qw_ql(1)+Qw_qr(1)))
            btp%Qw_face_ave_df(2,iquad,iface) = btp%Qw_face_ave_df(2,iquad,iface) + wst_l*(0.5*(Qw_ql(2)+Qw_qr(2)))
            btp%Qw_face_ave_df(3,iquad,iface) = btp%Qw_face_ave_df(3,iquad,iface) + wst_l*(0.5*(Qw_ql(3)+Qw_qr(3)))
            btp%uvb_face_ave_df(3,1,iquad,iface) = btp%uvb_face_ave_df(3,1,iquad,iface) + wst_l*(wl)
            btp%uvb_face_ave_df(3,2,iquad,iface) = btp%uvb_face_ave_df(3,2,iquad,iface) + wst_l*(wr)
         end if

         Qu_ql(1) = Qu_ql(1) + oe2_Hql
         Qu_qr(1) = Qu_qr(1) + oe2_Hqr
         fxl = nxl*Qu_ql(1) + nyl*Qu_ql(2) + nzl*Qu_ql(3)
         fxr = nxr*Qu_qr(1) + nyr*Qu_qr(2) + nzr*Qu_qr(3)
         flux_u = 0.5*(fxl-fxr) - (0.25*clam)*(qbr(3)-qbl(3))

         Qv_ql(2) = Qv_ql(2) + oe2_Hql
         Qv_qr(2) = Qv_qr(2) + oe2_Hqr
         fxl = nxl*Qv_ql(1) + nyl*Qv_ql(2) + nzl*Qv_ql(3)
         fxr = nxr*Qv_qr(1) + nyr*Qv_qr(2) + nzr*Qv_qr(3)
         flux_v = 0.5*(fxl-fxr) - (0.25*clam)*(qbr(4)-qbl(4))

         flux_w = 0.0
         if (has_w) then
            Qw_ql(3) = Qw_ql(3) + oe2_Hql
            Qw_qr(3) = Qw_qr(3) + oe2_Hqr
            fxl = nxl*Qw_ql(1) + nyl*Qw_ql(2) + nzl*Qw_ql(3)
            fxr = nxr*Qw_qr(1) + nyr*Qw_qr(2) + nzr*Qw_qr(3)
            flux_w = 0.5*(fxl-fxr) - (0.25*clam)*(qbr(5)-qbl(5))
         end if

         ! Store the face flux (left side); btp_colloc_mpi_apply adds it to the node
         wq = mf%jac_face(iquad,1,iface)

         mpi_flux(1,iquad,kk) = wq*flux_pb
         mpi_flux(2,iquad,kk) = wq*flux_u
         mpi_flux(3,iquad,kk) = wq*flux_v
         mpi_flux(4,iquad,kk) = wq*flux_w

      end do
   end do
   !$acc end parallel loop

end subroutine btp_colloc_nbhs_faces

end module mod_btp_colloc
