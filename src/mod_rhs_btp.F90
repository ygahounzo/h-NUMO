module mod_rhs_btp

   implicit none
   public :: create_rhs_btp, btp_face_bcl_traces_gpu, btp_rk_stage_set, btp_gpu_free

   real,    allocatable, dimension(:,:), private :: u_nod         ! nodal velocity (pb u)/pb, GPU path
   real,    allocatable, dimension(:,:), private :: face_bcl      ! baroclinic traces at the face quad points, GPU path
   real,    allocatable, dimension(:,:), private :: face_proj     ! projected face fluxes per face node, GPU path
   integer, allocatable, dimension(:),   private :: gather_start  ! first entry of each node in gather_list
   integer, allocatable, dimension(:),   private :: gather_list   ! face_proj columns of each node (< 0: left side)
   logical, private :: rk_fused = .false.                          ! SSPRK stage done inside the volume kernel B2
   logical, private :: rk_q0, rk_q2, rk_save0, rk_save2
   real,    private :: rk_a0, rk_a1, rk_a2, rk_dtt, rk_wst

contains

   !===========================================================================
   subroutine create_rhs_btp(G, inp, b, mf, par, btp, init, ref, mpic, mt, tsp, &
      rhs_btp, qb_df, qprime_df)
      !===========================================================================
      !  Top-level barotropic RHS driver.
      !  The velocity is interpolated to the quadrature points and the mass flux is
      !  pb_q u_q, so the pressure and mass-flux work cancel over a sloping bottom
      !  (interpolating pb u instead makes a gravity wave grow over steep slopes).
      !===========================================================================
      use mod_grid,             only: grid
      use mod_input,            only: input
      use mod_basis,            only: basis
      use mod_face,             only: face_CS
      use mod_parallel,         only: parallel_CS
      use mod_variables,        only: btp_CS
      use mod_initial,          only: initial
      use mod_ref,              only: mref
      use mod_mpi_communicator, only: mpi_communicator
      use mod_metrics,          only: metrics
      use mod_tensor,           only: tensor_CS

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
      type(metrics),          intent(in)    :: mt
      type(tensor_CS),        intent(in)    :: tsp

      real, dimension(inp%nvar_btp-1,G%npoin),             intent(out) :: rhs_btp
      real, dimension(inp%nvar_btp,G%npoin),               intent(inout) :: qb_df  ! updated when rk_fused
      real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers),   intent(in)    :: qprime_df

      ! 1. MPI halo exchange
      if (par%num_nbh > 0) &
         call btp_create_precommunicator(G, inp, b, mf, init, par, ref, mpic, qb_df, qprime_df, inp%nvar_btp)

      ! 2. Volume terms, 3. local face fluxes
      if (inp%lgpu_kernels) then
         if (.not. allocated(u_nod)) then
            allocate(u_nod(inp%nvar_btp-2, G%npoin))
            !$acc enter data create(u_nod)
         end if

         if (.not. allocated(gather_list)) call btp_face_gather_setup(G, b, mf)

         call btp_nodal_velocity_gpu(G, inp, qb_df, u_nod)

         ! Face fluxes first (stored in face_proj); the volume kernel adds them per node
         call create_btp_fluxes_qdf_gpu(G, b, inp, mf, init, btp, qb_df, u_nod, qprime_df)
         call create_rhs_btp_volume_qdf_qp_gpu(G, b, inp, init, btp, tsp, mt, rhs_btp, qb_df, u_nod)
      else
         call create_rhs_btp_volume_qdf_qp(G, b, inp, init, btp, tsp, mt, rhs_btp, qb_df)
         call create_btp_fluxes_qdf(G, b, inp, mf, init, btp, rhs_btp, qb_df, qprime_df)
      end if

      ! 4. MPI face fluxes
      if (par%num_nbh > 0) &
         call btp_create_postcommunicator(G, inp, b, mf, par, btp, init, ref, mpic, rhs_btp, inp%nvar_btp-1)
      ! M^-1 is applied in the SSPRK update

   end subroutine create_rhs_btp

   !===========================================================================
   subroutine btp_rk_stage_set(fused, a0, a1, a2, dtt, use_q0, use_q2, save0, save2, wst)
      !===========================================================================
      !  SSPRK stage coefficients for the update done in the volume kernel B2
      !  (ti_barotropic_ssprk_mlswe; fused = .false.: B2 stores rhs_btp instead)
      !===========================================================================
      implicit none

      logical, intent(in) :: fused, use_q0, use_q2, save0, save2
      real,    intent(in) :: a0, a1, a2, dtt, wst

      rk_fused = fused
      rk_a0    = a0
      rk_a1    = a1
      rk_a2    = a2
      rk_dtt   = dtt
      rk_wst   = wst
      rk_q0    = use_q0
      rk_q2    = use_q2
      rk_save0 = save0
      rk_save2 = save2

   end subroutine btp_rk_stage_set

   !===========================================================================
   subroutine btp_nodal_velocity_gpu(G, inp, qb_df, u_nod)
      !===========================================================================
      !  Nodal barotropic velocity u = (pb u)/pb, as the CPU path forms it.
      !===========================================================================
      use mod_grid,  only: grid
      use mod_input, only: input

      implicit none

      type(grid),  intent(in) :: G
      type(input), intent(in) :: inp

      real, dimension(inp%nvar_btp,G%npoin),   intent(in)  :: qb_df
      real, dimension(inp%nvar_btp-2,G%npoin), intent(out) :: u_nod

      integer :: I, npoin_l
      logical :: has_w

      npoin_l = G%npoin
      has_w   = (inp%nvar_btp == 5)

      !$acc parallel loop async(1) gang vector present(qb_df, u_nod) firstprivate(npoin_l, has_w)
      do I = 1, npoin_l
         u_nod(1, I) = qb_df(3, I) / qb_df(1, I)
         u_nod(2, I) = qb_df(4, I) / qb_df(1, I)

         if (has_w) u_nod(3, I) = qb_df(5, I) / qb_df(1, I)
      end do
      !$acc end parallel loop

   end subroutine btp_nodal_velocity_gpu


   subroutine create_rhs_btp_volume_qdf(G, b, inp, init, btp, tsp, rhs_btp, qb_df)
      !===========================================================================
      !  Barotropic volume term (GPU, one gang per element)
      !===========================================================================
      use mod_grid,      only: grid
      use mod_basis,     only: basis
      use mod_constants, only: gravity
      use mod_initial,   only: initial
      use mod_variables, only: btp_CS
      use mod_input,     only: input
      use mod_tensor,    only: tensor_CS

      implicit none

      type(grid),      intent(in)    :: G
      type(basis),     intent(in)    :: b
      type(input),     intent(in)    :: inp
      type(initial),   intent(in)    :: init
      type(btp_CS),    intent(inout) :: btp
      type(tensor_CS), intent(in)    :: tsp

      real, dimension(4,G%npoin), intent(in)  :: qb_df
      real, dimension(3,G%npoin), intent(out) :: rhs_btp

      real :: sc_x, sc_y, Hq, Qu1, Qu2, Qv1, Qv2
      real :: wq, hi, dhdx, dhdy, tb_u, tb_v, ope, ope2, grav_dp
      real :: dp, dpp, udp, vdp, ub, vb, ubot, vbot, spd, pbq
      real :: pp_k, up_k, vp_k
      real :: sum_up2, sum_uv, sum_vp2
      real :: wq_udp, wq_vdp, wq_scx, wq_scy, wq_Qu1, wq_Qu2, wq_Qv1, wq_Qv2
      real :: rhs_loc(3, b%npts)
      integer :: Iq, ie, iquad, jquad, ip, k, I, ijq
      integer :: npts_l, nqx_l, nqy_l, nelem_l, botfr_l, npts_q
      real    :: cd_mlswe_l, alpha_bot_l

      npts_l     = b%npts
      nqx_l      = b%nqx
      nqy_l      = b%nqy
      nelem_l    = G%nelem
      botfr_l    = inp%botfr
      cd_mlswe_l = real(inp%cd_mlswe)
      alpha_bot_l = real(init%alpha_mlswe(inp%nlayers))
      npts_q = b%npts_quad

      !$acc data present(init, tsp, btp,                                             &
      !$acc               rhs_btp, qb_df,                                            &
      !$acc               init%grad_zbot_quad, init%tau_wind, tsp%psih,             &
      !$acc               tsp%dpsidx, tsp%dpsidy,                                   &
      !$acc               tsp%indexq, tsp%indexq_e, tsp%wjac,                       &
      !$acc               init%coriolis_quad,                                        &
      !$acc               btp%tau_bot_ave, btp%H_ave, btp%Qu_ave,                   &
      !$acc               btp%Qv_ave, btp%ope_ave,                                  &
      !$acc               btp%uvb_ave, btp%btp_mass_flux_ave, btp%ope2_ave,        &
      !$acc               btp%bcl_H, btp%bcl_flux, btp%bcl_btp_flux, btp%pbq)

      ! Zero rhs_btp
      !$acc kernels
      rhs_btp = 0.0
      !$acc end kernels

      !$acc parallel loop gang                                                    &
      !$acc   private(rhs_loc,                                                   &
      !$acc           dp, dpp, udp, vdp, pbq, hi, Hq, wq, ub, vb,               &
      !$acc           ubot, vbot, spd, tb_u, tb_v, sc_x, sc_y,                   &
      !$acc           ope, ope2, grav_dp,                                         &
      !$acc           pp_k, up_k, vp_k,                                          &
      !$acc           Qu1, Qu2, Qv1, Qv2,                                        &
      !$acc           dhdx, dhdy, sum_up2, sum_uv, sum_vp2,                      &
      !$acc           wq_udp, wq_vdp, wq_scx, wq_scy,                            &
      !$acc           wq_Qu1, wq_Qu2, wq_Qv1, wq_Qv2,                           &
      !$acc           Iq, iquad, jquad, ip, I, ijq)                              &
      !$acc   firstprivate(npts_l, botfr_l, cd_mlswe_l, alpha_bot_l, npts_q)
      do ie = 1, nelem_l

         ! Zero the element accumulator
         !$acc loop seq
         do ip = 1, npts_l
            rhs_loc(1, ip) = 0.0
            rhs_loc(2, ip) = 0.0
            rhs_loc(3, ip) = 0.0
         end do

         ! Quadrature points of the element
         !$acc loop seq
         do ijq = 1, npts_q

            Iq = tsp%indexq_e(ijq, ie)
            wq = tsp%wjac(Iq)

            ! Barotropic state at the point
            dp = 0.0;  dpp = 0.0;  ub = 0.0;  vb = 0.0
            !$acc loop seq
            do ip = 1, npts_l
               I = tsp%indexq(ip, Iq)
               hi = tsp%psih(ip, Iq)
               dp  = dp  + hi * qb_df(1, I)
               dpp = dpp + hi * qb_df(2, I)
               ub  = ub  + hi * qb_df(3, I) / qb_df(1, I)
               vb  = vb  + hi * qb_df(4, I) / qb_df(1, I)
            end do

            udp = dp * ub
            vdp = dp * vb

            ! Layer coefficients of this sub-cycle
            Hq      = btp%bcl_H(Iq)
            sum_up2 = btp%bcl_flux(1,1,Iq)
            sum_uv  = btp%bcl_flux(1,2,Iq)
            sum_vp2 = btp%bcl_flux(2,2,Iq)
            pp_k    = btp%bcl_btp_flux(1,Iq)
            up_k    = btp%bcl_btp_flux(2,Iq)
            vp_k    = btp%bcl_btp_flux(3,Iq)
            pbq     = btp%pbq(Iq)

            ! Bottom friction
            tb_u = 0.0;  tb_v = 0.0
            if (botfr_l /= 0) then
               ubot = up_k + ub
               vbot = vp_k + vb
               if (botfr_l == 1) then
                  spd = (cd_mlswe_l / gravity) * pp_k
               elseif (botfr_l == 2) then
                  spd = (cd_mlswe_l / alpha_bot_l) * sqrt(ubot**2 + vbot**2)
               else   ! botfr 3 (checked in mod_input)
                  spd = cd_mlswe_l / alpha_bot_l
               end if
               tb_u = spd * ubot
               tb_v = spd * vbot
            end if

            ! Free-surface factor
            ope  = 1.0 + (dpp / pbq)
            ope2 = ope * ope
            Hq   = ope2 * Hq

            ! Source terms
            grav_dp = gravity * dp
            sc_x =  init%coriolis_quad(Iq) * vdp                           &
               + gravity * (init%tau_wind(1,Iq) - tb_u)                  &
               - grav_dp * init%grad_zbot_quad(1,Iq)
            sc_y = -init%coriolis_quad(Iq) * udp                           &
               + gravity * (init%tau_wind(2,Iq) - tb_v)                  &
               - grav_dp * init%grad_zbot_quad(2,Iq)

            ! Flux tensors
            Qu1 = ub * udp + ope * sum_up2
            Qu2 = vb * udp + ope * sum_uv
            Qv1 = ub * vdp + ope * sum_uv
            Qv2 = vb * vdp + ope * sum_vp2

            ! Time-average accumulators
            btp%H_ave(Iq)  = btp%H_ave(Iq)  + Hq
            btp%Qu_ave(1,Iq) = btp%Qu_ave(1,Iq) + Qu1
            btp%Qu_ave(2,Iq) = btp%Qu_ave(2,Iq) + Qu2
            btp%Qv_ave(1,Iq) = btp%Qv_ave(1,Iq) + Qv1
            btp%Qv_ave(2,Iq) = btp%Qv_ave(2,Iq) + Qv2

            btp%tau_bot_ave(1,Iq)       = btp%tau_bot_ave(1,Iq)       + tb_u
            btp%tau_bot_ave(2,Iq)       = btp%tau_bot_ave(2,Iq)       + tb_v
            btp%ope_ave(Iq)             = btp%ope_ave(Iq)             + ope
            btp%ope2_ave(Iq)            = btp%ope2_ave(Iq)            + ope2
            btp%btp_mass_flux_ave(1,Iq) = btp%btp_mass_flux_ave(1,Iq) + udp
            btp%btp_mass_flux_ave(2,Iq) = btp%btp_mass_flux_ave(2,Iq) + vdp
            btp%uvb_ave(1,Iq)           = btp%uvb_ave(1,Iq)           + ub
            btp%uvb_ave(2,Iq)           = btp%uvb_ave(2,Iq)           + vb

            ! Pressure on the diagonal
            Qu1 = Qu1 + Hq
            Qv2 = Qv2 + Hq

            wq_udp = wq * udp;   wq_vdp = wq * vdp
            wq_scx = wq * sc_x;  wq_scy = wq * sc_y
            wq_Qu1 = wq * Qu1;   wq_Qu2 = wq * Qu2
            wq_Qv1 = wq * Qv1;   wq_Qv2 = wq * Qv2

            ! Accumulate for the element
            !$acc loop seq
            do ip = 1, npts_l
               hi   = tsp%psih(ip, Iq)
               dhdx = tsp%dpsidx(ip, Iq)
               dhdy = tsp%dpsidy(ip, Iq)
               rhs_loc(1, ip) = rhs_loc(1, ip) + dhdx*wq_udp + dhdy*wq_vdp
               rhs_loc(2, ip) = rhs_loc(2, ip) + hi*wq_scx + dhdx*wq_Qu1 + dhdy*wq_Qu2
               rhs_loc(3, ip) = rhs_loc(3, ip) + hi*wq_scy + dhdx*wq_Qv1 + dhdy*wq_Qv2
            end do

         end do

         ! Store RHS
         Iq = tsp%indexq_e(1, ie)
         !$acc loop seq
         do ip = 1, npts_l
            I = tsp%indexq(ip, Iq)
            rhs_btp(1, I) = rhs_loc(1, ip)
            rhs_btp(2, I) = rhs_loc(2, ip)
            rhs_btp(3, I) = rhs_loc(3, ip)
         end do

      end do
      !$acc end data

   end subroutine create_rhs_btp_volume_qdf

   subroutine create_rhs_btp_volume_qdf_qp_gpu(G, b, inp, init, btp, tsp, mt, rhs_btp, qb_df, u_nod)
      !===========================================================================
      !  Barotropic volume term (GPU), four kernels:
      !    A0) interpolate qb_df along xi;  A) eta pass and physics at each quad point,
      !    stored as coefficients of psi, dpsi/dxi, dpsi/deta in F_vol;
      !    B1) eta pass of the projection;  B2) xi pass, one thread per node.
      !===========================================================================
      use mod_grid,      only: grid
      use mod_basis,     only: basis
      use mod_constants, only: gravity
      use mod_initial,   only: initial
      use mod_variables, only: btp_CS
      use mod_input,     only: input
      use mod_tensor,    only: tensor_CS
      use mod_metrics,   only: metrics
      ! use mod_initial_mlswe, only: check_btp_thickness   ! check off for now (host sync each substep)
      use mod_ape,       only: ape_on, ape_force_btp

      implicit none

      type(grid),      intent(in)    :: G
      type(basis),     intent(in)    :: b
      type(input),     intent(in)    :: inp
      type(initial),   intent(in)    :: init
      type(btp_CS),    intent(inout) :: btp
      type(tensor_CS), intent(in)    :: tsp
      type(metrics),   intent(in)    :: mt

      real, dimension(inp%nvar_btp,G%npoin),   intent(inout) :: qb_df  ! SSPRK update in B2 when rk_fused
      real, dimension(inp%nvar_btp-2,G%npoin), intent(in)  :: u_nod
      real, dimension(inp%nvar_btp-1,G%npoin), intent(out) :: rhs_btp

      real :: sc_x, sc_y, sc_z, Hq, qu, quv, qvu, qv, quz, qvz, qwu, qwv, qw, H_b
      real :: wq, hi, tb_u, tb_v, tb_w, ope, ope2
      real :: dp, dpp, udp, vdp, wdp, ub, vb, wb, ubot, vbot, wbot, spd, pbq
      real :: pp_k, up_k, vp_k, wp_k
      real :: sum_up2, sum_uv, sum_vu, sum_vp2, sum_uw, sum_vw, sum_ww, sum_wu, sum_wv
      real :: cfx, cfy, cfz
      real :: r1, r2, r3, r4
      real :: h_e, h_n
      real :: kx, ky, kz, ex, ey, ez, zx, zy, zz
      integer :: I, Iq, ip, ie, ijq, Iq0, n, m, iqx, iqy, iv
      integer :: npts_l, npts_q_l, nelem_l, botfr_l, nglx_l, nqx_l, ngly_l, nqy_l, k, k0, nqe_l, nne_l
      integer :: l, fi, nvarb_l
      real    :: qnew, nx, ny, nz, unl
      real    :: a0_l, a1_l, a2_l, dtt_l, wst_l
      logical :: fused_l, q0_l, q2_l, save0_l, save2_l
      real    :: a1, a2, a3, a4, b1, b2, b3, b4, py, dpy, px, dpx
      real    :: cd_l, alpha_bot_l
      logical :: has_w, ape_l

      npts_l      = b%npts
      npts_q_l    = b%npts_quad
      nelem_l     = G%nelem
      nglx_l      = b%nglx
      nqx_l       = b%nqx
      ngly_l      = b%ngly
      nqy_l       = b%nqy
      botfr_l     = inp%botfr
      nqe_l       = b%nqx * b%nqy * b%nqz   ! quad points per element: Iq = (ie-1)*nqe + (iqy-1)*nqx + iqx

      ! DG node index G%intma(n,m,1,ie) = (ie-1)*nne + (m-1)*nglx + n (mod_grid intma_dg;
      ! CG is refused in mod_input)
      nne_l       = b%nglx * b%ngly * b%nglz
      nvarb_l     = inp%nvar_btp

      ! SSPRK stage (btp_rk_stage_set)
      fused_l = rk_fused
      a0_l    = rk_a0
      a1_l    = rk_a1
      a2_l    = rk_a2
      dtt_l   = rk_dtt
      wst_l   = rk_wst
      q0_l    = rk_q0
      q2_l    = rk_q2
      save0_l = rk_save0
      save2_l = rk_save2

      cd_l        = real(inp%cd_mlswe)
      alpha_bot_l = real(init%alpha_mlswe(inp%nlayers))
      has_w       = (inp%nvar_btp == 5) ! sphere: w carried
      ape_l       = ape_on              ! Chen APE

      !$acc data present(init, tsp, btp, G%intma, G%intma_dg_quad, ape_force_btp,   &
      !$acc               rhs_btp, qb_df, u_nod,                                     &
      !$acc               init%grad_zbot_quad, init%tau_wind, tsp%psih,             &
      !$acc               tsp%dpsidx, tsp%dpsidy, tsp%dpsidz,                       &
      !$acc               tsp%dpsidz_x, tsp%dpsidz_y, tsp%dpsidz_z,                &
      !$acc               tsp%indexq, tsp%indexq_e, tsp%wjac, btp%F_vol,           &
      !$acc               btp%qb_T,                                                  &
      !$acc               b%psiqx, b%psiqy, b%dpsiqx, b%dpsiqy,                    &
      !$acc               mt%ksiq_x, mt%ksiq_y, mt%ksiq_z,                          &
      !$acc               mt%etaq_x, mt%etaq_y, mt%etaq_z,                          &
      !$acc               mt%zetaq_x, mt%zetaq_y, mt%zetaq_z,                       &
      !$acc               init%coriolis_3d_quad,                                     &
      !$acc               btp%tau_bot_ave, btp%H_ave, btp%Qu_ave,                   &
      !$acc               btp%Qv_ave, btp%Qw_ave, btp%ope_ave,                     &
      !$acc               btp%uvb_ave, btp%btp_mass_flux_ave, btp%ope2_ave,        &
      !$acc               btp%bcl_H, btp%bcl_flux, btp%bcl_btp_flux, btp%pbq,       &
      !$acc               face_proj, gather_start, gather_list,                      &
      !$acc               btp%qb0_df, btp%qb2_df, btp%ope2_ave_df, mt%massinv,       &
      !$acc               init%pbprime_df, init%kvector)

      ! Thickness check (off: host sync each substep)
      ! call check_btp_thickness(b, G, inp, qb_df, 'create_rhs_btp_volume_qdf_qp_gpu')

      ! Kernel A0: interpolate qb_df along xi
      !$acc parallel loop async(1) gang vector collapse(3)                                   &
      !$acc   firstprivate(nelem_l, nglx_l, ngly_l, nqx_l, nne_l, has_w)             &
      !$acc   private(Iq0, I, n, k, hi, dp, dpp, ub, vb, wb)
      do ie = 1, nelem_l
         do m = 1, ngly_l
            do iqx = 1, nqx_l
               dp = 0.0;  dpp = 0.0;  ub = 0.0;  vb = 0.0;  wb = 0.0
               !$acc loop seq
               do n = 1, nglx_l
                  I   = n + (m - 1)*nglx_l + (ie - 1)*nne_l
                  hi  = b%psiqx(n, iqx)
                  dp  = dp  + hi * qb_df(1, I)
                  dpp = dpp + hi * qb_df(2, I)
                  ub  = ub  + hi * u_nod(1, I)
                  vb  = vb  + hi * u_nod(2, I)

                  if (has_w) wb = wb + hi * u_nod(3, I)
               end do
               k = iqx + (m - 1)*nqx_l + (ie - 1)*nqx_l*ngly_l
               btp%qb_T(k, 1) = dp
               btp%qb_T(k, 2) = dpp
               btp%qb_T(k, 3) = ub
               btp%qb_T(k, 4) = vb
               if (has_w) btp%qb_T(k, 5) = wb
            end do
         end do
      end do
      !$acc end parallel loop

      ! Kernel A: physics at each quad point
      !$acc parallel loop async(1) gang vector collapse(3)                                   &
      !$acc   firstprivate(nelem_l, botfr_l, cd_l, alpha_bot_l, has_w, ape_l,      &
      !$acc                ngly_l, nqx_l, nqy_l, nqe_l)                             &
      !$acc   private(Iq, Iq0, dp, dpp, udp, vdp, wdp, pbq, H_b, Hq, wq, ub, vb, wb, &
      !$acc           ubot, vbot, wbot, spd, tb_u, tb_v, tb_w,                    &
      !$acc           cfx, cfy, cfz, sc_x, sc_y, sc_z, ope, ope2,                 &
      !$acc           pp_k, up_k, vp_k, wp_k,                                      &
      !$acc           sum_up2, sum_uv, sum_vu, sum_vp2, sum_uw, sum_vw, sum_ww,  &
      !$acc           sum_wu, sum_wv,                                              &
      !$acc           qu, quv, qvu, qv, quz, qvz, qwu, qwv, qw,                   &
      !$acc           kx, ky, kz, ex, ey, ez, zx, zy, zz,                         &
      !$acc           hi, k, k0, m)
      do ie = 1, nelem_l
         do iqy = 1, nqy_l
         do iqx = 1, nqx_l

            Iq  = iqx + (iqy - 1)*nqx_l + (ie - 1)*nqe_l

            dp = 0.0;  dpp = 0.0;  ub = 0.0;  vb = 0.0;  wb = 0.0

            ! Barotropic state: eta pass of the interpolation
            k0 = iqx + (ie - 1)*nqx_l*ngly_l
            !$acc loop seq
            do m = 1, ngly_l
               k   = k0 + (m - 1)*nqx_l
               hi  = b%psiqy(m, iqy)
               dp  = dp  + hi * btp%qb_T(k, 1)
               dpp = dpp + hi * btp%qb_T(k, 2)
               ub  = ub  + hi * btp%qb_T(k, 3)
               vb  = vb  + hi * btp%qb_T(k, 4)
               if (has_w) wb = wb + hi * btp%qb_T(k, 5)
            end do
            udp = dp * ub;  vdp = dp * vb;  wdp = dp * wb

            ! Layer coefficients of this sub-cycle
            H_b     = btp%bcl_H(Iq)
            sum_up2 = btp%bcl_flux(1,1,Iq)
            sum_uv  = btp%bcl_flux(1,2,Iq)
            sum_vu  = btp%bcl_flux(2,1,Iq)
            sum_vp2 = btp%bcl_flux(2,2,Iq)
            pp_k    = btp%bcl_btp_flux(1,Iq)
            up_k    = btp%bcl_btp_flux(2,Iq)
            vp_k    = btp%bcl_btp_flux(3,Iq)
            pbq     = btp%pbq(Iq)

            sum_uw = 0.0;  sum_vw = 0.0;  sum_ww = 0.0;  wp_k = 0.0
            sum_wu = 0.0;  sum_wv = 0.0
            if (has_w) then
               sum_uw = btp%bcl_flux(3,1,Iq)
               sum_vw = btp%bcl_flux(3,2,Iq)
               sum_wu = btp%bcl_flux(1,3,Iq)
               sum_wv = btp%bcl_flux(2,3,Iq)
               sum_ww = btp%bcl_flux(3,3,Iq)
               wp_k   = btp%bcl_btp_flux(4,Iq)
            end if

            wq = tsp%wjac(Iq)

            ! Coriolis vector f r_hat ((0,0,f) on Cartesian)
            cfx = init%coriolis_3d_quad(1, Iq)
            cfy = init%coriolis_3d_quad(2, Iq)
            cfz = init%coriolis_3d_quad(3, Iq)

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

            ! Sources: Coriolis, wind, bottom stress, bottom slope
            sc_x = -(cfy*wdp - cfz*vdp)                                  &
               + gravity * (init%tau_wind(1, Iq) - tb_u)                 &
               - gravity * dp * init%grad_zbot_quad(1, Iq)
            sc_y = -(cfz*udp - cfx*wdp)                                  &
               + gravity * (init%tau_wind(2, Iq) - tb_v)                 &
               - gravity * dp * init%grad_zbot_quad(2, Iq)

            ope  = 1.0 + (dpp / pbq)
            ope2 = ope * ope
            Hq   = ope2 * H_b

            qu  = ub * udp + ope * sum_up2
            quv = vb * udp + ope * sum_uv
            qvu = ub * vdp + ope * sum_vu
            qv  = vb * vdp + ope * sum_vp2

            ! Time-average accumulators
            btp%H_ave(Iq)    = btp%H_ave(Iq)    + Hq
            btp%Qu_ave(1,Iq) = btp%Qu_ave(1,Iq) + qu
            btp%Qu_ave(2,Iq) = btp%Qu_ave(2,Iq) + quv
            btp%Qv_ave(1,Iq) = btp%Qv_ave(1,Iq) + qvu
            btp%Qv_ave(2,Iq) = btp%Qv_ave(2,Iq) + qv

            btp%tau_bot_ave(1,Iq)       = btp%tau_bot_ave(1,Iq)       + tb_u
            btp%tau_bot_ave(2,Iq)       = btp%tau_bot_ave(2,Iq)       + tb_v
            btp%ope_ave(Iq)             = btp%ope_ave(Iq)             + ope
            btp%ope2_ave(Iq)            = btp%ope2_ave(Iq)            + ope2
            btp%btp_mass_flux_ave(1,Iq) = btp%btp_mass_flux_ave(1,Iq) + udp
            btp%btp_mass_flux_ave(2,Iq) = btp%btp_mass_flux_ave(2,Iq) + vdp
            btp%uvb_ave(1,Iq)           = btp%uvb_ave(1,Iq)           + ub
            btp%uvb_ave(2,Iq)           = btp%uvb_ave(2,Iq)           + vb

            ! Sphere: z-momentum fluxes and sources
            sc_z = 0.0;  quz = 0.0;  qvz = 0.0;  qwu = 0.0;  qwv = 0.0;  qw = 0.0
            if (has_w) then
               sc_z = -(cfx*vdp - cfy*udp)                                &
                    - gravity * tb_w                                        &
                    - gravity * dp * init%grad_zbot_quad(3, Iq)

               quz = wb * udp + ope * sum_uw
               qvz = wb * vdp + ope * sum_vw
               qwu = ub * wdp + ope * sum_wu
               qwv = vb * wdp + ope * sum_wv
               qw  = wb * wdp + ope * sum_ww

               btp%Qu_ave(3,Iq)            = btp%Qu_ave(3,Iq)            + quz
               btp%Qv_ave(3,Iq)            = btp%Qv_ave(3,Iq)            + qvz
               btp%Qw_ave(1,Iq)            = btp%Qw_ave(1,Iq)            + qwu
               btp%Qw_ave(2,Iq)            = btp%Qw_ave(2,Iq)            + qwv
               btp%Qw_ave(3,Iq)            = btp%Qw_ave(3,Iq)            + qw
               btp%tau_bot_ave(3,Iq)       = btp%tau_bot_ave(3,Iq)       + tb_w
               btp%btp_mass_flux_ave(3,Iq) = btp%btp_mass_flux_ave(3,Iq) + wdp
               btp%uvb_ave(3,Iq)           = btp%uvb_ave(3,Iq)           + wb
            end if

            ! Metric terms (z parts: sphere only)
            kx = mt%ksiq_x(iqx, iqy, 1, ie);  ky = mt%ksiq_y(iqx, iqy, 1, ie)
            ex = mt%etaq_x(iqx, iqy, 1, ie);  ey = mt%etaq_y(iqx, iqy, 1, ie)
            kz = 0.0;  ez = 0.0;  zx = 0.0;  zy = 0.0;  zz = 0.0
            if (has_w) then
               kz = mt%ksiq_z(iqx, iqy, 1, ie);  ez = mt%etaq_z(iqx, iqy, 1, ie)
               zx = mt%zetaq_x(iqx, iqy, 1, ie)
               zy = mt%zetaq_y(iqx, iqy, 1, ie)
               zz = mt%zetaq_z(iqx, iqy, 1, ie)
            end if

            if (ape_l) then
               sc_x = sc_x + ape_force_btp(1, Iq)
               sc_y = sc_y + ape_force_btp(2, Iq)
               sc_z = sc_z + ape_force_btp(3, Iq)
            end if

            ! Coefficients of psi (S + zeta.F), dpsi/dxi (ksi.F), dpsi/deta (eta.F)
            btp%F_vol(Iq,1,1) = wq*(zx*udp + zy*vdp + zz*wdp)
            btp%F_vol(Iq,1,2) = wq*(kx*udp + ky*vdp + kz*wdp)
            btp%F_vol(Iq,1,3) = wq*(ex*udp + ey*vdp + ez*wdp)
            btp%F_vol(Iq,2,1) = wq*(sc_x + zx*(Hq+qu) + zy*quv + zz*quz)
            btp%F_vol(Iq,2,2) = wq*(kx*(Hq+qu) + ky*quv + kz*quz)
            btp%F_vol(Iq,2,3) = wq*(ex*(Hq+qu) + ey*quv + ez*quz)
            btp%F_vol(Iq,3,1) = wq*(sc_y + zx*qvu + zy*(Hq+qv) + zz*qvz)
            btp%F_vol(Iq,3,2) = wq*(kx*qvu + ky*(Hq+qv) + kz*qvz)
            btp%F_vol(Iq,3,3) = wq*(ex*qvu + ey*(Hq+qv) + ez*qvz)
            btp%F_vol(Iq,4,1) = wq*(sc_z + zx*qwu + zy*qwv + zz*(Hq+qw))
            btp%F_vol(Iq,4,2) = wq*(kx*qwu + ky*qwv + kz*(Hq+qw))
            btp%F_vol(Iq,4,3) = wq*(ex*qwu + ey*qwv + ez*(Hq+qw))

         end do
         end do
      end do
      !$acc end parallel loop

      ! Kernel B1: eta pass of the projection
      !$acc parallel loop async(1) gang vector collapse(3)                                   &
      !$acc   firstprivate(nelem_l, ngly_l, nqx_l, nqy_l, nqe_l, has_w)              &
      !$acc   private(Iq, k, iqy, py, dpy, a1, a2, a3, a4, b1, b2, b3, b4)
      do ie = 1, nelem_l
         do m = 1, ngly_l
            do iqx = 1, nqx_l
               a1 = 0.0;  a2 = 0.0;  a3 = 0.0;  a4 = 0.0
               b1 = 0.0;  b2 = 0.0;  b3 = 0.0;  b4 = 0.0
               !$acc loop seq
               do iqy = 1, nqy_l
                  Iq  = iqx + (iqy - 1)*nqx_l + (ie - 1)*nqe_l
                  py  = b%psiqy(m, iqy)
                  dpy = b%dpsiqy(m, iqy)
                  a1 = a1 + py*btp%F_vol(Iq,1,1) + dpy*btp%F_vol(Iq,1,3)
                  b1 = b1 + py*btp%F_vol(Iq,1,2)
                  a2 = a2 + py*btp%F_vol(Iq,2,1) + dpy*btp%F_vol(Iq,2,3)
                  b2 = b2 + py*btp%F_vol(Iq,2,2)
                  a3 = a3 + py*btp%F_vol(Iq,3,1) + dpy*btp%F_vol(Iq,3,3)
                  b3 = b3 + py*btp%F_vol(Iq,3,2)
                  if (has_w) then
                     a4 = a4 + py*btp%F_vol(Iq,4,1) + dpy*btp%F_vol(Iq,4,3)
                     b4 = b4 + py*btp%F_vol(Iq,4,2)
                  end if
               end do
               k = iqx + (m - 1)*nqx_l + (ie - 1)*nqx_l*ngly_l
               btp%qb_T(k,1) = a1;  btp%qb_T(k,2) = b1
               btp%qb_T(k,3) = a2;  btp%qb_T(k,4) = b2
               btp%qb_T(k,5) = a3;  btp%qb_T(k,6) = b3
               btp%qb_T(k,7) = a4;  btp%qb_T(k,8) = b4
            end do
         end do
      end do
      !$acc end parallel loop

      ! Kernel B2: xi pass
      !$acc parallel loop async(1) gang vector collapse(3)                                   &
      !$acc   firstprivate(nelem_l, nglx_l, nqx_l, ngly_l, nne_l, has_w, nvarb_l,        &
      !$acc                fused_l, a0_l, a1_l, a2_l, dtt_l, wst_l, q0_l, q2_l,         &
      !$acc                save0_l, save2_l)                                             &
      !$acc   private(I, k, k0, iqx, px, dpx, r1, r2, r3, r4, l, fi,                    &
      !$acc           qnew, nx, ny, nz, unl, iv)
      do ie = 1, nelem_l
         do m = 1, ngly_l
         do n = 1, nglx_l
            I  = n + (m - 1)*nglx_l + (ie - 1)*nne_l
            k0 = (m - 1)*nqx_l + (ie - 1)*nqx_l*ngly_l
            r1 = 0.0;  r2 = 0.0;  r3 = 0.0;  r4 = 0.0
            !$acc loop seq
            do iqx = 1, nqx_l
               k   = iqx + k0
               px  = b%psiqx(n, iqx)
               dpx = b%dpsiqx(n, iqx)
               r1 = r1 + px*btp%qb_T(k,1) + dpx*btp%qb_T(k,2)
               r2 = r2 + px*btp%qb_T(k,3) + dpx*btp%qb_T(k,4)
               r3 = r3 + px*btp%qb_T(k,5) + dpx*btp%qb_T(k,6)
               if (has_w) r4 = r4 + px*btp%qb_T(k,7) + dpx*btp%qb_T(k,8)
            end do

            ! Face terms (create_btp_fluxes_qdf_gpu): xi-faces, then eta-faces
            !$acc loop seq
            do l = gather_start(I), gather_start(I+1) - 1
               fi = gather_list(l)
               if (fi < 0) then
                  r1 = r1 - face_proj(1, -fi)
                  r2 = r2 - face_proj(2, -fi)
                  r3 = r3 - face_proj(3, -fi)
                  if (has_w) r4 = r4 - face_proj(4, -fi)
               else
                  r1 = r1 + face_proj(1, fi)
                  r2 = r2 + face_proj(2, fi)
                  r3 = r3 + face_proj(3, fi)
                  if (has_w) r4 = r4 + face_proj(4, fi)
               end if
            end do

            if (.not. fused_l) then
               rhs_btp(1, I) = r1
               rhs_btp(2, I) = r2
               rhs_btp(3, I) = r3
               if (has_w) rhs_btp(4, I) = r4
            else
               ! SSPRK update of the node, as in ti_barotropic_ssprk_mlswe (no viscosity,
               ! no eta_cor source, no uvb_ave_df: collocated solver only)

               ! Stage-start states: qb0 at stage 1, qb2 (after stage 2) at stage 3
               if (save0_l) then
                  !$acc loop seq
                  do iv = 1, nvarb_l
                     btp%qb0_df(iv,I) = qb_df(iv,I)
                  end do
               end if

               if (save2_l) then
                  !$acc loop seq
                  do iv = 1, nvarb_l
                     btp%qb2_df(iv,I) = qb_df(iv,I)
                  end do
               end if

               btp%ope2_ave_df(I) = btp%ope2_ave_df(I) + wst_l*(1.0 + qb_df(2,I)/init%pbprime_df(I))**2

               ! Momentum components u, v (, w)
               qnew = a1_l*qb_df(3,I)
               if (q0_l) qnew = a0_l*btp%qb0_df(3,I) + qnew
               if (q2_l) qnew = qnew + a2_l*btp%qb2_df(3,I)
               qb_df(3,I) = qnew + dtt_l * (mt%massinv(I) * r2)

               qnew = a1_l*qb_df(4,I)
               if (q0_l) qnew = a0_l*btp%qb0_df(4,I) + qnew
               if (q2_l) qnew = qnew + a2_l*btp%qb2_df(4,I)
               qb_df(4,I) = qnew + dtt_l * (mt%massinv(I) * r3)

               if (has_w) then
                  qnew = a1_l*qb_df(5,I)
                  if (q0_l) qnew = a0_l*btp%qb0_df(5,I) + qnew
                  if (q2_l) qnew = qnew + a2_l*btp%qb2_df(5,I)
                  qb_df(5,I) = qnew + dtt_l * (mt%massinv(I) * r4)
               end if

               ! Mass
               qnew = a1_l*qb_df(2,I)
               if (q0_l) qnew = a0_l*btp%qb0_df(2,I) + qnew
               if (q2_l) qnew = qnew + a2_l*btp%qb2_df(2,I)
               qb_df(2,I) = qnew + dtt_l * (mt%massinv(I) * r1)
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
         end do
      end do
      !$acc end parallel loop
      !$acc end data

   end subroutine create_rhs_btp_volume_qdf_qp_gpu

   subroutine create_rhs_btp_volume_qdf_qp(G, b, inp, init, btp, tsp, mt, rhs_btp, qb_df)
      !===========================================================================
      !  Barotropic volume term (CPU), over-integrated and sum-factorised
      !===========================================================================
      use mod_grid,      only: grid
      use mod_basis,     only: basis
      use mod_constants, only: gravity
      use mod_initial,   only: initial
      use mod_variables, only: btp_CS
      use mod_input,     only: input
      use mod_tensor,    only: tensor_CS
      ! use mod_initial_mlswe, only: check_btp_thickness   ! check off for now (host sync each substep)
      use mod_ape,       only: ape_on, ape_force_btp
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
      integer :: I, Iq, ie, n, m, kq, lq, neq, nvb
      real    :: e_x, e_y, e_z, n_x, n_y, n_z, c_x, c_y, c_z
      real    :: F(3,4), S(4)
      real :: V(inp%nvar_btp, b%nglx, b%ngly), T(inp%nvar_btp, b%nqx, b%ngly), Qd(inp%nvar_btp, b%nqx, b%nqy)   ! state: nodes, after x, quad points
      real :: Ge(4, b%nqx, b%nqy), Gn(4, b%nqx, b%nqy), Gc(4, b%nqx, b%nqy)   ! weighted xi, eta and node terms
      real :: Ae(4, b%nqx, b%ngly), An(4, b%nqx, b%ngly)                      ! after the y contraction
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
      ! call check_btp_thickness(b, G, inp, qb_df, 'create_rhs_btp_volume_qdf_qp')

      nvb = inp%nvar_btp
      neq = 3
      if (has_w) neq = 4

      do ie = 1, G%nelem

         ! Nodal values: pb, pb', velocity
         do m = 1, b%ngly
            do n = 1, b%nglx
               V(:, n, m) = qb_df(1:nvb, G%intma(n, m, 1, ie))
               V(3:nvb, n, m) = V(3:nvb, n, m) / V(1, n, m)
            end do
         end do

         ! Interpolate in x
         T = 0.0
         do m = 1, b%ngly
            do kq = 1, b%nqx
               do n = 1, b%nglx
                  T(:, kq, m) = T(:, kq, m) + b%psiqx(n, kq) * V(:, n, m)
               end do
            end do
         end do

         ! Interpolate in y
         Qd = 0.0
         do lq = 1, b%nqy
            do m = 1, b%ngly
               Qd(:, :, lq) = Qd(:, :, lq) + b%psiqy(m, lq) * T(:, :, m)
            end do
         end do

         ! Physics at the quadrature points
         do lq = 1, b%nqy
            do kq = 1, b%nqx
               Iq = G%intma_dg_quad(kq, lq, 1, ie)

               dp  = Qd(1, kq, lq)
               dpp = Qd(2, kq, lq)
               ub  = Qd(3, kq, lq)
               vb  = Qd(4, kq, lq)
               wb  = 0.0
               if (has_w) wb = Qd(5, kq, lq)
               udp = dp * ub;  vdp = dp * vb;  wdp = dp * wb

               ! Layer coefficients of this sub-cycle
               H_b     = btp%bcl_H(Iq)
               sum_up2 = btp%bcl_flux(1,1,Iq)
               sum_uv  = btp%bcl_flux(1,2,Iq)
               sum_vu  = btp%bcl_flux(2,1,Iq)
               sum_vp2 = btp%bcl_flux(2,2,Iq)
               pp_k    = btp%bcl_btp_flux(1,Iq)
               up_k    = btp%bcl_btp_flux(2,Iq)
               vp_k    = btp%bcl_btp_flux(3,Iq)
               pbq     = btp%pbq(Iq)

               sum_uw = 0.0;  sum_vw = 0.0;  sum_ww = 0.0;  wp_k = 0.0
               sum_wu = 0.0;  sum_wv = 0.0
               if (has_w) then
                  sum_uw = btp%bcl_flux(3,1,Iq)
                  sum_vw = btp%bcl_flux(3,2,Iq)
                  sum_wu = btp%bcl_flux(1,3,Iq)
                  sum_wv = btp%bcl_flux(2,3,Iq)
                  sum_ww = btp%bcl_flux(3,3,Iq)
                  wp_k   = btp%bcl_btp_flux(4,Iq)
               end if

               wq = tsp%wjac(Iq)

               ! Coriolis vector f r_hat ((0,0,f) on Cartesian)
               cfx = init%coriolis_3d_quad(1, Iq)
               cfy = init%coriolis_3d_quad(2, Iq)
               cfz = init%coriolis_3d_quad(3, Iq)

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

               ! Sources: Coriolis, wind, bottom stress, bottom slope
               sc_x = -(cfy*wdp - cfz*vdp)                                  &
                  + gravity * (init%tau_wind(1, Iq) - tb_u)                 &
                  - gravity * dp * init%grad_zbot_quad(1, Iq)
               sc_y = -(cfz*udp - cfx*wdp)                                  &
                  + gravity * (init%tau_wind(2, Iq) - tb_v)                 &
                  - gravity * dp * init%grad_zbot_quad(2, Iq)

               ope  = 1.0 + (dpp / pbq)
               ope2 = ope * ope
               Hq   = ope2 * H_b

               qu  = ub * udp + ope * sum_up2
               quv = vb * udp + ope * sum_uv
               qvu = ub * vdp + ope * sum_vu
               qv  = vb * vdp + ope * sum_vp2

               ! Time-average accumulators
               btp%H_ave(Iq)    = btp%H_ave(Iq)    + Hq
               btp%Qu_ave(1,Iq) = btp%Qu_ave(1,Iq) + qu
               btp%Qu_ave(2,Iq) = btp%Qu_ave(2,Iq) + quv
               btp%Qv_ave(1,Iq) = btp%Qv_ave(1,Iq) + qvu
               btp%Qv_ave(2,Iq) = btp%Qv_ave(2,Iq) + qv

               btp%tau_bot_ave(1,Iq)       = btp%tau_bot_ave(1,Iq)       + tb_u
               btp%tau_bot_ave(2,Iq)       = btp%tau_bot_ave(2,Iq)       + tb_v
               btp%ope_ave(Iq)             = btp%ope_ave(Iq)             + ope
               btp%ope2_ave(Iq)            = btp%ope2_ave(Iq)            + ope2
               btp%btp_mass_flux_ave(1,Iq) = btp%btp_mass_flux_ave(1,Iq) + udp
               btp%btp_mass_flux_ave(2,Iq) = btp%btp_mass_flux_ave(2,Iq) + vdp
               btp%uvb_ave(1,Iq)           = btp%uvb_ave(1,Iq)           + ub
               btp%uvb_ave(2,Iq)           = btp%uvb_ave(2,Iq)           + vb

               ! Sphere: z-momentum fluxes and sources
               sc_z = 0.0;  quz = 0.0;  qvz = 0.0;  qwu = 0.0;  qwv = 0.0;  qw = 0.0
               if (has_w) then
                  sc_z = -(cfx*vdp - cfy*udp)                                &
                       - gravity * tb_w                                        &
                       - gravity * dp * init%grad_zbot_quad(3, Iq)

                  quz = wb * udp + ope * sum_uw
                  qvz = wb * vdp + ope * sum_vw
                  qwu = ub * wdp + ope * sum_wu
                  qwv = vb * wdp + ope * sum_wv
                  qw  = wb * wdp + ope * sum_ww

                  btp%Qu_ave(3,Iq)            = btp%Qu_ave(3,Iq)            + quz
                  btp%Qv_ave(3,Iq)            = btp%Qv_ave(3,Iq)            + qvz
                  btp%Qw_ave(1,Iq)            = btp%Qw_ave(1,Iq)            + qwu
                  btp%Qw_ave(2,Iq)            = btp%Qw_ave(2,Iq)            + qwv
                  btp%Qw_ave(3,Iq)            = btp%Qw_ave(3,Iq)            + qw
                  btp%tau_bot_ave(3,Iq)       = btp%tau_bot_ave(3,Iq)       + tb_w
                  btp%btp_mass_flux_ave(3,Iq) = btp%btp_mass_flux_ave(3,Iq) + wdp
                  btp%uvb_ave(3,Iq)           = btp%uvb_ave(3,Iq)           + wb
               end if

               if (ape_l) then
                  sc_x = sc_x + ape_force_btp(1, Iq)
                  sc_y = sc_y + ape_force_btp(2, Iq)
                  sc_z = sc_z + ape_force_btp(3, Iq)
               end if

               ! Weighted xi, eta and node terms for the projection
               wq  = mt%jacq(kq, lq, 1, ie)
               e_x = mt%ksiq_x(kq,lq,1,ie);  e_y = mt%ksiq_y(kq,lq,1,ie);  e_z = mt%ksiq_z(kq,lq,1,ie)
               n_x = mt%etaq_x(kq,lq,1,ie);  n_y = mt%etaq_y(kq,lq,1,ie);  n_z = mt%etaq_z(kq,lq,1,ie)

               ! Fluxes F(direction, equation) and sources S(equation): mass, u, v, w
               F(1,1) = udp;       F(2,1) = vdp;       F(3,1) = wdp
               F(1,2) = Hq + qu;   F(2,2) = quv;       F(3,2) = quz
               F(1,3) = qvu;       F(2,3) = Hq + qv;   F(3,3) = qvz
               F(1,4) = qwu;       F(2,4) = qwv;       F(3,4) = Hq + qw

               S(1) = 0.0;  S(2) = sc_x;  S(3) = sc_y;  S(4) = sc_z

               if (has_w) then
                  c_x = mt%zetaq_x(kq,lq,1,ie);  c_y = mt%zetaq_y(kq,lq,1,ie);  c_z = mt%zetaq_z(kq,lq,1,ie)
                  Ge(1:neq,kq,lq) = wq * (e_x*F(1,1:neq) + e_y*F(2,1:neq) + e_z*F(3,1:neq))
                  Gn(1:neq,kq,lq) = wq * (n_x*F(1,1:neq) + n_y*F(2,1:neq) + n_z*F(3,1:neq))
                  Gc(1:neq,kq,lq) = wq * (c_x*F(1,1:neq) + c_y*F(2,1:neq) + c_z*F(3,1:neq) + S(1:neq))
               else
                  Ge(1:neq,kq,lq) = wq * (e_x*F(1,1:neq) + e_y*F(2,1:neq))
                  Gn(1:neq,kq,lq) = wq * (n_x*F(1,1:neq) + n_y*F(2,1:neq))
                  Gc(1:neq,kq,lq) = wq * S(1:neq)
               end if

            end do
         end do

         ! Projection onto the test functions: contract over y
         Ae = 0.0
         An = 0.0
         do lq = 1, b%nqy
            do m = 1, b%ngly
               Ae(1:neq, :, m) = Ae(1:neq, :, m) + b%psiqy(m, lq) * Ge(1:neq, :, lq)
               An(1:neq, :, m) = An(1:neq, :, m) + b%dpsiqy(m, lq) * Gn(1:neq, :, lq) &
                                                 + b%psiqy(m, lq)  * Gc(1:neq, :, lq)
            end do
         end do

         ! Contract over x
         do m = 1, b%ngly
            do n = 1, b%nglx
               I = G%intma(n, m, 1, ie)
               do kq = 1, b%nqx
                  rhs_btp(1:neq, I) = rhs_btp(1:neq, I) + b%dpsiqx(n, kq) * Ae(1:neq, kq, m) &
                                                        + b%psiqx(n, kq)  * An(1:neq, kq, m)
               end do
            end do
         end do
      end do

   end subroutine create_rhs_btp_volume_qdf_qp

   subroutine btp_gpu_free()
      !===========================================================================
      !  Frees the GPU-path work arrays sized by the mesh (before a mesh adapt)
      !===========================================================================
      implicit none

      if (allocated(u_nod)) then
         !$acc exit data delete(u_nod)
         deallocate(u_nod)
      end if
      if (allocated(face_bcl)) then
         !$acc exit data delete(face_bcl)
         deallocate(face_bcl)
      end if
      if (allocated(gather_list)) then
         !$acc exit data delete(gather_start, gather_list, face_proj)
         deallocate(gather_start, gather_list, face_proj)
      end if

   end subroutine btp_gpu_free

   subroutine btp_face_gather_setup(G, b, mf)
      !===========================================================================
      !  Node list of the barotropic face terms, once per mesh: xi-faces then eta-faces,
      !  MPI faces added by btp_create_postcommunicator.
      !===========================================================================
      use mod_basis, only: basis
      use mod_grid,  only: grid
      use mod_face,  only: face_CS

      implicit none

      type(grid),    intent(in) :: G
      type(basis),   intent(in) :: b
      type(face_CS), intent(in) :: mf

      integer, dimension(:), allocatable :: nfill
      integer :: iface, n, I, s, slot, lface, ipass, j

      allocate(gather_start(G%npoin+1), gather_list(2*b%ngl*G%nface), face_proj(4, 2*b%ngl*G%nface))
      allocate(nfill(G%npoin))
      gather_start = 0
      gather_list  = 0
      face_proj    = 0.0

      ! pass 1 counts the entries of each node, pass 2 fills them
      do ipass = 1, 2
         nfill = 0
         do slot = 1, 2
            do iface = 1, G%nface

               if (G%face_type(iface) == 2) cycle

               do s = 1, 2
                  if (s == 2 .and. G%face(8, iface) <= 0) cycle
                  lface = G%face(4+s, iface)
                  if ((lface == 5 .or. lface == 6) .neqv. (slot == 1)) cycle
                  do n = 1, b%ngl
                     I = mf%face_I(n, s, iface)
                     nfill(I) = nfill(I) + 1
                     if (ipass == 2) then
                        j = n + b%ngl*(iface - 1)
                        if (s == 1) then
                           j = -j
                        else if (mf%face_half(iface) > 0) then
                           j = j + b%ngl*G%nface
                        end if
                        gather_list(gather_start(I) + nfill(I) - 1) = j
                     end if
                  end do
               end do

            end do
         end do
         if (ipass == 1) then
            gather_start(1) = 1
            do I = 1, G%npoin
               gather_start(I+1) = gather_start(I) + nfill(I)
            end do
         end if
      end do
      deallocate(nfill)

      !$acc enter data copyin(gather_start, gather_list, face_proj)

   end subroutine btp_face_gather_setup

   subroutine btp_face_bcl_traces_gpu(G, b, inp, mf, init, qprime_df)
      !===========================================================================
      !  Baroclinic traces at the face quad points for the barotropic face kernel:
      !  layer p, u, v, w on both sides (dry floor, wall conditions) and H_bcl of each
      !  side. qprime_df is fixed over the sub-steps, so this runs once per call of the
      !  sub-step driver, with the arithmetic of the face kernel it replaces.
      !===========================================================================
      use mod_basis,     only: basis
      use mod_grid,      only: grid
      use mod_face,      only: face_CS
      use mod_initial,   only: initial
      use mod_constants, only: gravity
      use mod_input,     only: input

      implicit none

      type(grid),    intent(in) :: G
      type(basis),   intent(in) :: b
      type(input),   intent(in) :: inp
      type(face_CS), intent(in) :: mf
      type(initial), intent(in) :: init

      real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(in) :: qprime_df

      integer :: iface, iquad, ifq, el, er, I, n, k, cl, cr
      integer :: ih   ! half of the coarse face (hanging faces), 0 otherwise
      integer :: ngl_f, nq_f, nlayers_f, nface_f
      real    :: hi, nxl, nyl, nzl, un, dry_cutoff_f
      real    :: pkl, pkr, ukl, ukr, vkl, vkr, wkl, wkr
      real    :: H_bcl_ql, H_bcl_qr, pprime_lk, pprime_rk, pprime_lk1, pprime_rk1
      logical :: has_w

      ngl_f        = b%ngl
      nq_f         = b%nq
      nlayers_f    = inp%nlayers
      nface_f      = G%nface
      dry_cutoff_f = inp%dry_cutoff
      has_w        = (inp%nvar_btp == 5) ! sphere: w carried

      if (.not. allocated(face_bcl)) then
         allocate(face_bcl(nface_f*nq_f, 8*nlayers_f + 2))
         !$acc enter data create(face_bcl)
      end if

      !$acc parallel loop async(1) gang vector                                               &
      !$acc   present(qprime_df, G%face, G%face_type, mf%normal_vector_q, mf%face_I,     &
      !$acc           b%psiq, mf%face_half, mf%psiq_face, init%alpha_mlswe, face_bcl)     &
      !$acc   private(iface, iquad, el, er, ih, I, n, k, cl, cr, hi, nxl, nyl, nzl, un,   &
      !$acc           pkl, pkr, ukl, ukr, vkl, vkr, wkl, wkr,                             &
      !$acc           H_bcl_ql, H_bcl_qr, pprime_lk, pprime_rk, pprime_lk1, pprime_rk1)    &
      !$acc   firstprivate(has_w, nlayers_f, ngl_f, nq_f, dry_cutoff_f)
      do ifq = 1, nface_f*nq_f

         iface = (ifq - 1)/nq_f + 1
         iquad = ifq - (iface - 1)*nq_f

         if (G%face_type(iface) == 2) cycle

         el = G%face(7, iface)
         er = G%face(8, iface)
         ih = mf%face_half(iface)   ! 0, or the half of the coarse (left) face

         nxl = mf%normal_vector_q(1, iquad, 1, iface)
         nyl = mf%normal_vector_q(2, iquad, 1, iface)
         nzl = mf%normal_vector_q(3, iquad, 1, iface)

         H_bcl_ql  = 0.0
         H_bcl_qr  = 0.0
         pprime_lk = 0.0
         pprime_rk = 0.0

         !$acc loop seq
         do k = 1, nlayers_f

            pkl = 0.0
            ukl = 0.0
            vkl = 0.0
            wkl = 0.0
            !$acc loop seq
            do n = 1, ngl_f
               hi  = mf%psiq_face(n, iquad, ih)
               I   = mf%face_I(n,1,iface)
               pkl = pkl + hi * qprime_df(1, I, k)
               ukl = ukl + hi * qprime_df(2, I, k)
               vkl = vkl + hi * qprime_df(3, I, k)
               if (has_w) wkl = wkl + hi * qprime_df(4, I, k)
            end do

            if (er > 0) then
               pkr = 0.0
               ukr = 0.0
               vkr = 0.0
               wkr = 0.0
               !$acc loop seq
               do n = 1, ngl_f
                  hi  = b%psiq(n, iquad)
                  I   = mf%face_I(n,2,iface)
                  pkr = pkr + hi * qprime_df(1, I, k)
                  ukr = ukr + hi * qprime_df(2, I, k)
                  vkr = vkr + hi * qprime_df(3, I, k)
                  if (has_w) wkr = wkr + hi * qprime_df(4, I, k)
               end do
            else
               pkr = pkl
               if (er == -4) then
                  un  = nxl * ukl + nyl * vkl + nzl * wkl
                  ukr = ukl - 2.0 * un * nxl
                  vkr = vkl - 2.0 * un * nyl
                  if (has_w) wkr = wkl - 2.0 * un * nzl
               else if (er == -2) then
                  ukr = -ukl
                  vkr = -vkl
                  if (has_w) wkr = -wkl
               else
                  ukr = ukl
                  vkr = vkl
                  wkr = wkl
               end if
            end if

            ! Dry layer: floor thickness, zero velocity
            if (pkl < (gravity/init%alpha_mlswe(k)) * dry_cutoff_f) then
               pkl = (gravity/init%alpha_mlswe(k)) * dry_cutoff_f
               ukl = 0.0
               vkl = 0.0
               wkl = 0.0
            end if
            if (pkr < (gravity/init%alpha_mlswe(k)) * dry_cutoff_f) then
               pkr = (gravity/init%alpha_mlswe(k)) * dry_cutoff_f
               ukr = 0.0
               vkr = 0.0
               wkr = 0.0
            end if

            cl = 4*(k - 1)
            cr = 4*(k - 1) + 4*nlayers_f
            face_bcl(ifq, cl + 1) = pkl
            face_bcl(ifq, cr + 1) = pkr
            face_bcl(ifq, cl + 2) = ukl
            face_bcl(ifq, cr + 2) = ukr
            face_bcl(ifq, cl + 3) = vkl
            face_bcl(ifq, cr + 3) = vkr
            face_bcl(ifq, cl + 4) = wkl
            face_bcl(ifq, cr + 4) = wkr

            pprime_lk1 = pprime_lk + pkl
            pprime_rk1 = pprime_rk + pkr
            H_bcl_ql   = H_bcl_ql  + 0.5*init%alpha_mlswe(k) * (pprime_lk1 + pprime_lk) * pkl
            H_bcl_qr   = H_bcl_qr  + 0.5*init%alpha_mlswe(k) * (pprime_rk1 + pprime_rk) * pkr
            pprime_lk  = pprime_lk1
            pprime_rk  = pprime_rk1

         end do  ! k

         face_bcl(ifq, 8*nlayers_f + 1) = H_bcl_ql
         face_bcl(ifq, 8*nlayers_f + 2) = H_bcl_qr

      end do  ! ifq
      !$acc end parallel loop

   end subroutine btp_face_bcl_traces_gpu

   subroutine create_btp_fluxes_qdf_gpu(G, b, inp, mf, init, btp, qb, u_nod, qprime_df)
      !===========================================================================
      !  Barotropic face term (GPU): 1. flux per (face, quad point) into flux_face_q;
      !  2. projection per (face, face node) into face_proj, added to the nodes by the
      !  volume kernel B2 (no atomics)
      !===========================================================================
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

      real, dimension(inp%nvar_btp,G%npoin),               intent(in)    :: qb
      real, dimension(inp%nvar_btp-2,G%npoin),             intent(in)    :: u_nod
      real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers),   intent(in)    :: qprime_df

      integer :: iface, iquad, ifq, ifn, el, er, I, n, k
      integer :: ih   ! half of the coarse face (hanging faces), 0 otherwise
      real    :: wq, hi, nxl, nyl, nzl, un
      real    :: pbl, pbr, clam, one_eta, one_eta2, half_clam, quarter_clam
      real    :: pU_L, pU_R, half_clam_dqb2, pbpert_edge
      real    :: qbl1, qbl2, qbl3, qbl4, qbl5, qbr1, qbr2, qbr3, qbr4, qbr5
      real    :: c_minus, c_plus
      real    :: ul, ur, vl, vr, wl, wr, opl, opr
      real    :: H_bcl_ql, H_bcl_qr, H_bcl_q, oe2_Hql, oe2_Hqr
      real    :: Qu_ql1, Qu_ql2, Qu_ql3, Qu_qr1, Qu_qr2, Qu_qr3
      real    :: Qv_ql1, Qv_ql2, Qv_ql3, Qv_qr1, Qv_qr2, Qv_qr3
      real    :: Qw_ql1, Qw_ql2, Qw_ql3, Qw_qr1, Qw_qr2, Qw_qr3
      real    :: flux_edge_x, flux_edge_y, flux_edge_z, flux_pb, flux_u, flux_v, flux_w
      real    :: pprime_lk, pprime_rk, pprime_lk1, pprime_rk1
      real    :: pkl, pkr, ukl, ukr, vkl, vkr, wkl, wkr
      real    :: ope_ppl_k, ope_ppr_k, uv_cross_l, uv_cross_r
      real    :: wq_flux_pb, wq_flux_u, wq_flux_v, wq_flux_w
      real    :: s_pb, s_u, s_v, s_w
      logical :: has_w

      integer :: ngl_f, nq_f, nlayers_f, nface_f   ! scalar copies
      integer :: cl, cr
      real    :: dry_cutoff_f
      ngl_f     = b%ngl
      nq_f      = b%nq
      nlayers_f = inp%nlayers
      nface_f   = G%nface
      dry_cutoff_f = inp%dry_cutoff
      has_w     = (inp%nvar_btp == 5) ! sphere: w carried

      !$acc data present(btp, qb, u_nod, qprime_df, face_proj,                     &
      !$acc               G%face, G%face_type, G%intma,                             &
      !$acc               mf%imapl, mf%imapr, mf%normal_vector_q, mf%jac_faceq,   &
      !$acc               b%psiq, mf%face_half, mf%psiq_face,                       &
      !$acc               init%pbprime_df, init%alpha_mlswe,                        &
      !$acc               btp%H_face_ave, btp%ope_face_ave, btp%ope2_face_ave,     &
      !$acc               btp%btp_mass_flux_face_ave,                               &
      !$acc               btp%Qu_face_ave, btp%Qv_face_ave, btp%Qw_face_ave,       &
      !$acc               btp%one_plus_eta_edge_2_ave,                              &
      !$acc               btp%uvb_face_ave, btp%flux_face_q, mf%face_I, face_bcl)

      !$acc parallel loop async(1) gang vector                                               &
      !$acc   private(iface, iquad, el, er, ih, I, n, k,                          &
      !$acc           qbl1, qbl2, qbl3, qbl4, qbl5, qbr1, qbr2, qbr3, qbr4, qbr5,  &
      !$acc           pbl, pbr,                                                    &
      !$acc           nxl, nyl, nzl, wq, hi, un,                                   &
      !$acc           clam, one_eta, one_eta2, half_clam, quarter_clam,            &
      !$acc           pU_L, pU_R, half_clam_dqb2, pbpert_edge,                    &
      !$acc           c_minus, c_plus, ul, ur, vl, vr, wl, wr, opl, opr,          &
      !$acc           H_bcl_ql, H_bcl_qr, H_bcl_q, oe2_Hql, oe2_Hqr,             &
      !$acc           Qu_ql1, Qu_ql2, Qu_ql3, Qu_qr1, Qu_qr2, Qu_qr3,            &
      !$acc           Qv_ql1, Qv_ql2, Qv_ql3, Qv_qr1, Qv_qr2, Qv_qr3,            &
      !$acc           Qw_ql1, Qw_ql2, Qw_ql3, Qw_qr1, Qw_qr2, Qw_qr3,            &
      !$acc           flux_edge_x, flux_edge_y, flux_edge_z, flux_pb, flux_u, flux_v, flux_w, &
      !$acc           pprime_lk, pprime_rk, pprime_lk1, pprime_rk1,               &
      !$acc           pkl, pkr, ukl, ukr, vkl, vkr, wkl, wkr,                     &
      !$acc           ope_ppl_k, ope_ppr_k, uv_cross_l, uv_cross_r,               &
      !$acc           wq_flux_pb, wq_flux_u, wq_flux_v, wq_flux_w, cl, cr)      &
      !$acc   firstprivate(has_w, nlayers_f)
      do ifq = 1, nface_f*nq_f

         iface = (ifq - 1)/nq_f + 1
         iquad = ifq - (iface - 1)*nq_f

         if (G%face_type(iface) == 2) cycle

         el = G%face(7, iface)
         er = G%face(8, iface)
         ih = mf%face_half(iface)   ! 0, or the half of the coarse (left) face

            nxl = mf%normal_vector_q(1, iquad, 1, iface)
            nyl = mf%normal_vector_q(2, iquad, 1, iface)
            nzl = mf%normal_vector_q(3, iquad, 1, iface)

            ! Left state
            qbl1 = 0.0;  qbl2 = 0.0;  qbl3 = 0.0;  qbl4 = 0.0;  qbl5 = 0.0
            pbl = 0.0
            !$acc loop seq
            do n = 1, ngl_f
               hi = mf%psiq_face(n, iquad, ih)
               I  = mf%face_I(n,1,iface)
               qbl1 = qbl1 + hi * qb(1,I)
               qbl2 = qbl2 + hi * qb(2,I)
               qbl3 = qbl3 + hi * u_nod(1,I)
               qbl4 = qbl4 + hi * u_nod(2,I)
               if (has_w) qbl5 = qbl5 + hi * u_nod(3,I)
               pbl    = pbl    + hi * init%pbprime_df(I)
            end do

            qbl3 = qbl1 * qbl3;  qbl4 = qbl1 * qbl4;  qbl5 = qbl1 * qbl5

            ! Right state or boundary condition
            if (er > 0) then
               qbr1 = 0.0;  qbr2 = 0.0;  qbr3 = 0.0;  qbr4 = 0.0;  qbr5 = 0.0
               pbr = 0.0
               !$acc loop seq
               do n = 1, ngl_f
                  hi = b%psiq(n, iquad)
                  I  = mf%face_I(n,2,iface)
                  qbr1 = qbr1 + hi * qb(1,I)
                  qbr2 = qbr2 + hi * qb(2,I)
                  qbr3 = qbr3 + hi * u_nod(1,I)
                  qbr4 = qbr4 + hi * u_nod(2,I)
                  if (has_w) qbr5 = qbr5 + hi * u_nod(3,I)
                  pbr    = pbr    + hi * init%pbprime_df(I)
               end do
               qbr3 = qbr1 * qbr3;  qbr4 = qbr1 * qbr4;  qbr5 = qbr1 * qbr5
            else
               qbr1 = qbl1;  qbr2 = qbl2
               qbr3 = qbl3;  qbr4 = qbl4;  qbr5 = qbl5
               pbr = pbl
               if (er == -4) then          ! slip wall
                  un     = nxl*qbl3 + nyl*qbl4 + nzl*qbl5
                  qbr3 = qbl3 - 2.0*un*nxl
                  qbr4 = qbl4 - 2.0*un*nyl
                  if (has_w) qbr5 = qbl5 - 2.0*un*nzl
               else if (er == -2) then     ! no-slip wall
                  qbr3 = -qbl3;  qbr4 = -qbl4
                  if (has_w) qbr5 = -qbl5
               end if
            end if

            ! Wave speeds
            pU_L = nxl*qbl3 + nyl*qbl4 + nzl*qbl5
            pU_R = -(nxl*qbr3 + nyl*qbr4 + nzl*qbr5)

            c_minus      = sqrt(init%alpha_mlswe(nlayers_f) * pbr)
            c_plus       = sqrt(init%alpha_mlswe(nlayers_f) * pbl)
            clam         = max(c_minus, c_plus)
            half_clam    = 0.5  * clam
            quarter_clam = 0.25 * clam

            pbpert_edge = 0.5*(qbl2 + qbr2) + (0.5/clam)*(pU_L + pU_R)
            one_eta     = 1.0 + pbpert_edge / pbl
            one_eta2    = one_eta * one_eta

            ul = qbl3 / qbl1;  ur = qbr3 / qbr1
            vl = qbl4 / qbl1;  vr = qbr4 / qbr1
            wl = 0.0;  wr = 0.0
            if (has_w) then
               wl = qbl5 / qbl1;  wr = qbr5 / qbr1
            end if

            ! Initialise flux tensors from barotropic state
            Qu_ql1 = ul * qbl3;  Qu_ql2 = vl * qbl3;  Qu_ql3 = 0.0
            Qu_qr1 = ur * qbr3;  Qu_qr2 = vr * qbr3;  Qu_qr3 = 0.0
            Qv_ql1 = ul * qbl4;  Qv_ql2 = vl * qbl4;  Qv_ql3 = 0.0
            Qv_qr1 = ur * qbr4;  Qv_qr2 = vr * qbr4;  Qv_qr3 = 0.0
            Qw_ql1 = 0.0;  Qw_ql2 = 0.0;  Qw_ql3 = 0.0
            Qw_qr1 = 0.0;  Qw_qr2 = 0.0;  Qw_qr3 = 0.0
            if (has_w) then
               Qu_ql3 = wl * qbl3;  Qu_qr3 = wr * qbr3
               Qv_ql3 = wl * qbl4;  Qv_qr3 = wr * qbr4
               Qw_ql1 = ul * qbl5;  Qw_ql2 = vl * qbl5;  Qw_ql3 = wl * qbl5
               Qw_qr1 = ur * qbr5;  Qw_qr2 = vr * qbr5;  Qw_qr3 = wr * qbr5
            end if

            ! Layer contributions: traces of this stage (btp_face_bcl_traces_gpu)
            H_bcl_ql = face_bcl(ifq, 8*nlayers_f + 1)
            H_bcl_qr = face_bcl(ifq, 8*nlayers_f + 2)

            !$acc loop seq
            do k = 1, nlayers_f

               cl  = 4*(k - 1)
               cr  = 4*(k - 1) + 4*nlayers_f
               pkl = face_bcl(ifq, cl + 1)
               pkr = face_bcl(ifq, cr + 1)
               ukl = face_bcl(ifq, cl + 2)
               ukr = face_bcl(ifq, cr + 2)
               vkl = face_bcl(ifq, cl + 3)
               vkr = face_bcl(ifq, cr + 3)
               wkl = 0.0
               wkr = 0.0
               if (has_w) then
                  wkl = face_bcl(ifq, cl + 4)
                  wkr = face_bcl(ifq, cr + 4)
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

            end do  ! k

            H_bcl_q = 0.5 * (H_bcl_ql + H_bcl_qr)

            half_clam_dqb2 = half_clam * (qbl2 - qbr2)
            flux_edge_x = 0.5*(qbl3 + qbr3) + nxl * half_clam_dqb2
            flux_edge_y = 0.5*(qbl4 + qbr4) + nyl * half_clam_dqb2
            flux_edge_z = 0.0
            if (has_w) flux_edge_z = 0.5*(qbl5 + qbr5) + nzl * half_clam_dqb2
            flux_pb     = nxl*flux_edge_x + nyl*flux_edge_y + nzl*flux_edge_z

            H_bcl_q = one_eta2 * H_bcl_q

            ! Time-average accumulators
            btp%btp_mass_flux_face_ave(1,iquad,iface) = btp%btp_mass_flux_face_ave(1,iquad,iface) + flux_edge_x
            btp%btp_mass_flux_face_ave(2,iquad,iface) = btp%btp_mass_flux_face_ave(2,iquad,iface) + flux_edge_y
            btp%H_face_ave(iquad,iface)    = btp%H_face_ave(iquad,iface)    + H_bcl_q
            btp%Qu_face_ave(1,iquad,iface) = btp%Qu_face_ave(1,iquad,iface) + 0.5*(Qu_ql1 + Qu_qr1)
            btp%Qu_face_ave(2,iquad,iface) = btp%Qu_face_ave(2,iquad,iface) + 0.5*(Qu_ql2 + Qu_qr2)
            btp%Qv_face_ave(1,iquad,iface) = btp%Qv_face_ave(1,iquad,iface) + 0.5*(Qv_ql1 + Qv_qr1)
            btp%Qv_face_ave(2,iquad,iface) = btp%Qv_face_ave(2,iquad,iface) + 0.5*(Qv_ql2 + Qv_qr2)

            opl = 1.0 + qbl2/pbl
            opr = 1.0 + qbr2/pbr
            btp%ope_face_ave(1,iquad,iface)  = btp%ope_face_ave(1,iquad,iface)  + opl
            btp%ope_face_ave(2,iquad,iface)  = btp%ope_face_ave(2,iquad,iface)  + opr
            btp%ope2_face_ave(1,iquad,iface) = btp%ope2_face_ave(1,iquad,iface) + opl*opl
            btp%ope2_face_ave(2,iquad,iface) = btp%ope2_face_ave(2,iquad,iface) + opr*opr
            btp%one_plus_eta_edge_2_ave(iquad,iface) = btp%one_plus_eta_edge_2_ave(iquad,iface) + one_eta2
            btp%uvb_face_ave(1,1,iquad,iface) = btp%uvb_face_ave(1,1,iquad,iface) + ul
            btp%uvb_face_ave(1,2,iquad,iface) = btp%uvb_face_ave(1,2,iquad,iface) + ur
            btp%uvb_face_ave(2,1,iquad,iface) = btp%uvb_face_ave(2,1,iquad,iface) + vl
            btp%uvb_face_ave(2,2,iquad,iface) = btp%uvb_face_ave(2,2,iquad,iface) + vr

            if (has_w) then
               btp%btp_mass_flux_face_ave(3,iquad,iface) = btp%btp_mass_flux_face_ave(3,iquad,iface) + flux_edge_z
               btp%Qu_face_ave(3,iquad,iface) = btp%Qu_face_ave(3,iquad,iface) + 0.5*(Qu_ql3 + Qu_qr3)
               btp%Qv_face_ave(3,iquad,iface) = btp%Qv_face_ave(3,iquad,iface) + 0.5*(Qv_ql3 + Qv_qr3)
               btp%Qw_face_ave(1,iquad,iface) = btp%Qw_face_ave(1,iquad,iface) + 0.5*(Qw_ql1 + Qw_qr1)
               btp%Qw_face_ave(2,iquad,iface) = btp%Qw_face_ave(2,iquad,iface) + 0.5*(Qw_ql2 + Qw_qr2)
               btp%Qw_face_ave(3,iquad,iface) = btp%Qw_face_ave(3,iquad,iface) + 0.5*(Qw_ql3 + Qw_qr3)
               btp%uvb_face_ave(3,1,iquad,iface) = btp%uvb_face_ave(3,1,iquad,iface) + wl
               btp%uvb_face_ave(3,2,iquad,iface) = btp%uvb_face_ave(3,2,iquad,iface) + wr
            end if

            ! Momentum fluxes
            oe2_Hql = one_eta2 * H_bcl_ql
            oe2_Hqr = one_eta2 * H_bcl_qr

            Qu_ql1 = Qu_ql1 + oe2_Hql
            Qu_qr1 = Qu_qr1 + oe2_Hqr
            Qv_ql2 = Qv_ql2 + oe2_Hql
            Qv_qr2 = Qv_qr2 + oe2_Hqr
            if (has_w) then
               Qw_ql3 = Qw_ql3 + oe2_Hql
               Qw_qr3 = Qw_qr3 + oe2_Hqr
            end if

            flux_u = 0.5 * (nxl*(Qu_ql1 + Qu_qr1) + nyl*(Qu_ql2 + Qu_qr2) + nzl*(Qu_ql3 + Qu_qr3)) &
               - quarter_clam * (qbr3 - qbl3)
            flux_v = 0.5 * (nxl*(Qv_ql1 + Qv_qr1) + nyl*(Qv_ql2 + Qv_qr2) + nzl*(Qv_ql3 + Qv_qr3)) &
               - quarter_clam * (qbr4 - qbl4)
            flux_w = 0.0
            if (has_w) flux_w = 0.5 * (nxl*(Qw_ql1 + Qw_qr1) + nyl*(Qw_ql2 + Qw_qr2) + nzl*(Qw_ql3 + Qw_qr3)) &
               - quarter_clam * (qbr5 - qbl5)

            wq         = mf%jac_faceq(iquad, 1, iface)
            wq_flux_pb = wq * flux_pb
            wq_flux_u  = wq * flux_u
            wq_flux_v  = wq * flux_v
            wq_flux_w  = wq * flux_w

            btp%flux_face_q(ifq,1) = wq_flux_pb
            btp%flux_face_q(ifq,2) = wq_flux_u
            btp%flux_face_q(ifq,3) = wq_flux_v
            btp%flux_face_q(ifq,4) = wq_flux_w

      end do  ! ifq
      !$acc end parallel loop

      ! Projection onto the face nodes, stored per (face node, face): left side, and the
      ! right side of a hanging face (fine side, full basis) in the second block
      !$acc parallel loop async(1) gang vector                                               &
      !$acc   private(iface, n, iquad, ifq, ih, hi, s_pb, s_u, s_v, s_w)            &
      !$acc   firstprivate(has_w)
      do ifn = 1, nface_f*ngl_f

         iface = (ifn - 1)/ngl_f + 1
         n     = ifn - (iface - 1)*ngl_f

         if (G%face_type(iface) == 2) cycle

         ih = mf%face_half(iface)

         s_pb = 0.0;  s_u = 0.0;  s_v = 0.0;  s_w = 0.0
         !$acc loop seq
         do iquad = 1, nq_f
            ifq  = iquad + (iface - 1)*nq_f
            hi   = mf%psiq_face(n, iquad, ih)
            s_pb = s_pb + hi * btp%flux_face_q(ifq,1)
            s_u  = s_u  + hi * btp%flux_face_q(ifq,2)
            s_v  = s_v  + hi * btp%flux_face_q(ifq,3)
            if (has_w) s_w = s_w + hi * btp%flux_face_q(ifq,4)
         end do

         face_proj(1, ifn) = s_pb
         face_proj(2, ifn) = s_u
         face_proj(3, ifn) = s_v
         face_proj(4, ifn) = s_w

         if (ih > 0) then
            s_pb = 0.0;  s_u = 0.0;  s_v = 0.0;  s_w = 0.0
            !$acc loop seq
            do iquad = 1, nq_f
               ifq  = iquad + (iface - 1)*nq_f
               hi   = b%psiq(n, iquad)
               s_pb = s_pb + hi * btp%flux_face_q(ifq,1)
               s_u  = s_u  + hi * btp%flux_face_q(ifq,2)
               s_v  = s_v  + hi * btp%flux_face_q(ifq,3)
               if (has_w) s_w = s_w + hi * btp%flux_face_q(ifq,4)
            end do

            face_proj(1, nface_f*ngl_f + ifn) = s_pb
            face_proj(2, nface_f*ngl_f + ifn) = s_u
            face_proj(3, nface_f*ngl_f + ifn) = s_v
            face_proj(4, nface_f*ngl_f + ifn) = s_w
         end if

      end do  ! ifn
      !$acc end parallel loop
      !$acc end data

   end subroutine create_btp_fluxes_qdf_gpu

   subroutine create_btp_fluxes_qdf(G, b, inp, mf, init, btp, rhs_btp, qb, qprime_df)
      !===========================================================================
      !  Barotropic face term (CPU), one face at a time
      !===========================================================================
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

      integer :: iface, iquad, el, er, il, jl, kl, ir, jr, kr, I, n, k
      real    :: wq, hi, hp, nxl, nyl, nzl, un
      real    :: pbl, pbr, clam, one_eta, one_eta2, half_clam, quarter_clam
      real    :: pU_L, pU_R, half_clam_dqb2, pbpert_edge
      real    :: qbl(5), qbr(5)
      real    :: c_minus, c_plus
      real    :: ul, ur, vl, vr, wl, wr, opl, opr
      real    :: H_bcl_ql, H_bcl_qr, H_bcl_q, oe2_Hql, oe2_Hqr
      real    :: Qu_ql1, Qu_ql2, Qu_ql3, Qu_qr1, Qu_qr2, Qu_qr3
      real    :: Qv_ql1, Qv_ql2, Qv_ql3, Qv_qr1, Qv_qr2, Qv_qr3
      real    :: Qw_ql1, Qw_ql2, Qw_ql3, Qw_qr1, Qw_qr2, Qw_qr3
      real    :: flux_edge_x, flux_edge_y, flux_edge_z, flux_pb, flux_u, flux_v, flux_w
      real    :: pprime_lk, pprime_rk, pprime_lk1, pprime_rk1
      real    :: pkl, pkr, ukl, ukr, vkl, vkr, wkl, wkr
      real    :: ope_ppl_k, ope_ppr_k, uv_cross_l, uv_cross_r
      real    :: wq_flux_pb, wq_flux_u, wq_flux_v, wq_flux_w
      real,    dimension(b%ngl) :: hi_c, hr_c
      integer, dimension(b%ngl) :: I_l, I_r
      integer :: ih
      logical :: has_w

      integer :: ngl_f, nq_f, nlayers_f, nface_f   ! scalar copies
      ngl_f     = b%ngl
      nq_f      = b%nq
      nlayers_f = inp%nlayers
      nface_f   = G%nface
      has_w     = (inp%nvar_btp == 5) ! sphere: w carried

      !$acc data present(btp, rhs_btp, qb, qprime_df,                              &
      !$acc               G%face, G%face_type, G%intma,                             &
      !$acc               mf%imapl, mf%imapr, mf%normal_vector_q, mf%jac_faceq,   &
      !$acc               b%psiq, mf%face_half, mf%psiq_face,                       &
      !$acc               init%pbprime_df, init%alpha_mlswe,                        &
      !$acc               btp%H_face_ave, btp%ope_face_ave, btp%ope2_face_ave,     &
      !$acc               btp%btp_mass_flux_face_ave,                               &
      !$acc               btp%Qu_face_ave, btp%Qv_face_ave, btp%Qw_face_ave,       &
      !$acc               btp%one_plus_eta_edge_2_ave,                              &
      !$acc               btp%uvb_face_ave)

      !$acc parallel loop gang                                                      &
      !$acc   private(el, er, il, jl, kl, ir, jr, kr, I, n, k,                    &
      !$acc           I_l, I_r, hi_c, hr_c, ih,                                    &
      !$acc           qbl, qbr, pbl, pbr,                                          &
      !$acc           nxl, nyl, nzl, wq, hi, hp, un,                               &
      !$acc           clam, one_eta, one_eta2, half_clam, quarter_clam,            &
      !$acc           pU_L, pU_R, half_clam_dqb2, pbpert_edge,                    &
      !$acc           c_minus, c_plus, ul, ur, vl, vr, wl, wr, opl, opr,          &
      !$acc           H_bcl_ql, H_bcl_qr, H_bcl_q, oe2_Hql, oe2_Hqr,             &
      !$acc           Qu_ql1, Qu_ql2, Qu_ql3, Qu_qr1, Qu_qr2, Qu_qr3,            &
      !$acc           Qv_ql1, Qv_ql2, Qv_ql3, Qv_qr1, Qv_qr2, Qv_qr3,            &
      !$acc           Qw_ql1, Qw_ql2, Qw_ql3, Qw_qr1, Qw_qr2, Qw_qr3,            &
      !$acc           flux_edge_x, flux_edge_y, flux_edge_z, flux_pb, flux_u, flux_v, flux_w, &
      !$acc           pprime_lk, pprime_rk, pprime_lk1, pprime_rk1,               &
      !$acc           pkl, pkr, ukl, ukr, vkl, vkr, wkl, wkr,                     &
      !$acc           ope_ppl_k, ope_ppr_k, uv_cross_l, uv_cross_r,               &
      !$acc           wq_flux_pb, wq_flux_u, wq_flux_v, wq_flux_w)              &
      !$acc   firstprivate(has_w)
      do iface = 1, nface_f

         if (G%face_type(iface) == 2) cycle

         el = G%face(7, iface)
         er = G%face(8, iface)
         ih = mf%face_half(iface)   ! 0, or the half of the coarse (left) face

         ! Node indices of the face
         !$acc loop seq
         do n = 1, ngl_f
            il = mf%imapl(1,n,1,iface)
            jl = mf%imapl(2,n,1,iface)
            kl = mf%imapl(3,n,1,iface)
            I_l(n) = G%intma(il, jl, kl, el)
         end do

         if (er > 0) then
            !$acc loop seq
            do n = 1, ngl_f
               ir = mf%imapr(1,n,1,iface)
               jr = mf%imapr(2,n,1,iface)
               kr = mf%imapr(3,n,1,iface)
               I_r(n) = G%intma(ir, jr, kr, er)
            end do
         end if

         !$acc loop seq
         do iquad = 1, nq_f

            nxl = mf%normal_vector_q(1, iquad, 1, iface)
            nyl = mf%normal_vector_q(2, iquad, 1, iface)
            nzl = mf%normal_vector_q(3, iquad, 1, iface)

            !$acc loop seq
            do n = 1, ngl_f
               hi_c(n) = mf%psiq_face(n, iquad, ih)
               hr_c(n) = b%psiq(n, iquad)
            end do

            ! Left state
            qbl(1) = 0.0;  qbl(2) = 0.0;  qbl(3) = 0.0;  qbl(4) = 0.0;  qbl(5) = 0.0
            pbl = 0.0
            !$acc loop seq
            do n = 1, ngl_f
               hi = hi_c(n)
               I  = I_l(n)
               hp = hi / qb(1,I)
               qbl(1) = qbl(1) + hi * qb(1,I)
               qbl(2) = qbl(2) + hi * qb(2,I)
               qbl(3) = qbl(3) + hp * qb(3,I)
               qbl(4) = qbl(4) + hp * qb(4,I)
               if (has_w) qbl(5) = qbl(5) + hp * qb(5,I)
               pbl    = pbl    + hi * init%pbprime_df(I)
            end do

            qbl(3) = qbl(1) * qbl(3);  qbl(4) = qbl(1) * qbl(4);  qbl(5) = qbl(1) * qbl(5)

            ! Right state or boundary condition
            if (er > 0) then
               qbr(1) = 0.0;  qbr(2) = 0.0;  qbr(3) = 0.0;  qbr(4) = 0.0;  qbr(5) = 0.0
               pbr = 0.0
               !$acc loop seq
               do n = 1, ngl_f
                  hi = hr_c(n)
                  I  = I_r(n)
                  hp = hi / qb(1,I)
                  qbr(1) = qbr(1) + hi * qb(1,I)
                  qbr(2) = qbr(2) + hi * qb(2,I)
                  qbr(3) = qbr(3) + hp * qb(3,I)
                  qbr(4) = qbr(4) + hp * qb(4,I)
                  if (has_w) qbr(5) = qbr(5) + hp * qb(5,I)
                  pbr    = pbr    + hi * init%pbprime_df(I)
               end do
               qbr(3) = qbr(1) * qbr(3);  qbr(4) = qbr(1) * qbr(4);  qbr(5) = qbr(1) * qbr(5)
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
            H_bcl_ql  = 0.0;  H_bcl_qr  = 0.0
            pprime_lk = 0.0;  pprime_rk = 0.0

            ! Layer contributions
            !$acc loop seq
            do k = 1, nlayers_f

               pkl = 0.0;  ukl = 0.0;  vkl = 0.0;  wkl = 0.0
               !$acc loop seq
               do n = 1, ngl_f
                  hi  = hi_c(n)
                  I   = I_l(n)
                  pkl = pkl + hi * qprime_df(1, I, k)
                  ukl = ukl + hi * qprime_df(2, I, k)
                  vkl = vkl + hi * qprime_df(3, I, k)
                  if (has_w) wkl = wkl + hi * qprime_df(4, I, k)
               end do

               if (er > 0) then
                  pkr = 0.0;  ukr = 0.0;  vkr = 0.0;  wkr = 0.0
                  !$acc loop seq
                  do n = 1, ngl_f
                     hi  = hr_c(n)
                     I   = I_r(n)
                     pkr = pkr + hi * qprime_df(1, I, k)
                     ukr = ukr + hi * qprime_df(2, I, k)
                     vkr = vkr + hi * qprime_df(3, I, k)
                     if (has_w) wkr = wkr + hi * qprime_df(4, I, k)
                  end do
               else
                  pkr = pkl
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
               if (pkl < (gravity/init%alpha_mlswe(k)) * inp%dry_cutoff) then
                  pkl = (gravity/init%alpha_mlswe(k)) * inp%dry_cutoff
                  ukl = 0.0;  vkl = 0.0;  wkl = 0.0
               end if
               if (pkr < (gravity/init%alpha_mlswe(k)) * inp%dry_cutoff) then
                  pkr = (gravity/init%alpha_mlswe(k)) * inp%dry_cutoff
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
               H_bcl_ql   = H_bcl_ql  + 0.5*init%alpha_mlswe(k) * (pprime_lk1 + pprime_lk) * pkl
               H_bcl_qr   = H_bcl_qr  + 0.5*init%alpha_mlswe(k) * (pprime_rk1 + pprime_rk) * pkr
               pprime_lk  = pprime_lk1
               pprime_rk  = pprime_rk1

            end do  ! k

            H_bcl_q = 0.5 * (H_bcl_ql + H_bcl_qr)

            half_clam_dqb2 = half_clam * (qbl(2) - qbr(2))
            flux_edge_x = 0.5*(qbl(3) + qbr(3)) + nxl * half_clam_dqb2
            flux_edge_y = 0.5*(qbl(4) + qbr(4)) + nyl * half_clam_dqb2
            flux_edge_z = 0.0
            if (has_w) flux_edge_z = 0.5*(qbl(5) + qbr(5)) + nzl * half_clam_dqb2
            flux_pb     = nxl*flux_edge_x + nyl*flux_edge_y + nzl*flux_edge_z

            H_bcl_q = one_eta2 * H_bcl_q

            ! Time-average accumulators
            btp%btp_mass_flux_face_ave(1,iquad,iface) = btp%btp_mass_flux_face_ave(1,iquad,iface) + flux_edge_x
            btp%btp_mass_flux_face_ave(2,iquad,iface) = btp%btp_mass_flux_face_ave(2,iquad,iface) + flux_edge_y
            btp%H_face_ave(iquad,iface)    = btp%H_face_ave(iquad,iface)    + H_bcl_q
            btp%Qu_face_ave(1,iquad,iface) = btp%Qu_face_ave(1,iquad,iface) + 0.5*(Qu_ql1 + Qu_qr1)
            btp%Qu_face_ave(2,iquad,iface) = btp%Qu_face_ave(2,iquad,iface) + 0.5*(Qu_ql2 + Qu_qr2)
            btp%Qv_face_ave(1,iquad,iface) = btp%Qv_face_ave(1,iquad,iface) + 0.5*(Qv_ql1 + Qv_qr1)
            btp%Qv_face_ave(2,iquad,iface) = btp%Qv_face_ave(2,iquad,iface) + 0.5*(Qv_ql2 + Qv_qr2)

            opl = 1.0 + qbl(2)/pbl
            opr = 1.0 + qbr(2)/pbr
            btp%ope_face_ave(1,iquad,iface)  = btp%ope_face_ave(1,iquad,iface)  + opl
            btp%ope_face_ave(2,iquad,iface)  = btp%ope_face_ave(2,iquad,iface)  + opr
            btp%ope2_face_ave(1,iquad,iface) = btp%ope2_face_ave(1,iquad,iface) + opl*opl
            btp%ope2_face_ave(2,iquad,iface) = btp%ope2_face_ave(2,iquad,iface) + opr*opr
            btp%one_plus_eta_edge_2_ave(iquad,iface) = btp%one_plus_eta_edge_2_ave(iquad,iface) + one_eta2
            btp%uvb_face_ave(1,1,iquad,iface) = btp%uvb_face_ave(1,1,iquad,iface) + ul
            btp%uvb_face_ave(1,2,iquad,iface) = btp%uvb_face_ave(1,2,iquad,iface) + ur
            btp%uvb_face_ave(2,1,iquad,iface) = btp%uvb_face_ave(2,1,iquad,iface) + vl
            btp%uvb_face_ave(2,2,iquad,iface) = btp%uvb_face_ave(2,2,iquad,iface) + vr

            if (has_w) then
               btp%btp_mass_flux_face_ave(3,iquad,iface) = btp%btp_mass_flux_face_ave(3,iquad,iface) + flux_edge_z
               btp%Qu_face_ave(3,iquad,iface) = btp%Qu_face_ave(3,iquad,iface) + 0.5*(Qu_ql3 + Qu_qr3)
               btp%Qv_face_ave(3,iquad,iface) = btp%Qv_face_ave(3,iquad,iface) + 0.5*(Qv_ql3 + Qv_qr3)
               btp%Qw_face_ave(1,iquad,iface) = btp%Qw_face_ave(1,iquad,iface) + 0.5*(Qw_ql1 + Qw_qr1)
               btp%Qw_face_ave(2,iquad,iface) = btp%Qw_face_ave(2,iquad,iface) + 0.5*(Qw_ql2 + Qw_qr2)
               btp%Qw_face_ave(3,iquad,iface) = btp%Qw_face_ave(3,iquad,iface) + 0.5*(Qw_ql3 + Qw_qr3)
               btp%uvb_face_ave(3,1,iquad,iface) = btp%uvb_face_ave(3,1,iquad,iface) + wl
               btp%uvb_face_ave(3,2,iquad,iface) = btp%uvb_face_ave(3,2,iquad,iface) + wr
            end if

            ! Momentum fluxes
            oe2_Hql = one_eta2 * H_bcl_ql
            oe2_Hqr = one_eta2 * H_bcl_qr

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

            wq         = mf%jac_faceq(iquad, 1, iface)
            wq_flux_pb = wq * flux_pb
            wq_flux_u  = wq * flux_u
            wq_flux_v  = wq * flux_v
            wq_flux_w  = wq * flux_w

            ! Store RHS: left and right sides
            !$acc loop seq
            do n = 1, ngl_f
               hi = hi_c(n)
               I  = I_l(n)
               !$acc atomic update
               rhs_btp(1,I) = rhs_btp(1,I) - hi * wq_flux_pb
               !$acc atomic update
               rhs_btp(2,I) = rhs_btp(2,I) - hi * wq_flux_u
               !$acc atomic update
               rhs_btp(3,I) = rhs_btp(3,I) - hi * wq_flux_v
               if (has_w) then
                  !$acc atomic update
                  rhs_btp(4,I) = rhs_btp(4,I) - hi * wq_flux_w
               end if
            end do

            if (er > 0) then
               !$acc loop seq
               do n = 1, ngl_f
                  hi = hr_c(n)
                  I  = I_r(n)
                  !$acc atomic update
                  rhs_btp(1,I) = rhs_btp(1,I) + hi * wq_flux_pb
                  !$acc atomic update
                  rhs_btp(2,I) = rhs_btp(2,I) + hi * wq_flux_u
                  !$acc atomic update
                  rhs_btp(3,I) = rhs_btp(3,I) + hi * wq_flux_v
                  if (has_w) then
                     !$acc atomic update
                     rhs_btp(4,I) = rhs_btp(4,I) + hi * wq_flux_w
                  end if
               end do
            end if

         end do  ! iquad

      end do  ! iface
      !$acc end data

   end subroutine create_btp_fluxes_qdf

end module mod_rhs_btp
