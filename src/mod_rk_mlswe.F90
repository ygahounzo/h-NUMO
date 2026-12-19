module mod_rk_mlswe

   ! ============================================================================================
   ! This module contains the routine for the barotropic solver
   !   Author: Yao Gahounzo
   !   Date: March 27, 2023
   ! It contains the following routine:
   ! - ti_barotropic_ssprk_mlswe: based on SSPRK time integration
   !   (see Higdon et al. 2005)
   !
   ! =============================================================================================

   implicit none

   public :: ti_barotropic_ssprk_mlswe

contains

   subroutine ti_barotropic_ssprk_mlswe(G, inp, b, mf, par, init, ref, mpic, mt, tsp, btp, &
      qb_df, qprime_df, dt_btp_in, qb_visc)

      use mod_grid,              only: grid
      use mod_input,             only: input
      use mod_initial,           only: initial
      use mod_basis,             only: basis
      use mod_face,              only: face_CS
      use mod_variables,         only: btp_CS
      use mod_parallel,          only: parallel_CS
      use mod_ref,               only: mref
      use mod_mpi_communicator,  only: mpi_communicator
      use mod_metrics,           only: metrics
      use mod_tensor,            only: tensor_CS
      use mod_rhs_btp,           only: create_rhs_btp, btp_face_bcl_traces_gpu, btp_rk_stage_set
      use mod_barotropic_terms,  only: btp_mom_boundary_df
      use mod_btp_colloc,        only: btp_colloc_begin, create_rhs_btp_colloc, btp_colloc_to_quad, &
                                       btp_colloc_flux_match, btp_colloc_flux_match_quad, btp_colloc_rk_stage
      use mod_laplacian_quad,    only: btp_create_laplacian
      use mod_openacc_utilities, only: acc_scale_slice, acc_nchunk

      implicit none

      type(grid),             intent(in)    :: G
      type(input),            intent(in)    :: inp
      type(basis),            intent(in)    :: b
      type(face_CS),          intent(in)    :: mf
      type(parallel_CS),      intent(in)    :: par
      type(initial),          intent(in)    :: init
      type(mref),             intent(inout) :: ref
      type(mpi_communicator), intent(inout)    :: mpic
      type(metrics),          intent(in)    :: mt
      type(tensor_CS),        intent(in)    :: tsp
      type(btp_CS),           intent(inout) :: btp

      real, dimension(inp%nvar_btp,G%npoin),             intent(inout) :: qb_df
      real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(in)    :: qprime_df
      real,                                               intent(in)    :: dt_btp_in
      ! Stage state of the held Laplacian (lbtp_visc_held); absent = per-stage Laplacian
      real, dimension(inp%nvar_btp,G%npoin), optional,   intent(in)    :: qb_visc

      integer :: mstep, ik, I, iv, nvarb_f, iarr, ichk, narr_ave
      real    :: N_inv, a0, a1, a2, dtt, inv_qb1, wst_l, qnew, rhs_k, nx, ny, nz, unl
      logical :: use_q0, use_q2, use_visc, visc_held, has_w, save0, save2, fused, colloc_terms, fused_std

      nvarb_f  = inp%nvar_btp
      use_visc = (inp%method_visc > 0)
      ! Barotropic Laplacian once, from the stage state qb_visc, held over the sub-steps
      visc_held = use_visc .and. inp%lbtp_visc_held .and. present(qb_visc)
      has_w    = (inp%nvar_btp == 5)   ! sphere: w carried

      ! Collocated GPU solver: the volume kernel does the SSPRK update of each node when
      ! no viscosity is added to the RHS after it (MPI faces: added as a correction,
      ! btp_colloc_mpi_apply)
      fused = inp%btp_collocation .and. inp%lgpu_kernels .and. .not. use_visc

      ! Standard GPU solver: the volume kernel B2 does the SSPRK update of each node when
      ! nothing is added to the RHS after it (no MPI faces, no viscosity)
      fused_std = inp%lgpu_kernels .and. .not. inp%btp_collocation .and. .not. use_visc &
                  .and. par%num_nbh == 0

      ! eta_cor mass source and the nodal velocity average uvb_ave_df: collocated solver only
      colloc_terms = inp%btp_collocation

      ! Device work runs on async queue 1; the host waits only before MPI sends,
      ! the viscosity and at the end

      ! Zero the accumulators: one kernel, one gang per (array, chunk)
      !$acc parallel loop gang collapse(2) async(1) default(present)
      do iarr = 1, 26
         do ichk = 1, acc_nchunk
            select case (iarr)
            case ( 1); call acc_scale_slice(btp%one_plus_eta_edge_2_ave, size(btp%one_plus_eta_edge_2_ave), 0.0, ichk, acc_nchunk)
            case ( 2); call acc_scale_slice(btp%uvb_ave, size(btp%uvb_ave), 0.0, ichk, acc_nchunk)
            case ( 3); call acc_scale_slice(btp%uvb_ave_df, size(btp%uvb_ave_df), 0.0, ichk, acc_nchunk)
            case ( 4); call acc_scale_slice(btp%ope_ave, size(btp%ope_ave), 0.0, ichk, acc_nchunk)
            case ( 5); call acc_scale_slice(btp%btp_mass_flux_ave, size(btp%btp_mass_flux_ave), 0.0, ichk, acc_nchunk)
            case ( 6); call acc_scale_slice(btp%H_ave, size(btp%H_ave), 0.0, ichk, acc_nchunk)
            case ( 7); call acc_scale_slice(btp%Qu_ave, size(btp%Qu_ave), 0.0, ichk, acc_nchunk)
            case ( 8); call acc_scale_slice(btp%Qv_ave, size(btp%Qv_ave), 0.0, ichk, acc_nchunk)
            case ( 9); call acc_scale_slice(btp%Qw_ave, size(btp%Qw_ave), 0.0, ichk, acc_nchunk)
            case (10); call acc_scale_slice(btp%ope2_ave_df, size(btp%ope2_ave_df), 0.0, ichk, acc_nchunk)
            case (11); call acc_scale_slice(btp%uvb_face_ave, size(btp%uvb_face_ave), 0.0, ichk, acc_nchunk)
            case (12); call acc_scale_slice(btp%ope_face_ave, size(btp%ope_face_ave), 0.0, ichk, acc_nchunk)
            case (13); call acc_scale_slice(btp%ope2_face_ave, size(btp%ope2_face_ave), 0.0, ichk, acc_nchunk)
            case (14); call acc_scale_slice(btp%btp_mass_flux_face_ave, size(btp%btp_mass_flux_face_ave), 0.0, ichk, acc_nchunk)
            case (15); call acc_scale_slice(btp%H_face_ave, size(btp%H_face_ave), 0.0, ichk, acc_nchunk)
            case (16); call acc_scale_slice(btp%Qu_face_ave, size(btp%Qu_face_ave), 0.0, ichk, acc_nchunk)
            case (17); call acc_scale_slice(btp%Qv_face_ave, size(btp%Qv_face_ave), 0.0, ichk, acc_nchunk)
            case (18); call acc_scale_slice(btp%Qw_face_ave, size(btp%Qw_face_ave), 0.0, ichk, acc_nchunk)
            case (19); call acc_scale_slice(btp%tau_wind_ave, size(btp%tau_wind_ave), 0.0, ichk, acc_nchunk)
            case (20); call acc_scale_slice(btp%tau_bot_ave, size(btp%tau_bot_ave), 0.0, ichk, acc_nchunk)
            case (21); call acc_scale_slice(btp%ope2_ave, size(btp%ope2_ave), 0.0, ichk, acc_nchunk)
            case (22); call acc_scale_slice(btp%graduvb_face_ave, size(btp%graduvb_face_ave), 0.0, ichk, acc_nchunk)
            case (23); call acc_scale_slice(btp%graduvb_ave, size(btp%graduvb_ave), 0.0, ichk, acc_nchunk)
            case (24); call acc_scale_slice(btp%qb2_df, size(btp%qb2_df), 0.0, ichk, acc_nchunk)
            case (25); call acc_scale_slice(btp%rhs_btp_visc, size(btp%rhs_btp_visc), 0.0, ichk, acc_nchunk)
            case (26); call acc_scale_slice(btp%nu_smag, size(btp%nu_smag), 0.0, ichk, acc_nchunk)
            end select
         end do
      end do

      ! Collocated BTP: zero the nodal accumulators, build the layer coefficients
      if (inp%btp_collocation) call btp_colloc_begin(G, inp, b, init, btp, qprime_df)

      ! Standard GPU solver: baroclinic traces at the face quad points, fixed over the sub-steps
      if (inp%lgpu_kernels .and. .not. inp%btp_collocation) &
         call btp_face_bcl_traces_gpu(G, b, inp, mf, init, qprime_df)

      ! Held viscosity: graduvb_ave and graduvb_face_ave hold the start gradient
      ! itself (not a sum), so the layer Laplacian sees the same gradient
      if (visc_held) then
         !$acc wait(1)
         call btp_create_laplacian(G, inp, b, mf, par, btp, init, ref, mpic, tsp, mt, &
                                   btp%rhs_btp_visc, qb_visc)
      end if

      ! Barotropic sub-steps (SSPRK)
      do mstep = 1, init%N_btp

         do ik = 1, inp%kstages

            a0  = init%ssprk_a(ik,1)
            a1  = init%ssprk_a(ik,2)
            a2  = init%ssprk_a(ik,3)
            dtt = dt_btp_in * init%ssprk_beta(ik)
            ! Stage weight of the averages (1 unless collocated)
            wst_l = 1.0
            if (inp%btp_collocation) wst_l = real(inp%kstages) * init%ssprk_w(ik)

            ! Terms with a zero coefficient (a0, a2) or no viscosity are not read
            use_q0 = (a0 /= 0.0)
            use_q2 = (a2 /= 0.0)

            ! The update stores the stage-start states it needs: qb0 at stage 1, and for
            ! the 5-stage SSPRK qb2 (the state after stage 2) at stage 3
            save0 = (ik == 1)
            save2 = (inp%kstages == 5 .and. ik == 3)

            if (inp%btp_collocation) then
               call btp_colloc_rk_stage(fused, a0, a1, a2, dtt, use_q0, use_q2, save0, save2)
               call create_rhs_btp_colloc(G, inp, b, mf, par, btp, init, ref, mpic, tsp, mt, ik, &
                  btp%rhs_btp, qb_df, qprime_df)
            else
               if (inp%lgpu_kernels) &
                  call btp_rk_stage_set(fused_std, a0, a1, a2, dtt, use_q0, use_q2, save0, save2, wst_l)
               call create_rhs_btp(G, inp, b, mf, par, btp, init, ref, mpic, mt, tsp, &
                  btp%rhs_btp, qb_df, qprime_df)
            end if

            if (use_visc .and. .not. visc_held) then
               !$acc wait(1)
               call btp_create_laplacian(G, inp, b, mf, par, btp, init, ref, mpic, tsp, mt, &
                                         btp%rhs_btp_visc, qb_df)
            end if

            ! SSPRK update (done in the volume kernel when fused or fused_std)
            if (.not. (fused .or. fused_std)) then

               !$acc parallel loop default(present) async(1) present(btp%qb0_df, btp%qb2_df, btp%rhs_btp_visc, &
               !$acc                        btp%ope2_ave_df, btp%uvb_ave_df, btp%rhs_btp,                      &
               !$acc                        btp%etacor_src_df, init%pbprime_df, init%kvector,                  &
               !$acc                        mt%massinv, qb_df)                                                 &
               !$acc    private(iv, qnew, rhs_k, inv_qb1, nx, ny, nz, unl)                                     &
               !$acc    firstprivate(a0, a1, a2, dtt, nvarb_f, wst_l, use_q0, use_q2, use_visc, has_w,         &
               !$acc                 save0, save2, colloc_terms)
               do I = 1, G%npoin

                  ! Stage-start states: qb0 at stage 1, qb2 (after stage 2) at stage 3
                  if (save0) then
                     !$acc loop seq
                     do iv = 1, nvarb_f
                        btp%qb0_df(iv,I) = qb_df(iv,I)
                     end do
                  end if

                  if (save2) then
                     !$acc loop seq
                     do iv = 1, nvarb_f
                        btp%qb2_df(iv,I) = qb_df(iv,I)
                     end do
                  end if

                  btp%ope2_ave_df(I) = btp%ope2_ave_df(I) + wst_l*(1.0 + qb_df(2,I)/init%pbprime_df(I))**2

                  ! Momentum components u, v (, w)
                  inv_qb1 = 1.0 / qb_df(1,I)
                  !$acc loop seq
                  do iv = 3, nvarb_f

                     if (colloc_terms) btp%uvb_ave_df(iv-2,I) = btp%uvb_ave_df(iv-2,I) + wst_l*(qb_df(iv,I) * inv_qb1)
                     rhs_k = btp%rhs_btp(iv-1,I)

                     if (use_visc) rhs_k = rhs_k + btp%rhs_btp_visc(iv-2,I)
                     qnew = a1*qb_df(iv,I)

                     if (use_q0) qnew = a0*btp%qb0_df(iv,I) + qnew
                     if (use_q2) qnew = qnew + a2*btp%qb2_df(iv,I)

                     qb_df(iv,I) = qnew + dtt * (mt%massinv(I) * rhs_k)
                  end do

                  ! Mass, with the eta_cor source (collocated solver only)
                  qnew = a1*qb_df(2,I)

                  if (use_q0) qnew = a0*btp%qb0_df(2,I) + qnew
                  if (use_q2) qnew = qnew + a2*btp%qb2_df(2,I)

                  rhs_k = btp%rhs_btp(1,I)
                  if (colloc_terms) rhs_k = rhs_k + btp%etacor_src_df(I)

                  qb_df(2,I) = qnew + dtt * (mt%massinv(I) * rhs_k)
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

               end do
               !$acc end parallel loop

            end if

            call btp_mom_boundary_df(G, b, mf, init, inp, qb_df)

         end do

      end do

      ! tau_wind is constant over the sub-steps
      !$acc kernels default(present) async(1) present(btp%tau_wind_ave, init%tau_wind)
      btp%tau_wind_ave = init%tau_wind
      !$acc end kernels

      ! Collocated BTP: flux match and interpolation of the averages to the quad points
      if (inp%btp_collocation) then
         call btp_colloc_flux_match(G, inp, b, mf, mt, tsp, btp)
         call btp_colloc_to_quad(G, inp, b, tsp, btp)
         call btp_colloc_flux_match_quad(G, inp, b, mf, mt, tsp, btp)
      end if

      N_inv = 1.0 / real(inp%kstages * init%N_btp)

      ! Held viscosity: the gradients (21, 22) are not sums, leave them unscaled
      narr_ave = 22
      if (visc_held) narr_ave = 20

      ! Sums -> averages: one kernel, one gang per (array, chunk)
      !$acc parallel loop gang collapse(2) async(1) default(present) firstprivate(narr_ave)
      do iarr = 1, narr_ave
         do ichk = 1, acc_nchunk
            select case (iarr)
            case ( 1); call acc_scale_slice(btp%uvb_ave_df, size(btp%uvb_ave_df), N_inv, ichk, acc_nchunk)
            case ( 2); call acc_scale_slice(btp%ope2_ave_df, size(btp%ope2_ave_df), N_inv, ichk, acc_nchunk)
            case ( 3); call acc_scale_slice(btp%ope2_ave, size(btp%ope2_ave), N_inv, ichk, acc_nchunk)
            case ( 4); call acc_scale_slice(btp%ope_ave, size(btp%ope_ave), N_inv, ichk, acc_nchunk)
            case ( 5); call acc_scale_slice(btp%H_ave, size(btp%H_ave), N_inv, ichk, acc_nchunk)
            case ( 6); call acc_scale_slice(btp%Qu_ave, size(btp%Qu_ave), N_inv, ichk, acc_nchunk)
            case ( 7); call acc_scale_slice(btp%Qv_ave, size(btp%Qv_ave), N_inv, ichk, acc_nchunk)
            case ( 8); call acc_scale_slice(btp%Qw_ave, size(btp%Qw_ave), N_inv, ichk, acc_nchunk)
            case ( 9); call acc_scale_slice(btp%btp_mass_flux_ave, size(btp%btp_mass_flux_ave), N_inv, ichk, acc_nchunk)
            case (10); call acc_scale_slice(btp%tau_bot_ave, size(btp%tau_bot_ave), N_inv, ichk, acc_nchunk)
            case (11); call acc_scale_slice(btp%ope_face_ave, size(btp%ope_face_ave), N_inv, ichk, acc_nchunk)
            case (12); call acc_scale_slice(btp%ope2_face_ave, size(btp%ope2_face_ave), N_inv, ichk, acc_nchunk)
            case (13); call acc_scale_slice(btp%H_face_ave, size(btp%H_face_ave), N_inv, ichk, acc_nchunk)
            case (14); call acc_scale_slice(btp%Qu_face_ave, size(btp%Qu_face_ave), N_inv, ichk, acc_nchunk)
            case (15); call acc_scale_slice(btp%Qv_face_ave, size(btp%Qv_face_ave), N_inv, ichk, acc_nchunk)
            case (16); call acc_scale_slice(btp%Qw_face_ave, size(btp%Qw_face_ave), N_inv, ichk, acc_nchunk)
            case (17); call acc_scale_slice(btp%btp_mass_flux_face_ave, size(btp%btp_mass_flux_face_ave), N_inv, ichk, acc_nchunk)
            case (18); call acc_scale_slice(btp%one_plus_eta_edge_2_ave, size(btp%one_plus_eta_edge_2_ave), N_inv, ichk, acc_nchunk)
            case (19); call acc_scale_slice(btp%uvb_ave, size(btp%uvb_ave), N_inv, ichk, acc_nchunk)
            case (20); call acc_scale_slice(btp%uvb_face_ave, size(btp%uvb_face_ave), N_inv, ichk, acc_nchunk)
            case (21); call acc_scale_slice(btp%graduvb_ave, size(btp%graduvb_ave), N_inv, ichk, acc_nchunk)
            case (22); call acc_scale_slice(btp%graduvb_face_ave, size(btp%graduvb_face_ave), N_inv, ichk, acc_nchunk)
            end select
         end do
      end do

      ! Wait before the baroclinic step reads the averages
      !$acc wait(1)

   end subroutine ti_barotropic_ssprk_mlswe

end module mod_rk_mlswe
