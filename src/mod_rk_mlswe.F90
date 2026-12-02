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
      qb_df, qprime_df, dt_btp_in)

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
      use mod_rhs_btp,           only: create_rhs_btp
      use mod_barotropic_terms,  only: btp_mom_boundary_df
      use mod_btp_colloc,        only: btp_colloc_begin, create_rhs_btp_colloc, btp_colloc_to_quad
      use mod_laplacian_quad,    only: btp_create_laplacian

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

      integer :: mstep, ik, I, iv, nvarb_f
      real    :: N_inv, a0, a1, a2, dtt, visc_term, inv_qb1, wst_l

      nvarb_f = inp%nvar_btp

      ! All device work of the barotropic sub-steps is queued on async queue 1
      ! (here and in create_rhs_btp / btp_mom_boundary_df and the routines
      ! they call), so the host does not wait after every kernel. Host-side
      ! synchronisation happens only where the host needs device results:
      ! before the MPI sends (pack_and_send_df_btp), before the (synchronous)
      ! viscosity path, and at the end of this routine. (check_btp_thickness,
      ! which also waited, is commented out for now.)

      ! Zero-initialise all accumulation buffers on device.
      !$acc kernels async(1) present(btp%one_plus_eta_edge_2_ave, btp%uvb_ave, btp%uvb_ave_df,      &
      !$acc                  btp%ope_ave, btp%btp_mass_flux_ave, btp%H_ave,                &
      !$acc                  btp%Qu_ave, btp%Qv_ave, btp%Qw_ave, btp%ope2_ave_df,          &
      !$acc                  btp%uvb_face_ave, btp%ope_face_ave, btp%ope2_face_ave,        &
      !$acc                  btp%btp_mass_flux_face_ave, btp%H_face_ave, btp%Qu_face_ave,  &
      !$acc                  btp%Qv_face_ave, btp%Qw_face_ave, btp%tau_wind_ave,           &
      !$acc                  btp%tau_bot_ave, btp%ope2_ave, btp%graduvb_face_ave,          &
      !$acc                  btp%graduvb_ave, btp%qb2_df, btp%rhs_btp_visc, btp%nu_smag)
      btp%one_plus_eta_edge_2_ave = 0.0;  btp%uvb_ave             = 0.0
      btp%uvb_ave_df              = 0.0;  btp%ope_ave             = 0.0
      btp%btp_mass_flux_ave       = 0.0;  btp%H_ave               = 0.0
      btp%Qu_ave                  = 0.0;  btp%Qv_ave              = 0.0
      btp%Qw_ave                  = 0.0;  btp%ope2_ave_df         = 0.0
      btp%uvb_face_ave            = 0.0;  btp%ope_face_ave        = 0.0
      btp%ope2_face_ave           = 0.0;  btp%btp_mass_flux_face_ave = 0.0
      btp%H_face_ave              = 0.0;  btp%Qu_face_ave         = 0.0
      btp%Qv_face_ave             = 0.0;  btp%Qw_face_ave         = 0.0
      btp%tau_wind_ave            = 0.0;  btp%tau_bot_ave         = 0.0
      btp%ope2_ave                = 0.0;  btp%graduvb_face_ave    = 0.0
      btp%graduvb_ave             = 0.0;  btp%qb2_df              = 0.0
      btp%rhs_btp_visc            = 0.0;  btp%nu_smag             = 0.0
      !$acc end kernels

      ! Collocated BTP (CPU): reset the nodal accumulators, build the layer coefficients
      if (inp%btp_collocation) call btp_colloc_begin(G, inp, b, init, btp, qprime_df)

      ! Time loop for the barotropic solver, with SSPRK time integration.
      do mstep = 1, init%N_btp

         !$acc kernels async(1) present(btp%qb0_df, qb_df)
         btp%qb0_df = qb_df
         !$acc end kernels

         do ik = 1, inp%kstages

            a0  = init%ssprk_a(ik,1)
            a1  = init%ssprk_a(ik,2)
            a2  = init%ssprk_a(ik,3)
            dtt = dt_btp_in * init%ssprk_beta(ik)
            ! Stage weight of the averages: 1 (equal weights) unless collocated BTP.
            wst_l = 1.0
            if (inp%btp_collocation) wst_l = real(inp%kstages) * init%ssprk_w(ik)

            if (inp%btp_collocation) then
               call create_rhs_btp_colloc(G, inp, b, mf, par, btp, init, ref, mpic, tsp, mt, ik, &
                  btp%rhs_btp, qb_df, qprime_df)
            else
            call create_rhs_btp(G, inp, b, mf, par, btp, init, ref, mpic, mt, tsp, &
               btp%rhs_btp, qb_df, qprime_df)
            end if

            if (inp%method_visc > 0) then
               !$acc wait(1)
               call btp_create_laplacian(G, inp, b, mf, par, btp, init, ref, mpic, tsp, mt, &
                                         btp%rhs_btp_visc, qb_df)
            end if

            !$acc parallel loop async(1) present(btp%qb0_df, btp%qb2_df, btp%rhs_btp_visc,        &
            !$acc                        btp%ope2_ave_df, btp%uvb_ave_df, btp%rhs_btp,   &
            !$acc                        init%pbprime_df, mt%massinv, qb_df)             &
            !$acc    private(iv, visc_term, inv_qb1) firstprivate(a0, a1, a2, dtt, nvarb_f, wst_l)
            do I = 1, G%npoin
               btp%ope2_ave_df(I) = btp%ope2_ave_df(I) + wst_l*(1.0 + qb_df(2,I)/init%pbprime_df(I))**2

               ! Momentum components: u,v[,w] -> uvb_ave_df(1..nvarb_f-2), rhs_btp(2..nvarb_f-1),
               ! rhs_btp_visc(1..nvarb_f-2) (one viscosity row per momentum component).
               ! qb_df(1,I) is unchanged until after this loop, so its reciprocal is
               ! computed once and reused rather than dividing on every iv.
               inv_qb1 = 1.0 / qb_df(1,I)
               !$acc loop seq
               do iv = 3, nvarb_f
                  btp%uvb_ave_df(iv-2,I) = btp%uvb_ave_df(iv-2,I) + wst_l*(qb_df(iv,I) * inv_qb1)
                  visc_term = btp%rhs_btp_visc(iv-2,I)
                  qb_df(iv,I) = a0*btp%qb0_df(iv,I) + a1*qb_df(iv,I) + a2*btp%qb2_df(iv,I) &
                               + dtt * (mt%massinv(I) * (btp%rhs_btp(iv-1,I) + visc_term))
               end do

               qb_df(2,I) = a0*btp%qb0_df(2,I) + a1*qb_df(2,I) + a2*btp%qb2_df(2,I) &
                            + dtt * (mt%massinv(I) * btp%rhs_btp(1,I))
               qb_df(1,I) = qb_df(2,I) + init%pbprime_df(I)
            end do
            !$acc end parallel loop

            call btp_mom_boundary_df(G, b, mf, init, inp, qb_df)

            if (inp%kstages == 5 .and. ik == 2) then
               !$acc kernels async(1) present(btp%qb2_df, qb_df)
               btp%qb2_df = qb_df
               !$acc end kernels
            end if

         end do

      end do

      ! tau_wind is constant over sub-steps; skip the accumulation loop.
      !$acc kernels async(1) present(btp%tau_wind_ave, init%tau_wind)
      btp%tau_wind_ave = init%tau_wind
      !$acc end kernels

      ! Collocated barotropic RHS: map the nodal accumulators to the quad arrays.
      if (inp%btp_collocation) call btp_colloc_to_quad(G, inp, b, tsp, btp)

      ! Normalise accumulators on GPU — no host round-trip needed.
      N_inv = 1.0 / real(inp%kstages * init%N_btp)

      !$acc kernels async(1) present(btp%uvb_ave_df, btp%ope2_ave_df, btp%ope2_ave, btp%ope_ave,    &
      !$acc                  btp%H_ave, btp%Qu_ave, btp%Qv_ave, btp%Qw_ave,                &
      !$acc                  btp%btp_mass_flux_ave, btp%tau_bot_ave,                        &
      !$acc                  btp%ope_face_ave, btp%ope2_face_ave, btp%H_face_ave,           &
      !$acc                  btp%Qu_face_ave, btp%Qv_face_ave, btp%Qw_face_ave,             &
      !$acc                  btp%btp_mass_flux_face_ave,                                    &
      !$acc                  btp%one_plus_eta_edge_2_ave, btp%uvb_ave, btp%uvb_face_ave,    &
      !$acc                  btp%graduvb_ave, btp%graduvb_face_ave)
      btp%uvb_ave_df               = N_inv * btp%uvb_ave_df
      btp%ope2_ave_df              = N_inv * btp%ope2_ave_df
      btp%ope2_ave                 = N_inv * btp%ope2_ave
      btp%ope_ave                  = N_inv * btp%ope_ave
      btp%H_ave                    = N_inv * btp%H_ave
      btp%Qu_ave                   = N_inv * btp%Qu_ave
      btp%Qv_ave                   = N_inv * btp%Qv_ave
      btp%Qw_ave                   = N_inv * btp%Qw_ave
      btp%btp_mass_flux_ave        = N_inv * btp%btp_mass_flux_ave
      btp%tau_bot_ave              = N_inv * btp%tau_bot_ave
      btp%ope_face_ave             = N_inv * btp%ope_face_ave
      btp%ope2_face_ave            = N_inv * btp%ope2_face_ave
      btp%H_face_ave               = N_inv * btp%H_face_ave
      btp%Qu_face_ave              = N_inv * btp%Qu_face_ave
      btp%Qv_face_ave              = N_inv * btp%Qv_face_ave
      btp%Qw_face_ave              = N_inv * btp%Qw_face_ave
      btp%btp_mass_flux_face_ave   = N_inv * btp%btp_mass_flux_face_ave
      btp%one_plus_eta_edge_2_ave  = N_inv * btp%one_plus_eta_edge_2_ave
      btp%uvb_ave                  = N_inv * btp%uvb_ave
      btp%uvb_face_ave             = N_inv * btp%uvb_face_ave
      btp%graduvb_ave              = N_inv * btp%graduvb_ave
      btp%graduvb_face_ave         = N_inv * btp%graduvb_face_ave
      !$acc end kernels

      ! The baroclinic code reads the averages next (synchronously).
      !$acc wait(1)

   end subroutine ti_barotropic_ssprk_mlswe

end module mod_rk_mlswe
