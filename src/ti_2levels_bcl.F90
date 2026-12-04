! ===========================================================================================================================
! This module contains the routines for the predictor-corrector (for baroclinic) and the RK35 time integration (for barotropic) methods
!   Author: Yao Gahounzo
!   Computing PhD
!   Boise State University
!   Date: October 27, 2023
! ==========================================================================================================================

subroutine ti_2levels_bcl(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, q_df, qb_df)

   use mod_grid,             only: grid
   use mod_basis,            only: basis
   use mod_input,            only: input
   use mod_initial,          only: initial
   use mod_metrics,          only: metrics
   use mod_face,             only: face_CS
   use mod_parallel,         only: parallel_CS
   use mod_ref,              only: mref
   use mod_mpi_communicator, only: mpi_communicator
   use mod_tensor,           only: tensor_CS
   use mod_variables,        only: btp_CS, bcl_CS
   use mod_splitting,        only: create_rhs_bcl
   use mod_rk_mlswe,         only: ti_barotropic_ssprk_mlswe
   use mod_barotropic_terms, only: btp_bcl_coeffs_qdf
   use mod_ape,              only: ape_stage
   use mod_layer_terms,      only: extract_qprime_df_face, layer_mom_boundary_df, extract_velocity
   use mod_create_rhs_mlswe, only: layer_mass_rhs, bcl_apply_implicit_vertical_viscosity
   use mod_initial_mlswe,    only: check_layer_thickness, poslimiter
   use mod_btp_colloc,       only: btp_colloc_set_etacor

   implicit none

   type(grid),             intent(in)    :: G
   type(input),            intent(in)    :: inp
   type(basis),            intent(in)    :: b
   type(face_CS),          intent(in)    :: mf
   type(parallel_CS),      intent(in)    :: par
   type(btp_CS),           intent(inout) :: btp
   type(bcl_CS),           intent(inout) :: bcl
   type(initial),          intent(in)    :: init
   type(mref),             intent(inout) :: ref
   type(mpi_communicator), intent(inout) :: mpic
   type(tensor_CS),        intent(in)    :: tsp
   type(metrics),          intent(in)    :: mt

   real, dimension(inp%nvar_bcl, G%npoin, inp%nlayers), intent(inout) :: q_df   ! sphere: q_df(2:4) = (Px, Py, Pz)
   real, dimension(inp%nvar_btp, G%npoin),              intent(inout) :: qb_df

   real, dimension(inp%nvar_bcl, G%npoin, inp%nlayers) :: qprime_df_n, qprime_df_pred, q_df_pred
   real, dimension(inp%nvar_bcl, G%npoin, inp%nlayers) :: q_df_temp
   real, dimension(G%npoin, inp%nlayers)    :: rhs_dp
   real, dimension(G%npoin)                 :: dp_norm_inv
   real    :: dsum
   integer :: k, I
   logical :: has_w
   real :: rl, rm, rn, omg, Px, Py, Pz, d_inv
   real :: tempu_s, tempv_s

   has_w = (inp%nvar_bcl == 4) ! sphere: w carried

   !$acc data create(qprime_df_n, qprime_df_pred, q_df_pred, q_df_temp, rhs_dp, dp_norm_inv)

   ! Predictor: forward Euler over dt

   ! qb_df at t=n
   !$acc kernels present(bcl%qbp_df, qb_df)
   bcl%qbp_df = qb_df
   !$acc end kernels

   ! Collocated BTP: eta_cor mass source for this step
   if (inp%btp_collocation) call btp_colloc_set_etacor(G, inp, mt, btp, q_df, qb_df)

   call extract_qprime_df_face(G, inp, b, mt, tsp, init, bcl, bcl%qprime_df, q_df, bcl%qbp_df)

   !$acc kernels present(qprime_df_n, bcl%qprime_df)
   qprime_df_n = bcl%qprime_df
   !$acc end kernels

   ! Layer coefficients (collocated BTP: only for the viscosity)
   if (.not. inp%btp_collocation .or. inp%method_visc > 0) &
      call btp_bcl_coeffs_qdf(G, inp, b, tsp, bcl, btp, bcl%qprime_df, init%alpha_mlswe, init%pbprime_df)
   ! Chen APE force (c_APE > 0)
   call ape_stage(G, b, inp, mf, par, ref, tsp, init%alpha_mlswe, init%zbot_df, q_df)

   ! Held BTP Laplacian: predictor at t=n
   if (inp%lbtp_visc_held) then
      !$acc kernels present(bcl%qb_visc_df, qb_df)
      bcl%qb_visc_df = qb_df
      !$acc end kernels
   end if
   call ti_barotropic_ssprk_mlswe(G, inp, b, mf, par, init, ref, mpic, mt, tsp, btp, qb_df, bcl%qprime_df, inp%dt_btp, &
                                  bcl%qb_visc_df)
   call create_rhs_bcl(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, bcl%rhs_bcl, bcl%qprime_df, q_df)

   !$acc kernels present(q_df_pred, q_df, bcl%rhs_bcl)
   q_df_pred = q_df + inp%dt*bcl%rhs_bcl
   !$acc end kernels

   ! Semi-implicit Coriolis rotation (predictor stage)
   if (.not. has_w) then
      ! Cartesian beta plane
      !$acc parallel loop gang collapse(2) &
      !$acc    present(init%fdt2_bcl, init%a_bcl, init%b_bcl, q_df_pred, q_df) &
      !$acc    private(tempu_s, tempv_s)
      do k = 1, inp%nlayers
         do I = 1, G%npoin
            tempu_s = q_df_pred(2,I,k) + init%fdt2_bcl(I)*q_df(3,I,k)
            tempv_s = q_df_pred(3,I,k) - init%fdt2_bcl(I)*q_df(2,I,k)
            q_df_pred(2,I,k) =  init%a_bcl(I)*tempu_s + init%b_bcl(I)*tempv_s
            q_df_pred(3,I,k) = -init%b_bcl(I)*tempu_s + init%a_bcl(I)*tempv_s
         end do
      end do
      !$acc end parallel loop
   else
      ! Sphere: (I + omega K_r)^-1, K_r the cross product with kvector
      !$acc parallel loop gang collapse(2) &
      !$acc    present(init%kvector, init%fdt2_bcl, q_df_pred, q_df) &
      !$acc    private(rl, rm, rn, omg, Px, Py, Pz, d_inv)
      do k = 1, inp%nlayers
         do I = 1, G%npoin
            rl    = init%kvector(1,I)
            rm    = init%kvector(2,I)
            rn    = init%kvector(3,I)
            omg   = init%fdt2_bcl(I)
            Px    = q_df_pred(2,I,k) + omg*(rn*q_df(3,I,k) - rm*q_df(4,I,k))
            Py    = q_df_pred(3,I,k) + omg*(rl*q_df(4,I,k) - rn*q_df(2,I,k))
            Pz    = q_df_pred(4,I,k) + omg*(rm*q_df(2,I,k) - rl*q_df(3,I,k))
            d_inv = 1.0 / (1.0 + omg**2)
            q_df_pred(2,I,k) = (Px - omg*(rm*Pz - rn*Py)) * d_inv
            q_df_pred(3,I,k) = (Py - omg*(rn*Px - rl*Pz)) * d_inv
            q_df_pred(4,I,k) = (Pz - omg*(rl*Py - rm*Px)) * d_inv
         end do
      end do
      !$acc end parallel loop
   end if

   call layer_mom_boundary_df(G, inp, b, mf, init, q_df_pred)

   ! Floor thickness before extract_velocity
   call poslimiter(b, G, inp, mt, q_df_pred, init%alpha_mlswe)

   ! Barotropic-baroclinic velocity consistency
   call extract_velocity(G, inp, b, mt, tsp, init, bcl, bcl%uv_df, q_df_pred, qb_df)
   !$acc kernels present(q_df_pred, bcl%uv_df)
   q_df_pred(2,:,:) = bcl%uv_df(1,:,:) * q_df_pred(1,:,:)
   q_df_pred(3,:,:) = bcl%uv_df(2,:,:) * q_df_pred(1,:,:)
   if (has_w) q_df_pred(4,:,:) = bcl%uv_df(3,:,:) * q_df_pred(1,:,:)
   !$acc end kernels

   ! Corrector: BTP again from t=n with the averaged qprime, then continuity and momentum

   ! Primed predicted state, before restoring the old BTP state
   call extract_qprime_df_face(G, inp, b, mt, tsp, init, bcl, qprime_df_pred, q_df_pred, qb_df)

   ! Held BTP Laplacian: corrector at the time-centred state, as the layer forcing
   if (inp%lbtp_visc_held) then
      !$acc kernels present(bcl%qb_visc_df, bcl%qbp_df, qb_df)
      bcl%qb_visc_df = 0.5*(bcl%qbp_df + qb_df)
      !$acc end kernels
   end if

   !$acc kernels present(qb_df, bcl%qbp_df)
   qb_df = bcl%qbp_df
   !$acc end kernels

   ! Time-centred layer forcing
   !$acc kernels present(bcl%qprime_df, qprime_df_pred)
   bcl%qprime_df = 0.5*(qprime_df_pred + bcl%qprime_df)
   !$acc end kernels

   ! Layer coefficients (collocated BTP: only for the viscosity)
   if (.not. inp%btp_collocation .or. inp%method_visc > 0) &
      call btp_bcl_coeffs_qdf(G, inp, b, tsp, bcl, btp, bcl%qprime_df, init%alpha_mlswe, init%pbprime_df)
   call ape_stage(G, b, inp, mf, par, ref, tsp, init%alpha_mlswe, init%zbot_df, q_df_pred)
   call ti_barotropic_ssprk_mlswe(G, inp, b, mf, par, init, ref, mpic, mt, tsp, btp, qb_df, bcl%qprime_df, inp%dt_btp, &
                                  bcl%qb_visc_df)

   ! Layer continuity
   call layer_mass_rhs(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, rhs_dp, bcl%qprime_df)

   ! Update layer thickness
   !$acc kernels present(q_df, rhs_dp)
   q_df(1,:,:) = q_df(1,:,:) + inp%dt*rhs_dp
   !$acc end kernels

   ! Limit the corrected thickness (scratch state; momentum stays at t=n)
   !$acc kernels present(q_df_temp,q_df)
   q_df_temp=q_df
   !$acc end kernels
   call poslimiter(b,G,inp,mt,q_df_temp,init%alpha_mlswe)
   !$acc wait(1)   ! poslimiter runs on queue 1
   !$acc kernels present(q_df_temp,q_df)
   q_df(1,:,:)=q_df_temp(1,:,:)
   !$acc end kernels
   call check_layer_thickness(b, G, inp, q_df, 'ti_2levels_bcl', 0)

   !$acc parallel loop gang vector                                          &
   !$acc    present(dp_norm_inv, init%pbprime_df, q_df, bcl%qprime_df, qprime_df_n) &
   !$acc    private(k, dsum)
   do I = 1, G%npoin
      dsum = 0.0
      !$acc loop seq
      do k = 1, inp%nlayers
         dsum = dsum + q_df(1,I,k)
      end do
      dp_norm_inv(I) = init%pbprime_df(I) / dsum
      !$acc loop seq
      do k = 1, inp%nlayers
         ! Averaged dp' for the pressure gradient
         bcl%qprime_df(1,I,k) = 0.5*(q_df(1,I,k) * dp_norm_inv(I) + qprime_df_n(1,I,k))
      end do
   end do
   !$acc end parallel loop

   ! Layer momentum (create_rhs_bcl; mass row unused)
   call create_rhs_bcl(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, bcl%rhs_bcl, bcl%qprime_df, q_df)

   ! Explicit momentum update into q_df_temp (q_df still at t=n for the rotation)
   !$acc kernels present(q_df_temp, q_df, bcl%rhs_bcl)
   q_df_temp(2,:,:) = q_df(2,:,:) + inp%dt*bcl%rhs_bcl(2,:,:)
   q_df_temp(3,:,:) = q_df(3,:,:) + inp%dt*bcl%rhs_bcl(3,:,:)
   if (has_w) q_df_temp(4,:,:) = q_df(4,:,:) + inp%dt*bcl%rhs_bcl(4,:,:)
   !$acc end kernels

   ! Semi-implicit Coriolis rotation (corrector)
   if (.not. has_w) then
      !$acc parallel loop gang collapse(2) &
      !$acc    present(init%fdt2_bcl, init%a_bcl, init%b_bcl, q_df_temp, q_df) &
      !$acc    private(tempu_s, tempv_s)
      do k = 1, inp%nlayers
         do I = 1, G%npoin
            tempu_s = q_df_temp(2,I,k) + init%fdt2_bcl(I)*q_df(3,I,k)
            tempv_s = q_df_temp(3,I,k) - init%fdt2_bcl(I)*q_df(2,I,k)
            q_df(2,I,k) =  init%a_bcl(I)*tempu_s + init%b_bcl(I)*tempv_s
            q_df(3,I,k) = -init%b_bcl(I)*tempu_s + init%a_bcl(I)*tempv_s
         end do
      end do
      !$acc end parallel loop
   else
      !$acc parallel loop gang collapse(2) &
      !$acc    present(init%kvector, init%fdt2_bcl, q_df_temp, q_df) &
      !$acc    private(rl, rm, rn, omg, Px, Py, Pz, d_inv)
      do k = 1, inp%nlayers
         do I = 1, G%npoin
            rl    = init%kvector(1,I)
            rm    = init%kvector(2,I)
            rn    = init%kvector(3,I)
            omg   = init%fdt2_bcl(I)
            Px    = q_df_temp(2,I,k) + omg*(rn*q_df(3,I,k) - rm*q_df(4,I,k))
            Py    = q_df_temp(3,I,k) + omg*(rl*q_df(4,I,k) - rn*q_df(2,I,k))
            Pz    = q_df_temp(4,I,k) + omg*(rm*q_df(2,I,k) - rl*q_df(3,I,k))
            d_inv = 1.0 / (1.0 + omg**2)
            q_df(2,I,k) = (Px - omg*(rm*Pz - rn*Py)) * d_inv
            q_df(3,I,k) = (Py - omg*(rn*Px - rl*Pz)) * d_inv
            q_df(4,I,k) = (Pz - omg*(rl*Py - rm*Px)) * d_inv
         end do
      end do
      !$acc end parallel loop
   end if

   call layer_mom_boundary_df(G, inp, b, mf, init, q_df)

   ! Floor thickness before extract_velocity
   call poslimiter(b, G, inp, mt, q_df, init%alpha_mlswe)

   ! Barotropic-baroclinic velocity consistency
   call extract_velocity(G, inp, b, mt, tsp, init, bcl, bcl%uv_df, q_df, qb_df)
   !$acc kernels present(q_df, bcl%uv_df)
   q_df(2,:,:) = bcl%uv_df(1,:,:) * q_df(1,:,:)
   q_df(3,:,:) = bcl%uv_df(2,:,:) * q_df(1,:,:)
   if (has_w) q_df(4,:,:) = bcl%uv_df(3,:,:) * q_df(1,:,:)
   !$acc end kernels

   !$acc end data

   ! Implicit inter-layer viscosity (ad_mlswe > 0), once per step
   call bcl_apply_implicit_vertical_viscosity(G, inp, b, mf, init, tsp, mt, bcl, q_df, qb_df)

end subroutine ti_2levels_bcl
