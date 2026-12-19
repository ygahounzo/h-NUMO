! ===========================================================================================================================
! This module contains the routines for the predictor-corrector (for baroclinic) and the RK35 time integration (for barotropic) methods
!   Author: Yao Gahounzo
!   Computing PhD
!   Boise State University
!   Date: October 27, 2023
! ==========================================================================================================================

subroutine ti_rk3_bcl(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, q_df, qb_df)

  ! q: layer variable dp, u*dp, v*dp at quad points and their face values: q_face
  ! q_df : layer variable dp, u*dp, v*dp at nodal (dof) point
  ! qprime: value dp', u' and v' at quad points and their face values: qprime_face
  ! qb : barotopic variable pb, pb_pert = pb'*eta, ub*pb, vb*pb at quad points and their face values: qb_face
  ! qb_df: : barotopic variable pb, pb_pert = pb'*eta, ub*pb, vb*pb at nodal points
  ! qprime_df: value dp', u' and v' at nodal points
  ! qp_df_out: output variable, thickness h_k, velocity u_k,v_k, free surface ssh

  use mod_grid,              only: grid
  use mod_input,             only: input
  use mod_basis,             only: basis
  use mod_face,              only: face_CS
  use mod_parallel,          only: parallel_CS
  use mod_initial,           only: initial
  use mod_ref,               only: mref
  use mod_mpi_communicator,  only: mpi_communicator
  use mod_metrics,           only: metrics
  use mod_tensor,         only: tensor_CS
  use mod_variables,         only: bcl_CS, btp_CS
  use mod_splitting,         only: create_rhs_bcl
  use mod_rk_mlswe,          only: ti_barotropic_ssprk_mlswe
  use mod_barotropic_terms,  only: btp_bcl_coeffs_qdf
  use mod_ape,               only: ape_stage
  use mod_layer_terms,       only: extract_qprime_df_face, layer_mom_boundary_df, extract_velocity
  use mod_initial_mlswe,    only: poslimiter, check_layer_thickness
  use mod_create_rhs_mlswe, only: bcl_apply_implicit_vertical_viscosity
  use mod_btp_colloc,        only: btp_colloc_set_etacor

  implicit none

  type(grid),             intent(in)    :: G
  type(input),            intent(in)    :: inp
  type(basis),            intent(in)    :: b
  type(face_CS),          intent(in)    :: mf
  type(parallel_CS),      intent(in)    :: par
  type(initial),          intent(inout) :: init
  type(mref),             intent(inout) :: ref
  type(mpi_communicator), intent(inout)    :: mpic
  type(metrics),          intent(in)    :: mt
  type(tensor_CS),        intent(in)    :: tsp
  type(bcl_CS),           intent(inout) :: bcl
  type(btp_CS),           intent(inout) :: btp

  real, dimension(inp%nvar_btp,G%npoin),             intent(inout) :: qb_df
  real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(inout) :: q_df

  integer :: k, ik, I
  real :: dtt, a1, a2
  logical :: has_w

  has_w = (inp%nvar_bcl == 4) ! sphere: w carried

  ! Stage-0 qb_df
  !$acc kernels present(bcl%qbp_df, qb_df)
  bcl%qbp_df = qb_df
  !$acc end kernels

  ! Collocated BTP: eta_cor mass source for this step
  if (inp%btp_collocation) call btp_colloc_set_etacor(G, inp, mt, btp, q_df, qb_df)

  ! Stage-0 layer state
  !$acc kernels present(bcl%q0_df, bcl%q1_df, q_df)
  bcl%q0_df = q_df
  bcl%q1_df = q_df
  !$acc end kernels

  do ik = 1, inp%kstages_bcl

    ! SSPRK coefficients
    dtt = inp%dt * init%ssprk_beta_bcl(ik)
    a1  = init%ssprk_a_bcl(ik,1)
    a2  = init%ssprk_a_bcl(ik,2)

    ! Baroclinic primed variables
    call extract_qprime_df_face(G, inp, b, mt, tsp, init, bcl, bcl%qprime_df, bcl%q1_df, qb_df)

    ! Layer coefficients (collocated BTP: only for the viscosity)
    if (.not. inp%btp_collocation .or. inp%method_visc > 0) &
      call btp_bcl_coeffs_qdf(G, inp, b, tsp, bcl, btp, bcl%qprime_df, init%alpha_mlswe, init%pbprime_df)
    ! Chen APE force (c_APE > 0)
    call ape_stage(G, b, inp, mf, par, ref, tsp, init%alpha_mlswe, init%zbot_df, bcl%q1_df)

    ! Held BTP Laplacian: the stage state, as for the layer coefficients above
    if (inp%lbtp_visc_held) then
      !$acc kernels present(bcl%qb_visc_df, qb_df)
      bcl%qb_visc_df = qb_df
      !$acc end kernels
    end if

    if (ik == 1 .and. inp%rk_bcl_FS) then
      ! FS: BTP at stage 1 only
      call ti_barotropic_ssprk_mlswe(G, inp, b, mf, par, init, ref, mpic, mt, tsp, btp, &
                                      qb_df, bcl%qprime_df, inp%dt_btp, bcl%qb_visc_df)

    elseif (.not. inp%rk_bcl_FS) then
      ! ES: BTP over the full dt from stage-0 qb_df
      !$acc kernels present(qb_df, bcl%qbp_df)
      qb_df      = bcl%qbp_df
      !$acc end kernels
      call ti_barotropic_ssprk_mlswe(G, inp, b, mf, par, init, ref, mpic, mt, tsp, btp, &
                                      qb_df, bcl%qprime_df, inp%dt_btp, bcl%qb_visc_df)
    endif

    ! Baroclinic RHS
    call create_rhs_bcl(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, bcl%rhs_bcl, bcl%qprime_df, bcl%q1_df)

    ! SSPRK update q = a1*q0 + a2*q1 + dt*rhs
    !$acc parallel loop gang vector collapse(2) present(q_df, bcl%q0_df, bcl%q1_df, bcl%rhs_bcl) &
    !$acc    firstprivate(a1, a2, dtt, has_w)
    do k = 1, inp%nlayers
      do I = 1, G%npoin
        q_df(1,I,k) = a1*bcl%q0_df(1,I,k) + a2*bcl%q1_df(1,I,k) + dtt*bcl%rhs_bcl(1,I,k)
        q_df(2,I,k) = a1*bcl%q0_df(2,I,k) + a2*bcl%q1_df(2,I,k) + dtt*bcl%rhs_bcl(2,I,k)
        q_df(3,I,k) = a1*bcl%q0_df(3,I,k) + a2*bcl%q1_df(3,I,k) + dtt*bcl%rhs_bcl(3,I,k)
        if (has_w) q_df(4,I,k) = a1*bcl%q0_df(4,I,k) + a2*bcl%q1_df(4,I,k) + dtt*bcl%rhs_bcl(4,I,k)
      end do
    end do
    !$acc end parallel loop

    ! Wall boundary condition
    call layer_mom_boundary_df(G, inp, b, mf, init, q_df)

    ! Floor thickness before extract_velocity
    call poslimiter(b, G, inp, mt, q_df, init%alpha_mlswe)

    ! Baroclinic velocity
    call extract_velocity(G, inp, b, mt, tsp, init, bcl, bcl%uv_df, q_df, qb_df)

    ! Momentum from the corrected velocity
    !$acc parallel loop gang vector collapse(2) present(q_df, bcl%uv_df) firstprivate(has_w)
    do k = 1, inp%nlayers
      do I = 1, G%npoin
        q_df(2,I,k) = bcl%uv_df(1,I,k) * q_df(1,I,k)
        q_df(3,I,k) = bcl%uv_df(2,I,k) * q_df(1,I,k)
        if (has_w) q_df(4,I,k) = bcl%uv_df(3,I,k) * q_df(1,I,k)
      end do
    end do
    !$acc end parallel loop

    ! Zhang-Shu positivity limiter
    call poslimiter(b, G, inp, mt, q_df, init%alpha_mlswe)

    call check_layer_thickness(b, G, inp, q_df, 'ti_rk3_bcl', ik)

    ! Save the stage result
    !$acc kernels present(bcl%q1_df, q_df)
    bcl%q1_df = q_df
    !$acc end kernels

  end do

  ! Implicit inter-layer viscosity (ad_mlswe > 0), once per step
  call bcl_apply_implicit_vertical_viscosity(G, inp, b, mf, init, tsp, mt, bcl, q_df, qb_df)

end subroutine ti_rk3_bcl
