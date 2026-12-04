! ===========================================================================================================================
! LSRK3 (Wicker & Skamarock, 2002) time integration for the baroclinic (BCL) mode:
!   phi^(n+1/3) = phi^n + (dt/3) * F(phi^n)
!   phi^(n+1/2) = phi^n + (dt/2) * F(phi^(n+1/3))
!   phi^(n+1)   = phi^n + dt     * F(phi^(n+1/2))
!   Author: Yao Gahounzo
!   COAPS, Florida State University
! ==========================================================================================================================

subroutine ti_lsrk3_bcl(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, q_df, qb_df)

  use mod_grid,              only: grid
  use mod_input,             only: input
  use mod_basis,             only: basis
  use mod_face,              only: face_CS
  use mod_parallel,          only: parallel_CS
  use mod_initial,           only: initial
  use mod_ref,               only: mref
  use mod_mpi_communicator,  only: mpi_communicator
  use mod_metrics,           only: metrics
  use mod_tensor,            only: tensor_CS
  use mod_variables,         only: bcl_CS, btp_CS
  use mod_splitting,         only: create_rhs_bcl
  use mod_btp_colloc,        only: btp_colloc_set_etacor
  use mod_rk_mlswe,          only: ti_barotropic_ssprk_mlswe
  use mod_barotropic_terms,  only: btp_bcl_coeffs_qdf
  use mod_ape,               only: ape_stage
  use mod_layer_terms,       only: extract_qprime_df_face, layer_mom_boundary_df, extract_velocity
  use mod_initial_mlswe,    only: poslimiter, check_layer_thickness
  use mod_create_rhs_mlswe, only: bcl_apply_implicit_vertical_viscosity

  implicit none

  type(grid),             intent(in)    :: G
  type(input),            intent(in)    :: inp
  type(basis),            intent(in)    :: b
  type(face_CS),          intent(in)    :: mf
  type(parallel_CS),      intent(in)    :: par
  type(initial),          intent(inout) :: init
  type(mref),             intent(inout) :: ref
  type(mpi_communicator), intent(inout) :: mpic
  type(metrics),          intent(in)    :: mt
  type(tensor_CS),        intent(in)    :: tsp
  type(bcl_CS),           intent(inout) :: bcl
  type(btp_CS),           intent(inout) :: btp

  real, dimension(inp%nvar_btp,G%npoin),             intent(inout) :: qb_df
  real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(inout) :: q_df

  integer :: k, ik, I, nominal_N_btp
  real :: dtt, dt_btp_in
  logical :: has_w
  real, parameter :: lsrk3_beta(3) = (/ 1.0/3.0, 1.0/2.0, 1.0 /)

  has_w = (inp%nvar_bcl == 4) ! sphere: w carried

  nominal_N_btp = init%N_btp ! ES changes it per stage

  ! Stage-0 qb_df
  !$acc kernels default(present) async(1) present(bcl%qbp_df, qb_df)
  bcl%qbp_df = qb_df
  !$acc end kernels

  ! Stage-0 layer state
  !$acc kernels default(present) async(1) present(bcl%q0_df, q_df)
  bcl%q0_df = q_df
  !$acc end kernels

  ! Collocated BTP: eta_cor mass source for this step
  if (inp%btp_collocation) call btp_colloc_set_etacor(G, inp, mt, btp, q_df, qb_df)

  do ik = 1, 3

    dtt = inp%dt * lsrk3_beta(ik)

    ! Baroclinic primed variables
    call extract_qprime_df_face(G, inp, b, mt, tsp, init, bcl, bcl%qprime_df, q_df, qb_df)
    ! Layer coefficients (collocated BTP: only for the viscosity)
    if (.not. inp%btp_collocation .or. inp%method_visc > 0) &
      call btp_bcl_coeffs_qdf(G, inp, b, tsp, bcl, btp, bcl%qprime_df, init%alpha_mlswe, init%pbprime_df)
    ! Chen APE force (c_APE > 0)
    call ape_stage(G, b, inp, mf, par, ref, tsp, init%alpha_mlswe, init%zbot_df, q_df)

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
      ! ES: BTP from stage-0 qb_df each stage
      !$acc kernels default(present) async(1) present(qb_df, bcl%qbp_df)
      qb_df      = bcl%qbp_df
      !$acc end kernels
      init%N_btp = max(1, ceiling(dtt / inp%dt_btp))
      dt_btp_in = dtt / real(init%N_btp)
      call ti_barotropic_ssprk_mlswe(G, inp, b, mf, par, init, ref, mpic, mt, tsp, btp, &
                                      qb_df, bcl%qprime_df, dt_btp_in, bcl%qb_visc_df)
    endif

    ! Baroclinic RHS
    call create_rhs_bcl(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, bcl%rhs_bcl, bcl%qprime_df, q_df)

    ! LSRK3 update q = q0 + dtt*rhs
    !$acc parallel loop default(present) gang vector collapse(2) async(1) present(q_df, bcl%q0_df, bcl%rhs_bcl) &
    !$acc    firstprivate(dtt, has_w)
    do k = 1, inp%nlayers
      do I = 1, G%npoin
        q_df(1,I,k) = bcl%q0_df(1,I,k) + dtt * bcl%rhs_bcl(1,I,k)
        q_df(2,I,k) = bcl%q0_df(2,I,k) + dtt * bcl%rhs_bcl(2,I,k)
        q_df(3,I,k) = bcl%q0_df(3,I,k) + dtt * bcl%rhs_bcl(3,I,k)
        if (has_w) q_df(4,I,k) = bcl%q0_df(4,I,k) + dtt * bcl%rhs_bcl(4,I,k)
      end do
    end do
    !$acc end parallel loop

    ! Wall BCs: enforce zero normal momentum at the wall (u.n = 0) and zero tangential
    call layer_mom_boundary_df(G, inp, b, mf, init, q_df)

    ! Floor thickness before extract_velocity
    call poslimiter(b, G, inp, mt, q_df, init%alpha_mlswe)

    ! Baroclinic velocity
    call extract_velocity(G, inp, b, mt, tsp, init, bcl, bcl%uv_df, q_df, qb_df)

    ! Momentum from the corrected velocity
    !$acc parallel loop default(present) gang vector collapse(2) async(1) present(q_df, bcl%uv_df) &
    !$acc    firstprivate(has_w)
    do k = 1, inp%nlayers
      do I = 1, G%npoin
        q_df(2,I,k) = bcl%uv_df(1,I,k) * q_df(1,I,k)
        q_df(3,I,k) = bcl%uv_df(2,I,k) * q_df(1,I,k)
        if (has_w) q_df(4,I,k) = bcl%uv_df(3,I,k) * q_df(1,I,k)
      end do
    end do
    !$acc end parallel loop

    ! Positivity limiter
    call poslimiter(b, G, inp, mt, q_df, init%alpha_mlswe)

    call check_layer_thickness(b, G, inp, q_df, 'ti_lsrk3_bcl', ik)

  end do

  init%N_btp = nominal_N_btp

  ! Implicit inter-layer viscosity (ad_mlswe > 0), once per step
  call bcl_apply_implicit_vertical_viscosity(G, inp, b, mf, init, tsp, mt, bcl, q_df, qb_df)

  ! Queue 1 work of the step done before returning
  !$acc wait(1)

end subroutine ti_lsrk3_bcl
