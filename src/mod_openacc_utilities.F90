module mod_openacc_utilities

   use openacc
   use mod_mpi_utilities
   use mod_grid,      only: grid
   use mod_basis,     only: basis
   use mod_initial,   only: initial
   use mod_metrics,   only: metrics
   use mod_face,      only: face_CS
   use mod_tensor,    only: tensor_CS
   use mod_variables, only: btp_CS, bcl_CS
   use mod_parallel,  only: parallel_CS
   use mod_ref,       only: mref

   implicit none

   integer :: numgpu, igpu
   logical :: is_openacc_initialized = .false.
   logical :: acc_data_on = .false.   ! openacc_enter_data done, openacc_exit_data not yet

   public :: numgpu, igpu
   public :: openacc_initialize, openacc_enter_data, openacc_exit_data, acc_scale_slice
   public :: acc_data_on

   ! Chunks per array for acc_scale_slice (gangs per array)
   integer, parameter, public :: acc_nchunk = 64

contains

   ! =========================================================================
   subroutine openacc_initialize(par)
      ! =========================================================================
      !  Assigns each MPI rank a GPU (round-robin) and prints a diagnostic line.
      !  Must be called after MPI_Init and before any OpenACC data regions.
      ! =========================================================================
      type(parallel_CS), intent(in) :: par

#ifdef _OPENACC
      numgpu = acc_get_num_devices(acc_device_nvidia)
      if (numgpu <= 0) then
         print *, 'Error in openacc_initialize: no NVIDIA GPUs found, numgpu = ', numgpu
         call exit(-99)
      end if

      ! mod(irank, numgpu) is always in [0, numgpu-1] because irank >= 0
      ! and numgpu > 0 — no need to check igpu < 0 afterwards.
      igpu = mod(irank, numgpu)
      call acc_set_device_num(igpu, acc_device_nvidia)

      is_openacc_initialized = .true.

      print *, '------------------------------------------'
      write(*,'("irank igpu nproc numgpu = ",4(i7,1x))') irank, igpu, par%nproc, numgpu
      print *, '------------------------------------------'
#endif
   end subroutine openacc_initialize

   ! =========================================================================
   subroutine openacc_enter_data(G, b, mf, btp, bcl, init, tsp, mt, par, ref)
      ! =========================================================================
      !  Uploads all static/read-only type-member arrays to the GPU once at startup.
      !  Read-write accumulation arrays (btp, bcl) are also entered here so
      !  they persist across barotropic substep calls.
      !
      !  All transfers below are synchronous (run once at startup, on the
      !  default queue); the trailing !$acc wait is a defensive no-op that
      !  simply confirms everything is resident before the first kernel launch.
      ! =========================================================================
      use mod_bc, only: bc_count, bc_list

      implicit none

      type(grid),        intent(in) :: G
      type(basis),       intent(in) :: b
      type(face_CS),     intent(in) :: mf
      type(btp_CS),      intent(in) :: btp
      type(bcl_CS),      intent(in) :: bcl
      type(initial),     intent(in) :: init
      type(tensor_CS),   intent(in) :: tsp
      type(metrics),     intent(in) :: mt
      type(parallel_CS), intent(in) :: par
      type(mref),        intent(in) :: ref

      ! NVHPC two-step deep copy: first copyin the parent struct (puts scalars
      ! and array descriptors on the device), then copyin each allocatable
      ! member array (creates device memory and patches device-side descriptors).
      ! Without the first step, kernel access to struct%array dereferences an
      ! invalid device pointer and causes CUDA error 700.

      ! mod_basis (scalar members are firstprivate in each kernel — NOT entered)
      !$acc enter data copyin(b)
      !$acc enter data copyin(b%dpsix, b%dpsiy, b%dpsiz,                       &
      !$acc                   b%dpsix_tr, b%dpsiy_tr, b%dpsiz_tr)
      !$acc enter data copyin(b%dpsiqx, b%dpsiqy, b%dpsiqz, b%psiq)
      !$acc enter data copyin(b%psiqx, b%psiqy)
      !$acc enter data copyin(b%psi)
      !$acc enter data copyin(b%wglx, b%wgly)

      ! mod_grid
      !$acc enter data copyin(G)
      !$acc enter data copyin(G%intma, G%face, G%intma_table, G%face_type)
      ! DG quad-point index (allocated for DG grids only)
      if (allocated(G%intma_dg_quad)) then
         !$acc enter data copyin(G%intma_dg_quad)
      end if

      ! mod_tensor
      !$acc enter data copyin(tsp)
      !$acc enter data copyin(tsp%wjac, tsp%psih, tsp%dpsidx, tsp%dpsidy,     &
      !$acc                   tsp%indexq,  tsp%indexq_e,                       &
      !$acc                   tsp%wjac_df, tsp%delta_sq_df, tsp%psih_df, tsp%dpsidx_df, &
      !$acc                   tsp%dpsidy_df, tsp%index_df, tsp%index_df_elt)
      ! Sphere vertical-momentum gradient terms (dpsidz*): populated on host
      ! at init in mod_tensor.F90 before any kernel runs, same as dpsidx/dpsidy.
      !$acc enter data copyin(tsp%dpsidz, tsp%dpsidz_x, tsp%dpsidz_y,          &
      !$acc                   tsp%dpsidz_z, tsp%dpsidz_df, tsp%dpsidz_df_x,    &
      !$acc                   tsp%dpsidz_df_y, tsp%dpsidz_df_z)

      ! mod_initial
      !$acc enter data copyin(init)
      !$acc enter data copyin(init%kvector, init%coriolis_constant)
      !$acc enter data copyin(init%q_df, init%pbprime_df,                      &
      !$acc                   init%qb_df)
      !$acc enter data copyin(init%alpha_mlswe, init%pbprime_df_face,          &
      !$acc                   init%zbot_df, init%tau_wind_df, init%zbot_face,  &
      !$acc                   init%grad_zbot_quad, init%grad_zbot_df,          &
      !$acc                   init%coriolis_3d_quad, init%z_interface_initial)
      !$acc enter data copyin(init%tau_wind, init%coriolis_df,                 &
      !$acc                   init%coriolis_quad, init%fdt_bcl, init%fdt2_bcl, &
      !$acc                   init%a_bcl, init%b_bcl)

      ! mod_metrics
      !$acc enter data copyin(mt)
      !$acc enter data copyin(mt%ksi_x, mt%ksi_y, mt%ksi_z,                   &
      !$acc                   mt%eta_x, mt%eta_y, mt%eta_z,                    &
      !$acc                   mt%zeta_x, mt%zeta_y, mt%zeta_z,                 &
      !$acc                   mt%jac, mt%xjac, mt%massinv)
      !$acc enter data copyin(mt%ksiq_x, mt%ksiq_y, mt%ksiq_z,                &
      !$acc                   mt%etaq_x, mt%etaq_y, mt%etaq_z,                 &
      !$acc                   mt%zetaq_x, mt%zetaq_y, mt%zetaq_z, mt%jacq)

      ! mod_face
      !$acc enter data copyin(mf)
      !$acc enter data copyin(mf%imapl, mf%imapr, mf%normal_vector,           &
      !$acc                   mf%normal_vector_q, mf%jac_faceq, mf%jac_face)
      !$acc enter data copyin(mf%face_I)
      !$acc enter data copyin(mf%face_half, mf%face_half_r, mf%psiq_face, mf%psig_face)

      ! mod_variables (btp_CS)
      !$acc enter data copyin(btp)
      !$acc enter data copyin(btp%qb_df, btp%rhs_btp, btp%rhs_btp_visc)
      !$acc enter data create(btp%nu_smag, btp%lap_flux_df)
      !$acc enter data create(btp%qb0_df, btp%qb2_df)
      !$acc enter data copyin(btp%ope_ave, btp%H_ave, btp%Qu_ave, btp%Qv_ave, &
      !$acc                   btp%Qw_ave,                                      &
      !$acc                   btp%ope2_ave, btp%ope2_ave_df,      &
      !$acc                   btp%btp_mass_flux_ave, btp%uvb_ave,              &
      !$acc                   btp%ope2_face_ave)
      !$acc enter data copyin(btp%one_plus_eta_edge_2_ave, btp%H_face_ave,     &
      !$acc                   btp%tau_wind_ave, btp%tau_bot_ave,               &
      !$acc                   btp%uvb_face_ave)
      !$acc enter data copyin(btp%btp_mass_flux_face_ave, btp%ope_face_ave,    &
      !$acc                   btp%Qu_face_ave, btp%Qv_face_ave,                &
      !$acc                   btp%Qw_face_ave)
      !$acc enter data copyin(btp%uvb_ave_df, btp%btp_dpp_graduvw,             &
      !$acc                   btp%pbprime_visc)
      !$acc enter data create(btp%pbprime_visc_scaled, btp%btp_dpp_graduvw_scaled)
      !$acc enter data copyin(btp%graduvb_ave, btp%graduvb_face_ave)
      !$acc enter data create(btp%bcl_H, btp%bcl_flux, btp%bcl_btp_flux, btp%pbq)
      !$acc enter data create(btp%F_vol, btp%qb_T, btp%flux_face_q)
      ! Collocated BTP (btp_collocation): nodal and face-node arrays
      if (allocated(btp%bcl_H_df)) then
         !$acc enter data create(btp%bcl_H_df, btp%bcl_flux_df, btp%bcl_btp_flux_df,          &
         !$acc                   btp%ope_ave_df, btp%Qu_ave_df, btp%Qv_ave_df, btp%Qw_ave_df, &
         !$acc                   btp%tau_bot_ave_df, btp%btp_mass_flux_ave_df,                &
         !$acc                   btp%btp_mass_flux_face_ave_df, btp%Qu_face_ave_df,           &
         !$acc                   btp%Qv_face_ave_df, btp%Qw_face_ave_df,                      &
         !$acc                   btp%ope_face_ave_df, btp%ope2_face_ave_df,                   &
         !$acc                   btp%one_plus_eta_edge_2_ave_df, btp%uvb_face_ave_df,         &
         !$acc                   btp%bcl_pprime_df, btp%bcl_dalpha,                           &
         !$acc                   btp%colloc_flux_df, btp%ope_pp_df,                            &
         !$acc                   btp%colloc_jac_df, btp%colloc_h_e, btp%colloc_h_n)
         !$acc enter data copyin(btp%bcl_pprime_face_df, btp%flux_match_df, btp%flux_match_face_df, &
         !$acc                   btp%colloc_face_flux_df, btp%colloc_gather_df)
      end if
      !$acc enter data copyin(btp%etacor_src_df)

      ! mod_variables (bcl_CS)
      !$acc enter data copyin(bcl)
      !$acc enter data create(bcl%rhs_bcl)
      !$acc enter data create(bcl%rhs_visc_bcl)
      !$acc enter data copyin(bcl%q_df)
      !$acc enter data copyin(bcl%qprime_df, bcl%dpprime_visc, bcl%dpp_graduvw, &
      !$acc                   bcl%dpp_uvp)
      !$acc enter data create(bcl%dpprime_visc_scaled, bcl%dpp_graduvw_scaled)
      !$acc enter data create(bcl%q0_df, bcl%q1_df, bcl%uv_df, bcl%qbp_df, bcl%qb_visc_df)
      !$acc enter data create(bcl%nu_smag)
      !$acc enter data create(bcl%F_bcl)
      !$acc enter data create(bcl%ev_dp, bcl%ev_max, bcl%ev_bc,                 &
      !$acc                   bcl%ev_ctd, bcl%ev_mdp, bcl%ev_r)
      !$acc enter data create(bcl%sf_z, bcl%sf_pep, bcl%sf_pem, bcl%sf_zep,     &
      !$acc                   bcl%sf_zem, bcl%sf_hl, bcl%sf_hr, bcl%sf_mdl,     &
      !$acc                   bcl%sf_mdr, bcl%sf_H, bcl%sf_fdp, bcl%sf_fu,      &
      !$acc                   bcl%sf_fv, bcl%sf_fw, bcl%sf_gl, bcl%sf_gr, bcl%sf_bd,  &
      !$acc                   bcl%gather_start, bcl%gather_list)
      ! dry_flg is written first by find_dry_elements (not host-initialized) --
      ! create, not copyin, matching nu_smag/rhs_bcl above.
      !$acc enter data create(bcl%dry_flg)

      ! mod_ref
      ! recv_data is a receive buffer: allocate on device, no initial copy needed.
      ! q_send/q_recv hold packed MPI boundary data; updated each sub-step via
      ! !$acc update device after unpack so create_nbhs_face_df can run on GPU.
      !$acc enter data copyin(ref)
      !$acc enter data create(ref%recv_data)
      !$acc enter data copyin(ref%q_send, ref%q_recv)
      !$acc enter data create(ref%send_data_dg)
      !$acc enter data create(ref%recv_data_dg)
      !$acc enter data create(ref%send_data_dg_lap)
      !$acc enter data create(ref%recv_data_dg_lap)
      !$acc enter data create(ref%q_send_lap, ref%q_recv_lap)
      !$acc enter data copyin(ref%face_pack_list)
      !$acc enter data create(ref%send_data_bcl, ref%recv_data_bcl)
      !$acc enter data create(ref%q_send_bcl, ref%q_recv_bcl)
      !$acc enter data create(ref%send_data_lap_bcl, ref%recv_data_lap_bcl)
      !$acc enter data create(ref%q_send_lap_bcl, ref%q_recv_lap_bcl)

      ! mod_parallel
      !$acc enter data copyin(par)
      !$acc enter data copyin(par%nbh_send_recv, par%num_send_recv, par%nbh_send_recv_multi)

      ! mod_bc
      !$acc enter data copyin(bc_count, bc_list)

      ! Block until all transfers complete before first kernel launch
      !$acc wait

      acc_data_on = .true.

   end subroutine openacc_enter_data

   ! =========================================================================
   subroutine openacc_exit_data(G, b, mf, btp, bcl, init, tsp, mt, par, ref)
      ! =========================================================================
      !  Frees the device copies made by openacc_enter_data (children before their
      !  parent struct), before the mesh arrays are rebuilt by a mesh adapt. No-op
      !  when the data are not on the device.
      ! =========================================================================
      use mod_bc, only: bc_count, bc_list

      implicit none

      type(grid),        intent(in) :: G
      type(basis),       intent(in) :: b
      type(face_CS),     intent(in) :: mf
      type(btp_CS),      intent(in) :: btp
      type(bcl_CS),      intent(in) :: bcl
      type(initial),     intent(in) :: init
      type(tensor_CS),   intent(in) :: tsp
      type(metrics),     intent(in) :: mt
      type(parallel_CS), intent(in) :: par
      type(mref),        intent(in) :: ref

      if (.not. acc_data_on) return

      !$acc wait

      ! mod_bc
      !$acc exit data delete(bc_count, bc_list)

      ! mod_parallel
      !$acc exit data delete(par%nbh_send_recv, par%num_send_recv, par%nbh_send_recv_multi)
      !$acc exit data delete(par)

      ! mod_ref
      !$acc exit data delete(ref%q_send_lap_bcl, ref%q_recv_lap_bcl)
      !$acc exit data delete(ref%send_data_lap_bcl, ref%recv_data_lap_bcl)
      !$acc exit data delete(ref%q_send_bcl, ref%q_recv_bcl)
      !$acc exit data delete(ref%send_data_bcl, ref%recv_data_bcl)
      !$acc exit data delete(ref%face_pack_list)
      !$acc exit data delete(ref%q_send_lap, ref%q_recv_lap)
      !$acc exit data delete(ref%recv_data_dg_lap)
      !$acc exit data delete(ref%send_data_dg_lap)
      !$acc exit data delete(ref%recv_data_dg)
      !$acc exit data delete(ref%send_data_dg)
      !$acc exit data delete(ref%q_send, ref%q_recv)
      !$acc exit data delete(ref%recv_data)
      !$acc exit data delete(ref)

      ! mod_variables (bcl_CS)
      !$acc exit data delete(bcl%dry_flg)
      !$acc exit data delete(bcl%sf_z, bcl%sf_pep, bcl%sf_pem, bcl%sf_zep, bcl%sf_zem, &
      !$acc              bcl%sf_hl, bcl%sf_hr, bcl%sf_mdl, bcl%sf_mdr, bcl%sf_H, bcl%sf_fdp, &
      !$acc              bcl%sf_fu, bcl%sf_fv, bcl%sf_fw, bcl%sf_gl, bcl%sf_gr, bcl%sf_bd, &
      !$acc              bcl%gather_start, bcl%gather_list)
      !$acc exit data delete(bcl%ev_dp, bcl%ev_max, bcl%ev_bc, bcl%ev_ctd, bcl%ev_mdp, &
      !$acc              bcl%ev_r)
      !$acc exit data delete(bcl%F_bcl)
      !$acc exit data delete(bcl%nu_smag)
      !$acc exit data delete(bcl%q0_df, bcl%q1_df, bcl%uv_df, bcl%qbp_df, bcl%qb_visc_df)
      !$acc exit data delete(bcl%dpprime_visc_scaled, bcl%dpp_graduvw_scaled)
      !$acc exit data delete(bcl%qprime_df, bcl%dpprime_visc, bcl%dpp_graduvw, bcl%dpp_uvp)
      !$acc exit data delete(bcl%q_df)
      !$acc exit data delete(bcl%rhs_visc_bcl)
      !$acc exit data delete(bcl%rhs_bcl)
      !$acc exit data delete(bcl)

      ! mod_variables (btp_CS)
      !$acc exit data delete(btp%etacor_src_df)
      if (allocated(btp%bcl_H_df)) then
         !$acc exit data delete(btp%bcl_pprime_face_df, btp%flux_match_df, &
         !$acc              btp%flux_match_face_df, btp%colloc_face_flux_df, &
         !$acc              btp%colloc_gather_df)
         !$acc exit data delete(btp%bcl_H_df, btp%bcl_flux_df, btp%bcl_btp_flux_df, &
         !$acc              btp%ope_ave_df, btp%Qu_ave_df, btp%Qv_ave_df, btp%Qw_ave_df, &
         !$acc              btp%tau_bot_ave_df, btp%btp_mass_flux_ave_df, &
         !$acc              btp%btp_mass_flux_face_ave_df, btp%Qu_face_ave_df, &
         !$acc              btp%Qv_face_ave_df, btp%Qw_face_ave_df, btp%ope_face_ave_df, &
         !$acc              btp%ope2_face_ave_df, btp%one_plus_eta_edge_2_ave_df, &
         !$acc              btp%uvb_face_ave_df, btp%bcl_pprime_df, btp%bcl_dalpha, &
         !$acc              btp%colloc_flux_df, btp%ope_pp_df, btp%colloc_jac_df, &
         !$acc              btp%colloc_h_e, btp%colloc_h_n)
      end if
      !$acc exit data delete(btp%F_vol, btp%qb_T, btp%flux_face_q)
      !$acc exit data delete(btp%bcl_H, btp%bcl_flux, btp%bcl_btp_flux, btp%pbq)
      !$acc exit data delete(btp%graduvb_ave, btp%graduvb_face_ave)
      !$acc exit data delete(btp%pbprime_visc_scaled, btp%btp_dpp_graduvw_scaled)
      !$acc exit data delete(btp%uvb_ave_df, btp%btp_dpp_graduvw, btp%pbprime_visc)
      !$acc exit data delete(btp%btp_mass_flux_face_ave, btp%ope_face_ave, btp%Qu_face_ave, &
      !$acc              btp%Qv_face_ave, btp%Qw_face_ave)
      !$acc exit data delete(btp%one_plus_eta_edge_2_ave, btp%H_face_ave, btp%tau_wind_ave, &
      !$acc              btp%tau_bot_ave, btp%uvb_face_ave)
      !$acc exit data delete(btp%ope_ave, btp%H_ave, btp%Qu_ave, btp%Qv_ave, btp%Qw_ave, &
      !$acc              btp%ope2_ave, btp%ope2_ave_df, btp%btp_mass_flux_ave, btp%uvb_ave, &
      !$acc              btp%ope2_face_ave)
      !$acc exit data delete(btp%qb0_df, btp%qb2_df)
      !$acc exit data delete(btp%nu_smag, btp%lap_flux_df)
      !$acc exit data delete(btp%qb_df, btp%rhs_btp, btp%rhs_btp_visc)
      !$acc exit data delete(btp)

      ! mod_face
      !$acc exit data delete(mf%face_half, mf%face_half_r, mf%psiq_face, mf%psig_face)
      !$acc exit data delete(mf%face_I)
      !$acc exit data delete(mf%imapl, mf%imapr, mf%normal_vector, mf%normal_vector_q, &
      !$acc              mf%jac_faceq, mf%jac_face)
      !$acc exit data delete(mf)

      ! mod_metrics
      !$acc exit data delete(mt%ksiq_x, mt%ksiq_y, mt%ksiq_z, mt%etaq_x, mt%etaq_y, mt%etaq_z, &
      !$acc              mt%zetaq_x, mt%zetaq_y, mt%zetaq_z, mt%jacq)
      !$acc exit data delete(mt%ksi_x, mt%ksi_y, mt%ksi_z, mt%eta_x, mt%eta_y, mt%eta_z, &
      !$acc              mt%zeta_x, mt%zeta_y, mt%zeta_z, mt%jac, mt%xjac, mt%massinv)
      !$acc exit data delete(mt)

      ! mod_initial
      !$acc exit data delete(init%tau_wind, init%coriolis_df, init%coriolis_quad, &
      !$acc              init%fdt_bcl, init%fdt2_bcl, init%a_bcl, init%b_bcl)
      !$acc exit data delete(init%alpha_mlswe, init%pbprime_df_face, init%zbot_df, &
      !$acc              init%tau_wind_df, init%zbot_face, init%grad_zbot_quad, &
      !$acc              init%grad_zbot_df, init%coriolis_3d_quad, init%z_interface_initial)
      !$acc exit data delete(init%q_df, init%pbprime_df, init%qb_df)
      !$acc exit data delete(init%kvector, init%coriolis_constant)
      !$acc exit data delete(init)

      ! mod_tensor
      !$acc exit data delete(tsp%dpsidz, tsp%dpsidz_x, tsp%dpsidz_y, tsp%dpsidz_z, &
      !$acc              tsp%dpsidz_df, tsp%dpsidz_df_x, tsp%dpsidz_df_y, tsp%dpsidz_df_z)
      !$acc exit data delete(tsp%wjac, tsp%psih, tsp%dpsidx, tsp%dpsidy, tsp%indexq, &
      !$acc              tsp%indexq_e, tsp%wjac_df, tsp%delta_sq_df, tsp%psih_df, &
      !$acc              tsp%dpsidx_df, tsp%dpsidy_df, tsp%index_df, tsp%index_df_elt)
      !$acc exit data delete(tsp)

      ! mod_grid
      if (allocated(G%intma_dg_quad)) then
         !$acc exit data delete(G%intma_dg_quad)
      end if
      !$acc exit data delete(G%intma, G%face, G%intma_table, G%face_type)
      !$acc exit data delete(G)

      ! mod_basis
      !$acc exit data delete(b%wglx, b%wgly)
      !$acc exit data delete(b%psi)
      !$acc exit data delete(b%psiqx, b%psiqy)
      !$acc exit data delete(b%dpsiqx, b%dpsiqy, b%dpsiqz, b%psiq)
      !$acc exit data delete(b%dpsix, b%dpsiy, b%dpsiz, b%dpsix_tr, b%dpsiy_tr, b%dpsiz_tr)
      !$acc exit data delete(b)

      acc_data_on = .false.

   end subroutine openacc_exit_data

   ! =========================================================================
   subroutine acc_scale_slice(a, n, s, ic, nc)
      ! =========================================================================
      !  a(lo:hi) = s * a(lo:hi) (s = 0: set to zero) for chunk ic of nc.
      !  Called from one gang per (array, chunk) so that a block of arrays of
      !  any shape is zeroed or scaled in a single kernel launch instead of
      !  one launch per array statement.
      ! =========================================================================
      !$acc routine vector
      integer, value :: n, ic, nc
      real,    value :: s
      real           :: a(n)
      integer :: i, lo, hi, chunk

      chunk = (n + nc - 1) / nc
      lo    = (ic - 1) * chunk + 1
      hi    = min(n, ic * chunk)

      if (s == 0.0) then
         !$acc loop vector
         do i = lo, hi
            a(i) = 0.0
         end do
      else
         !$acc loop vector
         do i = lo, hi
            a(i) = s * a(i)
         end do
      end if

   end subroutine acc_scale_slice

end module mod_openacc_utilities
