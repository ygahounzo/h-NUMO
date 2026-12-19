!----------------------------------------------------------------------!
!> @brief This module contains the entire time loop of the code.
!>@ author by Yao Gahounzo
!>      Computing PhD
!       Boise State University
!       Date: July 02, 2023
!----------------------------------------------------------------------!
module mod_time_loop

    use mod_mpi_utilities,    only: irank, irank0, MPI_PRECISION, wtime, numproc
    use mod_types,            only: r8
    use mod_grid,             only: grid
    use mod_basis,            only: basis
    use mod_input,            only: input
    use mod_initial,          only: initial
    use mod_metrics,          only: metrics
    use mod_face,             only: face_CS
    use mod_tensor,           only: tensor_CS
    use mod_variables,        only: btp_CS, bcl_CS
    use mod_global_grid,      only: grid_global
    use mod_parallel,         only: parallel_CS
    use mod_ref,              only: mref
    use mod_mpi_communicator, only: mpi_communicator
    use mpi
    use mod_openacc_utilities, only: openacc_initialize, openacc_enter_data, openacc_exit_data
    use mod_initial_mlswe,    only: bcl_itime
    use mod_bcl_filter,       only: bcl_filter_init, bcl_filter_apply, bcl_filter_report, bcl_filter_free
    use mod_btp_colloc,       only: btp_colloc_check
    use mod_ape,              only: ape_init, ape_energy, ape_free
    use mod_mesh_adapt,       only: mesh_adapt

    implicit none

    private

    public :: time_loop, rhs_time, write_time, walltime
    real(kind=r8) :: rhs_time, walltime

contains

    subroutine time_loop(G, inp, b, gg, par, mf, btp, bcl, init, ref, mpic, tsp, mt)

        use mod_restart,          only: restart_mlswe, write_restart_nc
        use mod_rk_mlswe,         only: ti_barotropic_ssprk_mlswe
        use mod_layer_terms,      only: extract_qprime_df_face
        use mod_barotropic_terms, only: btp_bcl_coeffs_qdf

        implicit none

        type(grid),             intent(inout) :: G
        type(input),            intent(inout) :: inp
        type(basis),            intent(in)    :: b
        type(grid_global),      intent(inout) :: gg
        type(parallel_CS),      intent(inout) :: par
        type(face_CS),          intent(inout) :: mf
        type(btp_CS),           intent(inout) :: btp
        type(bcl_CS),           intent(inout) :: bcl
        type(initial),          intent(inout) :: init
        type(mref),             intent(inout) :: ref
        type(mpi_communicator), intent(inout) :: mpic
        type(tensor_CS),        intent(inout) :: tsp
        type(metrics),          intent(inout) :: mt

        real, dimension(:,:,:), allocatable :: qout_mlswe
        integer :: AllocateStatus

        real :: filter_energy_before(2), filter_energy_after(2), ape_e
        real :: mass_conserv_l, mass_conserv_g
        real :: mass_conserv0_g(inp%nlayers)
        integer :: m, itime
        integer :: irestart, ntime, inorm, iadapt, nadapt
        integer :: iwrite_restart, irestart_nc
        logical :: lexist_restart_nc
        integer :: iloop, i, j, icol, ivar, npoin_bound, ifnp, idone, ii
        character :: fnp1*4, fnp4*4, fnp2*9, fnp*100, fnpm*72, fnpg*72
        character :: s_layers*3, fnp11*18, fnps*100
        integer :: ilevel

        real :: x, y, z, phi, lambda, r, time
        integer :: ip, ik, ipr, ikr, l, unit0, ierr
        real, dimension(G%npoin, inp%nlayers+1) :: mslwe_elevation

        real(kind=r8) :: time1, time2, tick
        real :: t1, t2
        real, dimension(3, G%npoin, inp%nlayers) :: q_df_read
        real, dimension(3, G%npoin)              :: qb_df_read

        call mpi_comm_rank(mpi_comm_world, irank, ierr)

        ! Stop before any output if btp_collocation is combined with unsupported options
        call btp_colloc_check(inp)

        ! Setup Number of Time-steps
        time  = 0
        ntime = ceiling(inp%time_final / inp%dt)

        ! GPU of this rank (before the start-up adapt, which puts the mesh arrays on it)
        call openacc_initialize(par)

        ! Flow-driven adapt: adapt to the initial state before the first step, with the
        ! initial conditions evaluated again on each new mesh (amr_adapt_lvl times)
        if ((inp%amr_flow_tol > 0.0 .or. inp%amr_flow_tol_vel > 0.0) .and. inp%amr_adapt_time >= 0.0 &
            .and. inp%time_initial == 0) then
            do l = 1, inp%amr_adapt_lvl
                bcl%q_df  = init%q_df
                btp%qb_df = init%qb_df
                call mesh_adapt(G, inp, b, gg, par, mf, btp, bcl, init, tsp, mt, ref, mpic, time)
            end do
            ! set up again below for the final mesh
            call bcl_filter_free()
            call ape_free()
        end if

        ! Allocate Memory
        allocate(qout_mlswe(5, G%npoin, inp%nlayers),   &
                 stat=AllocateStatus)
        if (AllocateStatus /= 0) stop "** Not Enough Memory - MOD_TIME_LOOP:Time_Loop **"

        ! Initialize all layers
        bcl%q_df = init%q_df
        btp%qb_df       = init%qb_df

        ! Single-layer configurations reduce to the barotropic system exactly
        ! (the one layer's mass/momentum *is* the barotropic mass/momentum), so
        ! the baroclinic perturbation qprime_df is identically zero (aside from
        ! the constant qprime_df(1,:,:) = pbprime_df term) for all time. Compute
        ! it once here so the barotropic-only path below never needs to touch
        ! the baroclinic driver at all.
        if (inp%nlayers == 1) then
            call extract_qprime_df_face(G, inp, b, mt, tsp, init, bcl, bcl%qprime_df, bcl%q_df, btp%qb_df)
            call btp_bcl_coeffs_qdf(G, inp, b, tsp, bcl, btp, bcl%qprime_df, init%alpha_mlswe, init%pbprime_df)
        end if

        ! Initialize/Restart
        inorm  = 0
        itime  = 0
        idone  = 0

        irestart = nint(inp%time_restart / inp%dt)
        if(irestart == 0) irestart = 1

        irestart_nc = 0
        if (inp%write_restart_time > 0.0) then
            iwrite_restart = nint(inp%write_restart_time / inp%dt)
            if(iwrite_restart == 0) iwrite_restart = 1
        else
            iwrite_restart = 0
        end if
#ifdef NO_NETCDF
        ! Built without NetCDF: restart files cannot be written.
        if (iwrite_restart > 0) then
            if (irank == irank0) print *, 'WARNING: built with NO_NETCDF, restart files will not be written'
            iwrite_restart = 0
        end if
#endif

        time = inp%time_initial

        if (inp%time_initial == 0) then

            if (irank == irank0) print *, "Begin Writing"

            fnp1 = '0000'

            if(inp%dump_data) then
                if(trim(inp%out_type) == 'txt') then
                    call diagnostics(G, inp, gg, par, init, qout_mlswe, bcl%q_df, btp%qb_df, itime, idone)
                elseif(trim(inp%out_type) == 'nc' .or. trim(inp%out_type) == 'netcd') then
#ifndef NO_NETCDF
                    call diagnostics_nc(G, inp, b, init, gg, par, tsp, qout_mlswe, bcl%q_df, btp%qb_df, itime, idone, time)
#else
                    error stop 'NetCDF output requires a build without NO_NETCDF'
#endif
                elseif(trim(inp%out_type) == 'vtk') then
                    do l = 1, inp%nlayers
                        ifnp = l
                        write(fnp1,'(i3.3)') ifnp
                        write(fnp2,'(a1,a3,a5)') "l", fnp1, "_0000"
                        call write_output_mlswe(G, inp, b, init, gg, par, tsp, bcl%q_df, qout_mlswe(:,:,l), btp%qb_df, fnp2, time, l)
                    end do
                end if
            end if

            if (irank == irank0) print *, "End Writing"

        else

            ! Continue the step, output and restart-file counters from
            ! time_initial, so that step-based cadences (outputs, filter,
            ! energy) stay aligned and earlier files are not overwritten.
            itime = nint(inp%time_initial / inp%dt)
            inorm = nint(inp%time_initial / inp%time_restart)
            if (inp%write_restart_time > 0.0) irestart_nc = nint(inp%time_initial / inp%write_restart_time)

            ifnp = inp%irestart_file_number

            write(fnp4,'(i4.4)') ifnp

            ! Prefer a RESTART/restart_mlswe_####.nc file if one exists for this
            ! restart index, regardless of out_type; otherwise fall back to the
            ! legacy text restart file (mlswe####).
            fnp = trim('RESTART/restart_mlswe_') // trim(fnp4) // trim('.nc')
            inquire(file=trim(fnp), exist=lexist_restart_nc)
            if (.not. lexist_restart_nc) fnp = trim('mlswe') // trim(fnp4)

            call restart_mlswe(G, inp, b, init, bcl%q_df, btp%qb_df, qout_mlswe, fnp)

            if(irank == 0) print *, ' Done Reading: ', trim(fnp)
        end if

        ! Set even when unused: passed to print_diagnostics_mlswe below
        unit0 = -1
        mass_conserv0_g = 0.0

        if(inp%lcheck_conserved) then

            if (.not. inp%dump_data) then
                call diagnostics(G, inp, gg, par, init, qout_mlswe, bcl%q_df, btp%qb_df, itime, 1)
            end if

            do l = 1, inp%nlayers
                call compute_conserved(G, b, tsp, mass_conserv_l, qout_mlswe(1,:,l))

                mass_conserv_g = 0.0
                call mpi_reduce(mass_conserv_l, mass_conserv_g, 1, MPI_PRECISION, &
                                mpi_sum, 0, mpi_comm_world, ierr)

                mass_conserv0_g(l) = mass_conserv_g
            end do

            fnps = trim('mass_mlswe.cons')

            unit0 = 111
            open(unit=unit0, file=fnps)

            write(s_layers,'(i3)') inp%nlayers
            fnp11 = '(i8,' // trim(adjustl(s_layers)) // '(e16.8,1x))'

        end if

        if (inp%lprint_diagnostics) then
            call print_diagnostics_mlswe(G, inp, b, tsp, init, qout_mlswe, btp%qb_df, time, itime, inp%dt, idone, &
                                         mass_conserv0_g, ntime, fnp11, unit0)
        end if

        if (irank == irank0) then
            print *, "--------------"
            print *, "Begin Time Integration: "
        end if

        ! (again after a start-up adapt: the state was reset to the initial conditions)
        call openacc_exit_data(G, b, mf, btp, bcl, init, tsp, mt, par, ref)
        call openacc_enter_data(G, b, mf, btp, bcl, init, tsp, mt, par, ref)
        ! Kernels read inp scalars (e.g. dry_cutoff); keep one device copy so each
        ! launch does not upload and free it. inp is not modified after initialization.
        !$acc enter data copyin(inp)

        ! Optional modal filter (ifilter > 0); reference = current state.
        call bcl_filter_init(G, b, inp, mt, bcl%q_df, btp%qb_df)
        ! Optional Chen APE term (c_APE > 0); runs on the device, so after enter data.
        call ape_init(G, b, inp, ref, init%alpha_mlswe)

        if (inp%lcheck_conserved) then
            ape_e = ape_energy(G, b, inp, mf, par, ref, tsp, init%alpha_mlswe, init%zbot_df, bcl%q_df)
            call write_energy_runtime(G, inp, tsp, init, bcl%q_df, ape_e, time, itime, .true.)
            if (inp%ifilter > 0) then
                call compute_runtime_energy(G, inp, tsp, init, bcl%q_df, filter_energy_after)
                if (irank == irank0) &
                    call write_filter_energy(time, itime, filter_energy_after, filter_energy_after, .true.)
            end if
        end if

        ! Step after which the mesh is first adapted (amr_adapt_time >= 0), and the
        ! number of steps between adapts after it (amr_adapt_interval > 0)
        iadapt = -1
        nadapt = 0
        if (inp%amr_adapt_time >= 0.0) iadapt = nint(inp%amr_adapt_time / inp%dt)
        if (inp%amr_adapt_interval > 0.0) nadapt = max(1, nint(inp%amr_adapt_interval / inp%dt))

        ! Time Loop

        idone   = 0
        rhs_time = 0.0

        do while (time < inp%time_final)

            itime = itime + 1
            time  = time  + inp%dt

            call mpi_barrier(mpi_comm_world, ierr)

            call cpu_time(time1)

            ! Record current step for check_btp_thickness / check_layer_thickness messages.
            bcl_itime = itime

            if (inp%nlayers == 1) then
              ! Barotropic-only path: skip the baroclinic driver entirely (see setup above).
              call ti_barotropic_ssprk_mlswe(G, inp, b, mf, par, init, ref, mpic, mt, tsp, btp, &
                                              btp%qb_df, bcl%qprime_df, inp%dt_btp)
              bcl%q_df(1,:,1) = btp%qb_df(1,:)
              bcl%q_df(2,:,1) = btp%qb_df(3,:)
              bcl%q_df(3,:,1) = btp%qb_df(4,:)
              if (inp%nvar_bcl == 4) bcl%q_df(4,:,1) = btp%qb_df(5,:)
            elseif (trim(inp%bcl_time_method) == 'rk3') then
              call ti_rk3_bcl(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, bcl%q_df, btp%qb_df)
            elseif (trim(inp%bcl_time_method) == 'lsrk3') then
              call ti_lsrk3_bcl(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, bcl%q_df, btp%qb_df)
            else
              call ti_2levels_bcl(G, inp, b, mf, par, btp, bcl, init, ref, mpic, tsp, mt, bcl%q_df, btp%qb_df)
            endif

            ! Optional modal filter of the layer and barotropic states.
            if (inp%ifilter > 0) then
              if (mod(itime, inp%ifilter) == 0) then
                if (inp%lcheck_conserved) then
                  !$acc update host(bcl%q_df)
                  call compute_runtime_energy(G, inp, tsp, init, bcl%q_df, filter_energy_before)
                end if
                call bcl_filter_apply(G, b, inp, init%pbprime_df, bcl%q_df, btp%qb_df)
                if (mod(itime, irestart) == 0) call bcl_filter_report(G, inp, itime)
                if (inp%lcheck_conserved) then
                  !$acc update host(bcl%q_df)
                  call compute_runtime_energy(G, inp, tsp, init, bcl%q_df, filter_energy_after)
                  if (irank == irank0) &
                    call write_filter_energy(time, itime, filter_energy_before, filter_energy_after, .false.)
                end if
              end if
            end if

            ! Adapt the mesh: state moved, mesh arrays rebuilt
            if (itime == iadapt) then
                if (nadapt > 0) iadapt = iadapt + nadapt
                call mesh_adapt(G, inp, b, gg, par, mf, btp, bcl, init, tsp, mt, ref, mpic, time)
                deallocate(qout_mlswe)
                allocate(qout_mlswe(5, G%npoin, inp%nlayers))
            end if

            call cpu_time(time2)

            rhs_time = rhs_time + time2 - time1

            ! Energy history is independent of whether spatial output is enabled;
            ! ienergy_runtime > 0 writes it every ienergy_runtime BCL steps instead.
            if (inp%lcheck_conserved .and. ((inp%ienergy_runtime > 0 .and. mod(itime, inp%ienergy_runtime) == 0) .or. &
                                            (inp%ienergy_runtime <= 0 .and. mod(itime, irestart) == 0))) then
                !$acc update host(bcl%q_df)
                ape_e = ape_energy(G, b, inp, mf, par, ref, tsp, init%alpha_mlswe, init%zbot_df, bcl%q_df)
                call write_energy_runtime(G, inp, tsp, init, bcl%q_df, ape_e, time, itime, .false.)
            end if

            if (mod(itime, irestart) == 0 .and. inp%dump_data) then
                inorm = inorm + 1

                !$acc update host(bcl%q_df, btp%qb_df)

                ifnp = inorm
                write(fnp1,'(i4.4)') ifnp

                if(trim(inp%out_type) == 'txt') then
                    call diagnostics(G, inp, gg, par, init, qout_mlswe, bcl%q_df, btp%qb_df, inorm, idone)
                elseif(trim(inp%out_type) == 'nc' .or. trim(inp%out_type) == 'netcd') then
#ifndef NO_NETCDF
                    call diagnostics_nc(G, inp, b, init, gg, par, tsp, qout_mlswe, bcl%q_df, btp%qb_df, inorm, idone, time)
#else
                    error stop 'NetCDF output requires a build without NO_NETCDF'
#endif
                elseif(trim(inp%out_type) == 'vtk') then
                    do l = 1, inp%nlayers
                        ifnp = l
                        write(fnp4,'(i3.3)') ifnp
                        write(fnp2,'(a1,a3,a1,a4)') "l", fnp4, "_", fnp1
                        call write_output_mlswe(G, inp, b, init, gg, par, tsp, bcl%q_df, qout_mlswe(:,:,l), btp%qb_df, fnp2, time, l)
                    end do
                end if

                if (inp%lprint_diagnostics) then
                    call print_diagnostics_mlswe(G, inp, b, tsp, init, qout_mlswe, btp%qb_df, time, itime, inp%dt, idone, &
                                                 mass_conserv0_g, ntime, fnp11, unit0)
                end if
            end if

            if (iwrite_restart > 0) then
                if (mod(itime, iwrite_restart) == 0) then
                    !$acc update host(bcl%q_df, btp%qb_df)
                    irestart_nc = irestart_nc + 1
                    call write_restart_nc(G, inp, gg, par, init, bcl%q_df, btp%qb_df, irestart_nc, time, itime)
                end if
            end if

        end do

        time2 = wtime()

        if (inp%lcheck_conserved) close(unit0)

        idone = 1

        !$acc update host(bcl%q_df, btp%qb_df)
        if (inp%lcheck_conserved) then
            ape_e = ape_energy(G, b, inp, mf, par, ref, tsp, init%alpha_mlswe, init%zbot_df, bcl%q_df)
            call write_energy_runtime(G, inp, tsp, init, bcl%q_df, ape_e, time, itime, .false.)
        end if
        if (.not. inp%dump_data) then
            call diagnostics(G, inp, gg, par, init, qout_mlswe, bcl%q_df, btp%qb_df, inorm, idone)
        end if
        call print_diagnostics_mlswe(G, inp, b, tsp, init, qout_mlswe, btp%qb_df, time, itime, inp%dt, idone, &
                                     mass_conserv0_g, ntime, fnp11, unit0)

        ! Always write a final restart (regardless of the periodic interval)
        ! so the run can be resumed from its exact end state.
        if (iwrite_restart > 0) then
            !$acc update host(bcl%q_df, btp%qb_df)
            irestart_nc = irestart_nc + 1
            call write_restart_nc(G, inp, gg, par, init, bcl%q_df, btp%qb_df, irestart_nc, time, itime)
        end if

    end subroutine time_loop

    subroutine write_time()
        open(unit=222, file='time.csv')
        write(222,*) rhs_time
        close(222)
    end subroutine write_time

end module mod_time_loop
