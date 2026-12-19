! ===============================================================================================
! This module contains the mesh set-up after the grid is made, and the mesh adapts during a run:
! move the state to the new mesh, free everything sized by the old mesh, rebuild it as at start-up
!   Date: December 17, 2026
! ===============================================================================================

module mod_mesh_adapt

    use mod_grid,             only: grid
    use mod_input,            only: input
    use mod_basis,            only: basis
    use mod_global_grid,      only: grid_global
    use mod_parallel,         only: parallel_CS
    use mod_face,             only: face_CS
    use mod_variables,        only: btp_CS, bcl_CS
    use mod_initial,          only: initial
    use mod_tensor,           only: tensor_CS
    use mod_metrics,          only: metrics
    use mod_ref,              only: mref
    use mod_mpi_communicator, only: mpi_communicator
    use mod_mpi_utilities,    only: irank, irank0

    implicit none

    private

    public :: initialize_fields, &
              mesh_adapt

    type(input) :: inp_setup              ! inp before the start-up set-up, reused by each rebuild
    logical     :: lsetup_saved = .false. ! inp_setup is set

contains

    !>@brief Faces, metrics, boundaries, tensors, model arrays, initial and
    !>       reference fields on the current grid
    subroutine initialize_fields(G, inp, b, par, mf, btp, bcl, init, tsp, mt, ref, mpic)

        use mod_bc,               only: mod_bc_create
        use mod_mpi_communicator, only: mod_mpi_communicator_create
        use mod_face,             only: mod_face_create, mod_face_create_boundary, mod_face_split_hanging, &
                                        mod_face_nc_mpi_setup, mod_face_snap_hanging
        use mod_initial,          only: mod_initial_create
        use mod_metrics,          only: mod_metrics_create_metrics, mod_metrics_create_mass
        use mod_parallel,         only: mod_parallel_reorder
        use mod_variables,        only: mod_allocate_mlswe
        use mod_ref,              only: mod_ref_create
        use mod_tensor,           only: compute_tensor_product

        implicit none

        type(grid),             intent(inout) :: G
        type(input),            intent(inout) :: inp
        type(basis),            intent(in)    :: b
        type(parallel_CS),      intent(inout) :: par
        type(face_CS),          intent(inout) :: mf
        type(btp_CS),           intent(inout) :: btp
        type(bcl_CS),           intent(inout) :: bcl
        type(initial),          intent(inout) :: init
        type(tensor_CS),        intent(inout) :: tsp
        type(metrics),          intent(inout) :: mt
        type(mref),             intent(inout) :: ref
        type(mpi_communicator), intent(inout) :: mpic

        if (.not. lsetup_saved) then
            inp_setup    = inp
            lsetup_saved = .true.
        end if

        !-----Create FACE, METRICS, MASS Matrix-----!
        ! Non-conforming mesh: each hanging face becomes two half faces
        call mod_face_split_hanging(G, inp, b, par)

        ! Create Face Data Structures on Processor
        call mod_face_create(G, inp, b, mf)
        ! Hanging faces: child face nodes onto the coarse face (curved meshes), rebuild the
        ! face geometry, then halves and child geometry from the neighbour on rank boundaries
        if (inp%is_mlswe) then
            if (mod_face_snap_hanging(G, b, mf, par)) call mod_face_create(G, inp, b, mf)
            call mod_face_nc_mpi_setup(G, b, mf, par)
        end if
        if (irank == irank0) print *, "Faces Created"

        ! Create Metrics
        call mod_metrics_create_metrics(G, b, inp, mt)
        if (irank == irank0) print *, "Metrics Created"

        ! Create the Boundary of each Processor Element
        call mod_face_create_boundary(G, mf, G%nboun)
        if (irank == irank0) print *, "Boundary Created"

        if (par%nproc > 1) then
            call mod_parallel_reorder(par, mf%face_send)
        endif

        ! Tensor products
        call compute_tensor_product(G, b, mt, tsp)
        if (irank == irank0) print *, "Tensor Products Computed"

        ! allocate btp_variables
        call mod_allocate_mlswe(inp, G, b, btp, bcl)

        !Create Initial Conditions
        call mod_initial_create(inp, b, G, mf, init, mt, par)
        if (irank == irank0) print *, "Initial Fields Created"

        ! Create Boundary Condtions
        call mod_bc_create(G, b, mf, par)
        if (irank == irank0) print *, "Boundary Conditions Created"

        ! Create Mass Matrix
        call mod_metrics_create_mass(G, b, par, mt)
        if (irank == irank0) print *, "Mass Matrix Created"

        ! Create Reference Fields
        call mod_ref_create(G, inp, init, par, b, ref)
        if (irank == irank0) print *, "Reference Fields Created"

        !Create DG Communicator arrays
        if (inp%space_method == 'dg') then
            call mod_mpi_communicator_create(par, mpic)
        end if

    end subroutine initialize_fields

    !>@brief Adapt the mesh to the flow (amr_flow_tol(_vel)), or back to the start-up box /
    !>       depth band: move the state, free and rebuild all mesh-sized arrays, evaluate
    !>       the bed again on the new mesh.
    subroutine mesh_adapt(G, inp, b, gg, par, mf, btp, bcl, init, tsp, mt, ref, mpic, time)

        use mpi
        use mod_constants,        only: gravity
        use mod_p4est,            only: mod_p4est_adapt, mod_p4est_set_bed_ref, mod_p4est_set_indicator
        use mod_initial,          only: mod_initial_bed, lsnap_guard
        use mod_face,             only: mod_face_build_node_index
        use mod_bc,               only: mod_bc_free
        use mod_ape,              only: ape_init, ape_free
        use mod_bcl_filter,       only: bcl_filter_init, bcl_filter_free, q_ref, qb_ref
        use mod_initial_mlswe,    only: poslimiter_free, poslimiter
        use mod_layer_terms,      only: extract_qprime_df_face
        use mod_barotropic_terms, only: btp_bcl_coeffs_qdf, btp_terms_free
        use mod_mpi_face_gather,  only: mpi_face_gather_free
        use mod_rhs_btp,          only: btp_gpu_free
        use mod_openacc_utilities, only: openacc_enter_data, openacc_exit_data, acc_data_on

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
        type(tensor_CS),        intent(inout) :: tsp
        type(metrics),          intent(inout) :: mt
        type(mref),             intent(inout) :: ref
        type(mpi_communicator), intent(inout) :: mpic
        real,                   intent(in)    :: time   ! [s]

        type(face_CS)          :: mf0
        type(btp_CS)           :: btp0
        type(bcl_CS)           :: bcl0
        type(initial)          :: init0
        type(tensor_CS)        :: tsp0
        type(metrics)          :: mt0
        type(mref)             :: ref0
        type(mpi_communicator) :: mpic0
        type(input)            :: inp_a

        real, dimension(:,:), allocatable :: q
        real, dimension(:),   allocatable :: db, dpp, bed, ind
        real    :: alpha(inp%nlayers)
        real    :: gal, ddp, dold, thr, def, take
        integer :: nl, nvl, nvb, nf, ns, nfs, nref, k, kk, ic, o, ip, ipass, npass
        integer :: nneg, nneg_g, nelem_g, ierr
        logical :: lref, lband, lflow

        if (inp%btp_collocation) error stop "mesh_adapt: not with btp_collocation"
        if (inp%is_non_conforming_flg == 0) error stop "mesh_adapt: needs is_non_conforming_flg > 0"

        nl  = inp%nlayers
        nvl = inp%nvar_bcl
        nvb = inp%nvar_btp

        ! Transfer array: layer states, barotropic state, filter reference (if kept), bed, pbprime
        ns   = nvl*nl + nvb
        lref = allocated(q_ref)
        ! Device: the state back to the host (the mesh arrays are rebuilt there)
        if (acc_data_on) then
            !$acc update host(bcl%q_df, btp%qb_df)
            if (lref) then
                !$acc update host(q_ref, qb_ref)
            end if
        end if
        nfs  = ns
        if (lref) nfs = 2*ns
        nf   = nfs + 2
        allocate(q(nf, G%npoin))
        do k = 1, nl
            q((k-1)*nvl+1:k*nvl, :) = bcl%q_df(:, :, k)
        end do
        q(nvl*nl+1:ns, :) = btp%qb_df(:, :)
        if (lref) then
            do k = 1, nl
                q(ns+(k-1)*nvl+1:ns+k*nvl, :) = q_ref(:, :, k)
            end do
            q(ns+nvl*nl+1:nfs, :) = qb_ref(:, :)
        end if
        q(nfs+1, :) = init%zbot_df
        q(nfs+2, :) = init%pbprime_df
        alpha = init%alpha_mlswe(1:nl)

        ! Free everything sized by the old mesh (G, par, gg are rebuilt by the adapt),
        ! device copies first
        call openacc_exit_data(G, b, mf, btp, bcl, init, tsp, mt, par, ref)
        call mod_bc_free()
        call ape_free()
        call bcl_filter_free()
        call poslimiter_free()
        call btp_terms_free()
        call btp_gpu_free()
        call mpi_face_gather_free()
        mf   = mf0
        btp  = btp0
        bcl  = bcl0
        init = init0
        tsp  = tsp0
        mt   = mt0
        ref  = ref0
        mpic = mpic0

        ! Mark towards the box / band levels only
        inp_a = inp
        inp_a%amr_mark_set2nc    = .true.
        inp_a%amr_mark_modes     = .false.
        inp_a%amr_mark_max_min   = .false.
        inp_a%amr_mark_random    = .false.
        inp_a%amr_mark_threshold = .false.
        inp_a%amr_num_neigh_iter = 0
        lband = (inp%nc_depth_band(2) > 0.0)
        ! Flow-driven: flow indicator above the start-up box / band floor, with buffer rings
        lflow = (inp%amr_flow_tol > 0.0 .or. inp%amr_flow_tol_vel > 0.0)
        if (lflow) then
            if (inp%amr_adapt_lvl < 1) error stop "mesh_adapt: amr_flow_tol(_vel) needs amr_adapt_lvl >= 1"
            inp_a%amr_num_neigh_iter = inp%amr_num_neigh_iter
        end if

        ! one level per pass, as many passes as levels can change
        npass = max(1, inp%max_mesh_lvl)
        if (lflow) npass = max(npass, inp%amr_adapt_lvl)
        do ipass = 1, npass
            ! depth band: mark on the initial-condition bed of the current mesh, as at start-up
            if (lband) then
                allocate(bed(G%npoin))
                call mod_initial_bed(inp, b, G, bed)
                call mod_p4est_set_bed_ref(G, bed)
                deallocate(bed)
            else
                call mod_p4est_set_bed_ref(G)
            end if
            if (lflow) then
                allocate(ind(G%nelem))
                call flow_indicator(G, inp, b, q, nl, nvl, nfs+1, alpha, ind)
                call mod_p4est_set_indicator(G, ind)
                deallocate(ind)
            end if
            call mod_p4est_adapt(G, inp_a, b, gg, par, mf, init, q)
            call mod_p4est_set_indicator(G)
        end do

        ! Same set-up as at start-up (times scaled once, dt_btp for the new mesh)
        inp = inp_setup
        ! after start-up the initial layers are not the state: no stop on their snapping
        lsnap_guard = (time <= 0.0)
        call initialize_fields(G, inp, b, par, mf, btp, bcl, init, tsp, mt, ref, mpic)
        lsnap_guard = .true.
        ! node table of the GPU face kernels (as in amain)
        if (inp%lgpu_kernels) call mod_face_build_node_index(G, b, mf)

        ! Bottom layer takes up the change of the re-evaluated bed (interfaces kept)
        allocate(db(G%npoin), dpp(G%npoin))
        db  = init%zbot_df - q(nfs+1, :)
        dpp = init%pbprime_df - q(nfs+2, :)
        gal = gravity/init%alpha_mlswe(nl)
        ! also the filter reference when it is a state (filter_ref = 'initial')
        nneg = 0
        nref = 1
        if (lref .and. inp%filter_ref == 'initial') nref = 2
        do ic = 1, nref
            o = (ic-1)*ns
            do ip = 1, G%npoin
                if (db(ip) /= 0.0 .or. dpp(ip) /= 0.0) then
                    ddp = -gal*db(ip)
                    dold = q(o+(nl-1)*nvl+1, ip)
                    q(o+(nl-1)*nvl+1, ip) = dold + ddp
                    q(o+nvl*nl+1, ip)     = q(o+nvl*nl+1, ip) + ddp
                    q(o+nvl*nl+2, ip)     = q(o+nvl*nl+2, ip) + ddp - dpp(ip)
                    ! outcrop: bottom layer stays at the film, the layers above give the rest
                    thr = min(dold, gal*inp%dry_cutoff)
                    if (q(o+(nl-1)*nvl+1, ip) < thr) then
                        def = thr - q(o+(nl-1)*nvl+1, ip)
                        q(o+(nl-1)*nvl+1, ip) = thr
                        do kk = nl-1, 1, -1
                            thr  = (gravity/init%alpha_mlswe(kk))*inp%dry_cutoff
                            take = min(def, max(0.0, q(o+(kk-1)*nvl+1, ip) - thr))
                            q(o+(kk-1)*nvl+1, ip) = q(o+(kk-1)*nvl+1, ip) - take
                            def = def - take
                            if (def <= 0.0) exit
                        end do
                        if (def > 0.0) nneg = nneg + 1
                    end if
                end if
            end do
        end do
        call MPI_Allreduce(nneg, nneg_g, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        if (nneg_g > 0) error stop "mesh_adapt: the bed change empties the whole column"
        deallocate(db, dpp)

        ! State on the new mesh
        do k = 1, nl
            bcl%q_df(:, :, k) = q((k-1)*nvl+1:k*nvl, :)
        end do
        btp%qb_df(:, :) = q(nvl*nl+1:ns, :)

        ! Device copies of the new mesh arrays and state, as at the start of the time loop
        call openacc_enter_data(G, b, mf, btp, bcl, init, tsp, mt, par, ref)
        !$acc update device(inp) if_present

        ! Positivity limiter: the transfer can take a thin layer below the film
        call poslimiter(b, G, inp, mt, bcl%q_df, init%alpha_mlswe)
        !$acc update host(bcl%q_df)

        ! Filter (reference state carried over) and APE arrays
        call bcl_filter_init(G, b, inp, mt, bcl%q_df, btp%qb_df)
        if (lref .and. allocated(q_ref)) then
            do k = 1, nl
                q_ref(:, :, k) = q(ns+(k-1)*nvl+1:ns+k*nvl, :)
            end do
            qb_ref(:, :) = q(ns+nvl*nl+1:nfs, :)
            !$acc update device(q_ref, qb_ref)
        end if
        call ape_init(G, b, inp, ref, init%alpha_mlswe)

        ! Single layer: the constant baroclinic part, as at the start of the time loop
        if (nl == 1) then
            call extract_qprime_df_face(G, inp, b, mt, tsp, init, bcl, bcl%qprime_df, bcl%q_df, btp%qb_df)
            call btp_bcl_coeffs_qdf(G, inp, b, tsp, bcl, btp, bcl%qprime_df, init%alpha_mlswe, init%pbprime_df)
        end if

        deallocate(q)

        call MPI_Allreduce(G%nelem, nelem_g, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        if (irank == irank0) print '(a,i8,a)', " Mesh adapted: state moved and mesh arrays rebuilt, ", &
            nelem_g, " elements"

    end subroutine mesh_adapt

    !>@brief Flow indicator of each element (> 1: refine): largest variation over the element
    !>       of an interface / free surface divided by amr_flow_tol, and of a layer velocity
    !>       component divided by amr_flow_tol_vel, on wet nodes only; 2 on the outcrop line.
    subroutine flow_indicator(G, inp, b, q, nl, nvl, ibed, alpha, ind)

        use mod_constants, only: gravity

        implicit none

        type(grid),  intent(in)  :: G
        type(input), intent(in)  :: inp
        type(basis), intent(in)  :: b
        real,        intent(in)  :: q(:,:)
        integer,     intent(in)  :: nl, nvl, ibed
        real,        intent(in)  :: alpha(nl)
        real,        intent(out) :: ind(G%nelem)

        real    :: zmin(nl), zmax(nl), umin(nvl-1, nl), umax(nvl-1, nl), z, h, hmin, u(nvl-1)
        logical :: lz, lu, lwet(nl), ldry(nl)
        integer :: e, i, j, k, l, ip, o

        lz   = (inp%amr_flow_tol > 0.0)
        lu   = (inp%amr_flow_tol_vel > 0.0)
        hmin = max(inp%dry_cutoff, inp%h_cutoff1)

        do e = 1, G%nelem
            zmin = huge(1.0)
            zmax = -huge(1.0)
            umin = huge(1.0)
            umax = -huge(1.0)
            lwet = .false.
            ldry = .false.
            do k = 1, b%nglz
                do j = 1, b%ngly
                    do i = 1, b%nglx
                        ip = G%intma(i, j, k, e)
                        z = q(ibed, ip)
                        do l = nl, 1, -1
                            o = (l-1)*nvl
                            h = alpha(l)/gravity*q(o+1, ip)
                            z = z + h
                            ! the top of a dry layer follows the bed, not the flow
                            if (h > hmin) then
                                zmin(l) = min(zmin(l), z)
                                zmax(l) = max(zmax(l), z)
                                u = q(o+2:o+nvl, ip)/q(o+1, ip)
                                umin(:, l) = min(umin(:, l), u)
                                umax(:, l) = max(umax(:, l), u)
                                lwet(l) = .true.
                            else
                                ldry(l) = .true.
                            end if
                        end do
                    end do
                end do
            end do
            ind(e) = 0.0
            if (lz) ind(e) = maxval(zmax - zmin, mask=lwet)/inp%amr_flow_tol
            if (lu) ind(e) = max(ind(e), maxval(umax - umin, mask=(umax >= umin))/inp%amr_flow_tol_vel)
            ! outcrop: a layer wet at some nodes and dry at others is refined to the finest level
            if (any(lwet .and. ldry)) ind(e) = max(ind(e), 2.0)
        end do

    end subroutine flow_indicator

end module mod_mesh_adapt
