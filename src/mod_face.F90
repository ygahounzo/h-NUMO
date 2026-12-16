!----------------------------------------------------------------------!
!>@brief This module builds the Faces and Normals
!>@author  J.F. Kelly and F.X. Giraldo on 11/2009
!>           Department of Applied Mathematics
!>           Naval Postgraduate School
!>           Monterey, CA 93943-5216
!>@ modified by Yao Gahounzo 
!>      Computing PhD 
!       Boise State University
!       Date: March 27, 2023
!       Added routines to build numormals at quadrature points
!----------------------------------------------------------------------!
module mod_face

    use mod_basis
    use mod_grid
    use mod_input

    type face_CS
        real,    dimension(:,:,:,:),  allocatable :: normal_vector, normal_vector_q
        real,    dimension(:,:,:),    allocatable :: jac_face, penalty, jac_faceq
        integer, dimension(:,:,:,:),  allocatable :: imapl, imapr, imapl_q, imapr_q
        integer, dimension(:), allocatable :: ip_bound, face_send, face_bound
        integer, dimension(:), allocatable :: face_nc
        ! Global node index of face node n on the left (side 1) and right
        ! (side 2) element: G%intma(imapl/imapr(:,n,1,iface), el/er); 0 where
        ! the side has no element. Built by mod_face_build_node_index.
        integer, dimension(:,:,:), allocatable :: face_I     ! (ngl,2,nface)
        ! Half faces of a hanging face (G%is_non_conforming = 1): face_half = 1 or 2
        ! for the half of the left (coarse) face the entry covers, 0 on conforming
        ! faces. psiq_face(:,:,h) = left-side nodal basis at the face quadrature
        ! points of half h (h = 0: b%psiq); the right side always uses b%psiq.
        ! psig_face: the same at the half's face LGL nodes (h = 0: b%psi), for the
        ! nodal (viscous) face terms. Slots 3, 4 = halves 1, 2 with the points in
        ! reverse order (MPI half faces, whose sides may run in opposite directions).
        ! face_half_r: the slot for the remote (received) side of an MPI face entry;
        ! nonzero only when the own side is a child (G%is_non_conforming = 3).
        integer, dimension(:),     allocatable :: face_half      ! (nface)
        integer, dimension(:),     allocatable :: face_half_r    ! (nface)
        real,    dimension(:,:,:), allocatable :: psiq_face      ! (ngl,nq,0:4)
        real,    dimension(:,:,:), allocatable :: psig_face      ! (ngl,ngl,0:4)
        integer nboun_max, num_bound, nface_nc
    end type face_CS

    public :: mod_face_create, mod_face_create_boundary, face_CS, mod_face_create_nc_list, &
              mod_face_build_node_index, mod_face_split_hanging, mod_face_nc_mpi_setup, &
              mod_face_snap_hanging, mod_face_snap_nodal, mod_face_hanging_mismatch

    private
    !-------------------------------------------------------------

    !module variables and parameters
    

  !-----------------------------------------------------------------------

contains

    !-----------------------------------------------------------------------

    subroutine mod_face_create(G, inp, b, mf)

        use mpi
        use mod_mpi_utilities, only: irank, irank0

        implicit none

        type(grid), intent(in) :: G
        type(input), intent(in) :: inp
        type(basis), intent(in) :: b
        type(face_CS), intent(inout) :: mf


        integer :: AllocateStatus, ierr  ,j , iface, nflip, nflip_all
        logical :: lflip_mesh
        logical, external :: face_is_flipped

        if(allocated(mf%normal_vector)) deallocate(mf%normal_vector,mf%jac_face,mf%imapl,mf%imapr, mf%penalty)
    
        allocate (mf%normal_vector(3,b%ngl,b%ngl,G%nface), mf%jac_face(b%ngl,b%ngl,G%nface), &
            mf%imapl(3,b%ngl,b%ngl,G%nface), mf%imapr(3,b%ngl,b%ngl,G%nface), mf%penalty(b%ngl,b%ngl,G%nface), &
            stat=AllocateStatus)
        if(allocated(mf%normal_vector_q)) deallocate(mf%normal_vector_q, mf%jac_faceq, mf%imapl_q, mf%imapr_q)
        if(inp%is_mlswe) then
            allocate (mf%normal_vector_q(3,b%nq,b%nq,G%nface), mf%jac_faceq(b%nq,b%nq,G%nface), &
                mf%imapl_q(3,b%nq,b%nq,G%nface), mf%imapr_q(3,b%nq,b%nq,G%nface), stat=AllocateStatus)
        end if
        if (AllocateStatus /= 0) stop "** Not Enough Memory - Mod_Face_Create **"

        !Create Normals
        call create_normals(mf%normal_vector,mf%jac_face,G%face,G%nface, b, G)
        ! Unstructured quad meshes: count faces whose two sides run in opposite
        ! directions (none on structured meshes, which are then unchanged)
        nflip = 0
        do iface = 1, G%nface
            if (face_is_flipped(G%face(5,iface), G%face(6,iface), G%face(7,iface), G%face(8,iface), &
                                G%face_type(iface), b, G)) nflip = nflip + 1
        end do
        call MPI_Allreduce(nflip, nflip_all, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        ! The count above sees only faces inside a rank: a partition can put every flipped face
        ! on a rank boundary. External sector meshes (unstructured) therefore always align the
        ! MPI faces; the alignment is consistent on both ranks for any mesh.
        lflip_mesh = (nflip_all > 0) .or. inp%lsector_mesh_external
        if (lflip_mesh .and. irank == irank0) print '(a,i8)', ' mod_face: flipped local faces (unstructured mesh): ', nflip_all

        !Create IMAP-DG for the sphere / non-conforming grid
        call create_imaplr(mf%imapl,mf%imapr,mf%normal_vector,mf%jac_face,G%face,G%nface, b, G, lflip_mesh)

        if(inp%is_mlswe) then
            call create_normals_quad(mf%normal_vector_q,mf%jac_faceq,G%face,G%nface, b, G)
            call create_imaplr_quad(mf%imapl_q,mf%imapr_q,mf%normal_vector_q,mf%jac_faceq,G%face,G%nface, b, G, lflip_mesh)
            call create_half_face_basis(G, b, mf)
        endif

    end subroutine mod_face_create

    !-----------------------------------------------------------------------
    !> Hanging faces of a non-conforming mesh: p4est stores each as one face with
    !> face(7) = coarse element and face(8:9) = the two children. Split each into
    !> half faces (coarse element, one child), marked G%is_non_conforming = 1: entry
    !> iface keeps the child in face(8), the child in face(9) gets a new entry after
    !> the last face. Existing face indices are unchanged. No-op on conforming meshes.
    !>
    !> Hanging faces on a rank boundary (p4est face_type 12: coarse element local,
    !> 21: coarse element on the neighbour) become one MPI face entry (face_type 2)
    !> per message copy p4est counts in par%nbh_send_recv_multi:
    !>   is_non_conforming = 2: own side is the coarse element (one entry per remote child),
    !>   is_non_conforming = 3: own side is a local child (one entry per local child).
    !> Children of a type-12 face that are local become ordinary half faces. The send/
    !> recv list is expanded to one entry (multiplicity 1) per copy, so the MPI pack,
    !> unpack and flux loops see one face per message slot. Which half each MPI entry
    !> covers is found from geometry in mod_face_nc_mpi_setup.
    !-----------------------------------------------------------------------
    subroutine mod_face_split_hanging(G, inp, b, par)

        use mpi
        use mod_mpi_utilities, only: irank, irank0
        use mod_parallel,      only: parallel_CS

        implicit none

        type(grid),        intent(inout) :: G
        type(input),       intent(in)    :: inp
        type(basis),       intent(in)    :: b
        type(parallel_CS), intent(inout) :: par

        integer :: iface, jface, jj, kk, inbh, ib, m, c, h, nhang, nhang_all, nbad, nbad_all
        integer :: nface_old, nface_new, ncopy_tot, ntot_new, ierr
        integer, dimension(:,:), allocatable :: face_new
        integer, dimension(:),   allocatable :: type_new, nc_new
        integer, dimension(:),   allocatable :: ncopy, copy_start, copy_used, copy_list
        integer, dimension(:),   allocatable :: nsr_new, multi_new, num_new

        if (size(G%face, 1) < 9) return

        nface_old = G%nface

        ! message copies of each rank-boundary hanging face
        allocate(ncopy(nface_old))
        ncopy = 0
        do jj = 1, par%num_send_recv_total
            iface = par%nbh_send_recv(jj)
            if (iface < 1 .or. iface > nface_old) cycle
            if (G%face_type(iface) == 12 .or. G%face_type(iface) == 21) &
                ncopy(iface) = ncopy(iface) + par%nbh_send_recv_multi(jj)
        end do

        nhang = 0
        nbad  = 0
        nface_new = nface_old
        do iface = 1, nface_old
            select case (G%face_type(iface))
            case (12)
                nhang = nhang + 1
                m = count(G%face(8:9,iface) > 0) + ncopy(iface)
                if (G%face(7,iface) <= 0 .or. m /= 2) nbad = nbad + 1
                nface_new = nface_new + m - 1
            case (21)
                nhang = nhang + 1
                m = count(G%face(8:9,iface) > 0)
                if (G%face(7,iface) > 0 .or. m < 1 .or. m /= ncopy(iface)) nbad = nbad + 1
                nface_new = nface_new + m - 1
            case default
                if (G%face(9,iface) > 0) then
                    nhang = nhang + 1
                    if (G%face(7,iface) <= 0 .or. G%face(8,iface) <= 0) nbad = nbad + 1
                    nface_new = nface_new + 1
                end if
            end select
        end do
        call MPI_Allreduce(nhang, nhang_all, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        call MPI_Allreduce(nbad,  nbad_all,  1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        if (nhang_all == 0) return

        if (nbad_all > 0) error stop 'mod_face_split_hanging: unexpected hanging-face table from p4est'
        if (.not. inp%is_mlswe) error stop 'hanging faces: only the multilayer (is_mlswe) model'
        if (inp%btp_collocation) error stop 'hanging faces: not with btp_collocation'
        if (inp%lgpu_kernels) error stop 'hanging faces: not with the GPU kernels (lgpu_kernels)'
        if (inp%c_APE > 0.0) error stop 'hanging faces: APE term (c_APE > 0) not supported yet'

        allocate(face_new(b%FACE_LEN, nface_new), type_new(nface_new), nc_new(nface_new))
        face_new(:, 1:nface_old) = G%face
        type_new(1:nface_old)    = G%face_type
        nc_new = 0

        ! MPI copy entries of each face, in the order they fill the send/recv list
        ncopy_tot = sum(ncopy)
        allocate(copy_start(nface_old), copy_used(nface_old), copy_list(max(ncopy_tot,1)))
        copy_used = 0
        kk = 0
        do iface = 1, nface_old
            copy_start(iface) = kk
            kk = kk + ncopy(iface)
        end do

        jface = nface_old
        do iface = 1, nface_old
            select case (G%face_type(iface))
            case (12)
                ! local children -> half faces, remote children -> MPI entries (own = coarse)
                m = 0
                do h = 1, 2
                    c = G%face(7+h,iface)
                    if (c <= 0) cycle
                    call next_entry()
                    face_new(:, jj)  = G%face(:, iface)
                    face_new(8, jj)  = c
                    face_new(9, jj)  = 0
                    type_new(jj)     = 1
                    nc_new(jj)       = 1
                end do
                do kk = 1, ncopy(iface)
                    call next_entry()
                    face_new(:, jj)  = G%face(:, iface)
                    face_new(6, jj)  = 0
                    face_new(8:9,jj) = 0
                    type_new(jj)     = 2
                    nc_new(jj)       = 2
                    copy_list(copy_start(iface)+kk) = jj
                end do
            case (21)
                ! one MPI entry per local child (own = child), in element order
                m  = 0
                kk = 0
                c  = G%face(8,iface)
                h  = G%face(9,iface)
                if (c > 0 .and. h > 0 .and. h < c) then
                    c = h
                    h = G%face(8,iface)
                end if
                if (c > 0) call add_child21(c)
                if (h > 0) call add_child21(h)
            case default
                if (G%face(9,iface) > 0) then
                    jface = jface + 1
                    face_new(:, jface)  = G%face(:, iface)
                    face_new(8, jface)  = G%face(9, iface)
                    face_new(9, jface)  = 0
                    face_new(9, iface)  = 0
                    type_new(iface)     = 1
                    type_new(jface)     = 1
                    nc_new(iface)       = 1
                    nc_new(jface)       = 1
                end if
            end select
        end do
        if (jface /= nface_new) error stop 'mod_face_split_hanging: face count mismatch'

        call move_alloc(face_new, G%face)
        call move_alloc(type_new, G%face_type)
        call move_alloc(nc_new,   G%is_non_conforming)
        G%nface = nface_new

        ! Expand the send/recv list: one entry of multiplicity 1 per message copy
        if (ncopy_tot > 0) then
            ntot_new = par%num_send_recv_total
            do jj = 1, par%num_send_recv_total
                iface = par%nbh_send_recv(jj)
                if (ncopy_at(iface) > 0) ntot_new = ntot_new + max(par%nbh_send_recv_multi(jj),1) - 1
            end do
            allocate(nsr_new(ntot_new), multi_new(ntot_new), num_new(par%num_nbh))
            num_new = 0
            jj = 0
            kk = 0
            do inbh = 1, par%num_nbh
                do ib = 1, par%num_send_recv(inbh)
                    jj = jj + 1
                    iface = par%nbh_send_recv(jj)
                    if (ncopy_at(iface) > 0 .and. par%nbh_send_recv_multi(jj) > 0) then
                        do m = 1, par%nbh_send_recv_multi(jj)
                            copy_used(iface) = copy_used(iface) + 1
                            kk = kk + 1
                            nsr_new(kk)   = copy_list(copy_start(iface) + copy_used(iface))
                            multi_new(kk) = 1
                            num_new(inbh) = num_new(inbh) + 1
                        end do
                    else
                        kk = kk + 1
                        nsr_new(kk)   = iface
                        multi_new(kk) = par%nbh_send_recv_multi(jj)
                        num_new(inbh) = num_new(inbh) + 1
                    end if
                end do
            end do
            if (kk /= ntot_new .or. any(copy_used /= ncopy)) &
                error stop 'mod_face_split_hanging: send/recv list expansion mismatch'
            call move_alloc(nsr_new,   par%nbh_send_recv)
            call move_alloc(multi_new, par%nbh_send_recv_multi)
            call move_alloc(num_new,   par%num_send_recv)
            par%num_send_recv_total = ntot_new
            deallocate(par%nbh_send_recv_half)
            allocate(par%nbh_send_recv_half(ntot_new*b%FACE_CHILDREN))
            par%nbh_send_recv_half = 0
        end if

        call MPI_Allreduce(ncopy_tot, kk, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        if (irank == irank0) print '(a,i8,a,i8,a)', ' mod_face: split ', nhang_all, &
            ' hanging faces into half faces (', kk, ' MPI half-face copies)'

    contains

        ! first entry of a face reuses its index, the others are appended
        subroutine next_entry()
            m = m + 1
            if (m == 1) then
                jj = iface
            else
                jface = jface + 1
                jj = jface
            end if
        end subroutine next_entry

        subroutine add_child21(cel)
            integer, intent(in) :: cel
            call next_entry()
            face_new(:, jj)  = G%face(:, iface)
            face_new(5, jj)  = G%face(6, iface)
            face_new(6, jj)  = 0
            face_new(7, jj)  = cel
            face_new(8:9,jj) = 0
            type_new(jj)     = 2
            nc_new(jj)       = 3
            kk = kk + 1
            copy_list(copy_start(iface)+kk) = jj
        end subroutine add_child21

        integer function ncopy_at(jf)
            integer, intent(in) :: jf
            ncopy_at = 0
            if (jf >= 1 .and. jf <= nface_old) ncopy_at = ncopy(jf)
        end function ncopy_at

    end subroutine mod_face_split_hanging

    !-----------------------------------------------------------------------
    !> Which half of the left (coarse) face each half face covers, and the left-side
    !> basis at the half's quadrature points. The right (child) side's node map
    !> imapr runs in the direction of the coarse face's imapl, so a child quadrature
    !> point xnq maps to coarse coordinate (xnq - 1)/2 (half 1) or (xnq + 1)/2 (half 2).
    !-----------------------------------------------------------------------
    subroutine create_half_face_basis(G, b, mf)

        use mod_legendre, only: lagrange_basis_filter

        implicit none

        type(grid),    intent(in)    :: G
        type(basis),   intent(in)    :: b
        type(face_CS), intent(inout) :: mf

        integer :: iface, el, er, ip_a, ip_b, ip_p, ip_q
        real    :: ab(3), s_p, s_q, ab2
        real    :: xh(b%nq), dpsi(b%ngl, b%nq), xg(b%ngl), dpsig(b%ngl, b%ngl)

        integer :: h, iq

        if (allocated(mf%face_half)) deallocate(mf%face_half, mf%face_half_r, mf%psiq_face, mf%psig_face)
        allocate(mf%face_half(G%nface), mf%face_half_r(G%nface), mf%psiq_face(b%ngl, b%nq, 0:4), &
                 mf%psig_face(b%ngl, b%ngl, 0:4))

        mf%psiq_face(:,:,0) = b%psiq
        xh = 0.5*(b%xnq - 1.0)
        call lagrange_basis_filter(b%ngl, b%xgl, b%nq, xh, b%wnq, mf%psiq_face(:,:,1), dpsi)
        xh = 0.5*(b%xnq + 1.0)
        call lagrange_basis_filter(b%ngl, b%xgl, b%nq, xh, b%wnq, mf%psiq_face(:,:,2), dpsi)

        mf%psig_face(:,:,0) = b%psi
        xg = 0.5*(b%xgl - 1.0)
        call lagrange_basis_filter(b%ngl, b%xgl, b%ngl, xg, b%wgl, mf%psig_face(:,:,1), dpsig)
        xg = 0.5*(b%xgl + 1.0)
        call lagrange_basis_filter(b%ngl, b%xgl, b%ngl, xg, b%wgl, mf%psig_face(:,:,2), dpsig)
        do h = 1, 2
            do iq = 1, b%nq
                mf%psiq_face(:,iq,h+2) = mf%psiq_face(:,b%nq+1-iq,h)
            end do
            do iq = 1, b%ngl
                mf%psig_face(:,iq,h+2) = mf%psig_face(:,b%ngl+1-iq,h)
            end do
        end do

        mf%face_half   = 0
        mf%face_half_r = 0
        do iface = 1, G%nface
            if (G%is_non_conforming(iface) /= 1) cycle
            el = G%face(7,iface)
            er = G%face(8,iface)
            ! coarse face end nodes A, B; child face end nodes P, Q (child order = coarse order)
            ip_a = G%intma(mf%imapl(1,1,1,iface),     mf%imapl(2,1,1,iface),     mf%imapl(3,1,1,iface),     el)
            ip_b = G%intma(mf%imapl(1,b%ngl,1,iface), mf%imapl(2,b%ngl,1,iface), mf%imapl(3,b%ngl,1,iface), el)
            ip_p = G%intma(mf%imapr(1,1,1,iface),     mf%imapr(2,1,1,iface),     mf%imapr(3,1,1,iface),     er)
            ip_q = G%intma(mf%imapr(1,b%ngl,1,iface), mf%imapr(2,b%ngl,1,iface), mf%imapr(3,b%ngl,1,iface), er)
            ab  = G%coord(:,ip_b) - G%coord(:,ip_a)
            ab2 = sum(ab*ab)
            s_p = sum((G%coord(:,ip_p) - G%coord(:,ip_a))*ab) / ab2
            s_q = sum((G%coord(:,ip_q) - G%coord(:,ip_a))*ab) / ab2
            if (abs(s_p) < 0.1 .and. abs(s_q - 0.5) < 0.1) then
                mf%face_half(iface) = 1
            else if (abs(s_p - 0.5) < 0.1 .and. abs(s_q - 1.0) < 0.1) then
                mf%face_half(iface) = 2
            else
                print '(a,i8,a,2f10.5)', ' create_half_face_basis: face ', iface, ' child ends at ', s_p, s_q
                error stop 'create_half_face_basis: child face is not a half of the coarse face'
            end if
        end do

    end subroutine create_half_face_basis

    !-----------------------------------------------------------------------
    !> Curved hanging faces: move the child's nodes on each hanging face onto the
    !> coarse face polynomial, so both sides of the half face share one face curve.
    !> Otherwise (sphere) the child's nodes lie on the exact surface but the coarse
    !> face is the polynomial through the coarse nodes; the coarse element then
    !> integrates its hanging face over a slightly different curve than its own,
    !> and a lake at rest is not kept at rest. Only face nodes move (a few metres
    !> on the sphere); the hanging vertex stays shared by both children. Returns
    !> .true. when there is any hanging face anywhere, so the caller rebuilds the
    !> face geometry.
    !-----------------------------------------------------------------------
    logical function mod_face_snap_hanging(G, b, mf, par) result(lhanging)

        use mod_parallel,      only: parallel_CS
        use mod_mpi_utilities, only: irank, irank0

        implicit none

        type(grid),        intent(inout) :: G
        type(basis),       intent(in)    :: b
        type(face_CS),     intent(in)    :: mf
        type(parallel_CS), intent(in)    :: par

        real, dimension(:,:), allocatable :: x
        real :: dmax

        allocate(x(3, G%npoin))
        x = G%coord
        call mod_face_snap_nodal(G, b, mf, par, x, lhanging, dmax)
        if (lhanging) then
            G%coord = x
            if (irank == irank0) print '(a,es10.3,a)', &
                ' mod_face: hanging-face child nodes moved onto the coarse face, max ', dmax, ' m'
        end if
        deallocate(x)

    end function mod_face_snap_hanging

    !-----------------------------------------------------------------------
    !> Nodal fields q(nf,npoin) at the child nodes of each hanging face set to the
    !> coarse element's face polynomial there (the face trace seen from the coarse
    !> side), so both sides of a half face carry the same trace. Applied to the
    !> coordinates (mod_face_snap_hanging) and to the initial bed, layer thicknesses
    !> and interfaces: one linear map for all fields keeps linear relations such as
    !> dp = g/alpha (z_k - z_k+1) exact at the moved nodes. Local half faces use the
    !> coarse nodes directly; MPI half faces with the child local
    !> (G%is_non_conforming = 3) receive the coarse node values and coordinates from
    !> the neighbour. lhanging: any hanging face on any rank; dmax: largest change
    !> (over all ranks).
    !-----------------------------------------------------------------------
    subroutine mod_face_snap_nodal(G, b, mf, par, q, lhanging, dmax)

        use mpi
        use mod_parallel,      only: parallel_CS
        use mod_mpi_utilities, only: MPI_PRECISION

        implicit none

        type(grid),        intent(in)    :: G
        type(basis),       intent(in)    :: b
        type(face_CS),     intent(in)    :: mf
        type(parallel_CS), intent(in)    :: par
        real,              intent(inout) :: q(:,:)
        logical,           intent(out)   :: lhanging
        real,              intent(out)   :: dmax

        integer :: iface, el, er, n, m, ip, kk, nent, slot, nf, nrec, nloc, nall, ierr
        integer, dimension(:), allocatable :: ent_face
        real,    dimension(:,:), allocatable :: sbuf, rbuf, qc
        real    :: dloc, xa(3), xb(3)

        nloc = count(G%is_non_conforming(1:G%nface) > 0)
        call MPI_Allreduce(nloc, nall, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        lhanging = (nall > 0)
        dmax = 0.0
        if (.not. lhanging) return

        nf = size(q, 1)
        allocate(qc(nf, b%ngl))
        dloc = 0.0

        ! local half faces: child nodes (imapr, in the coarse direction) from the coarse nodes
        do iface = 1, G%nface
            if (G%is_non_conforming(iface) /= 1) cycle
            el = G%face(7,iface)
            er = G%face(8,iface)
            do m = 1, b%ngl
                qc(:,m) = q(:, G%intma(mf%imapl(1,m,1,iface), mf%imapl(2,m,1,iface), &
                                       mf%imapl(3,m,1,iface), el))
            end do
            do n = 1, b%ngl
                ip = G%intma(mf%imapr(1,n,1,iface), mf%imapr(2,n,1,iface), mf%imapr(3,n,1,iface), er)
                call snap_node(ip, n, mf%face_half(iface))
            end do
        end do

        ! MPI half faces: coarse node values and coordinates from the neighbour
        call nc_mpi_slots(G, par, ent_face, nent)
        nrec = (3 + nf)*b%ngl
        allocate(sbuf(nrec, nent), rbuf(nrec, nent))
        call pack_face_coords(G, b, mf, ent_face, nent, sbuf(1:3*b%ngl,:))
        do kk = 1, nent
            iface = ent_face(kk)
            el    = G%face(7, iface)
            if (G%face_type(iface) /= 2 .or. el <= 0) cycle
            do n = 1, b%ngl
                ip = G%intma(mf%imapl(1,n,1,iface), mf%imapl(2,n,1,iface), mf%imapl(3,n,1,iface), el)
                sbuf(3*b%ngl+(n-1)*nf+1:3*b%ngl+n*nf, kk) = q(:, ip)
            end do
        end do
        call nc_mpi_exchange(par, nrec, nent, sbuf, rbuf)
        do kk = 1, nent
            iface = ent_face(kk)
            if (G%is_non_conforming(iface) /= 3) cycle
            el = G%face(7,iface)
            xa = rbuf(1:3, kk)
            xb = rbuf(3*b%ngl-2:3*b%ngl, kk)
            slot = nc_half_slot(xa, xb, sbuf(1:3,kk), sbuf(3*b%ngl-2:3*b%ngl,kk), iface)
            qc = reshape(rbuf(3*b%ngl+1:nrec, kk), (/nf, b%ngl/))
            do n = 1, b%ngl
                ip = G%intma(mf%imapl(1,n,1,iface), mf%imapl(2,n,1,iface), mf%imapl(3,n,1,iface), el)
                call snap_node(ip, n, slot)
            end do
        end do

        call MPI_Allreduce(dloc, dmax, 1, MPI_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
        deallocate(qc, sbuf, rbuf, ent_face)

    contains

        subroutine snap_node(ipn, nn, s)
            integer, intent(in) :: ipn, nn, s
            integer :: mm
            real    :: qn(nf)
            qn = 0.0
            do mm = 1, b%ngl
                qn = qn + mf%psig_face(mm,nn,s)*qc(:,mm)
            end do
            dloc = max(dloc, sqrt(sum((q(:,ipn) - qn)**2)))
            q(:,ipn) = qn
        end subroutine snap_node

    end subroutine mod_face_snap_nodal

    !-----------------------------------------------------------------------
    !> Largest difference (all ranks) between the child values of q(nf,npoin) on the
    !> hanging faces and the coarse face polynomial there; 0 without hanging faces.
    !> A field snapped by mod_face_snap_nodal gives round-off.
    !-----------------------------------------------------------------------
    real function mod_face_hanging_mismatch(G, b, mf, par, q) result(dmax)

        use mod_parallel, only: parallel_CS

        implicit none

        type(grid),        intent(in) :: G
        type(basis),       intent(in) :: b
        type(face_CS),     intent(in) :: mf
        type(parallel_CS), intent(in) :: par
        real,              intent(in) :: q(:,:)

        real, dimension(:,:), allocatable :: qs
        logical :: lhanging

        allocate(qs(size(q,1), size(q,2)))
        qs = q
        call mod_face_snap_nodal(G, b, mf, par, qs, lhanging, dmax)
        deallocate(qs)

    end function mod_face_hanging_mismatch

    !-----------------------------------------------------------------------
    !> MPI half faces (G%is_non_conforming = 2 or 3, see mod_face_split_hanging):
    !> exchange once the face geometry of every MPI face entry (own face nodes in
    !> imapl order, nodal and quadrature normals and face Jacobians) and set
    !>   own = coarse (2): face_half = half of the own face covered by the remote child,
    !>       +2 when the child runs against the own imapl direction; the entry's points
    !>       are the child's, so the normals/Jacobians become the child's (negated).
    !>   own = child  (3): face_half_r = the same for the remote (coarse) side.
    !> Call after mod_face_create (and mod_face_snap_hanging) and before any MPI face
    !> kernel; a no-op without MPI half faces.
    !-----------------------------------------------------------------------
    subroutine mod_face_nc_mpi_setup(G, b, mf, par)

        use mpi
        use mod_parallel, only: parallel_CS

        implicit none

        type(grid),        intent(in)    :: G
        type(basis),       intent(in)    :: b
        type(face_CS),     intent(inout) :: mf
        type(parallel_CS), intent(in)    :: par

        integer :: nmsg, nent, kk, iface, n, iq, nc_loc, nc_all, ierr, h, ng
        integer, dimension(:), allocatable :: ent_face
        real,    dimension(:,:), allocatable :: sbuf, rbuf

        nc_loc = count(G%is_non_conforming(1:G%nface) >= 2)
        call MPI_Allreduce(nc_loc, nc_all, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
        if (nc_all == 0) return

        call nc_mpi_slots(G, par, ent_face, nent)

        ! per slot: node coords (3*ngl), nodal normals + jac (4*ngl), quad normals + jac (4*nq)
        ng   = 3*b%ngl
        nmsg = 7*b%ngl + 4*b%nq
        allocate(sbuf(nmsg, nent), rbuf(nmsg, nent))
        sbuf = 0.0
        call pack_face_coords(G, b, mf, ent_face, nent, sbuf(1:ng,:))
        do kk = 1, nent
            iface = ent_face(kk)
            if (G%face_type(iface) /= 2 .or. G%face(7,iface) <= 0) cycle
            do n = 1, b%ngl
                sbuf(ng+4*n-3:ng+4*n-1, kk) = mf%normal_vector(:, n, 1, iface)
                sbuf(ng+4*n, kk)            = mf%jac_face(n, 1, iface)
            end do
            do iq = 1, b%nq
                sbuf(7*b%ngl+4*iq-3:7*b%ngl+4*iq-1, kk) = mf%normal_vector_q(:, iq, 1, iface)
                sbuf(7*b%ngl+4*iq, kk)                  = mf%jac_faceq(iq, 1, iface)
            end do
        end do
        call nc_mpi_exchange(par, nmsg, nent, sbuf, rbuf)

        do kk = 1, nent
            iface = ent_face(kk)
            if (G%is_non_conforming(iface) == 2) then
                ! own coarse: where the remote child's ends lie on the own face
                h = nc_half_slot(sbuf(1:3,kk), sbuf(ng-2:ng,kk), rbuf(1:3,kk), rbuf(ng-2:ng,kk), iface)
                mf%face_half(iface) = h
                ! the entry's points are the child's: take its geometry, outward from the own side
                do n = 1, b%ngl
                    mf%normal_vector(:, n, 1, iface) = -rbuf(ng+4*n-3:ng+4*n-1, kk)
                    mf%jac_face(n, 1, iface)         =  rbuf(ng+4*n, kk)
                end do
                do iq = 1, b%nq
                    mf%normal_vector_q(:, iq, 1, iface) = -rbuf(7*b%ngl+4*iq-3:7*b%ngl+4*iq-1, kk)
                    mf%jac_faceq(iq, 1, iface)          =  rbuf(7*b%ngl+4*iq, kk)
                end do
            else if (G%is_non_conforming(iface) == 3) then
                ! own child: where the own ends lie on the remote coarse face
                mf%face_half_r(iface) = nc_half_slot(rbuf(1:3,kk), rbuf(ng-2:ng,kk), &
                                                     sbuf(1:3,kk), sbuf(ng-2:ng,kk), iface)
            end if
        end do

        deallocate(ent_face, sbuf, rbuf)

    end subroutine mod_face_nc_mpi_setup

    !-----------------------------------------------------------------------
    !> MPI message slots in send/recv order (as in pack_and_send_df_btp): the face
    !> entry of each slot.
    !-----------------------------------------------------------------------
    subroutine nc_mpi_slots(G, par, ent_face, nent)

        use mod_parallel, only: parallel_CS

        implicit none

        type(grid),        intent(in)  :: G
        type(parallel_CS), intent(in)  :: par
        integer, dimension(:), allocatable, intent(out) :: ent_face
        integer,           intent(out) :: nent

        integer :: jj, kk, inbh, ib, n

        nent = 0
        do jj = 1, par%num_send_recv_total
            nent = nent + par%nbh_send_recv_multi(jj)
        end do
        allocate(ent_face(max(nent,1)))
        kk = 0
        jj = 0
        do inbh = 1, par%num_nbh
            do ib = 1, par%num_send_recv(inbh)
                jj = jj + 1
                do n = 1, par%nbh_send_recv_multi(jj)
                    kk = kk + 1
                    ent_face(kk) = par%nbh_send_recv(jj)
                end do
            end do
        end do

    end subroutine nc_mpi_slots

    !-----------------------------------------------------------------------
    !> Own face node coordinates (imapl order) of each MPI slot's face entry.
    !-----------------------------------------------------------------------
    subroutine pack_face_coords(G, b, mf, ent_face, nent, sbuf)

        implicit none

        type(grid),    intent(in)  :: G
        type(basis),   intent(in)  :: b
        type(face_CS), intent(in)  :: mf
        integer,       intent(in)  :: nent, ent_face(:)
        real,          intent(out) :: sbuf(3*b%ngl, nent)

        integer :: kk, iface, el, n, ip

        sbuf = 0.0
        do kk = 1, nent
            iface = ent_face(kk)
            el    = G%face(7, iface)
            if (G%face_type(iface) /= 2 .or. el <= 0) cycle
            do n = 1, b%ngl
                ip = G%intma(mf%imapl(1,n,1,iface), mf%imapl(2,n,1,iface), mf%imapl(3,n,1,iface), el)
                sbuf(3*n-2:3*n, kk) = G%coord(:, ip)
            end do
        end do

    end subroutine pack_face_coords

    !-----------------------------------------------------------------------
    !> Swap one nmsg-long record per MPI slot with the neighbours.
    !-----------------------------------------------------------------------
    subroutine nc_mpi_exchange(par, nmsg, nent, sbuf, rbuf)

        use mpi
        use mod_parallel,      only: parallel_CS
        use mod_mpi_utilities, only: MPI_PRECISION

        implicit none

        type(parallel_CS), intent(in)  :: par
        integer,           intent(in)  :: nmsg, nent
        real,              intent(in)  :: sbuf(nmsg, nent)
        real,              intent(out) :: rbuf(nmsg, nent)

        integer :: nreq, istart, jj, inbh, ib, nsize, ierr
        integer, dimension(2*max(par%num_nbh,1)) :: ireq

        rbuf   = 0.0
        nreq   = 0
        istart = 1
        jj     = 0
        do inbh = 1, par%num_nbh
            nsize = 0
            do ib = 1, par%num_send_recv(inbh)
                jj = jj + 1
                nsize = nsize + par%nbh_send_recv_multi(jj)
            end do
            if (nsize > 0) then
                nreq = nreq + 1
                call mpi_irecv(rbuf(1, istart), nsize*nmsg, MPI_PRECISION, par%nbh_proc(inbh)-1, 97, &
                               MPI_COMM_WORLD, ireq(nreq), ierr)
                nreq = nreq + 1
                call mpi_isend(sbuf(1, istart), nsize*nmsg, MPI_PRECISION, par%nbh_proc(inbh)-1, 97, &
                               MPI_COMM_WORLD, ireq(nreq), ierr)
            end if
            istart = istart + nsize
        end do
        call mpi_waitall(nreq, ireq, MPI_STATUSES_IGNORE, ierr)

    end subroutine nc_mpi_exchange

    !-----------------------------------------------------------------------
    !> Basis slot of a half face: which half of the coarse face A-B the child face
    !> P-Q covers (1, 2), +2 when P-Q runs against A-B.
    !-----------------------------------------------------------------------
    integer function nc_half_slot(xa, xb, xp, xq, iface) result(h)

        implicit none

        real,    intent(in) :: xa(3), xb(3), xp(3), xq(3)
        integer, intent(in) :: iface

        real :: ab(3), s_p, s_q, s_lo, s_hi

        ab   = xb - xa
        s_p  = sum((xp - xa)*ab) / sum(ab*ab)
        s_q  = sum((xq - xa)*ab) / sum(ab*ab)
        s_lo = min(s_p, s_q)
        s_hi = max(s_p, s_q)
        if (abs(s_lo) < 0.1 .and. abs(s_hi - 0.5) < 0.1) then
            h = 1
        else if (abs(s_lo - 0.5) < 0.1 .and. abs(s_hi - 1.0) < 0.1) then
            h = 2
        else
            print '(a,i8,a,2f10.5)', ' nc_half_slot: face ', iface, ' child ends at ', s_p, s_q
            error stop 'nc_half_slot: child face is not a half of the coarse face'
        end if
        if (s_p > s_q) h = h + 2

    end function nc_half_slot

    !-----------------------------------------------------------------------
    subroutine mod_face_build_node_index(G, b, mf)

        ! Face node -> global node index table mf%face_I, so face kernels do
        ! one index load per gather instead of the imapl -> intma chain.
        ! Call once the mesh, faces and boundary flags are final.

        implicit none

        type(grid),    intent(in)    :: G
        type(basis),   intent(in)    :: b
        type(face_CS), intent(inout) :: mf

        integer :: iface, n, el, er

        if (allocated(mf%face_I)) deallocate(mf%face_I)
        allocate(mf%face_I(b%ngl, 2, G%nface))
        mf%face_I = 0

        do iface = 1, G%nface
            el = G%face(7, iface)
            er = G%face(8, iface)
            do n = 1, b%ngl
                if (el > 0) mf%face_I(n,1,iface) = &
                    G%intma(mf%imapl(1,n,1,iface), mf%imapl(2,n,1,iface), mf%imapl(3,n,1,iface), el)
                if (er > 0) mf%face_I(n,2,iface) = &
                    G%intma(mf%imapr(1,n,1,iface), mf%imapr(2,n,1,iface), mf%imapr(3,n,1,iface), er)
            end do
        end do

    end subroutine mod_face_build_node_index

    !-----------------------------------------------------------------------
    subroutine mod_face_create_boundary(G, mf, nboun)

        implicit none

        type(grid), intent(in) :: G
        type(face_CS), intent(inout) :: mf

        integer nboun

        if(allocated(mf%face_send)) deallocate(mf%face_send, mf%face_bound)
        allocate( mf%face_send(nboun), mf%face_bound(G%nface))
        
    end subroutine mod_face_create_boundary

    !-----------------------------------------------------------------------
    subroutine mod_face_create_nc_list(mf, G)

        implicit none
        
        type(face_CS), intent(inout) :: mf
        type(grid), intent(in) :: G

        integer :: i,j

        j = 0

        mf%nface_nc = 0
        do i=1,G%nface
            if(G%face(9,i)>0 .or. G%face_type(i)==12) mf%nface_nc = mf%nface_nc + 1
        end do

        if(allocated(mf%face_nc)) deallocate(mf%face_nc)
        allocate(mf%face_nc(mf%nface_nc))
        mf%face_nc=0

        if(mf%nface_nc>0) then
            do i=1,G%nface
                if(G%face(9,i)>0 .or. G%face_type(i)==12) then
                    j=j+1
                    mf%face_nc(j)=i
                end if
            end do

            if (mf%nface_nc.ne.j) then
                print*,"mod_face_create_nc_list: number of non-conforming faces mismatch"
                stop
            end if
        end if

    end subroutine mod_face_create_nc_list

end module mod_face
