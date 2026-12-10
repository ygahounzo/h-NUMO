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
        integer nboun_max, num_bound, nface_nc
    end type face_CS

    public :: mod_face_create, mod_face_create_boundary, face_CS, mod_face_create_nc_list, &
              mod_face_build_node_index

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
        endif

    end subroutine mod_face_create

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
