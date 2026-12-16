!----------------------------------------------------------------------!
!>This module builds the Faces and Normals
!>@author  J.F. Kelly on 11/2009
!>           Department of Applied Mathematics
!>           Naval Postgraduate School
!>           Monterey, CA 93943-5216
!>@date 11 October 2009
!> Creates normals for spectral element hexahedra
!>@date 16 November 2009
!>@date December 2014, Daniel S. Abdi, Fixed bug in jac_face
!> and modified for inter-processor faces
!>@ modified by Yao Gahounzo 
!>      Computing PhD 
!       Boise State University
!       Date: April 03, 2023
!----------------------------------------------------------------------!
subroutine create_normals(nv,jac_face,face,nface, b, G)

    use mod_basis
    use mod_grid
    use mod_gradient, only: compute_local_gradient_v3

    implicit none

    type(basis), intent(in) :: b
    type(grid), intent(in) :: G

    !global
    integer, intent(in) :: nface
    real, dimension(3,b%ngl,b%ngl,nface), intent(out) :: nv
    real, dimension(b%ngl,b%ngl,nface), intent(out) :: jac_face
    integer, intent(in) :: face(b%FACE_LEN,nface)

    !local
    integer :: iface, i, j, k, ip, l, m
    integer :: ilocl, ilocr, iel, ier, ndim
    real :: ww, nx, ny, nz, nlen, xn, yn, zn, rnorm
    logical :: lhalf

    !local arrays
    real, dimension(b%nglx,b%ngly,b%nglz) :: x, y, z
    real, dimension(b%nglx,b%ngly,b%nglz) :: x_ksi, x_eta, x_zeta, &
        y_ksi, y_eta, y_zeta, &
        z_ksi, z_eta, z_zeta
  
    !Initialize MXM dimension
    ndim=1

    !initialize the global matrix
    nv=0
    jac_face=0

    !loop thru the faces
    do iface=1,nface

        !Store Left and Right Elements
        ilocl=face(5,iface)
        ilocr=face(6,iface)
        iel= face(7,iface)
        ier= face(8,iface)

        ! Half face of a hanging face: normals and lengths from the child (right)
        ! element, whose face is the half; the normal is reversed to point out of
        ! the coarse (left) element.
        lhalf = (G%is_non_conforming(iface) == 1)
        if (lhalf) then
            iel   = ier
            ilocl = ilocr
        end if

        if(iel.ne.0) then
        
            !Store Element Variables
            do k=1,b%nglz
                do j=1,b%ngly
                    do i=1,b%nglx
                        ip=G%intma(i,j,k,iel)
                        x(i,j,k)=G%coord(1,ip)
                        y(i,j,k)=G%coord(2,ip)
                        z(i,j,k)=G%coord(3,ip)
                    end do !i
                end do !j
            end do !k
        
            !Construct Mapping Derivatives
            call compute_local_gradient_v3(x_ksi,x_eta,x_zeta,x,b,ndim)
            call compute_local_gradient_v3(y_ksi,y_eta,y_zeta,y,b,ndim)
            call compute_local_gradient_v3(z_ksi,z_eta,z_zeta,z,b,ndim)
           
            !set jacobian matrix J for 2D

            do k=1,b%nglz
                do j=1,b%ngly
                    do i=1,b%nglx
                        if(b%nglx == 1) then
                            x_ksi(i,j,k) = 1;  y_ksi(i,j,k) = 0;  z_ksi(i,j,k) = 0;
                            x_eta(i,j,k) = 0;  x_zeta(i,j,k) = 0;
                        endif
                        if(b%ngly == 1) then
                            x_eta(i,j,k) = 0;  y_eta(i,j,k) = 1;  z_eta(i,j,k) = 0;
                            y_ksi(i,j,k) = 0; y_zeta(i,j,k) = 0;
                        endif
                        if(b%nglz == 1) then
                            xn = y_ksi(i,j,k)*z_eta(i,j,k) - z_ksi(i,j,k)*y_eta(i,j,k)
                            yn = z_ksi(i,j,k)*x_eta(i,j,k) - x_ksi(i,j,k)*z_eta(i,j,k)
                            zn = x_ksi(i,j,k)*y_eta(i,j,k) - y_ksi(i,j,k)*x_eta(i,j,k)
                            rnorm = sqrt(xn*xn + yn*yn + zn*zn)
                            if (rnorm > 0.0) then
                                x_zeta(i,j,k) = xn / rnorm
                                y_zeta(i,j,k) = yn / rnorm
                                z_zeta(i,j,k) = zn / rnorm
                            else
                                x_zeta(i,j,k) = 0.0; y_zeta(i,j,k) = 0.0; z_zeta(i,j,k) = 1.0
                            end if
                            ! lradial_sphere_normal: zeta = exact radial direction (node position), as in
                            ! numa_bonev_tsunami. Shared by both elements of a face, so face normals are
                            ! equal and opposite across local and MPI faces.
                            if (G%lradial_normal) then
                                rnorm = sqrt(x(i,j,k)**2 + y(i,j,k)**2 + z(i,j,k)**2)
                                x_zeta(i,j,k) = x(i,j,k) / rnorm
                                y_zeta(i,j,k) = y(i,j,k) / rnorm
                                z_zeta(i,j,k) = z(i,j,k) / rnorm
                            end if
                        endif
                    enddo
                enddo
            enddo
              
            !Compute Normals
            select case (ilocl)
           
                case(1)
                    ! Face 1: zeta = -1
                    do l=1,b%nglx
                        do m = 1,b%ngly
                            ww=b%wglx(l)*b%wgly(m)
                            i = l
                            j = m
                            k = 1
                            nx = + y_eta(i,j,k)*z_ksi(i,j,k) - z_eta(i,j,k)*y_ksi(i,j,k)
                            ny = - x_eta(i,j,k)*z_ksi(i,j,k) + z_eta(i,j,k)*x_ksi(i,j,k)
                            nz = + x_eta(i,j,k)*y_ksi(i,j,k) - y_eta(i,j,k)*x_ksi(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            jac_face(l,m,iface) = ww*nlen
                            nv(1,l,m,iface) = nx/nlen
                            nv(2,l,m,iface) = ny/nlen
                            nv(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l
           
                case(2)
                    ! Face 2: zeta = +1
                    do l=1,b%nglx
                        do m=1,b%ngly
                            ww=b%wglx(l)*b%wgly(m)
                            i = l
                            j = m
                            k = b%nglz
                            nx = - y_eta(i,j,k)*z_ksi(i,j,k) + z_eta(i,j,k)*y_ksi(i,j,k)
                            ny = + x_eta(i,j,k)*z_ksi(i,j,k) - z_eta(i,j,k)*x_ksi(i,j,k)
                            nz = - x_eta(i,j,k)*y_ksi(i,j,k) + y_eta(i,j,k)*x_ksi(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            jac_face(l,m,iface) = ww*nlen
                            nv(1,l,m,iface) = nx/nlen
                            nv(2,l,m,iface) = ny/nlen
                            nv(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l

                case(3)
                    ! Face 3: eta = -1
                    do l=1,b%nglx
                        do m=1,b%nglz
                            ww=b%wglx(l)*b%wglz(m)
                            i = l
                            j = 1
                            k = m
                            nx = + y_ksi(i,j,k)*z_zeta(i,j,k) - z_ksi(i,j,k)*y_zeta(i,j,k)
                            ny = - x_ksi(i,j,k)*z_zeta(i,j,k) + z_ksi(i,j,k)*x_zeta(i,j,k)
                            nz = + x_ksi(i,j,k)*y_zeta(i,j,k) - y_ksi(i,j,k)*x_zeta(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            jac_face(l,m,iface) = ww*nlen
                            nv(1,l,m,iface) = nx/nlen
                            nv(2,l,m,iface) = ny/nlen
                            nv(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l

                case(4)
                    ! Face 4: eta = +1
                    do l=1,b%nglx
                        do m=1,b%nglz
                            ww=b%wglx(l)*b%wglz(m)
                            i = l
                            j = b%ngly
                            k = m
                            nx = - y_ksi(i,j,k)*z_zeta(i,j,k) + z_ksi(i,j,k)*y_zeta(i,j,k)
                            ny = + x_ksi(i,j,k)*z_zeta(i,j,k) - z_ksi(i,j,k)*x_zeta(i,j,k)
                            nz = - x_ksi(i,j,k)*y_zeta(i,j,k) + y_ksi(i,j,k)*x_zeta(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            jac_face(l,m,iface) = ww*nlen
                            nv(1,l,m,iface) = nx/nlen
                            nv(2,l,m,iface) = ny/nlen
                            nv(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l

                case(5)
                    ! Face 5: ksi = -1
                    do l=1,b%ngly
                        do m=1,b%nglz
                            ww=b%wgly(l)*b%wglz(m)
                            i = 1
                            j = l
                            k = m
                            nx = - y_eta(i,j,k)*z_zeta(i,j,k) + z_eta(i,j,k)*y_zeta(i,j,k)
                            ny = + x_eta(i,j,k)*z_zeta(i,j,k) - z_eta(i,j,k)*x_zeta(i,j,k)
                            nz = - x_eta(i,j,k)*y_zeta(i,j,k) + y_eta(i,j,k)*x_zeta(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            jac_face(l,m,iface) = ww*nlen
                            nv(1,l,m,iface) = nx/nlen
                            nv(2,l,m,iface) = ny/nlen
                            nv(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l

                case(6)
                    ! Face 6: ksi = +1
                    do l=1,b%ngly
                        do m=1,b%nglz
                            ww=b%wgly(l)*b%wglz(m)
                            i = b%nglx
                            j = l
                            k = m
                            nx = + y_eta(i,j,k)*z_zeta(i,j,k) - z_eta(i,j,k)*y_zeta(i,j,k)
                            ny = - x_eta(i,j,k)*z_zeta(i,j,k) + z_eta(i,j,k)*x_zeta(i,j,k)
                            nz = + x_eta(i,j,k)*y_zeta(i,j,k) - y_eta(i,j,k)*x_zeta(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            jac_face(l,m,iface) = ww*nlen
                            nv(1,l,m,iface) = nx/nlen
                            nv(2,l,m,iface) = ny/nlen
                            nv(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l
            end select
            if (lhalf) nv(:,:,:,iface) = -nv(:,:,:,iface)
        end if
    end do !iface

end subroutine create_normals
!----------------------------------------------------------------------!
!>@brief Create (global) data structure imapl and imapr, which denote the node
!> points which need to be sent to the left element and the right element
!> in the construction of DG-fluxes
!>@author James F. Kelly
!>@date 11 October 2010
!>@date 28 May 2015, Daniel S. Abdi
!----------------------------------------------------------------------!
subroutine create_imaplr(imapl,imapr,nv,jac_face,face,nface, b, G, lflip_mesh)

    use mod_basis
    use mod_grid
  
    implicit none

    type(basis), intent(in) :: b
    type(grid), intent(in) :: G
    logical, intent(in) :: lflip_mesh  ! mesh has flipped faces (unstructured)
  
    integer nface, ngl_i, ngl_j, ngl_ij, plane_ij
    integer face(b%FACE_LEN,nface), imapl(3,b%ngl,b%ngl,nface), imapr(3,b%ngl,b%ngl,nface)
    integer iface, ilocl, ilocr, i, j, k, ii, l, m, iel, ier, il, ir,ip, isort
    integer jmapl(3,b%ngl2), jmapr(3,b%ngl2),  orderl(b%ngl2), orderr(b%ngl2)
    real nodel(b%ngl2), noder(b%ngl2)
    real nv(3,b%ngl,b%ngl,nface),jac_face(b%ngl,b%ngl,nface)
    real nvc(3,b%ngl,b%ngl), jac_facec(b%ngl,b%ngl)
    real x, y, z

    integer ik,jk,kk
    logical, external :: face_is_flipped, face_mpi_reversed

    do iface = 1,nface
        ilocl=face(5,iface)
        ilocr=face(6,iface)
        iel= face(7,iface)
        ier= face(8,iface)

        call mod_grid_get_face_ngl(b, ilocl, ngl_i, ngl_j, plane_ij)
        if(G%face_type(iface)==21) call mod_grid_get_face_ngl(b, ilocr, ngl_i, ngl_j, ngl_ij)

        ii = 0
        do l = 1,ngl_i
            do m = 1,ngl_j
                ii = ii + 1

                !store Left-Side local GridPoint Pointers
                select case (ilocl)
                    case(1)
                        ! Face 1: zeta = -1
                        i = l
                        j = m
                        k = 1
                    case(2)
                        ! Face 2: zeta = +1
                        i = l
                        j = m
                        k = b%nglz
                    case(3)
                        ! Face 3: eta = -1
                        i = l
                        j = 1
                        k = m
                    case(4)
                        ! Face 4: eta = +1
                        i = l
                        j = b%ngly
                        k = m
                    case(5)
                        ! Face 5: ksi = -1
                        i = 1
                        j = l
                        k = m
                    case(6)
                        ! Face 6: ksi = +1
                        i = b%nglx
                        j = l
                        k = m
                end select
                jmapl(1,ii)=i
                jmapl(2,ii)=j
                jmapl(3,ii)=k

                if(iel>0) then
                    !sort based on coordinate NOT local node id
                    ip = G%intma(i,j,k,iel);
                    x = G%coord(1,ip);
                    y = G%coord(2,ip);
                    z = G%coord(3,ip);
                    nodel(ii)=sqrt(x*x+y*y+z*z)+x-2*y+3*z
                else
                    nodel(ii)=ii
                end if

                !Now Store Right-Side Local GridPoint Pointers
                select case (ilocr)

                    case(1)
                        ! Face 1: zeta = -1
                        i = l
                        j = m
                        k = 1
                    case(2)
                        ! Face 2: zeta = +1
                        i = l
                        j = m
                        k = b%nglz
                    case(3)
                        ! Face 3: eta = -1
                        i = l
                        j = 1
                        k = m
                    case(4)
                        ! Face 4: eta = +1
                        i = l
                        j = b%ngly
                        k = m
                    case(5)
                        ! Face 5: ksi = -1
                        i = 1
                        j = l
                        k = m
                    case(6)
                        ! Face 6: ksi = +1
                        i = b%nglx
                        j = l
                        k = m
                end select
                jmapr(1,ii)=i
                jmapr(2,ii)=j
                jmapr(3,ii)=k
                if ((ier > 0).and.(G%face_type(iface).ne.21)) then
                    !sort based on coordinate NOT local node id
                    ip = G%intma(i,j,k,ier);
                    x = G%coord(1,ip);
                    y = G%coord(2,ip);
                    z = G%coord(3,ip);
                    noder(ii)=sqrt(x*x+y*y+z*z)+x-2*y+3*z
                else
                    noder(ii)=nodel(ii)
                end if
            end do   !m
        end do !l
     
        ngl_ij=ngl_i * ngl_j
        do l=1,ngl_ij
            orderl(l)=l
            orderr(l)=l
        end do
        ! unstructured meshes: the right element may run along the edge the other way
        if (face_is_flipped(ilocl, ilocr, iel, ier, G%face_type(iface), b, G)) then
            do l=1,ngl_ij
                orderr(l)=ngl_ij+1-l
            end do
        end if
        ! ... and on MPI faces both ranks must use the same direction
        if (lflip_mesh) then
            if (face_mpi_reversed(ilocl, iel, ier, G%face_type(iface), b, G)) then
                do l=1,ngl_ij
                    orderl(l)=ngl_ij+1-l
                    orderr(l)=ngl_ij+1-l
                end do
            end if
        end if

        !store imapl,imapr
        ii = 0
        do i=1,ngl_i
            do j=1,ngl_j
                ii = ii + 1
                il=orderl(ii)
                ir=orderr(ii)
                imapl(:,i,j,iface)=jmapl(:,il)
                imapr(:,i,j,iface)=jmapr(:,ir)
         
                !sort normals (half face: computed on the right element, in its order)
                isort = il
                if (G%is_non_conforming(iface) == 1) isort = ir
                l = (isort - 1)/ngl_j + 1
                m = mod(isort - 1,ngl_j) + 1
                nvc(:,i,j)=nv(:,l,m,iface)
                jac_facec(i,j)=jac_face(l,m,iface)
            end do
        end do !l

        !Store sorted normals
        do i=1,ngl_i
            do j=1,ngl_j
                nv(:,i,j,iface)=nvc(:,i,j)
                jac_face(i,j,iface)=jac_facec(i,j)
            end do
        end do !l


    end do !iface

end subroutine create_imaplr

!----------------------------------------------------------------------!
!>@brief True when the right element of a local face runs along the
!> shared edge in the opposite direction to the left element (possible
!> on unstructured quad meshes; never on structured ones). Compares the
!> directions (last - first face node) of the two sides.
!> Faces with a boundary or MPI neighbour: .false.
!----------------------------------------------------------------------!
logical function face_is_flipped(ilocl, ilocr, iel, ier, face_type, b, G)

    use mod_basis
    use mod_grid

    implicit none

    type(basis), intent(in) :: b
    type(grid), intent(in) :: G
    integer, intent(in) :: ilocl, ilocr, iel, ier, face_type

    integer :: il1, jl1, iln, jln, ir1, jr1, irn, jrn, ipl1, ipln, ipr1, iprn

    face_is_flipped = .false.
    if (iel <= 0 .or. ier <= 0 .or. face_type == 21) return

    call face_end_nodes(ilocl, il1, jl1, iln, jln)
    call face_end_nodes(ilocr, ir1, jr1, irn, jrn)
    ipl1 = G%intma(il1, jl1, 1, iel)
    ipln = G%intma(iln, jln, 1, iel)
    ipr1 = G%intma(ir1, jr1, 1, ier)
    iprn = G%intma(irn, jrn, 1, ier)
    ! Edge directions of the two sides opposed. Also holds for a half face (a hanging
    ! face's child side), whose end nodes are not the left side's.
    face_is_flipped = sum((G%coord(:,iprn) - G%coord(:,ipr1)) * &
                          (G%coord(:,ipln) - G%coord(:,ipl1))) < 0.0

contains

    subroutine face_end_nodes(iloc, i1, j1, in, jn)
        integer, intent(in)  :: iloc
        integer, intent(out) :: i1, j1, in, jn
        select case (iloc)
            case(3)                       ! eta = -1: i runs
                i1 = 1; j1 = 1; in = b%nglx; jn = 1
            case(4)                       ! eta = +1
                i1 = 1; j1 = b%ngly; in = b%nglx; jn = b%ngly
            case(5)                       ! ksi = -1: j runs
                i1 = 1; j1 = 1; in = 1; jn = b%ngly
            case(6)                       ! ksi = +1
                i1 = b%nglx; j1 = 1; in = b%nglx; jn = b%ngly
            case default
                i1 = 1; j1 = 1; in = 1; jn = 1
        end select
    end subroutine face_end_nodes

end function face_is_flipped

!----------------------------------------------------------------------!
!>@brief MPI faces on meshes with flipped faces: true when the local
!> element's natural face direction is against a fixed global direction
!> (d.w < 0, d = last - first face node, w = (1, sqrt2, sqrt3)). Both
!> ranks then pack and read the shared face in the same order.
!----------------------------------------------------------------------!
logical function face_mpi_reversed(ilocl, iel, ier, face_type, b, G)

    use mod_basis
    use mod_grid

    implicit none

    type(basis), intent(in) :: b
    type(grid), intent(in) :: G
    integer, intent(in) :: ilocl, iel, ier, face_type

    integer :: i1, j1, in, jn
    real :: d(3), s

    face_mpi_reversed = .false.
    if (face_type /= 2 .or. ier /= 0 .or. iel <= 0) return

    select case (ilocl)
        case(3)
            i1 = 1; j1 = 1; in = b%nglx; jn = 1
        case(4)
            i1 = 1; j1 = b%ngly; in = b%nglx; jn = b%ngly
        case(5)
            i1 = 1; j1 = 1; in = 1; jn = b%ngly
        case(6)
            i1 = b%nglx; j1 = 1; in = b%nglx; jn = b%ngly
        case default
            return
    end select
    d = G%coord(:, G%intma(in, jn, 1, iel)) - G%coord(:, G%intma(i1, j1, 1, iel))
    s = d(1) + sqrt(2.0)*d(2) + sqrt(3.0)*d(3)
    if (abs(s) < 1.0e-6*sqrt(sum(d**2))) print *, 'WARNING face_mpi_reversed: face nearly normal to w'
    face_mpi_reversed = (s < 0.0)

end function face_mpi_reversed
