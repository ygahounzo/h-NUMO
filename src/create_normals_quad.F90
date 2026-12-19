!----------------------------------------------------------------------!
!>This module builds the Faces and Normals at quadrature points
!>@ author by Yao Gahounzo 
!>      Computing PhD 
!       Boise State University
!       Date: March 27, 2023
!----------------------------------------------------------------------!
subroutine create_normals_quad(nv_q,jac_faceq,face,nface,b,G)

    use mod_basis
    use mod_grid
    use mod_gradient, only: compute_local_gradient_quad_v3

    implicit none

    type(basis), intent(in) :: b
    type(grid), intent(in) :: G

    !global
    integer, intent(in) :: nface
    real, dimension(3,b%nq,b%nq,nface), intent(out) :: nv_q
    real, dimension(b%nq,b%nq,nface), intent(out) :: jac_faceq
    integer, intent(in) :: face(b%FACE_LEN,nface)

    !local
    integer :: iface, i, j, k, ip, l, m
    integer :: ilocl, ilocr, iel, ier, ndim
    real :: ww, nx, ny, nz, nlen, xn, yn, zn, rnorm
    integer :: rn, rm
    logical :: lhalf

    !local arrays
    real, dimension(b%nglx,b%ngly,b%nglz) :: x, y, z
    real, dimension(b%nqx,b%nqy,b%nqz) :: x_ksiq, x_etaq, x_zetaq
    real, dimension(b%nqx,b%nqy,b%nqz) :: y_ksiq, y_etaq, y_zetaq
    real, dimension(b%nqx,b%nqy,b%nqz) :: z_ksiq, z_etaq, z_zetaq
  
    !Initialize MXM dimension
    ndim=1

    !initialize the global matrix
    nv_q=0.0
    jac_faceq=0.0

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

                        !print* ,'x = ',x(i,j,k)
                    end do !i
                end do !j
            end do !k

            !Construct Mapping Derivatives

            call compute_local_gradient_quad_v3(x_ksiq,x_etaq,x_zetaq,x,b)
            call compute_local_gradient_quad_v3(y_ksiq,y_etaq,y_zetaq,y,b)
            call compute_local_gradient_quad_v3(z_ksiq,z_etaq,z_zetaq,z,b)

            !set jacobian matrix J for 2D

            do k=1,b%nqz
                do j=1,b%nqy
                    do i=1,b%nqx
                        if(b%nqx == 1) then
                            x_ksiq(i,j,k) = 1.0;  y_ksiq(i,j,k) = 0.0;  z_ksiq(i,j,k) = 0.0;
                            x_etaq(i,j,k) = 0.0;  x_zetaq(i,j,k) = 0.0;
                        endif
                        if(b%nqy == 1) then
                            x_etaq(i,j,k) = 0.0;  y_etaq(i,j,k) = 1.0;  z_etaq(i,j,k) = 0.0;
                            y_ksiq(i,j,k) = 0.0; y_zetaq(i,j,k) = 0.0;
                        endif
                        if(b%nqz == 1) then
                            xn = y_ksiq(i,j,k)*z_etaq(i,j,k) - z_ksiq(i,j,k)*y_etaq(i,j,k)
                            yn = z_ksiq(i,j,k)*x_etaq(i,j,k) - x_ksiq(i,j,k)*z_etaq(i,j,k)
                            zn = x_ksiq(i,j,k)*y_etaq(i,j,k) - y_ksiq(i,j,k)*x_etaq(i,j,k)
                            rnorm = sqrt(xn*xn + yn*yn + zn*zn)
                            if (rnorm > 0.0) then
                                x_zetaq(i,j,k) = xn / rnorm
                                y_zetaq(i,j,k) = yn / rnorm
                                z_zetaq(i,j,k) = zn / rnorm
                            else
                                x_zetaq(i,j,k) = 0.0; y_zetaq(i,j,k) = 0.0; z_zetaq(i,j,k) = 1.0
                            end if
                            ! lradial_sphere_normal: zeta = exact radial direction (position interpolated
                            ! to the quadrature point), as in numa_bonev_tsunami. Shared by both elements
                            ! of a face, so face normals are equal and opposite across local and MPI faces.
                            if (G%lradial_normal) then
                                xn = 0.0; yn = 0.0; zn = 0.0
                                do rm = 1, b%ngly
                                    do rn = 1, b%nglx
                                        xn = xn + b%psiqx(rn,i)*b%psiqy(rm,j)*x(rn,rm,1)
                                        yn = yn + b%psiqx(rn,i)*b%psiqy(rm,j)*y(rn,rm,1)
                                        zn = zn + b%psiqx(rn,i)*b%psiqy(rm,j)*z(rn,rm,1)
                                    end do
                                end do
                                rnorm = sqrt(xn*xn + yn*yn + zn*zn)
                                x_zetaq(i,j,k) = xn / rnorm
                                y_zetaq(i,j,k) = yn / rnorm
                                z_zetaq(i,j,k) = zn / rnorm
                            end if
                        endif
                    enddo
                enddo
            enddo
              
            !Compute Normals
            select case (ilocl)
           
                case(1)
                    ! Face 1: zeta = -1
                    do l=1,b%nqx
                        do m = 1,b%nqy
                            ww=b%wnqx(l)*b%wnqy(m)
                            i = l
                            j = m
                            k = 1
                            nx = + y_etaq(i,j,k)*z_ksiq(i,j,k) - z_etaq(i,j,k)*y_ksiq(i,j,k)
                            ny = - x_etaq(i,j,k)*z_ksiq(i,j,k) + z_etaq(i,j,k)*x_ksiq(i,j,k)
                            nz = + x_etaq(i,j,k)*y_ksiq(i,j,k) - y_etaq(i,j,k)*x_ksiq(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            !print*, 'nlen = ', nlen
                            jac_faceq(l,m,iface) = ww*nlen
                            nv_q(1,l,m,iface) = nx/nlen
                            nv_q(2,l,m,iface) = ny/nlen
                            nv_q(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l
           
                case(2)
                    ! Face 2: zeta = +1
                    do l=1,b%nqx
                        do m=1,b%nqy
                            ww=b%wnqx(l)*b%wnqy(m)
                            i = l
                            j = m
                            k = b%nqz
                            nx = - y_etaq(i,j,k)*z_ksiq(i,j,k) + z_etaq(i,j,k)*y_ksiq(i,j,k)
                            ny = + x_etaq(i,j,k)*z_ksiq(i,j,k) - z_etaq(i,j,k)*x_ksiq(i,j,k)
                            nz = - x_etaq(i,j,k)*y_ksiq(i,j,k) + y_etaq(i,j,k)*x_ksiq(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            jac_faceq(l,m,iface) = ww*nlen
                            nv_q(1,l,m,iface) = nx/nlen
                            nv_q(2,l,m,iface) = ny/nlen
                            nv_q(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l

                case(3)
                    ! Face 3: eta = -1
                    do l=1,b%nqx
                        do m=1,b%nqz
                            ww=b%wnqx(l)*b%wnqz(m)
                            i = l
                            j = 1
                            k = m
                            nx = + y_ksiq(i,j,k)*z_zetaq(i,j,k) - z_ksiq(i,j,k)*y_zetaq(i,j,k)
                            ny = - x_ksiq(i,j,k)*z_zetaq(i,j,k) + z_ksiq(i,j,k)*x_zetaq(i,j,k)
                            nz = + x_ksiq(i,j,k)*y_zetaq(i,j,k) - y_ksiq(i,j,k)*x_zetaq(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            !print*, 'nlen = ', nlen
                            jac_faceq(l,m,iface) = ww*nlen
                            nv_q(1,l,m,iface) = nx/nlen
                            nv_q(2,l,m,iface) = ny/nlen
                            nv_q(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l

                case(4)
                    ! Face 4: eta = +1
                    do l=1,b%nqx
                        do m=1,b%nqz
                            ww=b%wnqx(l)*b%wnqz(m)
                            i = l
                            j = b%nqy
                            k = m
                            nx = - y_ksiq(i,j,k)*z_zetaq(i,j,k) + z_ksiq(i,j,k)*y_zetaq(i,j,k)
                            ny = + x_ksiq(i,j,k)*z_zetaq(i,j,k) - z_ksiq(i,j,k)*x_zetaq(i,j,k)
                            nz = - x_ksiq(i,j,k)*y_zetaq(i,j,k) + y_ksiq(i,j,k)*x_zetaq(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            jac_faceq(l,m,iface) = ww*nlen
                            nv_q(1,l,m,iface) = nx/nlen
                            nv_q(2,l,m,iface) = ny/nlen
                            nv_q(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l

                case(5)
                    ! Face 5: ksi = -1
                    do l=1,b%nqy
                        do m=1,b%nqz
                            ww=b%wnqy(l)*b%wnqz(m)
                            i = 1
                            j = l
                            k = m
                            nx = - y_etaq(i,j,k)*z_zetaq(i,j,k) + z_etaq(i,j,k)*y_zetaq(i,j,k)
                            ny = + x_etaq(i,j,k)*z_zetaq(i,j,k) - z_etaq(i,j,k)*x_zetaq(i,j,k)
                            nz = - x_etaq(i,j,k)*y_zetaq(i,j,k) + y_etaq(i,j,k)*x_zetaq(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            jac_faceq(l,m,iface) = ww*nlen
                            nv_q(1,l,m,iface) = nx/nlen
                            nv_q(2,l,m,iface) = ny/nlen
                            nv_q(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l

                case(6)
                    ! Face 6: ksi = +1
                    do l=1,b%nqy
                        do m=1,b%nqz
                            ww=b%wnqy(l)*b%wnqz(m)
                            i = b%nqx
                            j = l
                            k = m
                            nx = + y_etaq(i,j,k)*z_zetaq(i,j,k) - z_etaq(i,j,k)*y_zetaq(i,j,k)
                            ny = - x_etaq(i,j,k)*z_zetaq(i,j,k) + z_etaq(i,j,k)*x_zetaq(i,j,k)
                            nz = + x_etaq(i,j,k)*y_zetaq(i,j,k) - y_etaq(i,j,k)*x_zetaq(i,j,k)
                            nlen = sqrt(nx*nx + ny*ny + nz*nz)
                            jac_faceq(l,m,iface) = ww*nlen
                            nv_q(1,l,m,iface) = nx/nlen
                            nv_q(2,l,m,iface) = ny/nlen
                            nv_q(3,l,m,iface) = nz/nlen
                        end do !m
                    end do !l
            end select
            if (lhalf) nv_q(:,:,:,iface) = -nv_q(:,:,:,iface)
        end if
    end do !iface

end subroutine create_normals_quad


!----------------------------------------------------------------------!
!>@brief Create (global) data structure imapl_q and imapr_q, which denote the node
!> points which need to be sent to the left element and the right element
!>@ author by Yao Gahounzo 
!>      Computing PhD 
!       Boise State University
!       Date: March 27, 2023
!----------------------------------------------------------------------!
subroutine create_imaplr_quad(imapl_q,imapr_q,nv_q,jac_faceq,face,nface,b,G,lflip_mesh)

    use mod_basis
    use mod_grid
  
    implicit none

    type(basis), intent(in) :: b
    type(grid), intent(in) :: G
    logical, intent(in) :: lflip_mesh  ! mesh has flipped faces (unstructured)
  
    integer nface, nq_i, nq_j, nq_ij, plane_ij
    integer face(b%FACE_LEN,nface), imapl_q(3,b%nq,b%nq,nface), imapr_q(3,b%nq,b%nq,nface)
    integer iface, ilocl, ilocr, i, j, k, ii, l, m, iel, ier, il, ir,ip, isort
    integer jmapl_q(3,b%nq2), jmapr_q(3,b%nq2),  orderl(b%nq2), orderr(b%nq2)
    real nv_q(3,b%nq,b%nq,nface),jac_faceq(b%nq,b%nq,nface)
    real nvc_q(3,b%nq,b%nq), jac_facecq(b%nq,b%nq)
    real x, y, z

    integer ik,jk,kk
    logical, external :: face_is_flipped, face_mpi_reversed

    do iface = 1,nface
        ilocl=face(5,iface)
        ilocr=face(6,iface)
        iel= face(7,iface)
        ier= face(8,iface)

        call mod_grid_get_face_nq(b, ilocl, nq_i, nq_j, plane_ij)

        ii = 0
        do l = 1,nq_i
            do m = 1,nq_j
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
                        k = b%nqz
                    case(3)
                        ! Face 3: eta = -1
                        i = l
                        j = 1
                        k = m
                    case(4)
                        ! Face 4: eta = +1
                        i = l
                        j = b%nqy
                        k = m
                    case(5)
                        ! Face 5: ksi = -1
                        i = 1
                        j = l
                        k = m
                    case(6)
                        ! Face 6: ksi = +1
                        i = b%nqx
                        j = l
                        k = m
                end select
                jmapl_q(1,ii)=i
                jmapl_q(2,ii)=j
                jmapl_q(3,ii)=k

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
                        k = b%nqz
                    case(3)
                        ! Face 3: eta = -1
                        i = l
                        j = 1
                        k = m
                    case(4)
                        ! Face 4: eta = +1
                        i = l
                        j = b%nqy
                        k = m
                    case(5)
                        ! Face 5: ksi = -1
                        i = 1
                        j = l
                        k = m
                    case(6)
                        ! Face 6: ksi = +1
                        i = b%nqx
                        j = l
                        k = m
                end select
                jmapr_q(1,ii)=i
                jmapr_q(2,ii)=j
                jmapr_q(3,ii)=k
            end do   !m
        end do !l
     
        nq_ij=nq_i * nq_j
        do l=1,nq_ij
            orderl(l)=l
            orderr(l)=l
        end do
        ! unstructured meshes: the right element may run along the edge the other way
        if (face_is_flipped(ilocl, ilocr, iel, ier, G%face_type(iface), b, G)) then
            do l=1,nq_ij
                orderr(l)=nq_ij+1-l
            end do
        end if
        ! ... and on MPI faces both ranks must use the same direction
        if (lflip_mesh) then
            if (face_mpi_reversed(ilocl, iel, ier, G%face_type(iface), b, G)) then
                do l=1,nq_ij
                    orderl(l)=nq_ij+1-l
                    orderr(l)=nq_ij+1-l
                end do
            end if
        end if

        !store imapl_q,imapr_q
        ii = 0
        do i=1,nq_i
            do j=1,nq_j
                ii = ii + 1
                il=orderl(ii)
                ir=orderr(ii)
                imapl_q(:,i,j,iface)=jmapl_q(:,il)
                imapr_q(:,i,j,iface)=jmapr_q(:,ir)
         
                !sort normals (half face: computed on the right element, in its order)
                isort = il
                if (G%is_non_conforming(iface) == 1) isort = ir
                l = (isort - 1)/nq_j + 1
                m = mod(isort - 1,nq_j) + 1
                nvc_q(:,i,j)=nv_q(:,l,m,iface)
                jac_facecq(i,j)=jac_faceq(l,m,iface)
            end do
        end do !l

        !Store sorted normals
        do i=1,nq_i
            do j=1,nq_j
                nv_q(:,i,j,iface)=nvc_q(:,i,j)
                jac_faceq(i,j,iface)=jac_facecq(i,j)
            end do
        end do !l
    end do !iface
    
end subroutine create_imaplr_quad
