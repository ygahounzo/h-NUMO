module mod_mpi_face_gather

   ! MPI-face contributions added to the nodes in a fixed order, without atomics, so
   ! multi-rank GPU runs are run-to-run reproducible.
   !
   ! The face kernels (one MPI face kk per thread or gang) store the contribution of
   ! face kk to each of its ngl nodes in a buffer; mpi_face_add_* then adds, at each
   ! node, its xi-face contributions and then its eta-face ones, in face order (two or
   ! more of a kind at hanging faces).

   implicit none

   private

   public :: mpi_face_gather_setup
   public :: mpi_face_gather_free
   public :: mpi_face_add_bcl
   public :: mpi_face_add_continuity
   public :: mpi_face_add_btp
   public :: mpi_nnode, mpi_node, mpi_gather_start, mpi_gather
   public :: bcl_mpi_buf, cont_mpi_buf, btp_mpi_buf

   logical :: gather_set = .false.

   integer :: mpi_nnode = 0                  ! nodes on MPI faces
   integer, allocatable :: mpi_node(:)       ! (mpi_nnode) node index
   integer, allocatable :: mpi_gather_start(:) ! (mpi_nnode+1) first entry of each node in mpi_gather
   integer, allocatable :: mpi_gather(:)     ! (ngl*nboun_valid) face points, idx = n + ngl*(kk-1)

   ! Per-face node contributions of the baroclinic MPI faces
   real, allocatable :: bcl_mpi_buf(:,:,:,:) ! (4,ngl,nlayers,nboun_valid) momentum and mass
   real, allocatable :: cont_mpi_buf(:,:,:)  ! (ngl,nlayers,nboun_valid)   layer mass

   ! Per-face node contributions of the barotropic MPI faces (create_nbhs_face_df)
   real, allocatable :: btp_mpi_buf(:,:,:)   ! (4,ngl,nboun_valid) mass and momentum

contains

   subroutine mpi_face_gather_setup(G, b, mf, ref, nlayers)

      ! Gather table (first call after start-up or a mesh adapt): the nodes on MPI faces
      ! and, for each, the face points of its xi-faces (local faces 5, 6) and then of its
      ! eta-faces, in face order; kk is the position of the face in ref%face_pack_list.

      use mod_basis, only: basis
      use mod_grid,  only: grid
      use mod_face,  only: face_CS
      use mod_ref,   only: mref

      implicit none

      type(grid),    intent(in) :: G
      type(basis),   intent(in) :: b
      type(face_CS), intent(in) :: mf
      type(mref),    intent(in) :: ref
      integer,       intent(in) :: nlayers

      integer :: kk, iface, n, el, I, lface, slot, ip, nf
      integer, allocatable :: pos(:)
      integer, allocatable :: cnt(:,:)      ! (2,ngl*nf) face points of each kind at a node

      if (gather_set) return

      nf = max(ref%nboun_valid, 1)

      allocate(pos(G%npoin))
      allocate(cnt(2, b%ngl*nf))
      allocate(mpi_node(b%ngl*nf))
      allocate(mpi_gather(b%ngl*nf))
      allocate(bcl_mpi_buf(4, b%ngl, nlayers, nf))
      allocate(cont_mpi_buf(b%ngl, nlayers, nf))
      allocate(btp_mpi_buf(4, b%ngl, nf))

      pos          = 0
      cnt          = 0
      mpi_node     = 0
      mpi_gather   = 0
      bcl_mpi_buf  = 0.0
      cont_mpi_buf = 0.0
      btp_mpi_buf  = 0.0
      mpi_nnode    = 0

      do kk = 1, ref%nboun_valid

         iface = ref%face_pack_list(kk)
         el    = G%face(7, iface)
         lface = G%face(5, iface)
         slot  = 2
         if (lface == 5 .or. lface == 6) slot = 1

         do n = 1, b%ngl

            I = G%intma(mf%imapl(1,n,1,iface), mf%imapl(2,n,1,iface), mf%imapl(3,n,1,iface), el)

            ! New node
            if (pos(I) == 0) then
               mpi_nnode = mpi_nnode + 1
               pos(I) = mpi_nnode
               mpi_node(mpi_nnode) = I
            end if

            ip = pos(I)
            cnt(slot, ip) = cnt(slot, ip) + 1

         end do
      end do

      ! First entry of each node; cnt then holds the next free entry of each kind
      allocate(mpi_gather_start(mpi_nnode+1))

      mpi_gather_start(1) = 1
      do ip = 1, mpi_nnode
         mpi_gather_start(ip+1) = mpi_gather_start(ip) + cnt(1, ip) + cnt(2, ip)
         cnt(2, ip) = mpi_gather_start(ip) + cnt(1, ip)
         cnt(1, ip) = mpi_gather_start(ip)
      end do

      ! Face points of each node: xi-faces, then eta-faces, each in face order
      do kk = 1, ref%nboun_valid

         iface = ref%face_pack_list(kk)
         el    = G%face(7, iface)
         lface = G%face(5, iface)
         slot  = 2
         if (lface == 5 .or. lface == 6) slot = 1

         do n = 1, b%ngl

            I  = G%intma(mf%imapl(1,n,1,iface), mf%imapl(2,n,1,iface), mf%imapl(3,n,1,iface), el)
            ip = pos(I)

            mpi_gather(cnt(slot, ip)) = n + b%ngl * (kk - 1)
            cnt(slot, ip) = cnt(slot, ip) + 1

         end do
      end do

      deallocate(pos, cnt)

      !$acc enter data copyin(mpi_node, mpi_gather_start, mpi_gather, bcl_mpi_buf, cont_mpi_buf, btp_mpi_buf)

      gather_set = .true.

   end subroutine mpi_face_gather_setup

   subroutine mpi_face_gather_free()

      ! Free the table and buffers (before a mesh adapt); the next setup builds them again

      implicit none

      if (.not. gather_set) return

      !$acc exit data delete(mpi_node, mpi_gather_start, mpi_gather, bcl_mpi_buf, cont_mpi_buf, btp_mpi_buf)

      deallocate(mpi_node, mpi_gather_start, mpi_gather, bcl_mpi_buf, cont_mpi_buf, btp_mpi_buf)

      mpi_nnode  = 0
      gather_set = .false.

   end subroutine mpi_face_gather_free

   subroutine mpi_face_add_bcl(npoin, nvar, nlayers, ngl, rhs)

      ! rhs(1:4,I,k) -= bcl_mpi_buf of the node's xi-faces, then of its eta-faces

      implicit none

      integer, intent(in)    :: npoin, nvar, nlayers, ngl
      real,    intent(inout) :: rhs(nvar, npoin, nlayers)

      integer :: ip, k, l, I, fi, n, kk, nnode_l

      nnode_l = mpi_nnode

      if (nnode_l < 1) return

      !$acc parallel loop gang vector collapse(2) default(present) &
      !$acc    present(mpi_node, mpi_gather_start, mpi_gather, bcl_mpi_buf, rhs) private(I, l, fi, n, kk)
      do k = 1, nlayers
         do ip = 1, nnode_l

            I = mpi_node(ip)

            !$acc loop seq
            do l = mpi_gather_start(ip), mpi_gather_start(ip+1) - 1

               fi = mpi_gather(l)

               n  = mod(fi - 1, ngl) + 1
               kk = (fi - 1) / ngl + 1

               rhs(1,I,k) = rhs(1,I,k) - bcl_mpi_buf(1,n,k,kk)
               rhs(2,I,k) = rhs(2,I,k) - bcl_mpi_buf(2,n,k,kk)
               rhs(3,I,k) = rhs(3,I,k) - bcl_mpi_buf(3,n,k,kk)
               rhs(4,I,k) = rhs(4,I,k) - bcl_mpi_buf(4,n,k,kk)

            end do

         end do
      end do
      !$acc end parallel loop

   end subroutine mpi_face_add_bcl

   subroutine mpi_face_add_continuity(npoin, nlayers, ngl, rhs)

      ! rhs(I,k) -= cont_mpi_buf of the node's xi-faces, then of its eta-faces

      implicit none

      integer, intent(in)    :: npoin, nlayers, ngl
      real,    intent(inout) :: rhs(npoin, nlayers)

      integer :: ip, k, l, I, fi, n, kk, nnode_l

      nnode_l = mpi_nnode

      if (nnode_l < 1) return

      !$acc parallel loop gang vector collapse(2) default(present) &
      !$acc    present(mpi_node, mpi_gather_start, mpi_gather, cont_mpi_buf, rhs) private(I, l, fi, n, kk)
      do k = 1, nlayers
         do ip = 1, nnode_l

            I = mpi_node(ip)

            !$acc loop seq
            do l = mpi_gather_start(ip), mpi_gather_start(ip+1) - 1

               fi = mpi_gather(l)

               n  = mod(fi - 1, ngl) + 1
               kk = (fi - 1) / ngl + 1

               rhs(I,k) = rhs(I,k) - cont_mpi_buf(n,k,kk)

            end do

         end do
      end do
      !$acc end parallel loop

   end subroutine mpi_face_add_continuity

   subroutine mpi_face_add_btp(npoin, nvar, ngl, has_w, rhs)

      ! rhs(1:3 or 4,I) -= btp_mpi_buf of the node's xi-faces, then of its eta-faces.
      ! Runs on async queue 1, after the barotropic face kernel that fills the buffer.

      implicit none

      integer, intent(in)    :: npoin, nvar, ngl
      logical, intent(in)    :: has_w
      real,    intent(inout) :: rhs(nvar, npoin)

      integer :: ip, l, I, fi, n, kk, nnode_l

      nnode_l = mpi_nnode

      if (nnode_l < 1) return

      !$acc parallel loop async(1) gang vector default(present) &
      !$acc    present(mpi_node, mpi_gather_start, mpi_gather, btp_mpi_buf, rhs) private(I, l, fi, n, kk)
      do ip = 1, nnode_l

         I = mpi_node(ip)

         !$acc loop seq
         do l = mpi_gather_start(ip), mpi_gather_start(ip+1) - 1

            fi = mpi_gather(l)

            n  = mod(fi - 1, ngl) + 1
            kk = (fi - 1) / ngl + 1

            rhs(1,I) = rhs(1,I) - btp_mpi_buf(1,n,kk)
            rhs(2,I) = rhs(2,I) - btp_mpi_buf(2,n,kk)
            rhs(3,I) = rhs(3,I) - btp_mpi_buf(3,n,kk)

            if (has_w) rhs(4,I) = rhs(4,I) - btp_mpi_buf(4,n,kk)

         end do

      end do
      !$acc end parallel loop

   end subroutine mpi_face_add_btp

end module mod_mpi_face_gather
