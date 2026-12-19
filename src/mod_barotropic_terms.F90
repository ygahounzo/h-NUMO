! ================================================================================================
! This module contains the routines for the barotropic flux terms
!   Author: Yao Gahounzo
!   Computing PhD
!   Boise State University
!   Date: March 27, 2023
! ================================================================================================

module mod_barotropic_terms

    implicit none

    public :: &
                btp_mom_boundary_df, &
                btp_bcl_coeffs_qdf, &
                btp_terms_free

    logical :: wall_set  = .false.   ! wall faces counted
    logical :: has_walls = .false.   ! mesh has wall faces (er = -4 or -2)

    ! Node-gradient weights of btp_bcl_coeffs_qdf, GPU copy with the node fastest so the
    ! threads (nodes) read consecutive addresses: dh_nod(Iq,ip,1:3) = d psi_ip/dx, dy, dz at
    ! node Iq, the sums of the tsp%dpsid*_df tables that kernel formed (1.5 GB at 128x128)
    real, allocatable, dimension(:,:,:), private :: dh_nod

    contains

    subroutine btp_mom_boundary_df(G, b, mf, init, inp, qb)

        use mod_basis,    only: basis
        use mod_grid,     only: grid
        use mod_face,     only: face_CS
        use mod_initial,  only: initial
        use mod_input,    only: input

        implicit none

        type(grid),    intent(in)    :: G
        type(basis),   intent(in)    :: b
        type(face_CS), intent(in)    :: mf
        type(initial), intent(in)    :: init
        type(input),   intent(in)    :: inp

        real, intent(inout) :: qb(inp%nvar_btp,G%npoin)

        integer :: iface, il, jl, el, er, I, kl, n
        real :: nx, ny, nz, unl
        logical :: has_w

        has_w = (inp%nvar_btp == 5) ! sphere: w carried

        ! Wall faces of the mesh, counted once (the sphere has none)
        if (.not. wall_set) then
            has_walls = any(G%face(8,1:G%nface) == -4 .or. G%face(8,1:G%nface) == -2)
            wall_set  = .true.
        end if

        ! Walls (the radial momentum on the sphere is removed in the SSPRK update)
        if (has_walls) then
            !$acc parallel loop default(present) async(1) present(G%face, G%intma, mf%imapl, mf%normal_vector, qb) &
            !$acc    private(il, jl, kl, el, er, I, nx, ny, nz, unl) firstprivate(has_w)
            do iface = 1, G%nface

                el = G%face(7,iface)
                er = G%face(8,iface)

                if (er == -4) then
                    !$acc loop seq
                    do n = 1, b%ngl
                        il = mf%imapl(1,n,1,iface)
                        jl = mf%imapl(2,n,1,iface)
                        kl = mf%imapl(3,n,1,iface)
                        I  = G%intma(il,jl,kl,el)
                        nx = mf%normal_vector(1,n,1,iface)
                        ny = mf%normal_vector(2,n,1,iface)
                        nz = 0.0
                        if (has_w) nz = mf%normal_vector(3,n,1,iface)
                        unl = qb(3,I)*nx + qb(4,I)*ny
                        if (has_w) unl = unl + qb(5,I)*nz
                        !$acc atomic update
                        qb(3,I) = qb(3,I) - unl*nx
                        !$acc atomic update
                        qb(4,I) = qb(4,I) - unl*ny
                        if (has_w) then
                            !$acc atomic update
                            qb(5,I) = qb(5,I) - unl*nz
                        end if
                    end do

                elseif (er == -2) then
                    !$acc loop seq
                    do n = 1, b%ngl
                        il = mf%imapl(1,n,1,iface)
                        jl = mf%imapl(2,n,1,iface)
                        kl = mf%imapl(3,n,1,iface)
                        I  = G%intma(il,jl,kl,el)
                        !$acc atomic write
                        qb(3,I) = 0.0
                        !$acc atomic write
                        qb(4,I) = 0.0
                        if (has_w) then
                            !$acc atomic write
                            qb(5,I) = 0.0
                        end if
                    end do
                end if
            end do
            !$acc end parallel loop
        end if

        ! Solid body rotation: momentum direction from the initial wind field
        if (has_w .and. trim(inp%test_case) == 'solid_body') then
            !$acc parallel loop default(present) async(1) present(qb, init%qb_df)
            do I = 1, G%npoin
                qb(3,I) = (init%qb_df(3,I)/init%qb_df(1,I)) * qb(1,I)
                qb(4,I) = (init%qb_df(4,I)/init%qb_df(1,I)) * qb(1,I)
                qb(5,I) = (init%qb_df(5,I)/init%qb_df(1,I)) * qb(1,I)
            end do
            !$acc end parallel loop
        end if

    end subroutine btp_mom_boundary_df

    subroutine btp_bcl_coeffs_qdf(G, inp, b, tsp, bcl, btp, qprime_df, alpha_mlswe, pbprime_df)

        ! Layer coefficients of the barotropic fluxes and pressure (btp%bcl_*),
        ! once per stage (qprime_df is fixed in the sub-cycle)

        use mod_grid,      only: grid
        use mod_input,     only: input
        use mod_basis,     only: basis
        use mod_constants, only: gravity
        use mod_tensor,    only: tensor_CS
        use mod_variables, only: bcl_CS, btp_CS

        implicit none

        type(grid),      intent(in)    :: G
        type(input),     intent(in)    :: inp
        type(basis),     intent(in)    :: b
        type(tensor_CS), intent(in)    :: tsp
        type(bcl_CS),    intent(inout) :: bcl
        type(btp_CS),    intent(inout) :: btp

        real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(in) :: qprime_df
        real, dimension(inp%nlayers),           intent(in) :: alpha_mlswe
        real, dimension(G%npoin),               intent(in) :: pbprime_df

        integer :: Iq, ip, k, npoin_l, nlayers_l, npts_l, npoin_q_l, I
        integer :: I0, n, m, ie, ir, iqx, iqy, nglx_l, ngly_l, nqx_l, nqe_l
        real :: du_dx, du_dy, du_dz, dv_dx, dv_dy, dv_dz, dw_dx, dw_dy, dw_dz
        real :: dhdx, dhdy, dhdz, dpp
        real :: btg(9), pbps
        real :: pprime_k, pprime_k1
        real :: H_b, H_bclq, flux(3,3), pbq, hi, dry_k
        real :: pp_k, up_k, vp_k, wp_k
        real :: pbl_l, dbot, wbl, ubl, vbl, wwbl, pk, uk, vk, wk   ! bottom-boundary-layer drag average
        logical :: has_w, bbl_l

        npoin_l   = G%npoin
        npoin_q_l = G%npoin_q
        nlayers_l = inp%nlayers
        npts_l    = b%npts
        nglx_l    = b%nglx
        ngly_l    = b%ngly
        nqx_l     = b%nqx
        nqe_l     = b%nqx * b%nqy * b%nqz
        has_w     = (inp%nvar_bcl == 4) ! sphere: w carried

        ! DG (CG is refused in mod_input): the npts nodes of element ie are (ie-1)*npts + ip,
        ! ip = n + (m-1)*nglx, so tsp%index_df and tsp%indexq are this arithmetic, and
        ! tsp%psih(ip,Iq) = psiqx(n,iqx)*psiqy(m,iqy) (mod_tensor)
        ! Bottom boundary layer (hbbl_mlswe) in pressure, as the layer split of the stress
        ! (tempbot, mod_create_rhs_mlswe)
        bbl_l     = (inp%botfr /= 0)
        pbl_l     = (gravity/alpha_mlswe(nlayers_l)) * inp%hbbl_mlswe

        ! Node-gradient weights, node fastest (first call)
        if (.not. allocated(dh_nod)) then
            allocate(dh_nod(npoin_l, npts_l, 3))
            !$acc enter data create(dh_nod)

            !$acc parallel loop collapse(2) async(1) default(present) gang vector &
            !$acc    present(dh_nod, tsp%dpsidx_df, tsp%dpsidy_df, tsp%dpsidz_df,  &
            !$acc            tsp%dpsidz_df_x, tsp%dpsidz_df_y, tsp%dpsidz_df_z)    &
            !$acc    firstprivate(npoin_l, npts_l, has_w)
            do ip = 1, npts_l
                do Iq = 1, npoin_l
                    if (has_w) then
                        dh_nod(Iq,ip,1) = tsp%dpsidx_df(ip,Iq) + tsp%dpsidz_df_x(ip,Iq)
                        dh_nod(Iq,ip,2) = tsp%dpsidy_df(ip,Iq) + tsp%dpsidz_df_y(ip,Iq)
                        dh_nod(Iq,ip,3) = tsp%dpsidz_df(ip,Iq) + tsp%dpsidz_df_z(ip,Iq)
                    else
                        dh_nod(Iq,ip,1) = tsp%dpsidx_df(ip,Iq)
                        dh_nod(Iq,ip,2) = tsp%dpsidy_df(ip,Iq)
                        dh_nod(Iq,ip,3) = 0.0
                    end if
                end do
            end do
            !$acc end parallel loop
        end if

        ! One thread per node
        !$acc parallel loop async(1) default(present) gang vector         &
        !$acc    present(bcl%dpprime_visc, bcl%dpp_graduvw, bcl%dpp_uvp,  &
        !$acc            btp%btp_dpp_graduvw,                             &
        !$acc            btp%pbprime_visc, qprime_df, dh_nod)             &
        !$acc    firstprivate(npoin_l, nlayers_l, npts_l, has_w)          &
        !$acc    private(dhdx, dhdy, dhdz, dpp,                           &
        !$acc            du_dx, du_dy, du_dz, dv_dx, dv_dy, dv_dz,        &
        !$acc            dw_dx, dw_dy, dw_dz,                             &
        !$acc            btg, pbps, I, I0)
        do Iq = 1, npoin_l
            btg = 0.0; pbps = 0.0
            I0  = ((Iq - 1)/npts_l)*npts_l          ! first node of the element, minus 1
            !$acc loop seq
            do k = 1, nlayers_l
                dpp = qprime_df(1,Iq,k)
                bcl%dpprime_visc(Iq,k) = dpp

                du_dx = 0.0; du_dy = 0.0; du_dz = 0.0
                dv_dx = 0.0; dv_dy = 0.0; dv_dz = 0.0
                dw_dx = 0.0; dw_dy = 0.0; dw_dz = 0.0
                !$acc loop seq
                do ip = 1, npts_l
                    I    = I0 + ip
                    dhdx = dh_nod(Iq,ip,1)
                    dhdy = dh_nod(Iq,ip,2)
                    dhdz = dh_nod(Iq,ip,3)
                    du_dx = du_dx + dhdx*qprime_df(2,I,k)
                    du_dy = du_dy + dhdy*qprime_df(2,I,k)
                    dv_dx = dv_dx + dhdx*qprime_df(3,I,k)
                    dv_dy = dv_dy + dhdy*qprime_df(3,I,k)
                    if (has_w) then
                        du_dz = du_dz + dhdz*qprime_df(2,I,k)
                        dv_dz = dv_dz + dhdz*qprime_df(3,I,k)
                        dw_dx = dw_dx + dhdx*qprime_df(4,I,k)
                        dw_dy = dw_dy + dhdy*qprime_df(4,I,k)
                        dw_dz = dw_dz + dhdz*qprime_df(4,I,k)
                    end if
                end do

                ! x and y gradients
                bcl%dpp_graduvw(1,Iq,k) = dpp*du_dx
                bcl%dpp_graduvw(2,Iq,k) = dpp*du_dy
                bcl%dpp_graduvw(3,Iq,k) = dpp*dv_dx
                bcl%dpp_graduvw(4,Iq,k) = dpp*dv_dy

                bcl%dpp_uvp(1,Iq,k) = dpp*qprime_df(2,Iq,k)
                bcl%dpp_uvp(2,Iq,k) = dpp*qprime_df(3,Iq,k)

                btg(1:4) = btg(1:4) + bcl%dpp_graduvw(1:4,Iq,k)
                pbps = pbps + dpp

                ! Sphere: z gradients
                if (has_w) then
                    bcl%dpp_graduvw(5,Iq,k) = dpp*du_dz
                    bcl%dpp_graduvw(6,Iq,k) = dpp*dv_dz
                    bcl%dpp_graduvw(7,Iq,k) = dpp*dw_dx
                    bcl%dpp_graduvw(8,Iq,k) = dpp*dw_dy
                    bcl%dpp_graduvw(9,Iq,k) = dpp*dw_dz

                    bcl%dpp_uvp(3,Iq,k) = dpp*qprime_df(4,Iq,k)

                    btg(5:9) = btg(5:9) + bcl%dpp_graduvw(5:9,Iq,k)
                end if
            end do
            btp%pbprime_visc(Iq) = pbps
            if (has_w) then
                btp%btp_dpp_graduvw(:,Iq) = btg(1:9)
            else
                btp%btp_dpp_graduvw(:,Iq) = btg(1:4)
            end if
        end do
        !$acc end parallel loop

        ! Layer coefficients at the quad points
        !$acc parallel loop async(1) default(present) gang vector                  &
        !$acc    private(pp_k, up_k, vp_k, wp_k, pprime_k, pprime_k1,              &
        !$acc            H_b, H_bclq, flux, pbq, hi, I, dbot, wbl, ubl, vbl, wwbl,  &
        !$acc            pk, uk, vk, wk, I0, ie, ir, iqx, iqy, n, m)               &
        !$acc    firstprivate(npoin_q_l, nlayers_l, npts_l, has_w, bbl_l, pbl_l,   &
        !$acc                 nglx_l, ngly_l, nqx_l, nqe_l)                        &
        !$acc    present(b%psiqx, b%psiqy, qprime_df, alpha_mlswe, pbprime_df,     &
        !$acc            btp%bcl_H, btp%bcl_flux, btp%bcl_btp_flux, btp%pbq)
        do Iq = 1, npoin_q_l
           H_b = 0.0
           pbq = 0.0;  pprime_k = 0.0

           flux = 0.0

           ! Element and quad point of Iq; I0 + ip are the element's nodes
           ie  = (Iq - 1)/nqe_l + 1
           ir  = Iq - 1 - (ie - 1)*nqe_l
           iqy = ir/nqx_l + 1
           iqx = ir - (iqy - 1)*nqx_l + 1
           I0  = (ie - 1)*npts_l

           ! pbprime at the quad point
           !$acc loop seq
           do m = 1, ngly_l
              !$acc loop seq
              do n = 1, nglx_l
                 I   = I0 + n + (m - 1)*nglx_l
                 pbq = pbq + (b%psiqx(n, iqx) * b%psiqy(m, iqy)) * pbprime_df(I)
              end do
           end do

           ! Layer loop: H_b and the momentum flux
           !$acc loop seq
           do k = 1, nlayers_l
              pp_k = 0.0;  up_k = 0.0;  vp_k = 0.0;  wp_k = 0.0

              !$acc loop seq
              do m = 1, ngly_l
                 !$acc loop seq
                 do n = 1, nglx_l
                    I    = I0 + n + (m - 1)*nglx_l
                    hi   = b%psiqx(n, iqx) * b%psiqy(m, iqy)
                    pp_k = pp_k + hi * qprime_df(1, I, k)
                    up_k = up_k + hi * qprime_df(2, I, k)
                    vp_k = vp_k + hi * qprime_df(3, I, k)
                    if (has_w) wp_k = wp_k + hi * qprime_df(4, I, k)
                 end do
              end do

              ! Dry layer: floor thickness, zero velocity
              if (pp_k < (gravity/alpha_mlswe(k)) * inp%dry_cutoff) then
                 pp_k = (gravity/alpha_mlswe(k)) * inp%dry_cutoff
                 up_k = 0.0;  vp_k = 0.0;  wp_k = 0.0
              end if

              pprime_k1 = pprime_k + pp_k
              H_bclq = 0.5 * alpha_mlswe(k) * (pprime_k1**2 - pprime_k**2)
              H_b = H_b + H_bclq

              ! flux(i,j) = sum_k u_i,k (pp_k u_j,k); w row and column on the sphere only
              flux(1,1) = flux(1,1) + up_k*(pp_k*up_k)
              flux(2,1) = flux(2,1) + vp_k*(pp_k*up_k)
              flux(1,2) = flux(1,2) + up_k*(pp_k*vp_k)
              flux(2,2) = flux(2,2) + vp_k*(pp_k*vp_k)
              if (has_w) then
                 flux(3,1) = flux(3,1) + wp_k*(pp_k*up_k)
                 flux(3,2) = flux(3,2) + wp_k*(pp_k*vp_k)
                 flux(1,3) = flux(1,3) + up_k*(pp_k*wp_k)
                 flux(2,3) = flux(2,3) + vp_k*(pp_k*wp_k)
                 flux(3,3) = flux(3,3) + wp_k*(pp_k*wp_k)
              end if

              pprime_k = pprime_k1
           end do
           ! pp_k, up_k, vp_k, wp_k: bottom layer

           ! Bottom layer thinner than the bottom boundary layer (a film on a shelf, held at
           ! rest): drag over the bottom boundary layer, the layers that feel the stress.
           ! Velocity = its thickness-weighted average, thickness (botfr 1) = its thickness.
           if (bbl_l .and. pp_k < pbl_l) then
              dbot = 0.0;  ubl = 0.0;  vbl = 0.0;  wwbl = 0.0
              !$acc loop seq
              do k = nlayers_l, 1, -1
                 pk = 0.0;  uk = 0.0;  vk = 0.0;  wk = 0.0
                 !$acc loop seq
                 do m = 1, ngly_l
                    !$acc loop seq
                    do n = 1, nglx_l
                       I  = I0 + n + (m - 1)*nglx_l
                       hi = b%psiqx(n, iqx) * b%psiqy(m, iqy)
                       pk = pk + hi * qprime_df(1, I, k)
                       uk = uk + hi * qprime_df(2, I, k)
                       vk = vk + hi * qprime_df(3, I, k)
                       if (has_w) wk = wk + hi * qprime_df(4, I, k)
                    end do
                 end do
                 if (pk < (gravity/alpha_mlswe(k)) * inp%dry_cutoff) then
                    pk = (gravity/alpha_mlswe(k)) * inp%dry_cutoff
                    uk = 0.0;  vk = 0.0;  wk = 0.0
                 end if
                 wbl  = min(pbl_l, dbot + pk) - dbot
                 dbot = dbot + wbl
                 ubl  = ubl  + wbl * uk
                 vbl  = vbl  + wbl * vk
                 wwbl = wwbl + wbl * wk
              end do
              pp_k = dbot
              up_k = ubl / dbot;  vp_k = vbl / dbot;  wp_k = wwbl / dbot
           end if

           btp%bcl_H(Iq) = H_b
           btp%pbq(Iq)   = pbq
           if (has_w) then
              btp%bcl_flux(:,:,Iq)    = flux(1:3,1:3)
              btp%bcl_btp_flux(1,Iq)  = pp_k
              btp%bcl_btp_flux(2,Iq)  = up_k
              btp%bcl_btp_flux(3,Iq)  = vp_k
              btp%bcl_btp_flux(4,Iq)  = wp_k
           else
              btp%bcl_flux(:,:,Iq)    = flux(1:2,1:2)
              btp%bcl_btp_flux(1,Iq)  = pp_k
              btp%bcl_btp_flux(2,Iq)  = up_k
              btp%bcl_btp_flux(3,Iq)  = vp_k
           end if
        end do
        !$acc end parallel loop

       !$acc wait(1)   ! queue 1 work of this routine done before returning

    end subroutine btp_bcl_coeffs_qdf

    !> Free the mesh-sized node-gradient weights and the wall flag (before a mesh adapt);
    !> the next call sets them again
    subroutine btp_terms_free()

        implicit none

        if (allocated(dh_nod)) then
            !$acc exit data delete(dh_nod)
            deallocate(dh_nod)
        end if

        wall_set = .false.

    end subroutine btp_terms_free

end module mod_barotropic_terms
