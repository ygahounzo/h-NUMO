!----------------------------------------------------------------------!
!>@brief This module contains Initial Conditions settings
!   Author: Yao Gahounzo 
!   Computing PhD 
!   Boise State University
!   Date: March 27, 2023
!----------------------------------------------------------------------!
module mod_initial_mlswe

    use mod_input,   only: input, is_sphere_geometry

    use mod_basis,   only: basis
    use mod_grid,    only: grid
    use mod_metrics, only: metrics
    use mod_face,    only: face_CS
    use mod_tensor,  only: tensor_CS

    public :: &
        bot_topo_derivatives, &
        interpolate_pbprime_init, wind_stress_coriolis, &
        map_deriv, ssprk_coefficients, poslimiter, find_dry_elements, &
        check_layer_thickness, check_btp_thickness, poslimiter_free, &
        bcl_itime

    private

    ! Current BCL time-step index; set by the time loop before each BCL call
    ! so that check_btp_thickness can report "BTP failure at step N".
    integer, save :: bcl_itime = 0

    ! poslimiter scratch: thickness interpolated in x to the quadrature points, one
    ! slice per element. Kept on the device between calls so poslimiter can run async.
    real, allocatable, save :: poslim_T(:,:,:)

    contains
    
    !> Compute the gradient of the bottom topography at quadrature points
    subroutine bot_topo_derivatives(b, G, inp, mf, zbot,zbot_face,zbot_df)

        implicit none

        type(basis), intent(in) :: b
        type(grid), intent(in) :: G
        type(input), intent(in) :: inp
        type(face_CS), intent(in) :: mf

        real, dimension(G%npoin), intent(in) :: zbot_df
        real, dimension(G%npoin_q), intent(out) :: zbot
        real, dimension(2,b%nq,G%nface), intent(out) :: zbot_face
        
        ! Declare local variables
        integer :: il, jl, ir, jr,kl,kr, el, er, ilocl, ilocr, l, I1,I2, iface, &
                    iquad, jquad, nq_i, nq_j, plane_ij
        integer :: e,I, m,n,Iq
        real :: depth, x, y, r, xm, yl, hi

        ! Initialize output arrays (zbot is accumulated below)
        zbot = 0.0

        do e = 1, G%nelem
            do jquad = 1, b%nqy
                do iquad = 1, b%nqx
                
                    Iq = G%intma_dg_quad(iquad, jquad, 1, e)

                    do m = 1, b%ngly
                        do n = 1, b%nglx
                            
                            I = G%intma(n, m, 1, e)
                            
                            hi = b%psiqx(n, iquad) * b%psiqy(m, jquad)
                            
                            zbot(Iq) = zbot(Iq) + zbot_df(I) * hi
                        end do 
                    end do 
                end do 
            end do 
        end do

        zbot_face = 0.0

        !open(10,file='zbot.txt',status='unknown')
        
        do iface=1,G%nface

            !Store Left Side Variables
            ilocl = G%face(5,iface)
            ilocr = G%face(6,iface)
            el = G%face(7,iface)
            er = G%face(8,iface)
                
            do jquad = 1,1

                do iquad = 1, b%nq

                    if (mf%face_half(iface) > 0) then
                        ! half face: coarse-side nodes at the child's quadrature points
                        zbot_face(1,iquad,iface) = 0.0
                        do n = 1, b%ngl
                            I1 = G%intma(mf%imapl(1,n,1,iface), mf%imapl(2,n,1,iface), &
                                         mf%imapl(3,n,1,iface), el)
                            zbot_face(1,iquad,iface) = zbot_face(1,iquad,iface) + &
                                mf%psiq_face(n,iquad,mf%face_half(iface)) * zbot_df(I1)
                        end do
                    else
                        il = mf%imapl_q(1,iquad,jquad,iface)
                        jl = mf%imapl_q(2,iquad,jquad,iface)
                        kl = mf%imapl_q(3,iquad,jquad,iface)

                        I1 = G%intma_dg_quad(il,jl,kl,el)

                        zbot_face(1,iquad,iface) = zbot(I1)
                    end if

                    if(er > 0) then

                        ir = mf%imapr_q(1,iquad,jquad,iface)
                        jr = mf%imapr_q(2,iquad,jquad,iface)
                        kr = mf%imapr_q(3,iquad,jquad,iface)

                        I2 = G%intma_dg_quad(ir,jr,kr,er)

                        zbot_face(2,iquad,iface) = zbot(I2)

                    else

                        zbot_face(2,iquad,iface) = zbot_face(1,iquad,iface)

                    end if

                end do
            end do
        end do
        
    end subroutine bot_topo_derivatives

    !> Free the element-sized poslimiter scratch (before a mesh adapt)
    subroutine poslimiter_free()

        implicit none

        if (allocated(poslim_T)) then
            !$acc exit data delete(poslim_T)
            deallocate(poslim_T)
        end if

    end subroutine poslimiter_free
   
    !> Interpolate pressure perturbation from DOF to quadrature points
    subroutine interpolate_pbprime_init(pbprime_df_face, pbprime_df, b, G, inp, mf)

        implicit none

        type(basis), intent(in) :: b
        type(grid), intent(in) :: G
        type(input), intent(in) :: inp
        type(face_CS), intent(in) :: mf

        real, dimension(G%npoin), intent(in) :: pbprime_df
        real, dimension(2,b%ngl,G%nface), intent(out) :: pbprime_df_face
        
        integer :: k, e, iquad, jquad, kquad, l, m, n, I, Iq, iface, I1
        integer :: I2, nq_i, nq_j, plane_ij, ilocl, ilocr, el, er, il, jl, kl, ir, jr, kr
        integer :: ngl_i, ngl_j, ii, jj 
        real :: hi

        pbprime_df_face = 0.0
        ! no faces yet: initial conditions evaluated for the bed only (mod_initial_bed)
        if (.not. allocated(mf%imapl)) return

        do iface = 1, G%nface

            !Store Left Side Variables
            ilocl = G%face(5,iface)
            ilocr = G%face(6,iface)
            el = G%face(7,iface)
            er = G%face(8,iface)

            do jj = 1,1
                do ii = 1, b%ngl

                    il = mf%imapl(1,ii,jj,iface)
                    jl = mf%imapl(2,ii,jj,iface)
                    kl = mf%imapl(3,ii,jj,iface)
                    I1 = G%intma(il,jl,kl,el)

                    pbprime_df_face(1,ii,iface) = pbprime_df(I1)
                    if(er > 0) then

                        ir = mf%imapr(1,ii,jj,iface)
                        jr = mf%imapr(2,ii,jj,iface)
                        kr = mf%imapr(3,ii,jj,iface)
                        I2 = G%intma(ir,jr,kr,er)

                        pbprime_df_face(2,ii,iface) = pbprime_df(I2)
                    else
                        pbprime_df_face(2,ii,iface) = pbprime_df_face(1,ii,iface)
                    endif
                enddo
            enddo
        end do

    end subroutine interpolate_pbprime_init

    !> Wind Stress and Coriolis Force
    subroutine wind_stress_coriolis(b, G, inp, tau_wind, coriolis_df, coriolis_quad, fdt_bcl, fdt2_bcl, &
            a_bcl, b_bcl, tau_wind_df, coriolis_3d_quad, kvector)

        use mod_constants, only: gravity, omega

        implicit none

        type(basis), intent(in) :: b
        type(grid),  intent(in) :: G
        type(input), intent(in) :: inp

        real, dimension(2,G%npoin),   intent(in)  :: tau_wind_df
        real, dimension(3,G%npoin),   intent(in)  :: kvector
        real, dimension(2,G%npoin_q), intent(out) :: tau_wind
        real, dimension(G%npoin),     intent(out) :: coriolis_df
        real, dimension(G%npoin_q),   intent(out) :: coriolis_quad
        real, dimension(G%npoin),     intent(out) :: fdt_bcl, fdt2_bcl, a_bcl, b_bcl
        real, dimension(3,G%npoin_q), intent(out) :: coriolis_3d_quad

        integer :: e, iquad, jquad, kquad, l, m, n, I, Iq
        real    :: ym, Ly, y, hi, x_k, y_k, z_k, f_k

        tau_wind         = 0.0
        coriolis_df      = 0.0
        coriolis_quad    = 0.0
        coriolis_3d_quad = 0.0

        Ly = inp%ydims(2)
        ym = 0.5*Ly

        ! f at DOF nodes: sphere uses 2*Omega*sin(lat) = 2*Omega*kvector(3)
        if (is_sphere_geometry(inp%geometry_type)) then
            if (trim(inp%test_case) == 'gravity_wave') then
                ! Non-rotating test: f = 0 everywhere.
                do concurrent (I = 1:G%npoin)
                    coriolis_df(I) = 0.0
                end do
            else
                do concurrent (I = 1:G%npoin)
                    coriolis_df(I) = 2.0*omega*kvector(3,I)
                end do
            end if
        else
            do concurrent (I = 1:G%npoin)
                y = G%coord(2,I)
                coriolis_df(I) = inp%f0 + inp%beta*(y - ym)
            end do
        end if

        do concurrent (e = 1:G%nelem, kquad = 1:b%nqz, jquad = 1:b%nqy, iquad = 1:b%nqx)

            Iq = G%intma_dg_quad(iquad, jquad, kquad, e)

            do l = 1, b%nglz
                do m = 1, b%ngly
                    do n = 1, b%nglx

                        I  = G%intma(n, m, l, e)
                        hi = b%psiqx(n, iquad) * b%psiqy(m, jquad)

                        x_k = kvector(1,I)
                        y_k = kvector(2,I)
                        z_k = kvector(3,I)
                        f_k = coriolis_df(I)

                        coriolis_quad(Iq)      = coriolis_quad(Iq)      + f_k        * hi
                        coriolis_3d_quad(1,Iq) = coriolis_3d_quad(1,Iq) + (f_k*x_k) * hi
                        coriolis_3d_quad(2,Iq) = coriolis_3d_quad(2,Iq) + (f_k*y_k) * hi
                        coriolis_3d_quad(3,Iq) = coriolis_3d_quad(3,Iq) + (f_k*z_k) * hi

                        tau_wind(1,Iq) = tau_wind(1,Iq) + tau_wind_df(1,I) * hi
                        tau_wind(2,Iq) = tau_wind(2,Iq) + tau_wind_df(2,I) * hi

                    end do
                end do
            end do
        end do

        fdt_bcl  = inp%dt * coriolis_df
        fdt2_bcl = 0.5 * fdt_bcl
        a_bcl    = 1.0 / (1.0 + fdt2_bcl**2)
        b_bcl    = fdt2_bcl / (1.0 + fdt2_bcl**2)

    end subroutine wind_stress_coriolis

    subroutine ssprk_coefficients(inp, ssprk_a, ssprk_beta, ssprk_w, ssprk_a_bcl, ssprk_beta_bcl)
        implicit none

        type(input), intent(in) :: inp
        real, dimension(inp%kstages,3),       intent(out) :: ssprk_a
        real, dimension(inp%kstages),         intent(out) :: ssprk_beta
        real, dimension(inp%kstages),         intent(out) :: ssprk_w
        real, dimension(inp%kstages_bcl,3),   intent(out) :: ssprk_a_bcl
        real, dimension(inp%kstages_bcl),     intent(out) :: ssprk_beta_bcl

        real, dimension(inp%kstages) :: y2c
        integer :: is

        if(inp%ti_method_btp == 'lsrk') then

            if(inp%kstages == 5) then 

                ssprk_a(1,1) = 0.0
                ssprk_a(2,1) = -567301805773.0 / 1357537059087.0
                ssprk_a(3,1) = -2404267990393.0 / 2016746695238.0
                ssprk_a(4,1) = -3550918686646.0 / 2091501179385.0
                ssprk_a(5,1) = -1275806237668.0 / 842570457699.0

                ssprk_beta(1) = 1432997174477.0 / 9575080441755.0
                ssprk_beta(2) = 5161836677717.0 / 13612068292357.0
                ssprk_beta(3) = 1720146321549.0 / 2090206949498.0
                ssprk_beta(4) = 3134564353537.0 / 4481467310338.0
                ssprk_beta(5) = 2277821191437.0 / 14882151754819.0

            elseif(inp%kstages == 14) then

                ssprk_a(1,1) = 0.0
                ssprk_a(2,1) = -0.7188012108672410
                ssprk_a(3,1) = -0.7785331173421570
                ssprk_a(4,1) = -0.0053282796654044
                ssprk_a(5,1) = -0.8552979934029281
                ssprk_a(6,1) = -3.9564138245774565
                ssprk_a(7,1) = -1.5780575380587385
                ssprk_a(8,1) = -2.0837094552574054
                ssprk_a(9,1) = -0.7483334182761610
                ssprk_a(10,1) = -0.7032861106563359
                ssprk_a(11,1) =  0.0013917096117681
                ssprk_a(12,1) = -0.0932075369637460
                ssprk_a(13,1) = -0.9514200470875948
                ssprk_a(14,1) = -7.1151571693922548

                ssprk_beta(1) = 0.0367762454319673d0;
                ssprk_beta(2) = 0.3136296607553959d0;
                ssprk_beta(3) = 0.1531848691869027d0;
                ssprk_beta(4) = 0.0030097086818182d0;
                ssprk_beta(5) = 0.3326293790646110d0;
                ssprk_beta(6) = 0.2440251405350864d0;
                ssprk_beta(7) = 0.3718879239592277d0;
                ssprk_beta(8) = 0.6204126221582444d0;
                ssprk_beta(9) = 0.1524043173028741d0;
                ssprk_beta(10) = 0.0760894927419266d0;
                ssprk_beta(11) = 0.0077604214040978d0;
                ssprk_beta(12) = 0.0024647284755382d0;
                ssprk_beta(13) = 0.0780348340049386d0;
                ssprk_beta(14) = 5.5059777270269628d0;
            end if 

        else 

            select case (inp%kstages)
            case (1)               !RK1
                ssprk_a(1,1)=1.0;       ssprk_a(1,2)=0.0;  ssprk_a(1,3)=0.0; ssprk_beta(1)=1.0
            case (2)               !RK2
                ssprk_a(1,1)=1.0;       ssprk_a(1,2)=0.0;  ssprk_a(1,3)=0.0; ssprk_beta(1)=1.0
                ssprk_a(2,1)=1.0/2.0; ssprk_a(2,2)=1.0/2.0; ssprk_a(2,3)=0.0; ssprk_beta(2)=1.0/2.0
            case (3)              !RK3; SSP(3,3)
                ssprk_a(1,1)=1.0;       ssprk_a(1,2)=0.0;   ssprk_a(1,3)=0.0; ssprk_beta(1)=1.0
                ssprk_a(2,1)=3.0/4.0; ssprk_a(2,2)=1.0/4.0; ssprk_a(2,3)=0.0; ssprk_beta(2)=1.0/4.0
                ssprk_a(3,1)=1.0/3.0; ssprk_a(3,2)=2.0/3.0; ssprk_a(3,3)=0.0; ssprk_beta(3)=2.0/3.0
            case (4)              !RK3; SSP(4,3)
                ssprk_a(1,1)=1.0;       ssprk_a(1,2)=0.0;  ssprk_a(1,3)=0.0; ssprk_beta(1)=1.0/2.0
                ssprk_a(2,1)=0.0;       ssprk_a(2,2)=1.0;  ssprk_a(2,3)=0.0; ssprk_beta(2)=1.0/2.0
                ssprk_a(3,1)=2.0/3.0; ssprk_a(3,2)=1.0/3.0; ssprk_a(3,3)=0.0; ssprk_beta(3)=1.0/6.0
                ssprk_a(4,1)=0.0;       ssprk_a(4,2)=1.0;  ssprk_a(4,3)=0.0; ssprk_beta(4)=1.0/2.0
            case (5)              !RK3; SSP(5,3)
                ssprk_a(1,1)=1.0;       ssprk_a(1,2)=0.0; ssprk_a(1,3)=0.0
                ssprk_beta(1)=0.377268915331368
                ssprk_a(2,1)=0.0;       ssprk_a(2,2)=1.0; ssprk_a(2,3)=0.0
                ssprk_beta(2)=0.377268915331368
                ssprk_a(3,1)=0.355909775063327; ssprk_a(3,2)=1.0-ssprk_a(3,1); ssprk_a(3,3)=0.0
                ssprk_beta(3)=0.242995220537396
                ssprk_a(4,1)=0.367933791638137; ssprk_a(4,2)=1.0-ssprk_a(4,1); ssprk_a(4,3)=0.0
                ssprk_beta(4)=0.238458932846290
                ssprk_a(5,1)=0.0; ssprk_a(5,2)=0.762406163401431; ssprk_a(5,3)=1.0-ssprk_a(5,2)
                ssprk_beta(5)=0.287632146308408
            end select
        endif

        ! Effective weight b_i of BTP stage i in one SSPRK sub-step of
        ! ti_barotropic_ssprk_mlswe (sum_i b_i = 1): the coefficient of dt*R_i after
        ! y_i = a0*y_0 + a1*y_{i-1} + a2*y_2 + beta_i*R_i, with y_2 kept after stage 2
        ! when kstages = 5. Used to weight the BTP time averages (btp_collocation).
        ssprk_w = 0.0;  y2c = 0.0
        do is = 1, inp%kstages
            ssprk_w = ssprk_a(is,2)*ssprk_w + ssprk_a(is,3)*y2c
            ssprk_w(is) = ssprk_w(is) + ssprk_beta(is)
            if (inp%kstages == 5 .and. is == 2) y2c = ssprk_w
        end do

        select case (inp%kstages_bcl)
        case (2)    ! SSP(2,2)
            ssprk_a_bcl(1,1)=1.0;       ssprk_a_bcl(1,2)=0.0;     ssprk_a_bcl(1,3)=0.0; ssprk_beta_bcl(1)=1.0
            ssprk_a_bcl(2,1)=1.0/2.0;   ssprk_a_bcl(2,2)=1.0/2.0; ssprk_a_bcl(2,3)=0.0; ssprk_beta_bcl(2)=1.0/2.0
        case (3)    ! SSP(3,3)
            ssprk_a_bcl(1,1)=1.0;       ssprk_a_bcl(1,2)=0.0;       ssprk_a_bcl(1,3)=0.0; ssprk_beta_bcl(1)=1.0
            ssprk_a_bcl(2,1)=3.0/4.0;   ssprk_a_bcl(2,2)=1.0/4.0;   ssprk_a_bcl(2,3)=0.0; ssprk_beta_bcl(2)=1.0/4.0
            ssprk_a_bcl(3,1)=1.0/3.0;   ssprk_a_bcl(3,2)=2.0/3.0;   ssprk_a_bcl(3,3)=0.0; ssprk_beta_bcl(3)=2.0/3.0
        end select

    end subroutine ssprk_coefficients

    subroutine poslimiter(b, G, inp, mt, q, alpha)

        use mod_constants, only: gravity

        implicit none

        type(basis),   intent(in)    :: b
        type(grid),    intent(in)    :: G
        type(input),   intent(in)    :: inp
        type(metrics), intent(in)    :: mt

        real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(inout) :: q
        real, dimension(inp%nlayers),                       intent(in)    :: alpha

        real    :: pmin, pavg, uavg, vavg, wavg, wsum, wjac, threshold, theta, denom
        real    :: d1, d2, d3, d4, hn
        real    :: h_up, h_dn          ! element sums of the neighbour layers (compensation layer choice)
        real    :: g_l
        ! Relative reduction of theta: keeps the limited minimum a few ulps above
        ! the threshold despite rounding, and theta < 1 whenever pmin < threshold.
        real, parameter :: theta_safety = 8.0 * epsilon(1.0)
        integer :: I, k, kc, n, m, e, ipass, nelem_l, nlayers_l, nglx_l, ngly_l, nglz_l, nqx_l, nqy_l
        integer :: nvar_l, npoin_l
        real    :: dry_cutoff_l
        logical :: has_w, has_nan_e
        integer :: iq, jq
        real    :: s
        logical :: limited     ! pass 1 changed this element
        integer :: jstat

        nelem_l      = G%nelem
        nlayers_l    = inp%nlayers
        nglx_l       = b%nglx
        ngly_l       = b%ngly
        nglz_l       = b%nglz
        nqx_l        = b%nqx
        nqy_l        = b%nqy
        nvar_l       = inp%nvar_bcl
        npoin_l      = G%npoin
        dry_cutoff_l = inp%dry_cutoff
        has_w        = (inp%nvar_bcl == 4) ! w (vertical momentum) is only carried on sphere_hex

        g_l          = gravity

        ! Scratch for the x-interpolated thickness (sum-factorised minimum): first call only
        if (.not. allocated(poslim_T)) then
            allocate(poslim_T(b%nqx, b%ngly, G%nelem))
            !$acc enter data create(poslim_T)
        end if

        ! Zhang-Shu limiting of each layer toward its element mean, with the
        ! minimum taken over the nodes and the volume and face quadrature points
        ! (where the RHS evaluates the thickness). mt%jac carries the GLL weights,
        ! so the means below are the exact element means.
        !
        ! Pass 1 keeps the column: the change made to layer k (thickness and
        ! momentum) is subtracted from a neighbouring layer kc (the one below; the
        ! one above for the bottom layer, and for a middle layer whose upper
        ! neighbour is thicker over the element), so sum_k q(:,I,k), and with it the
        ! barotropic pb and momentum, is unchanged at every node. The change has
        ! zero element mean, so every layer keeps its element mass and momentum.
        ! Pass 2 is the fallback for the case where the compensation pushes a neighbour
        ! below its threshold: poslim_joint, which also keeps the column.
        !
        ! DG elements own their nodes exclusively -- no cross-element races on q.
        !$acc parallel loop default(present) gang async(1)                                                      &
        !$acc    present(G%intma, b%psiqx, b%psiqy, mt%jac, q, alpha, poslim_T)                                 &
        !$acc    firstprivate(nelem_l, nlayers_l, nglx_l, ngly_l, nglz_l, nqx_l, nqy_l, nvar_l, npoin_l, has_w, &
        !$acc                 g_l, dry_cutoff_l)                                                                &
        !$acc    private(pmin, pavg, uavg, vavg, wavg, wsum, wjac, threshold, theta, denom,                     &
        !$acc            d1, d2, d3, d4, hn, h_up, h_dn, I, k, kc, n, m, ipass, has_nan_e, iq, jq, s,        &
        !$acc            limited)
        do e = 1, nelem_l
            limited = .false.
            !$acc loop seq
            do ipass = 1, 2
#ifndef _OPENACC
                ! Pass 2: all layers together, keeps the column at every node. The per-layer pass
                ! below remains for elements where that is not possible (and in OpenACC builds).
                if (ipass == 2) then
                    if (.not. limited) exit
                    call poslim_joint(b, G, inp, mt, q, alpha, e, jstat)
                    if (jstat < 2) exit
                end if
#endif
                !$acc loop seq
                do k = 1, nlayers_l
                    threshold = (g_l / alpha(k)) * dry_cutoff_l
                    kc = k + 1
                    if (k == nlayers_l) kc = k - 1

                    pavg      = 0.0
                    uavg      = 0.0
                    vavg      = 0.0
                    wavg      = 0.0
                    wsum      = 0.0
                    has_nan_e = .false.
                    !$acc loop seq
                    do m = 1, ngly_l
                        !$acc loop seq
                        do n = 1, nglx_l
                            I    = G%intma(n,m,1,e)
                            wjac = mt%jac(n,m,1,e)
                            ! IEEE: NaN /= NaN, so track NaN separately.
                            if (q(1,I,k) /= q(1,I,k)) has_nan_e = .true.
                            wsum = wsum + wjac
                            pavg = pavg + wjac * q(1,I,k)
                            uavg = uavg + wjac * q(2,I,k)
                            vavg = vavg + wjac * q(3,I,k)
                            if (has_w) wavg = wavg + wjac * q(4,I,k)
                        end do
                    end do
                    pavg = pavg / wsum
                    uavg = uavg / wsum
                    vavg = vavg / wsum
                    if (has_w) wavg = wavg / wsum

                    ! Minimum over the GLL nodes and the quadrature points, sum-factorised:
                    ! interpolate in x, then in y
                    pmin = huge(1.0)
                    !$acc loop seq
                    do m = 1, ngly_l
                        !$acc loop seq
                        do n = 1, nglx_l
                            pmin = min(pmin, q(1,G%intma(n,m,1,e),k))
                        end do
                    end do

                    !$acc loop seq
                    do m = 1, ngly_l
                        !$acc loop seq
                        do iq = 1, nqx_l
                            s = 0.0
                            !$acc loop seq
                            do n = 1, nglx_l
                                s = s + b%psiqx(n,iq) * q(1,G%intma(n,m,1,e),k)
                            end do
                            poslim_T(iq,m,e) = s
                        end do
                    end do

                    !$acc loop seq
                    do jq = 1, nqy_l
                        !$acc loop seq
                        do iq = 1, nqx_l
                            s = 0.0
                            !$acc loop seq
                            do m = 1, ngly_l
                                s = s + b%psiqy(m,jq) * poslim_T(iq,m,e)
                            end do
                            pmin = min(pmin, s)
                        end do
                    end do

                    ! Middle layer to be limited: compensate in the thicker neighbour (element-mean
                    ! thickness in m), not always the one below. A layer resting on films (outcropped
                    ! deeper layers) then keeps its column through the layer above it, as the bottom
                    ! layer does; the films cannot take its change.
                    if (k > 1 .and. k < nlayers_l .and. ipass == 1 .and. &
                        (pavg <= threshold .or. pmin < threshold * (1.0 - 1.0e-10))) then
                        h_up = 0.0
                        h_dn = 0.0
                        !$acc loop seq
                        do m = 1, ngly_l
                            !$acc loop seq
                            do n = 1, nglx_l
                                I    = G%intma(n,m,1,e)
                                wjac = mt%jac(n,m,1,e)
                                h_up = h_up + wjac * q(1,I,k-1)
                                h_dn = h_dn + wjac * q(1,I,k+1)
                            end do
                        end do
                        if (h_up * alpha(k-1) > h_dn * alpha(k+1)) kc = k - 1
                    end if

                    if (pavg <= threshold .or. pavg /= pavg .or. has_nan_e) then
                        ! Entire element dry (or NaN) -- clamp to minimum, zero momentum.
                        limited = .true.
                        !$acc loop seq
                        do m = 1, ngly_l
                            !$acc loop seq
                            do n = 1, nglx_l
                                I = G%intma(n,m,1,e)
                                if (ipass == 1 .and. nlayers_l > 1 .and. .not. has_nan_e) then
                                    q(1,I,kc) = q(1,I,kc) + (q(1,I,k) - threshold)
                                    q(2,I,kc) = q(2,I,kc) + q(2,I,k)
                                    q(3,I,kc) = q(3,I,kc) + q(3,I,k)
                                    if (has_w) q(4,I,kc) = q(4,I,kc) + q(4,I,k)
                                end if
                                q(1,I,k) = threshold
                                q(2,I,k) = 0.0
                                q(3,I,k) = 0.0
                                if (has_w) q(4,I,k) = 0.0
                            end do
                        end do
                    else if (pmin < threshold * (1.0 - 1.0e-10)) then
                        ! Zhang-Shu: scale toward element average so min(h) >= threshold.
                        limited = .true.
                        ! Evaluated as avg + theta*(q - avg): the form q + (theta-1)*(q - avg)
                        ! cancels when theta ~ 1 and left nodes a rounding error below zero
                        ! (dry_cutoff = 0), and a negative below eps*pavg made theta round to
                        ! exactly 1, so the node was never repaired. The d's are the actual
                        ! changes, so the column compensation below stays exact.
                        denom = pavg - pmin
                        theta = merge(min(1.0, (pavg - threshold) / denom), 0.0, denom /= 0.0)
                        theta = min(theta * (1.0 - theta_safety), 1.0 - theta_safety)
                        !$acc loop seq
                        do m = 1, ngly_l
                            !$acc loop seq
                            do n = 1, nglx_l
                                I  = G%intma(n,m,1,e)
                                hn = pavg + theta * (q(1,I,k) - pavg)
                                d1 = hn - q(1,I,k)
                                q(1,I,k) = hn
                                hn = uavg + theta * (q(2,I,k) - uavg)
                                d2 = hn - q(2,I,k)
                                q(2,I,k) = hn
                                hn = vavg + theta * (q(3,I,k) - vavg)
                                d3 = hn - q(3,I,k)
                                q(3,I,k) = hn
                                d4 = 0.0
                                if (has_w) then
                                    hn = wavg + theta * (q(4,I,k) - wavg)
                                    d4 = hn - q(4,I,k)
                                    q(4,I,k) = hn
                                end if
                                if (ipass == 1 .and. nlayers_l > 1) then
                                    q(1,I,kc) = q(1,I,kc) - d1
                                    q(2,I,kc) = q(2,I,kc) - d2
                                    q(3,I,kc) = q(3,I,kc) - d3
                                    if (has_w) q(4,I,kc) = q(4,I,kc) - d4
                                end if
                            end do !n
                        end do !m
                    end if
                end do !k
            end do !ipass
        end do !e
        !$acc end parallel loop

        !$acc wait(1)   ! queue 1 work done before callers read q

    end subroutine poslimiter


    !------------------------------------------------------------------!
    ! Joint positivity limiter of one element (fallback of poslimiter).
    !   q_k <- t_k + theta (q_k - t_k),  t_k = thr_k + r_k (P - sum thr),  P = sum_k q_k
    ! r_k: share of layer k in the element-mean column above the films; one theta for all layers.
    ! sum_k t_k = P at every node and mean(t_k) = mean(q_k), so the column and the layer masses
    ! are unchanged. Momentum: same theta, target r_k M + mean(m_k) - r_k mean(M).
    ! istat: 0 nothing to do, 1 limited, 2 not possible (NaN, or column thinner than the films)
    !------------------------------------------------------------------!
    subroutine poslim_joint(b, G, inp, mt, q, alpha, e, istat)
        use mod_constants, only: gravity
        implicit none
        type(basis),   intent(in)    :: b
        type(grid),    intent(in)    :: G
        type(input),   intent(in)    :: inp
        type(metrics), intent(in)    :: mt
        real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(inout) :: q
        real, dimension(inp%nlayers), intent(in) :: alpha
        integer, intent(in)  :: e
        integer, intent(out) :: istat

        real :: thr(inp%nlayers), r(inp%nlayers), qm(inp%nvar_bcl,inp%nlayers), cm(inp%nvar_bcl)
        real :: qe(inp%nvar_bcl,b%nglx,b%ngly,inp%nlayers), te(inp%nvar_bcl,b%nglx,b%ngly,inp%nlayers)
        real :: col(inp%nvar_bcl,b%nglx,b%ngly)
        real :: w, wsum, theta, st, qs, ts, psi
        integer :: k, n, m, iq, jq, iv
        logical :: need

        do k = 1, inp%nlayers
            thr(k) = (gravity/alpha(k))*inp%dry_cutoff
            do m = 1, b%ngly
                do n = 1, b%nglx
                    qe(:,n,m,k) = q(:,G%intma(n,m,1,e),k)
                end do
            end do
        end do
        istat = 2
        if (any(qe /= qe)) return
        st = sum(thr)

        ! Anything below its film?
        need = .false.
        do k = 1, inp%nlayers
            if (minval(qe(1,:,:,k)) < thr(k)*(1.0 - 1.0e-10)) need = .true.
            if (.not. need) then
                do jq = 1, b%nqy
                    do iq = 1, b%nqx
                        qs = 0.0
                        do m = 1, b%ngly
                            do n = 1, b%nglx
                                qs = qs + b%psiqx(n,iq)*b%psiqy(m,jq)*qe(1,n,m,k)
                            end do
                        end do
                        if (qs < thr(k)*(1.0 - 1.0e-10)) need = .true.
                    end do
                end do
            end if
        end do
        if (.not. need) then
            istat = 0
            return
        end if

        ! Element means and column
        wsum = 0.0; qm = 0.0
        do m = 1, b%ngly
            do n = 1, b%nglx
                w = mt%jac(n,m,1,e); wsum = wsum + w
                qm = qm + w*qe(:,n,m,:)
                do iv = 1, inp%nvar_bcl
                    col(iv,n,m) = sum(qe(iv,n,m,:))
                end do
            end do
        end do
        qm = qm/wsum
        if (minval(col(1,:,:)) <= st) return
        do iv = 1, inp%nvar_bcl
            cm(iv) = sum(qm(iv,:))
        end do
        r = max(qm(1,:) - thr, 0.0)
        if (sum(r) <= 0.0) return
        r = r/sum(r)

        ! Targets
        do k = 1, inp%nlayers
            te(1,:,:,k) = thr(k) + r(k)*(col(1,:,:) - st)
            do iv = 2, inp%nvar_bcl
                te(iv,:,:,k) = r(k)*col(iv,:,:) + (qm(iv,k) - r(k)*cm(iv))
            end do
        end do

        ! Largest theta that keeps every layer above its film at nodes and quadrature points
        theta = 1.0
        do k = 1, inp%nlayers
            do m = 1, b%ngly
                do n = 1, b%nglx
                    if (qe(1,n,m,k) < thr(k)) theta = min(theta, max(te(1,n,m,k) - thr(k), 0.0)/(te(1,n,m,k) - qe(1,n,m,k)))
                end do
            end do
            do jq = 1, b%nqy
                do iq = 1, b%nqx
                    qs = 0.0; ts = 0.0
                    do m = 1, b%ngly
                        do n = 1, b%nglx
                            psi = b%psiqx(n,iq)*b%psiqy(m,jq)
                            qs = qs + psi*qe(1,n,m,k)
                            ts = ts + psi*te(1,n,m,k)
                        end do
                    end do
                    if (qs < thr(k) .and. ts > qs) theta = min(theta, max(ts - thr(k), 0.0)/(ts - qs))
                end do
            end do
        end do
        theta = theta*(1.0 - 8.0*epsilon(1.0))

        do k = 1, inp%nlayers
            do m = 1, b%ngly
                do n = 1, b%nglx
                    q(:,G%intma(n,m,1,e),k) = te(:,n,m,k) + theta*(qe(:,n,m,k) - te(:,n,m,k))
                end do
            end do
        end do
        istat = 1
    end subroutine poslim_joint

    !------------------------------------------------------------------!
    ! Classify each element per layer:
    !   0 = fully wet, 1 = semi-dry (mixed), 2 = fully dry
    ! Call once per RK stage before the volume and surface RHS routines.
    !------------------------------------------------------------------!
    subroutine find_dry_elements(G, inp, b, tsp, q_df, alpha, dry_flg)

      use mod_constants, only: gravity

      implicit none

      type(grid),      intent(in) :: G
      type(input),     intent(in) :: inp
      type(basis),     intent(in) :: b
      type(tensor_CS), intent(in) :: tsp

      real,    dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(in)  :: q_df
      real,    dimension(inp%nlayers),            intent(in)  :: alpha
      integer, dimension(G%nelem,inp%nlayers),   intent(out) :: dry_flg

      integer :: ie, k, ip, I, Iq
      integer :: nelem_l, nlayers_l, npts_l
      real    :: threshold, dp_node, dry_cutoff_l
      logical :: any_wet, any_dry

      nelem_l      = G%nelem
      nlayers_l    = inp%nlayers
      npts_l       = b%npts
      dry_cutoff_l = real(inp%dry_cutoff)

      ! One gang per (element, layer) pair; inner ip loop is sequential.
      !$acc parallel loop default(present) gang collapse(2) async(1)   &
      !$acc    present(tsp%indexq_e, tsp%indexq, q_df, alpha, dry_flg) &
      !$acc    firstprivate(nelem_l, nlayers_l, npts_l, dry_cutoff_l)  &
      !$acc    private(any_wet, any_dry, dp_node, threshold, Iq, I)
      do ie = 1, nelem_l
        do k = 1, nlayers_l
          Iq        = tsp%indexq_e(1, ie)
          threshold = (gravity / alpha(k)) * dry_cutoff_l
          any_wet   = .false.
          any_dry   = .false.
          !$acc loop seq
          do ip = 1, npts_l
            I       = tsp%indexq(ip, Iq)
            dp_node = q_df(1, I, k)
            if (dp_node >= threshold) then
              any_wet = .true.
            else
              any_dry = .true.
            end if
          end do
          if (.not. any_dry) then
            dry_flg(ie, k) = 0
          else if (any_wet) then
            dry_flg(ie, k) = 1
          else
            dry_flg(ie, k) = 2
          end if
        end do
      end do
      !$acc end parallel loop

    end subroutine find_dry_elements

    subroutine check_layer_thickness(b, G, inp, q, label, stage)
        ! Scan q(1,:,:) element-by-element for negative or NaN dp.
        ! The first rank that finds a bad element prints the location and aborts.
        ! A device-side count of bad nodes runs first; q is only downloaded and
        ! scanned on the host when that count is non-zero.
        use mpi

        implicit none

        type(basis),  intent(in) :: b
        type(grid),   intent(in) :: G
        type(input),  intent(in) :: inp

        real, dimension(inp%nvar_bcl,G%npoin,inp%nlayers), intent(in) :: q
        character(len=*), intent(in) :: label
        integer,          intent(in) :: stage  ! pass 0 when there is no stage concept

        integer :: k, e, n, m, I, irank, ierr, nn
        integer :: nbad, npoin_l, nlayers_l
        real    :: dp, pmin, cx, cy, cz, radius, clat, clon
        real, parameter :: pi = acos(-1.0), rad2deg = 180.0/acos(-1.0)
        logical :: has_nan

        npoin_l   = G%npoin
        nlayers_l = inp%nlayers

        ! .not.(dp >= 0) is true for both negative and NaN dp.
        nbad = 0
        !$acc parallel loop default(present) gang vector collapse(2) async(1) present(q) &
        !$acc    firstprivate(npoin_l, nlayers_l) reduction(+:nbad)
        do k = 1, nlayers_l
            do I = 1, npoin_l
                if (.not. (q(1,I,k) >= 0.0)) nbad = nbad + 1
            end do
        end do
        !$acc end parallel loop

        ! nbad is needed on the host: the queue 1 work so far is done after this
        !$acc wait(1)

        if (nbad == 0) return

        !$acc update host(q(1:1,:,:))

        call mpi_comm_rank(mpi_comm_world, irank, ierr)

        do k = 1, inp%nlayers
            do e = 1, G%nelem
                pmin    = huge(1.0)
                has_nan = .false.
                cx = 0.0; cy = 0.0; cz = 0.0; nn = 0
                do m = 1, b%ngly
                    do n = 1, b%nglx
                        I  = G%intma(n,m,1,e)
                        dp = q(1,I,k)
                        if (dp /= dp) then
                            has_nan = .true.
                        else
                            pmin = min(pmin, dp)
                        end if
                        cx = cx + G%coord(1,I)
                        cy = cy + G%coord(2,I)
                        cz = cz + G%coord(3,I)
                        nn = nn + 1
                    end do
                end do
                if (.not. (pmin >= 0.0) .or. has_nan) then
                    ! Compute element centroid lat/lon from average 3D coordinates.
                    cx = cx / nn;  cy = cy / nn;  cz = cz / nn
                    radius = sqrt(cx**2 + cy**2 + cz**2)
                    clat   = asin(cz / radius) * rad2deg
                    clon   = atan2(cy, cx)     * rad2deg
                    if (clon < 0.0) clon = clon + 360.0

                    if (stage > 0) then
                        if (has_nan) then
                            write(*,'(A,A,": step ",I8,", stage ",I1,", layer ",I3,", element ",I6, &
                                     &", lat=",F7.2,", lon=",F7.2,", NaN in dp, rank ",I4)') &
                                'Fatal error ', trim(label), bcl_itime, stage, k, e, clat, clon, irank
                        else
                            write(*,'(A,A,": step ",I8,", stage ",I1,", layer ",I3,", element ",I6, &
                                     &", lat=",F7.2,", lon=",F7.2,", min dp=",ES12.4,", rank ",I4)') &
                                'Fatal error ', trim(label), bcl_itime, stage, k, e, clat, clon, pmin, irank
                        end if
                    else
                        if (has_nan) then
                            write(*,'(A,A,": step ",I8,", layer ",I3,", element ",I6, &
                                     &", lat=",F7.2,", lon=",F7.2,", NaN in dp, rank ",I4)') &
                                'Fatal error ', trim(label), bcl_itime, k, e, clat, clon, irank
                        else
                            write(*,'(A,A,": step ",I8,", layer ",I3,", element ",I6, &
                                     &", lat=",F7.2,", lon=",F7.2,", min dp=",ES12.4,", rank ",I4)') &
                                'Fatal error ', trim(label), bcl_itime, k, e, clat, clon, pmin, irank
                        end if
                    end if
                    call mpi_abort(mpi_comm_world, 1, ierr)
                end if
            end do
        end do

    end subroutine check_layer_thickness

    subroutine check_btp_thickness(b, G, inp, qb, label)
        ! Scan qb(1,:) element-by-element for negative or NaN barotropic dp.
        ! The first rank that finds a bad element prints the location and aborts.
        ! A device-side count of bad nodes runs first; qb is only downloaded and
        ! scanned on the host when that count is non-zero.
        use mpi

        implicit none

        type(basis),  intent(in) :: b
        type(grid),   intent(in) :: G
        type(input),  intent(in) :: inp

        real, dimension(inp%nvar_btp,G%npoin), intent(in) :: qb
        character(len=*), intent(in) :: label

        integer :: e, n, m, I, irank, ierr, nn
        integer :: nbad, npoin_l
        real    :: dp, pmin, cx, cy, cz, radius, clat, clon
        real, parameter :: rad2deg = 180.0/acos(-1.0)
        logical :: has_nan

        npoin_l = G%npoin

        ! .not.(dp >= 0) is true for both negative and NaN dp.
        ! Callers may have queued work on async queue 1 (barotropic sub-step).
        !$acc wait(1)
        nbad = 0
        !$acc parallel loop default(present) gang vector present(qb) &
        !$acc    firstprivate(npoin_l) reduction(+:nbad)
        do I = 1, npoin_l
            if (.not. (qb(1,I) >= 0.0)) nbad = nbad + 1
        end do
        !$acc end parallel loop

        if (nbad == 0) return

        !$acc update host(qb(1:1,:))

        call mpi_comm_rank(mpi_comm_world, irank, ierr)

        do e = 1, G%nelem
            pmin    = huge(1.0)
            has_nan = .false.
            cx = 0.0; cy = 0.0; cz = 0.0; nn = 0
            do m = 1, b%ngly
                do n = 1, b%nglx
                    I  = G%intma(n,m,1,e)
                    dp = qb(1,I)
                    if (dp /= dp) then
                        has_nan = .true.
                    else
                        pmin = min(pmin, dp)
                    end if
                    cx = cx + G%coord(1,I)
                    cy = cy + G%coord(2,I)
                    cz = cz + G%coord(3,I)
                    nn = nn + 1
                end do
            end do
            if (.not. (pmin >= 0.0) .or. has_nan) then
                ! Compute element centroid lat/lon from average 3D coordinates.
                cx = cx / nn;  cy = cy / nn;  cz = cz / nn
                radius = sqrt(cx**2 + cy**2 + cz**2)
                clat   = asin(cz / radius) * rad2deg
                clon   = atan2(cy, cx)     * rad2deg
                if (clon < 0.0) clon = clon + 360.0

                if (has_nan) then
                    write(*,'(A,A,": step ",I8,", element ",I6,", lat=",F7.2,", lon=",F7.2,", NaN in barotropic dp, rank ",I4)') &
                        'Fatal error ', trim(label), bcl_itime, e, clat, clon, irank
                else
                    write(*,'(A,A,": step ",I8,", element ",I6,", lat=",F7.2,", lon=",F7.2,", min barotropic dp=",ES12.4,", rank ",I4)') &
                        'Fatal error ', trim(label), bcl_itime, e, clat, clon, pmin, irank
                end if
                call mpi_abort(mpi_comm_world, 1, ierr)
            end if
        end do

    end subroutine check_btp_thickness

end module mod_initial_mlswe
