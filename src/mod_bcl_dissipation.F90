! =====================================================================================
! Internal-wave Rusanov (LLF) penalty on the layer face fluxes (bcl_diss_fac).
! The face routines add diss*(q_left - q_right) to each layer flux before the
! barotropic deficit step, so the column sum of the penalty is removed there and
! only the internal modes are damped. Restored 2026-12-03 from 08794cd.
! The speed is a resting-column estimate, not a hyperbolicity bound under shear.
! =====================================================================================
module mod_bcl_dissipation

    implicit none

    private

    public :: internal_wave_diss

contains

    real function internal_wave_speed(n, alpha, dp_lr, s, gravity) result(speed)

        ! Largest internal gravity-wave speed of a resting column, side s of dp_lr

        !$acc routine seq

        implicit none

        integer, intent(in) :: n
        real,    intent(in) :: alpha(n)   ! layer specific volumes
        real,    intent(in) :: dp_lr(2,n) ! left (1) and right (2) layer pressure thicknesses
        integer, intent(in) :: s          ! side: 1 left, 2 right
        real,    intent(in) :: gravity    ! gravitational acceleration

        real :: h, rho, total_h, total_mass, pairs, previous_rho, density_step
        real :: h1, h2, reduced, discriminant
        integer :: k

        speed = 0.0
        if (n < 2) return

        ! Two layers: exact two-layer internal speed
        if (n == 2) then
            h1 = max(0.0, alpha(1)*dp_lr(s,1)/gravity)
            h2 = max(0.0, alpha(2)*dp_lr(s,2)/gravity)
            total_h = h1+h2
            if (total_h <= 0.0) return
            reduced = max(0.0, (alpha(1)-alpha(2))/alpha(1))
            discriminant = max(0.0, total_h**2-4.0*reduced*h1*h2)
            speed = sqrt(2.0*gravity*reduced*h1*h2/(total_h+sqrt(discriminant)))
            return
        end if

        ! More layers: c^2 <= g*sum_{i<j} h_i*h_j*(rho_j-rho_i)/sum rho_i*h_i
        total_h = 0.0
        total_mass = 0.0
        pairs = 0.0
        density_step = 0.0
        previous_rho = 1.0/alpha(1)
        do k = 1, n
            rho = 1.0/alpha(k)
            h = max(0.0, alpha(k)*dp_lr(s,k)/gravity)
            density_step = density_step + (rho-previous_rho)*total_h
            pairs = pairs + h*density_step
            total_h = total_h+h
            total_mass = total_mass+rho*h
            previous_rho = rho
        end do
        if (total_mass > 0.0) speed = sqrt(gravity*max(0.0,pairs)/total_mass)

    end function internal_wave_speed

    real function internal_wave_diss(n, alpha, dp_lr, factor, dry_cutoff, gravity) result(diss)

        ! Penalty coefficient 0.5*factor*max(c_left, c_right); zero if any layer is at the dry floor

        !$acc routine seq

        implicit none

        integer, intent(in) :: n
        real,    intent(in) :: alpha(n)      ! layer specific volumes
        real,    intent(in) :: dp_lr(2,n)    ! left (1) and right (2) layer pressure thicknesses
        real,    intent(in) :: factor        ! bcl_diss_fac
        real,    intent(in) :: dry_cutoff    ! dry floor (m)
        real,    intent(in) :: gravity       ! gravitational acceleration

        real :: hmin
        integer :: k

        diss = 0.0
        if (factor <= 0.0 .or. n < 2) return

        ! Keep the wet/dry treatment: no penalty if either column has a layer at the floor
        do k = 1, n
            hmin = alpha(k)*min(dp_lr(1,k), dp_lr(2,k))/gravity
            if (hmin <= dry_cutoff*(1.0+64.0*epsilon(hmin))) return
        end do

        diss = 0.5*factor*max(internal_wave_speed(n, alpha, dp_lr, 1, gravity), &
                              internal_wave_speed(n, alpha, dp_lr, 2, gravity))

    end function internal_wave_diss

end module mod_bcl_dissipation
