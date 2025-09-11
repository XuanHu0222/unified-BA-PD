module int_halfstep
! This module contains the half-step algorithm for the integration of the equations of motion
! ref: https://www.compadre.org/PICUP/resources/Numerical-Integration/
! In this algorithm the average velocity during an interval is taken to be the velocity in the middle of the interval
!      v(n+1/2) = v(n-1/2) + a(n) * dt_hs
!      x(n+1)   = x(n) + v(n+1/2) * dt_hs
! Note that the half-step algorithm is not self-starting.
! This problem can be overcome by adopting the Euler algorithm for the first half step
!      v(1/2)   = v(0) + a(0) * dt_hs/2
! If Rayleigh damping is used, the half-step algorithm becomes
!      v(n+1/2) = [(2 - c * dt_hs) * v(n-1/2) + 2 * dt_hs * a(n)] / (2 + c * dt_hs)
!      x(n+1)   = x(n) + v(n+1/2) * dt_hs
! where c is the Rayleigh damping coefficient
use const
use math
use dat

implicit none

save

real (kind=8) :: dt_hs, damp_ratio
real (kind=8), allocatable :: dens(:), velhalf(:,:) 
real (kind=8), allocatable :: velhalfold(:,:), pforceold(:,:)


    
contains
    subroutine init_halfstep(dens_in, dt_max, d_rat)
        
        implicit none
        
        real(8), intent(in) :: dens_in, dt_max, d_rat
        damp_ratio = d_rat
        ! ref: Introduction to Practical Peridynamics: Computational Solid Mechanics Without Stress and Strain pp. 334
        !dt_hs = dt_max * (dsqrt(1.0d0 + damp_ratio**2) - damp_ratio)
        dt_hs = dt_max
        allocate(dens(totnode));           dens       = dens_in
        allocate(velhalf(totnode, 3));     velhalf    = 0.0d0; 
        allocate(velhalfold(totnode, 3));  velhalfold = 0.0d0;
        allocate(pforceold(totnode, 3));   pforceold  = 0.0d0;
    end subroutine

    subroutine assign_dens(IDarray, IDdens)

        implicit none

        integer, intent(in) :: IDarray(*)
        real(8), intent(in) :: IDdens(*)
        integer :: i

        do i = 1, totnode
            dens(i) = IDdens(IDarray(i))
        end do
    end subroutine assign_dens
    
    subroutine integrator_halfstep(tt)

        implicit none
        
        integer :: i, j, tt
        real (kind=8) :: cdamp, cdamp1, cdamp2, Kii

        cdamp = 0.0d0; cdamp1 = 0.0d0; cdamp2 = 0.0d0;
        ! calculate damping coefficient cdamp
	    do i = 1,totnode
            do j = 1, ndim
                if (abs(velhalfold(i, j)) .gt. eps_val) then
                    Kii = (pforce(i, j) - pforceold(i, j)) / (velhalfold(i, j)*dt_hs)
                    cdamp1 = cdamp1 + disp(i, j) * 1.0d0/dens(i) * (-Kii) * disp(i, j)
                end if
		        cdamp2 = cdamp2 + disp(i,j) * disp(i,j)
            end do
        end do
        if (cdamp2 .gt. eps_val) then
            if ((cdamp1 / cdamp2) .gt. 0.0d0) then 
                cdamp = 2.0d0 * sqrt(cdamp1 / cdamp2)
            else
                cdamp = 0.0d0
            end if
        else
            cdamp = 0.0d0
        end if
        cdamp = min(cdamp, 1.9d0) * damp_ratio
        do i = 1,totnode
            do j = 1, ndim
                if (is_disp_bound(i, j) .eq. 0) then
		            if (tt .eq. 1) then
                        velhalf(i,j) = vel(i, j) + 0.5d0 * dt_hs * (pforce(i, j) + bforce(i, j)) / dens(i)
                    else	
                        velhalf(i,j) = ((2.0d0 - cdamp * dt_hs) * velhalfold(i,j) + &
                                         2.0d0 * dt_hs * (pforce(i,j) + bforce(i,j)) / dens(i)) &
                                       / (2.0d0 + cdamp * dt_hs)
                    end if
                    vel(i,j) = 0.5d0 * (velhalfold(i,j) + velhalf(i,j))
                    disp(i,j) = disp(i,j) + velhalf(i,j) * dt_hs
                    velhalfold(i,j) = velhalf(i,j)
                else 
                    vel(i, j) = bdisp(i, j)
                    velhalf(i, j) = bdisp(i, j)
                    velhalfold(i, j) = bdisp(i, j)
                    disp(i, j) = disp(i, j) + bdisp(i, j) * dt_hs
                end if
                pforceold(i, j) = pforce(i, j)
            end do
        end do
    end subroutine
end module int_halfstep