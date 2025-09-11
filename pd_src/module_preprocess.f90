module preprocess
    
use const
use math
use dat
implicit none

save
contains
    
    subroutine break_bond(node1, node2)
    
        implicit none
        
        integer i, node1, node2, nodej
        do i = 1, numfam(node1)
        ! Remove this neighbour by replacing it with the last neighbour
        ! on the list, remove the last neighbour on the list by
        ! replacing it with -1, then reducing the number of neighbours
        ! by 1
            nodej = nodefam(node1, i)
            if (nodej .eq. node2) then
                nodefam(node1, i) = nodefam(node1, numfam(node1))
                nodefam(node1, numfam(node1)) = 0
                numfam(node1) = numfam(node1) - 1
                exit
            end if
        end do
    
        do i = 1, numfam(node2)
        ! Remove this neighbour by replacing it with the last neighbour
        ! on the list, remove the last neighbour on the list by
        ! replacing it with -1, then reducing the number of neighbours
        ! by 1
            nodej = nodefam(node2, i)
            if (nodej .eq. node1) then
                nodefam(node2, i) = nodefam(node2, numfam(node2))
                nodefam(node2, numfam(node2)) = 0
                numfam(node2) = numfam(node2) - 1
                exit
            end if
        end do
    end subroutine
    
    subroutine add_bound(n_boun, b_cond, bset, is_bound)

        implicit none
        
        integer n_boun, k, i, ndof
        integer is_bound(totnode, 3)
        real*8  b_cond(n_boun, 8), bset(totnode, 3)
        real*8  x, y, z, xlow, ylow, zlow, xhi, yhi, zhi, val
        do k = 1, n_boun
            xlow = min(b_cond(k, 1), b_cond(k, 4))
            ylow = min(b_cond(k, 2), b_cond(k, 5))
            zlow = min(b_cond(k, 3), b_cond(k, 6))
            xhi  = max(b_cond(k, 1), b_cond(k, 4))
            yhi  = max(b_cond(k, 2), b_cond(k, 5))
            zhi  = max(b_cond(k, 3), b_cond(k, 6))
            ndof = anint(b_cond(k, 7))
            val  = b_cond(k, 8)
            do i = 1, totnode
                x = coord(i, 1); y = coord(i, 2); z = coord(i, 3);
                if ((x .ge. xlow) .and. (x .le. xhi) .and. &
                    (y .ge. ylow) .and. (y .le. yhi) .and. &
                    (z .ge. zlow) .and. (z .le. zhi)) then
                    if (i .eq. 686) then
                        x = coord(i, 1)
                    end if
                    is_bound(i, ndof) = 1
                    bset(i, ndof) = bset(i, ndof) + val
                end if
            end do
        end do
    end subroutine
    
    subroutine set_bound(n_boun, b_cond, bset, is_bound)

        implicit none
        
        integer n_boun, k, i, ndof
        integer is_bound(totnode, 3)
        real*8  b_cond(n_boun, 8), bset(totnode, 3)
        real*8  x, y, z, xlow, ylow, zlow, xhi, yhi, zhi, val
        do k = 1, n_boun
            xlow = min(b_cond(k, 1), b_cond(k, 4))
            ylow = min(b_cond(k, 2), b_cond(k, 5))
            zlow = min(b_cond(k, 3), b_cond(k, 6))
            xhi  = max(b_cond(k, 1), b_cond(k, 4))
            yhi  = max(b_cond(k, 2), b_cond(k, 5))
            zhi  = max(b_cond(k, 3), b_cond(k, 6))
            ndof = anint(b_cond(k, 7))
            val  = b_cond(k, 8)
            do i = 1, totnode
                x = coord(i, 1); y = coord(i, 2); z = coord(i, 3);
                if ((x .ge. xlow) .and. (x .le. xhi) .and. &
                    (y .ge. ylow) .and. (y .le. yhi) .and. &
                    (z .ge. zlow) .and. (z .le. zhi)) then
                    is_bound(i, ndof) = 1
                    bset(i, ndof) = val
                end if
            end do
        end do
    end subroutine
    
    subroutine set_bound2(n_boun, b_cond, b_type)

        implicit none
        
        integer, intent(in):: n_boun
        real(8), intent(in):: b_cond(n_boun, 8)
        character(len=1), intent(in) :: b_type
        integer :: k, i, ndof
        real(8) :: x, y, z, xlow, ylow, zlow, xhi, yhi, zhi, val
        do k = 1, n_boun
            xlow = min(b_cond(k, 1), b_cond(k, 4))
            ylow = min(b_cond(k, 2), b_cond(k, 5))
            zlow = min(b_cond(k, 3), b_cond(k, 6))
            xhi  = max(b_cond(k, 1), b_cond(k, 4))
            yhi  = max(b_cond(k, 2), b_cond(k, 5))
            zhi  = max(b_cond(k, 3), b_cond(k, 6))
            ndof = anint(b_cond(k, 7))
            val  = b_cond(k, 8)
            do i = 1, totnode
                x = coord(i, 1); y = coord(i, 2); z = coord(i, 3);
                if ((x .ge. xlow) .and. (x .le. xhi) .and. &
                    (y .ge. ylow) .and. (y .le. yhi) .and. &
                    (z .ge. zlow) .and. (z .le. zhi)) then
                    if (b_type .eq. 'd') then
                        is_disp_bound(i, ndof) = 1
                        bdisp(i, ndof) = val
                    elseif (b_type .eq. 'f') then
                        is_force_bound(i, ndof) = 1
                        bforce(i, ndof) = val
                    end if
                end if
            end do
        end do
    end subroutine
    
    subroutine create_fam()

        implicit none
    
        integer i, j
        real*8 vec(3), dist
        vec = 0.0d0
        do i = 1, totnode
            do j = i+1, totnode
                vec(1) = coord(i, 1) - coord(j, 1)
                vec(2) = coord(i, 2) - coord(j, 2)
                vec(3) = coord(i, 3) - coord(j, 3)
                dist = norm(vec)
                if ((dist .le. delta) .and. (dist .gt. 0)) then
                    numfam(i) = numfam(i) + 1
                    nodefam(i, numfam(i)) = j
                    numfam(j) = numfam(j) + 1
                    nodefam(j, numfam(j)) = i
                end if
            end do
        end do
    end subroutine
    
    subroutine calc_surf_correction()
    ! This subroutine is used to calculate the correction factors
    ! for the surface/boundary effect

        implicit none
        
        integer i, ind, ind2, j
        real*8  tmp, tmp_corr, vol_h_max
        
        vol_h_max = maxval(vol_h)
    
        do i = 1, totnode
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                if (i .lt. j) then
                    ! Set stiffness correction factor for this bond
                    tmp_corr = 2.0d0 * vol_h_max / (vol_h(i) + vol_h(j))
                    correction(i, ind) = correction(i, ind) * tmp_corr
                    ! Also set for j, since it is symmetric
                    do ind2 = 1, numfam(j)
                        if (nodefam(j, ind2) .eq. i) then
                            correction(j, ind2)= correction(j, ind2) * tmp_corr
                            exit
                        end if
                    end do
                end if
            end do
        end do
    end subroutine calc_surf_correction

    subroutine modify_vol(dist, delta, space, coeff_mod)
        
        implicit none
        
        real*8 dist, delta, space, coeff_mod
        ! volume correction section
        if (dist .lt. (delta-space/2.0d0)) then
            coeff_mod = 1.0
        elseif (dist .lt. (delta+space/2.0d0)) then
            coeff_mod = (delta + space/2.0d0 - dist) / space
        else
            coeff_mod = 0.0d0
        end if
    end subroutine modify_vol
    
    subroutine calc_vols()

        implicit none
        
        integer ind, i, j, ind2
        real(8) :: fam_vol_i, coeff_mod, vol_init
        real(8) :: node1(1, 3), node2(1, 3), vec(3), dist
        
        vol_init = space**ndim
        do i = 1, totnode
            fam_vol_i = 0.0d0;
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                if (i .lt. j) then
                    vec(1) = coord(i, 1) - coord(j, 1)
                    vec(2) = coord(i, 2) - coord(j, 2)
                    vec(3) = coord(i, 3) - coord(j, 3)
                    dist = norm(vec) 
                    call modify_vol(dist, delta, space, coeff_mod)
                    vol(i, ind) = vol_init * coeff_mod
                    do ind2 = 1, numfam(j)
                        if (nodefam(j, ind2) .eq. i) then
                            vol(j, ind2) = vol(i, ind)
                            exit
                        end if
                    end do  
                end if    
                fam_vol_i = fam_vol_i + vol(i, ind)
            end do
            
            ind = numfam(i) + 1
            vol(i, ind) = vol_init
            fam_vol_i = fam_vol_i + vol(i, ind)
            
            vol_h(i) = fam_vol_i
        end do
    end subroutine calc_vols
    
end module
    