module model_HPPD
    ! =====================================================
    ! SUB-HORIZON-BASED ELASTICITY MODEL
    ! HORIZON-PARTITION
    ! =====================================================
    use const
    use math
    use dat
    use constitutive_law
    use omp_lib
    implicit none
    
    save
    real(8) :: unit(3, 3), npart
    integer :: totsub
    real(8), allocatable :: prop(:, :)
    real(8), allocatable :: isv_BA(:, :), gradF_BA(:, :), gradFold_BA(:, :), PK1_BA(:, :), smises_BA(:), Kinv_BA(:, :)
    real(8), allocatable :: BA1_set(:), BA9_set(:, :)
    integer, allocatable :: numsub(:), nodesub(:, :), sub_map(:, :), mat_type(:)
    
    contains
    
    subroutine init_EL(n_mat, prop_len, npart_in)
    
        implicit none
    
        integer, intent(in) :: n_mat, prop_len
        real(8), intent(in) :: npart_in
        integer :: i, ind, j, sub_i, idx
        
        unit = 0.0d0
        unit(1, 1) = 1.0d0; unit(2, 2) = 1.0d0; unit(3, 3) = 1.0d0;

        npart = npart_in
        ! initialize material arrays
        allocate(prop(n_mat, prop_len)); prop = 0.0d0
        allocate(mat_type(totnode)); mat_type = 1
        allocate(numsub(totnode)); numsub = 0
        allocate(nodesub(totnode, maxfam)); nodesub = 0
        allocate(sub_map(totnode, nint(npart))); sub_map = 0
        ! we create the nodesub in order to save some space
        idx = 0
        do i = 1, totnode
            call sub_partition(i, numsub(i), nodesub(i, :))
            do ind = 1, numsub(i)
                idx = idx + 1
                sub_map(i, ind) = idx
            end do
        end do
        totsub = sum(numsub(1:totnode))

        allocate(isv_BA(totsub, 4));    
        isv_BA(:, :) = 0.0d0
        allocate(gradF_BA(totsub, 9));  
        gradF_BA(:, :) = 0.0d0; gradF_BA(:, 1:3) = 1.0d0
        allocate(gradFold_BA(totsub, 9)); 
        gradFold_BA(:, :) = 0.0d0; gradFold_BA(:, 1:3) = 1.0d0
        allocate(PK1_BA(totsub, 9));    
        PK1_BA(:, :) = 0.0d0
        allocate(smises_BA(totsub));    
        smises_BA(:) = 0.0d0
        allocate(BA1_set(maxfam));
        BA1_set(:) = 0.0d0
        allocate(BA9_set(maxfam, 9));
        BA9_set(:, :) = 0.0d0
        allocate(Kinv_BA(totsub, 6));
        call calc_Kinv_BA()
    end subroutine init_EL

    subroutine sub_partition(i, nsub, map_i)

        implicit none

        integer, intent(in) :: i
        integer, intent(out) :: nsub, map_i(:)
        integer :: ind, j, k, sub_i, jj, flag
        integer, allocatable :: bond_count(:)
        real(8) :: xi(3), theta, phi,tmp

        if (ndim .eq. 2) then
            nsub = nint(npart)
            do while (.true.)
                map_i(:) = 0
                flag = 0
                allocate(bond_count(nsub)); bond_count = 0
                do ind = 1, numfam(i)
                    j = nodefam(i, ind)
                    xi(:) = coord(j, :) - coord(i, :)
                    theta = acos(xi(1) / norm(xi))
                    if (xi(2) < 0.0d0) theta = 2.0*pi-theta
                    map_i(ind) = ceiling(max(theta-1.0d-10, 1.0d-10) / (2.0d0*pi/nsub))
                    bond_count(map_i(ind)) = bond_count(map_i(ind)) + 1
                end do
                do sub_i = 1, nsub
                    if (bond_count(sub_i) .le. ceiling(delta/space)) then
                        flag = -1
                        exit
                    end if
                end do
                if (flag .eq. 0) exit
                nsub = nsub - 1
                deallocate(bond_count)
            end do
            deallocate(bond_count)
        elseif (ndim .eq. 3) then
            ! try to split the horizon into 8 sub-horizons,
            ! if the number of bonds in any sub-horizon is less than the threshold,
            ! then we reduce the number of sub-horizons by 1
            nsub = 8
            allocate(bond_count(nsub)); bond_count(:) = 0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                xi(:) = coord(j, :) - coord(i, :)
                theta = 0.0d0
                phi = 0.0d0
                if (dabs(xi(1)) .gt. 1.0e-4*space) then
                    theta = atan2(xi(2), xi(1))
                    theta = theta + pi
                else
                    call RANDOM_SEED()
                    call RANDOM_NUMBER(tmp)
                    if (xi(2) .lt. -1.0e-4*space) theta = 3.0d0/2.0d0*pi + 1.0e-6 * (tmp-0.5d0)
                    if (xi(2) .gt.  1.0e-4*space) theta = 1.0d0/2.0d0*pi + 1.0e-6 * (tmp-0.5d0)
                end if
                tmp = norm(xi(1:2))
                if (dabs(tmp) .gt. 1.0e-4*space) then
                    phi = atan2(xi(3), tmp)
                    phi = phi + pi/2.0d0
                else
                    if (xi(3) .lt. -1.0e-4*space) phi = 0.001d0 * pi
                    if (xi(3) .gt.  1.0e-4*space) phi = 0.999d0 * pi
                end if
                map_i(ind) = 2*(floor(theta / (pi/2.0d0))) + ceiling(phi / (pi/2.0d0))
                bond_count(map_i(ind)) = bond_count(map_i(ind)) + 1
            end do
            do sub_i = 1, 8
                if (bond_count(sub_i) .le. ceiling(real(maxfam)/16.0d0)) then
                    ! not sufficient bonds in this sub-horizon
                    nsub = 1
                    map_i(:) = 1
                end if
            end do
            deallocate(bond_count)
        end if
    end subroutine sub_partition

    subroutine set_prop(ind, prop_i)

        implicit none

        integer, intent(in) :: ind
        real(8), intent(in) :: prop_i(:)

        prop(ind, :) = prop_i(:)
    end subroutine set_prop

    subroutine calc_wfcn_BA(i, sub_i, w_val)

        implicit none
        
        integer, intent(in) :: i, sub_i
        real(8), intent(inout) :: w_val(:)
        integer :: ind, j
        real(8) :: deno, xi(3), dist_val
        
        w_val(:) = 0.0d0
        !---------------------------------------------
        !    influence function is not normalized
        !---------------------------------------------
        !deno = 0.0d0
        do ind = 1, numfam(i)
            j = nodefam(i, ind)
            xi(:) = coord(j, :) - coord(i, :)
            dist_val = norm(xi)
            !if (nodesub(i, ind) .eq. sub_i) w_val(ind) = 1.0d0
            ! =======================================================
            ! NOTE: delta/xi is even worse than the constant value, espeically in dynamic case
            ! =======================================================
            !if (nodesub(i, ind) .eq. sub_i) w_val(ind) = delta / (dist_val + 1.0e-4*space)
            if (nodesub(i, ind) .eq. sub_i) w_val(ind) = delta / dist_val
            !deno = deno + w_val(ind) * vol(i, ind)
        end do
        !w_val(:) = w_val(:) / deno
    end subroutine calc_wfcn_BA

    subroutine calc_Kinv_BA()
    
        implicit none

        integer :: i, ind, j, sub_i, k, idx
        real(8) :: Kmat(3, 3), xi(3)
        real(8), allocatable :: w_val(:)

        allocate(w_val(maxfam)); w_val = 0.0d0
        
        !$omp parallel do private(ind, j, Kmat, w_val, sub_i, k, xi, idx)
        do i = 1, totnode
            do sub_i = 1, numsub(i)
                idx = sub_map(i, sub_i)
                w_val(:) = 0.0d0
                call calc_wfcn_BA(i, sub_i, w_val)
                Kmat(:, :) = 0.0d0
                do ind = 1, numfam(i)
                    j = nodefam(i, ind)
                    xi(:) = coord(j, :) - coord(i, :)
                    Kmat = Kmat + w_val(ind) * tensor_product(xi, xi) * vol(i, ind)
                end do
                if (ndim .eq. 2) Kmat(3, 3) = 1.0d0
                Kmat = inverse(Kmat)
                !$omp critical
                Kinv_BA(idx, :) = voigt2vec(Kmat, 6)
                !$omp end critical
            end do
        end do
        !$omp end parallel do
        deallocate(w_val)
    end subroutine calc_Kinv_BA

    subroutine calc_gradF_BA()

        implicit none

        integer :: i, ind, j, idx, sub_i, k
        real(8) :: Lmat(3, 3), Kmat(3, 3), Fmat(3, 3), xi(3), eta(3), zeta(3)
        real(8), allocatable :: w_val(:)
        
        allocate(w_val(maxfam)); w_val = 0.0d0
        !$omp parallel do private(sub_i, idx, Lmat, Kmat, Fmat, w_val, ind, j, k, xi, eta, zeta)
        do i = 1, totnode
            do sub_i = 1, numsub(i)
                idx = sub_map(i, sub_i)
                Lmat(:, :) = 0.0d0
                Kmat = voigt2mat(Kinv_BA(idx, :))
                Fmat(:, :) = 0.0d0
                w_val(:) = 0.0d0
                call calc_wfcn_BA(i, sub_i, w_val)
                do ind = 1, numfam(i)
                    j = nodefam(i, ind)
                    xi(:) = coord(j, :) - coord(i, :)
                    eta(:) = disp(j, :) - disp(i, :)
                    zeta = xi + eta
                    Lmat = Lmat + w_val(ind) * tensor_product(zeta, xi) * vol(i, ind)
                end do
                Fmat = matrixmul(Lmat, Kmat)
                if (ndim .eq. 2) Fmat(3, 3) = 1.0d0
                !$omp critical
                gradF_BA(idx, :) = voigt2vec(Fmat, 9)
                !$omp end critical
            end do
        end do
        !$omp end parallel do
        deallocate(w_val)
    end subroutine calc_gradF_BA

    subroutine calc_PK1_BA()
        ! This subroutine calculates the first Piola-Kirchhoff stress tensor
        ! However, it is simplifed to be the Cauchy stress tensor since deformation is small
        implicit none

        integer :: i, ind, j, idx, sub_i, k
        real(8) :: Fmat0(3, 3), Fmat1(3, 3), dEmat(3, 3), S0mat(3, 3), E1mat(3, 3)
        real(8) :: isv0(4), S1mat(3, 3), isv1(4), smises1
        
        !$omp parallel do private(sub_i, idx, ind, j, Fmat0, Fmat1, dEmat, E1mat, S0mat, isv0, S1mat, isv1, smises1)
        do i = 1, totnode
            do sub_i = 1, numsub(i)
                idx = sub_map(i, sub_i)
                Fmat0 = voigt2mat(gradFold_BA(idx, :))
                Fmat1 = voigt2mat(gradF_BA(idx, :))
                dEmat = 0.5d0 * (Fmat1 - Fmat0 + transpose(Fmat1 - Fmat0))
                E1mat = 0.5d0 * (Fmat1 + transpose(Fmat1)) - unit
                S0mat = voigt2mat(PK1_BA(idx, :))
                isv0(:) = isv_BA(idx, :)
                call EL_model(prop(mat_type(i), :), dEmat, S0mat, isv0, E1mat, S1mat, smises1, isv1)
                !$omp critical
                PK1_BA(idx, :) = voigt2vec(S1mat, 9)
                isv_BA(idx, :) = isv1(:)
                smises_BA(idx) = smises1
                !$omp end critical
            end do
        end do
        !$omp end parallel do
    end subroutine calc_PK1_BA

    subroutine calc_pForce_BA()

        implicit none

        integer :: i, ind, j, sub_i, k, idx, ind2, ii
        real(8) :: T_i(3), T_j(3), Pmat(3, 3), Kmat(3, 3), PKmat(3, 3), wsub
        real(8), allocatable :: w_val(:)
        
        allocate(w_val(maxfam)); w_val = 0.0d0
        pforce(:, :) = 0.0d0
        !$omp parallel do private(ind, j, T_i, sub_i, idx, Pmat, Kmat, PKmat, T_j, ii, wsub, w_val, ind2) 
        do i = 1, totnode
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                T_i(:) = 0.0d0
                sub_i = nodesub(i, ind)
                idx = sub_map(i, sub_i)
                Pmat = voigt2mat(PK1_BA(idx, :))
                Kmat = voigt2mat(Kinv_BA(idx, :))
                PKmat = matrixmul(Pmat, Kmat)
                T_j = 0.0d0
                do ii = 1, 3
                    T_j(ii) = PKmat(ii, 1) * (coord(j, 1) - coord(i, 1)) + &
                              PKmat(ii, 2) * (coord(j, 2) - coord(i, 2)) + &
                              PKmat(ii, 3) * (coord(j, 3) - coord(i, 3))
                end do
                wsub = 0.0d0
                call calc_wfcn_BA(i, sub_i, w_val)
                do ind2 = 1, numfam(i)
                    wsub = wsub + 1.0d0 / vol_h(i) * w_val(ind2) * vol(i, ind)
                end do
                T_i(:) = T_i(:) + wsub * T_j(:)
                !$omp critical
                ! ==============================================
                ! rho_i ddot(u_i) = sum(T_ij * V_j - T_ji * V_j) + b
                !                 = sum(T_ij * V_j) - sum(T_ji * V_j) + b
                ! T_ij = (PK^(-1))_(eff, ij) * xi_ij 
                pforce(i, :) = pforce(i, :) + correction(i, ind) * T_i(:) * vol(i, ind)
                ! ==============================================
                ! rho_j ddot(u_j) = sum(T_ji * V_i - T_ij * V_i) + b
                !                 = sum(T_ji * V_i) - sum(T_ij * V_i) + b
                pforce(j, :) = pforce(j, :) - correction(i, ind) * T_i(:) * vol(i, numfam(i)+1)
                !$omp end critical
            end do
        end do
        !$omp end parallel do
        
    end subroutine calc_pForce_BA

    subroutine output_strain()
        ! This subroutine calculates the infinitesimal strain tensor
        ! The strain tensor is calculated using the average-sense
        implicit none

        integer :: i, ind, j
        real(8) :: Fmat(3, 3), Gmat(3, 3), Emat(3, 3)

        do i = 1, totnode
            Fmat(:, :) = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                Fmat = Fmat + voigt2mat(gradF_BA(nodesub(i, ind), :))
            end do
            Fmat(:, :) = Fmat(:, :) / dble(numfam(i))
            Gmat(:, :) = Fmat(:, :)
            Gmat(1, 1) = Gmat(1, 1) - 1.0d0
            Gmat(2, 2) = Gmat(2, 2) - 1.0d0
            Gmat(3, 3) = Gmat(3, 3) - 1.0d0
            Emat = 0.5d0 * (Gmat + transpose(Gmat))
            strain(i, :) = voigt2vec(Emat, 6)
        end do
    end subroutine output_strain

    subroutine output_stress()
        ! This subroutine calculates the infinitesimal cauchy tensor
        ! The stress tensor is calculated using the average-sense
        implicit none

        integer :: i, ind, j
        real(8) :: Smat(3, 3)

        do i = 1, totnode
            Smat(:, :) = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                Smat = Smat + voigt2mat(PK1_BA(nodesub(i, ind), :))
            end do
            Smat(:, :) = Smat(:, :) / dble(numfam(i))
            stress(i, :) = voigt2vec(Smat, 6)
        end do
    end subroutine output_stress

    subroutine output_miscell()

        implicit none

        integer :: i, ind, j
        real(8) :: isv(3), smises

        do i = 1, totnode
            isv(:) = 0.0d0
            smises = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                isv = isv + isv_BA(nodesub(i, ind), :)
                smises = smises + smises_BA(nodesub(i, ind))
            end do
            isv(:) = isv(:) / dble(numfam(i))
            smises = smises / dble(numfam(i))
            misc(i, 1:3) = isv(:)
            misc(i, 4) = smises
        end do
    end subroutine output_miscell
end module model_HPPD
    