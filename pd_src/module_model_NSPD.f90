module model_NSPD
    ! =====================================================
    ! NON-SPHERICAL-INFLUENCE-FUNCTION-BASED ELASTICITY MODEL
    ! =====================================================
    use const
    use math
    use dat
    use constitutive_law
    use omp_lib
    implicit none
    
    save
    real(8) :: unit(3, 3), n1_val, n2_val
    integer :: totbond
    real(8), allocatable :: prop(:, :)
    real(8), allocatable :: isv_BA(:, :), gradF_BA(:, :), gradFold_BA(:, :), PK1_BA(:, :), smises_BA(:), Kinv_BA(:, :)
    real(8), allocatable :: BA1_set(:), BA9_set(:, :)
    integer, allocatable :: bond_map(:, :), mat_type(:)
    
    contains
    
    subroutine init_EL(n_mat, prop_len, n1_in, n2_in)
    
        implicit none
    
        integer, intent(in) :: n_mat, prop_len
        real(8), intent(in) :: n1_in, n2_in
        integer :: i, ind, j, ind2, idx
        
        unit = 0.0d0
        unit(1, 1) = 1.0d0; unit(2, 2) = 1.0d0; unit(3, 3) = 1.0d0;

        n1_val = n1_in; n2_val = n2_in;
        ! initialize material arrays
        allocate(prop(n_mat, prop_len)); prop = 0.0d0
        totbond = sum(numfam(1:totnode))
        allocate(mat_type(totnode)); mat_type = 1
        allocate(bond_map(totnode, maxfam)); bond_map = 0
        ! we create the bond_map in order to save some space
        idx = 0
        do i = 1, totnode
            do ind = 1, numfam(i)
                idx = idx + 1
                bond_map(i, ind) = idx
            end do
        end do

        allocate(isv_BA(totbond, 4));    
        isv_BA(:, :) = 0.0d0
        allocate(gradF_BA(totbond, 9));  
        gradF_BA(:, :) = 0.0d0; gradF_BA(:, 1:3) = 1.0d0
        allocate(gradFold_BA(totbond, 9)); 
        gradFold_BA(:, :) = 0.0d0; gradFold_BA(:, 1:3) = 1.0d0
        allocate(PK1_BA(totbond, 9));    
        PK1_BA(:, :) = 0.0d0
        allocate(smises_BA(totbond));    
        smises_BA(:) = 0.0d0
        allocate(BA1_set(maxfam));
        BA1_set(:) = 0.0d0
        allocate(BA9_set(maxfam, 9));
        BA9_set(:, :) = 0.0d0
        allocate(Kinv_BA(totbond, 6));
        call calc_Kinv_BA()
    end subroutine init_EL

    subroutine set_prop(ind, prop_i)

        implicit none

        integer, intent(in) :: ind
        real(8), intent(in) :: prop_i(:)

        prop(ind, :) = prop_i(:)
    end subroutine set_prop

    subroutine calc_wfcn_BA(i, j, w_val)

        implicit none
        
        integer, intent(in) :: i, j
        real(8), intent(inout) :: w_val(:)
        integer :: ind, k
        real(8) :: xi(3), xi0(3), dist_val, cos_val, deno
        
        xi0(:) = coord(j, :) - coord(i, :)
        !---------------------------------------------
        !    influence function is not normalized
        !---------------------------------------------
        !deno = 0.0d0
        w_val = 0.0d0
        do ind = 1, numfam(i)
            k = nodefam(i, ind)
            xi(:) = coord(k, :) - coord(i, :)
            ! ==============================================================
            ! ! weight function is a function of distance and angle
            ! ! this non-symmetric function is worse than the gaussian function, especially in dynamic case
            ! dist_val = dabs(norm(xi) - norm(xi0)) / delta
            ! cos_val = dot_product(xi, xi0) / (norm(xi)*norm(xi0))
            ! cos_val = min(max(cos_val, -1.0), 1.0)
            ! w_val(ind) = exp(-n1_val*dist_val) * (0.5d0+0.5d0*cos_val)**n2_val
            ! ==============================================================
            ! weight function is a function of radius distance only
            dist_val = (norm(xi - xi0) / delta)**2
            w_val(ind) = exp(-n1_val*dist_val)
            ! ==============================================================
            !deno = deno + w_val(ind) * vol(i, ind)
        end do
        !w_val = w_val / deno
    end subroutine calc_wfcn_BA

    subroutine calc_Kinv_BA()
    
        implicit none

        integer :: i, ind, j, ind2, k, idx
        real(8) :: Kmat(3, 3), xi(3)
        
        !$omp parallel do private(BA9_set, ind, j, Kmat, BA1_set, ind2, k, xi, idx)
        do i = 1, totnode
            BA9_set(:, :) = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                xi(:) = coord(j, :) - coord(i, :)
                Kmat = tensor_product(xi, xi)
                BA9_set(ind, :) = voigt2vec(Kmat, 9)
            end do
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                Kmat(:, :) = 0.0d0
                BA1_set(:) = 0.0d0
                call calc_wfcn_BA(i, j, BA1_set)
                do ind2 = 1, numfam(i)
                    k = nodefam(i, ind2)
                    xi(:) = coord(k, :) - coord(i, :)
                    Kmat = Kmat + BA1_set(ind2) * voigt2mat(BA9_set(ind2, :)) * vol(i, ind2)
                end do
                if (ndim .eq. 2) Kmat(3, 3) = 1.0d0
                Kmat = inverse(Kmat)
                idx = bond_map(i, ind)
                !$omp critical
                Kinv_BA(idx, :) = voigt2vec(Kmat, 6)
                !$omp end critical
            end do
        end do
        !$omp end parallel do
    end subroutine calc_Kinv_BA

    subroutine calc_gradF_BA()

        implicit none

        integer :: i, ind, j, idx, ind2, k
        real(8) :: Lmat(3, 3), Kmat(3, 3), Fmat(3, 3), xi(3), eta(3), zeta(3)

        !$omp parallel do private(BA9_set, ind, j, idx, Lmat, Kmat, Fmat, BA1_set, ind2, k, xi, eta, zeta)
        do i = 1, totnode
            BA9_set(:, :) = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                xi(:) = coord(j, :) - coord(i, :)
                eta(:) = disp(j, :) - disp(i, :)
                zeta = xi + eta
                Lmat = tensor_product(zeta, xi)
                BA9_set(ind, :) = voigt2vec(Lmat, 9)
            end do
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                idx = bond_map(i, ind)
                Lmat(:, :) = 0.0d0
                Kmat = voigt2mat(Kinv_BA(idx, :))
                Fmat(:, :) = 0.0d0
                BA1_set(:) = 0.0d0
                call calc_wfcn_BA(i, j, BA1_set)
                do ind2 = 1, numfam(i)
                    Lmat = Lmat + BA1_set(ind2) * voigt2mat(BA9_set(ind2, :)) * vol(i, ind2)
                end do
                Fmat = matrixmul(Lmat, Kmat)
                if (ndim .eq. 2) Fmat(3, 3) = 1.0d0
                !$omp critical
                gradF_BA(idx, :) = voigt2vec(Fmat, 9)
                !$omp end critical
            end do
        end do
        !$omp end parallel do
    end subroutine calc_gradF_BA

    subroutine calc_PK1_BA()
        ! This subroutine calculates the first Piola-Kirchhoff stress tensor
        ! However, it is simplifed to be the Cauchy stress tensor since deformation is small
        implicit none

        integer :: i, ind, j, idx, ind2, k
        real(8) :: Fmat0(3, 3), Fmat1(3, 3), dEmat(3, 3), S0mat(3, 3), E1mat(3, 3)
        real(8) :: isv0(4), S1mat(3, 3), isv1(4), smises1

        !$omp parallel do private(ind, j, idx, Fmat0, Fmat1, dEmat, E1mat, S0mat, isv0, S1mat, isv1, smises1)
        do i = 1, totnode
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                idx = bond_map(i, ind)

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

        integer :: i, ind, j, ind2, k, idx, ii
        real(8) :: T_i(3), T_j(3), Pmat(3, 3), Kmat(3, 3), PKmat(3, 3)

        pforce(:, :) = 0.0d0
        !$omp parallel do private(BA1_set, BA9_set, ind, j, T_i, ind2, k, idx, Pmat, Kmat, PKmat, T_j, ii) 
        do i = 1, totnode
            BA9_set(:, :) = 0.0d0
            do ind = 1, numfam(i)
                idx = bond_map(i, ind)
                Pmat = voigt2mat(PK1_BA(idx, :))
                Kmat = voigt2mat(Kinv_BA(idx, :))
                PKmat = matrixmul(Pmat, Kmat)
                BA9_set(ind, :) = voigt2vec(PKmat, 9)
            end do
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                T_i(:) = 0.0d0
                BA1_set(:) = 0.0d0
                PKmat(:, :) = 0.0d0
                if (isv_BA(bond_map(i, ind), 1) .gt. 0.9d0) then
                    PKmat(:, :) = 0.0d0
                else
                    call calc_wfcn_BA(i, j, BA1_set)
                    do ind2 = 1, numfam(i)
                        Kmat = voigt2mat(BA9_set(ind2, :))
                        PKmat(:, :) = PKmat(:, :) + 1.0d0/vol_h(i) * BA1_set(ind2) * Kmat(:, :) * vol(i, ind2)
                    end do
                end if
                T_i = 0.0d0
                do ii = 1, 3
                    T_i(ii) = PKmat(ii, 1) * (coord(j, 1) - coord(i, 1)) + &
                              PKmat(ii, 2) * (coord(j, 2) - coord(i, 2)) + &
                              PKmat(ii, 3) * (coord(j, 3) - coord(i, 3))
                end do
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
                Fmat = Fmat + voigt2mat(gradF_BA(bond_map(i, ind), :))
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
                Smat = Smat + voigt2mat(PK1_BA(bond_map(i, ind), :))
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
                isv = isv + isv_BA(bond_map(i, ind), :)
                smises = smises + smises_BA(bond_map(i, ind))
            end do
            isv(:) = isv(:) / dble(numfam(i))
            smises = smises / dble(numfam(i))
            misc(i, 1:3) = isv(:)
            misc(i, 4) = smises
        end do
    end subroutine output_miscell
end module model_NSPD
    