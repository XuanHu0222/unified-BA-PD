module model_BCPD
    ! =====================================================
    ! BOND-CORRECTION-BASED ELASTICITY MODEL
    ! =====================================================
    use const
    use math
    use dat
    use omp_lib
    use constitutive_law
    implicit none

    save
    integer :: totbond, w_type
    real(8) :: unit(3, 3)
    real(8), allocatable :: prop(:, :)
    real(8), allocatable :: isv_BA(:, :), gradF_BA(:, :), gradFold_BA(:, :)
    real(8), allocatable :: PK1_BA(:, :), smises_BA(:), wfcn_val(:, :), Kinv(:, :)
    integer, allocatable :: bond_map(:, :), mat_type(:)

    contains

    subroutine init_EL(n_mat, prop_len, w_in)

        implicit none
        ! prop(1): emod_el
        ! prop(2): prat_el
        ! prop(3): s0
        ! prop(4): N/A
        ! isv(1): dmg
        ! isv(2): N/A
        ! isv(3): N/A
        ! isv(4): N/A

        integer, intent(in) :: n_mat, prop_len, w_in
        integer :: i, ind, j, ind2, idx

        unit = 0.0d0
        unit(1, 1) = 1.0d0; unit(2, 2) = 1.0d0; unit(3, 3) = 1.0d0

        w_type = w_in
        ! initialize material arrays
        allocate(prop(n_mat, prop_len)); prop = 0.0d0
        totbond = sum(numfam(1: totnode))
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
        isv_BA = 0.0d0
        allocate(gradF_BA(totbond, 9));
        gradF_BA = 0.0d0; gradF_BA(:, 1:3) = 1.0d0
        allocate(gradFold_BA(totbond, 9));
        gradFold_BA = 0.0d0; gradFold_BA(:, 1:3) = 1.0d0
        allocate(PK1_BA(totbond, 9));
        PK1_BA = 0.0d0
        allocate(smises_BA(totbond));
        smises_BA = 0.0d0
        allocate(wfcn_val(totnode, maxfam));
        wfcn_val = 0.0d0
        allocate(Kinv(totnode, 6));
        Kinv = 0.0d0

        call calc_wfcn()
        call calc_Kinv()

    end subroutine init_EL

    subroutine set_prop(ind, prop_i)

        implicit none

        integer, intent(in) :: ind
        real(8), intent(in) :: prop_i(:)

        prop(ind, :) = prop_i(:)
    end subroutine set_prop

    subroutine calc_wfcn()

        implicit none

        integer :: i, j, ind
        real(8) :: xi(3), dist, x0, denom
        real(8), allocatable :: w_tmp(:)

        wfcn_val(:, :) = 0.0d0
        allocate(w_tmp(maxfam)); w_tmp = 0.0d0
        !$omp parallel do private(denom, w_tmp, ind, j, xi, dist, x0)
        do i = 1, totnode
            !---------------------------------------------
            !    influence function is not normalized
            !---------------------------------------------
            denom = 0.0d0
            w_tmp(:) = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                xi = coord(j, :) - coord(i, :)
                dist = norm(xi)
                x0 = dist / delta
                select case(w_type)
                case(1)
                    ! uniform influence function
                    w_tmp(ind) = 1.0d0
                case(2)
                    ! gaussian influence function
                    w_tmp(ind) = exp(-(3.0d0*x0)**2)
                case(3)
                    ! influence function used by Silling
                    ! =======================================================
                    ! NOTE: delta/xi is even worse than the constant value, espeically in dynamic case
                    ! =======================================================
                    !w_tmp(ind) = delta / (dist + 1.0e-4*space)
                    w_tmp(ind) = delta / dist
                end select
                denom = denom + w_tmp(ind) * vol(i, ind)
            end do
            do ind = 1, numfam(i)
                w_tmp(ind) = w_tmp(ind) / denom
            end do
            !$omp critical
            wfcn_val(i, :) = w_tmp(:)
            !$omp end critical
        end do
        !$omp end parallel do
    end subroutine calc_wfcn

    subroutine calc_Kinv()

        implicit none

        integer :: i, ind, j, ii, jj, idx
        real(8) :: xi(3), Kmat(3, 3)
        real(8), allocatable :: w_val(:)

        allocate(w_val(maxfam)); w_val = 0.0d0

        !$omp parallel do private(Kmat, ind, j, xi)
        do i = 1, totnode
            Kmat(:, :) = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                xi(:) = coord(j, :) - coord(i, :)
                Kmat = Kmat + wfcn_val(i, ind) * tensor_product(xi, xi) * vol(i, ind)
            end do
            if (ndim .eq. 2) Kmat(3, 3) = 1.0d0
            Kmat = inverse(Kmat)
            !$omp critical
            Kinv(i, :) = voigt2vec(Kmat, 6)
            !$omp end critical
        end do
        !$omp end parallel do
    end subroutine calc_Kinv

    subroutine calc_gradF_BA()

        implicit none

        integer i, ind, j, idx
        real*8 eta(3), xi(3), zeta(3)
        real*8 Nmat(3, 3), Kmat(3, 3), Fmat(3, 3)

        !$omp parallel do private(Nmat, ind, j, eta, xi, zeta, Kmat, Fmat, idx)
        do i = 1, totnode
            Nmat = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                eta(:) = disp(j, :) - disp(i, :)
                xi(:) = coord(j, :) - coord(i, :)
                zeta = xi + eta
                Nmat = Nmat + wfcn_val(i, ind) * tensor_product(zeta, xi) * vol(i, ind)
            end do
            Kmat = voigt2mat(Kinv(i, :))
            Fmat = matrixmul(Nmat, Kmat)
            if (ndim .eq. 2) Fmat(3, 3) = 1.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                idx = bond_map(i, ind)
                eta(:) = disp(j, :) - disp(i, :)
                xi(:) = coord(j, :) - coord(i, :)
                zeta = xi + eta
                ! I use Nmat and Kmat here simply for temporary storage
                Nmat = unit - tensor_product(xi, xi) / norm(xi)**2
                Kmat = tensor_product(zeta, xi) / norm(xi)**2
                ! Fmat <- Fmat * (I - xi\otimes xi / |xi|^2) + zeta\otimes xi / |xi|^2
                Nmat = matrixmul(Fmat, Nmat) + Kmat
                !$omp critical
                gradF_BA(idx, :) = voigt2vec(Nmat, 9)
                !$omp end critical
            end do
        end do
        !$omp end parallel do
    end subroutine calc_gradF_BA

    subroutine calc_PK1_BA()
        ! This subroutine calculates the first Piola-Kirchhoff stress tensor
        ! However, it is simplifed to be the Cauchy stress tensor since deformation is small
        implicit none

        integer :: i, ind, idx
        real(8) :: Fmat0(3, 3), Fmat1(3, 3), dEmat(3, 3), E1mat(3, 3)
        real(8) :: S0mat(3, 3), isv0(4), S1mat(3, 3), smises1, isv1(4)

        !$omp parallel do private(ind, idx, Fmat0, Fmat1, dEmat, E1mat) &
        !$omp private(S0mat, isv0, S1mat, smises1, isv1)
        do i = 1, totnode
            do ind = 1, numfam(i)
                idx = bond_map(i, ind)
                Fmat0 = voigt2mat(gradFold_BA(idx, :))
                Fmat1 = voigt2mat(gradF_BA(idx, :))
                dEmat = 0.5d0 * (Fmat1 - Fmat0 + transpose(Fmat1 - Fmat0))
                E1mat = 0.5d0 * (Fmat1 + transpose(Fmat1)) - unit
                S0mat = voigt2mat(PK1_BA(idx, :))
                isv0 = isv_BA(idx, :)
                call EL_model(prop(mat_type(i), :), dEmat, S0mat, isv0, E1mat, S1mat, smises1, isv1)
                !$omp critical
                PK1_BA(idx, :) = voigt2vec(S1mat, 9)
                isv_BA(idx, :) = isv1
                smises_BA(idx) = smises1
                !$omp end critical
            end do
        end do
        !$omp end parallel do

    end subroutine calc_PK1_BA

    subroutine calc_pForce_BA()

        implicit none

        integer :: i, ind, j, idx, ii, jj, ind2, k, idx2
        real(8) :: Kmat(3, 3), xi(3), Pmat(3, 3), T_j(3), Qmat(3, 3), xi2(3)

        pforce(:, :) = 0.0d0
        ! pforce_i = pforce_i + T_j * vol_j
        ! T_j = w_val(xi_j) * sum_k [weight * P_k * (I - xi_k\otimes xi_k / |xi_k|^2) * K^{-1} * vol_k] * xi_j +
        !       weight * P_j * xi_j / |xi_j|^2
        !$omp parallel do private(Kmat, ind, j, idx, xi, Pmat, T_j, ii, jj, Qmat) &
        !$omp private(ind2, k, idx2, xi2)
        do i = 1, totnode
            Kmat = voigt2mat(Kinv(i, :))
            Qmat(:, :) = 0.0d0
            do ind2 = 1, numfam(i)
                k = nodefam(i, ind2)
                idx2 = bond_map(i, ind2)
                xi2(:) = coord(k, :) - coord(i, :)
                Pmat = voigt2mat(PK1_BA(idx2, :))
                ! P A'
                Pmat = matrixmul(Pmat, unit - tensor_product(xi2, xi2) / norm(xi2)**2)
                Pmat = matrixmul(Pmat, Kmat)
                Pmat = (1.0d0/vol_h(i)) * Pmat * vol(i, ind2)
                Qmat = Qmat + Pmat
            end do

            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                idx = bond_map(i, ind)
                xi(:) = coord(j, :) - coord(i, :)
                Pmat(:, :) = 0.0d0
                Pmat = voigt2mat(PK1_BA(idx, :))
                Pmat = 1.0d0/vol_h(i)/(norm(xi)**2) * Pmat
                Pmat = wfcn_val(i, ind)*Qmat + Pmat

                T_j(:) = 0.0d0
                do ii = 1, 3
                    do jj = 1, 3
                        T_j(ii) = T_j(ii) + Pmat(ii, jj) * xi(jj)
                    end do
                end do

                !$omp critical
                ! ==============================================
                ! rho_i ddot(u_i) = sum(T_ij * V_j - T_ji * V_j) + b
                !                 = sum(T_ij * V_j) - sum(T_ji * V_j) + b
                ! T_ij = (PK^(-1))_(eff, ij) * xi_ij 
                pforce(i, :) = pforce(i, :) + correction(i, ind) * T_j(:) * vol(i, ind)
                ! ==============================================
                ! rho_j ddot(u_j) = sum(T_ji * V_i - T_ij * V_i) + b
                !                 = sum(T_ji * V_i) - sum(T_ij * V_i) + b
                pforce(j, :) = pforce(j, :) - correction(i, ind) * T_j(:) * vol(i, numfam(i)+1)
                !$omp end critical
            end do
        end do
        !$omp end parallel do
    end subroutine calc_pForce_BA

    subroutine output_strain()
        ! This subroutine calculates the infinitesimal strain tensor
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
        ! This subroutine calculates the stress tensor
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
        real(8) :: isv(4), smises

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
            !! 1: dmgt
            !misc(i, 1) = isv(2)
            !! 2: dmgc
            !misc(i, 2) = isv(3)
            !! 3: kappa
            !misc(i, 3) = isv(4)
            ! 4: mises stress
            misc(i, 4) = smises
            ! 6: damage
            misc(i, 6) = isv(1)
        end do
    end subroutine output_miscell

end module model_BCPD
