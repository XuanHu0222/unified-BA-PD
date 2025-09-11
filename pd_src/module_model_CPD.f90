module model_CPD
    use const
    use math
    use dat
    use omp_lib
    use constitutive_law
    implicit none
    
    save

    real(8), allocatable :: prop(:, :)
    real(8), allocatable :: wfcn_val(:, :), Kinv(:, :), gradF(:, :), gradFold(:, :), PK1(:, :), isv(:, :), smises(:)
    integer, allocatable :: mat_type(:)
    real(8) :: unit(3, 3)
    
    contains
    
    subroutine init_EL(n_mat, prop_len, w_in)
    
        implicit none
        
        integer, intent(in) :: n_mat, prop_len, w_in

        allocate(prop(n_mat, prop_len)); prop = 0.0d0
        allocate(mat_type(totnode)); mat_type = 1
        allocate(wfcn_val(totnode, maxfam)); wfcn_val = 0.0d0;
        allocate(Kinv(totnode, 6)); Kinv = 0.0d0;
        allocate(gradF(totnode, 9)); gradF = 0.0d0; gradF(:, 1:3) = 1.0d0;
        allocate(gradFold(totnode, 9)); gradFold = 0.0d0; gradFold(:, 1:3) = 1.0d0;
        allocate(PK1(totnode, 9)); PK1 = 0.0d0;
        allocate(isv(totnode, 4)); isv = 0.0d0;
        allocate(smises(totnode)); smises = 0.0d0;

        unit = 0.0d0; unit(1, 1) = 1.0d0; unit(2, 2) = 1.0d0; unit(3, 3) = 1.0d0

        call calc_wfcn(w_in)
        call calc_Kinv()
        
    end subroutine init_EL

    subroutine set_prop(ind, prop_i)

        implicit none

        integer, intent(in) :: ind
        real(8), intent(in) :: prop_i(:)

        prop(ind, :) = prop_i(:)
    end subroutine set_prop

    subroutine calc_wfcn(w_type)

        implicit none
        
        integer, intent(in) :: w_type
        integer :: i, j, ind
        real(8) :: vec(3), dist, x0, denom, w_tmp(maxfam)
        
        wfcn_val = 0.0d0
        !$omp parallel do private(denom, w_tmp, ind, j, vec, dist, x0)
        do i = 1, totnode
            !---------------------------------------------
            !    influence function is not normalized
            !---------------------------------------------
            !denom = 0.0d0
            w_tmp = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                vec(1) = coord(i, 1) - coord(j, 1)
                vec(2) = coord(i, 2) - coord(j, 2)
                vec(3) = coord(i, 3) - coord(j, 3)
                dist = norm(vec)
                x0 = dist / delta
                select case(w_type)
                case(1)
                    w_tmp(ind) = 1.0d0
                case(2)
                    w_tmp(ind) = exp(-(3.0d0*x0)**2)
                case(3)
                    !w_tmp(ind) = delta / (dist + 1.0e-4*space)
                    w_tmp(ind) = delta / dist
                end select
                !denom = denom + w_tmp(ind) * vol(i, ind)
            end do            
            !do ind = 1, numfam(i) + 1
            !    w_tmp(ind) = w_tmp(ind) / denom
            !end do
            !$omp critical
            wfcn_val(i, :) = w_tmp(:)
            !$omp end critical
        end do
        !$omp end parallel do
    end subroutine calc_wfcn

    subroutine calc_Kinv()

        implicit none
        
        integer i, ind, j, ii, jj, idx
        real*8 dist, dir(3), xi_ij(3), k_tmp(3, 3), kinv_tmp(3, 3)
        
        kinv = 0.0d0;
        !$omp parallel do private(k_tmp, ind, j, xi_ij)
        do i = 1, totnode
            k_tmp = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                xi_ij(1) = coord(j, 1) - coord(i, 1)
                xi_ij(2) = coord(j, 2) - coord(i, 2)
                xi_ij(3) = coord(j, 3) - coord(i, 3)
                k_tmp = k_tmp + wfcn_val(i, ind) * tensor_product(xi_ij, xi_ij) * vol(i, ind)
            end do
            if (ndim .eq. 2) then
                call invert(k_tmp, 2, 3)
            else
                call invert(k_tmp, 3, 3)
            end if
            !$omp critical
            Kinv(i, :) = voigt2vec(k_tmp, 6)
            !$omp end critical
        end do
        !$omp end parallel do
    end subroutine calc_Kinv

    subroutine run_EL()

        implicit none

        call calc_gradF()
        call calc_PK1()
        call calc_pForce()
        gradFold(:, :) = gradF(:, :)
        
    end subroutine run_EL

    subroutine calc_gradF()

        implicit none
        
        integer i, ind, j, ii, jj, idx
        real*8 eta(3), xi(3), zeta(3)
        real*8 Nmat(3, 3), Kmat(3, 3), Fmat(3, 3)
        
        !$omp parallel do private(Nmat, ind, j, eta, xi, zeta, Kmat, Fmat)
        do i = 1, totnode
            Nmat = 0.0d0
            do ind = 1, numfam(i)
                j = nodefam(i, ind)
                eta(1) = disp(j, 1) - disp(i, 1)
                eta(2) = disp(j, 2) - disp(i, 2)
                eta(3) = disp(j, 3) - disp(i, 3)
                xi(1) = coord(j, 1) - coord(i, 1)
                xi(2) = coord(j, 2) - coord(i, 2)
                xi(3) = coord(j, 3) - coord(i, 3)
                zeta = xi + eta
                if (bond_dmg(i, ind) .lt. 0.99d0) then
                    Nmat = Nmat + wfcn_val(i, ind) * tensor_product(zeta, xi) * vol(i, ind)
                else
                    Nmat = Nmat + wfcn_val(i, ind) * tensor_product(xi, xi) * vol(i, ind)
                end if
            end do            
            Kmat = 0.0d0
            Kmat = voigt2mat(Kinv(i, :))           
            Fmat = matrixmul(Nmat, Kmat)
            if (ndim .eq. 2) Fmat(3, 3) = 1.0d0
            !$omp critical
            gradF(i, :) = voigt2vec(Fmat, 9)
            !$omp end critical
        end do
        !$omp end parallel do
    end subroutine calc_gradF
    
    subroutine calc_PK1()
        ! This subroutine calculates the first Piola-Kirchhoff stress tensor
        ! However, it is simplifed to be the Cauchy stress tensor since deformation is small
        implicit none

        integer :: i
        real(8) :: Fmat0(3, 3), Fmat1(3, 3), dEmat(3, 3), E1mat(3, 3)
        real(8) :: isv0(4), S0mat(3, 3), S1mat(3, 3), smises1, isv1(4)

        !$omp parallel do private(Fmat0, Fmat1, dEmat, E1mat, S0mat, S1mat, smises1, isv1)
        do i = 1, totnode
            Fmat0 = voigt2mat(gradFold(i, :))
            Fmat1 = voigt2mat(gradF(i, :))
            dEmat = 0.5d0 * (Fmat1 - Fmat0 + transpose(Fmat1 - Fmat0))
            S0mat = voigt2mat(PK1(i, :))
            dEmat = 0.5d0 * (Fmat1 - Fmat0 + transpose(Fmat1 - Fmat0))
            E1mat = 0.5d0 * (Fmat1 + transpose(Fmat1)) - unit
            S0mat = voigt2mat(PK1(i, :))
            isv0 = isv(i, :)
            call EL_model(prop(mat_type(i), :), dEmat, S0mat, isv0, E1mat, S1mat, smises1, isv1)
            !$omp critical
            PK1(i, :) = voigt2vec(S1mat, 9)
            isv(i, :) = isv1
            smises(i) = smises1
            !$omp end critical
        end do
        !$omp end parallel do

    end subroutine calc_PK1

    subroutine calc_pForce()

        implicit none

        integer :: i, ind, j, ii, jj, idx
        real(8) :: xi(3), T_i(3), Kmat(3, 3), Pmat(3, 3), PKinv(3, 3)

        pforce(:, :) = 0.0d0
        !$omp parallel do private(ind, j, xi, Kmat, Pmat, PKinv, T_i)
        do i = 1, totnode
            do ind = 1, numfam(i)
                if (bond_dmg(i, ind) .lt. 0.99d0) then
                    j = nodefam(i, ind)
                    xi(:) = coord(j, :) - coord(i, :)
                    Kmat = voigt2mat(Kinv(i, :))
                    Pmat = voigt2mat(PK1(i, :))
                    PKinv = matrixmul(Pmat, Kmat)
                    ! calculate T_i first
                    ! T_i<xi_ij> = w(xi_ij) * P<i> * K^{-1}<i> * xi_ij
                    T_i(:) = 0.0d0
                    do ii = 1, 3
                        do jj = 1, 3
                            T_i(ii) = T_i(ii) + wfcn_val(i, ind) * PKinv(ii, jj) * xi(jj)
                        end do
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
                end if
            end do
        end do
        !$omp end parallel do        
    end subroutine calc_pForce

    subroutine output_EL()

        implicit none

        call output_strain()
        call output_stress()
    end subroutine output_EL


    subroutine output_strain()
        ! This subroutine calculates the infinitesimal strain tensor
        implicit none

        integer :: i
        real(8) :: Fmat(3, 3), Gmat(3, 3), Emat(3, 3)

        do i = 1, totnode
            Fmat = voigt2mat(gradF(i, :))
            Gmat = Fmat; 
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

        stress(1: totnode, :) = PK1(1: totnode, 1: 6)
    end subroutine output_stress
    
    !  subroutine calc_stable_time(time_interval)
        
    !      implicit none
        
    !      real*8 time_interval, C_ip
         
    !      C_ip = bc / space
    !      time_interval = sqrt(2.0d0*dens / (max_vol_h*C_ip))
    !  end subroutine calc_stable_time
     
    ! subroutine calc_bond_dmg()

    !     implicit none 
    !     integer :: i, ind, j
    !     real(8) :: xi(3), eta(3), zeta(3)

    !     do i = 1, totnode
    !         do ind = 1, numfam(i)
    !             j = nodefam(i, ind)
                
    !             xi(1) = coord(j, 1) - coord(i, 1)
    !             xi(2) = coord(j, 2) - coord(i, 2)
    !             xi(3) = coord(j, 3) - coord(i, 3)
    !             eta(1) = disp(j, 1) - disp(i, 1)
    !             eta(2) = disp(j, 2) - disp(i, 2)
    !             eta(3) = disp(j, 3) - disp(i, 3)
    !             zeta = xi + eta
    !             if ((norm(zeta)-norm(xi))/norm(xi) .gt. s0) then
    !                 bond_dmg(i, ind) = 1.0d0
    !             end if
    !         end do
    !     end do
    ! end subroutine calc_bond_dmg

end module model_CPD
    