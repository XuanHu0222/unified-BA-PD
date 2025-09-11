module constitutive_law
    use const
    use math
    use dat
    implicit none
    
    contains

    subroutine EL_model(prop_in, dEmat, S0mat, isv0, E1mat, S1mat, smises1, isv1)

        implicit none

        real(8), intent(in) :: prop_in(:), dEmat(3, 3), S0mat(3, 3), isv0(4), E1mat(3, 3)
        real(8), intent(out) :: S1mat(3, 3), smises1, isv1(4)

        integer :: i, j
        real(8) :: emod_el, prat_el, s0_el, dmg0, Eeigm(3, 3), Xmat(3, 3), dmg1
        real(8) :: tmp, ddsdde(6, 6), dEvec(6), dSvec(6), dSmat(3, 3)


        emod_el = prop_in(1)
        prat_el = prop_in(2)
        s0_el = prop_in(3)

        dmg0 = isv0(1)
        dmg1 = 0.0d0
        !! ====================================== 
        !! damage is disabled in this subroutine
        !! ======================================
        ! check if the first principle strain exceeds the critical value
        !dmg1 = 0.0d0
        !Eeigm = E1mat
        !call Jacobi(Eeigm, Xmat, 1.0d-20, ndim)
        !if (max(Eeigm(1, 1), max(Eeigm(2, 2), Eeigm(3, 3))) .gt. s0_el) then
        !    dmg1 = 1.0d0
        !end if
        ! initialize the output quantities
        S1mat(:, :) = 0.0d0
        smises1 = 0.0d0
        isv1(:) = 0.0d0
        if ((dmg0 .gt. 0.99d0) .or. (dmg1 .gt. 0.99d0)) then
            S1mat(:, :) = 0.0d0
            smises1 = 0.0d0
            isv1(1) = dmg1
        else
            ddsdde(:, :) = 0.0d0
            if ((ndim .eq. 2) .and. (plane_type .eq. 's')) then
                !! www.efunda.com/formulae/solid_mechanics/mat_mechanics/hooke_plane_stress.cfm
                tmp = emod_el / (1.0d0 - prat_el**2)
                ddsdde(1, 1) = tmp
                ddsdde(2, 2) = ddsdde(1, 1)
                ddsdde(1, 2) = prat_el * tmp
                ddsdde(2, 1) = ddsdde(1, 2)
                ddsdde(6, 6) = (1.0d0 - prat_el) * tmp
            else
                !! www.efunda.com/formulae/solid_mechanics/mat_mechanics/hooke_plane_strain.cfm
                tmp = emod_el / (1.0d0+prat_el) / (1.0d0-2.0d0*prat_el)
                ddsdde(1, 1) = (1.0d0-prat_el) * tmp
                ddsdde(2, 2) = ddsdde(1, 1)
                ddsdde(3, 3) = ddsdde(1, 1)
                ddsdde(1, 2) = prat_el * tmp
                ddsdde(1, 3) = ddsdde(1, 2)
                ddsdde(2, 3) = ddsdde(1, 2)
                ddsdde(2, 1) = ddsdde(1, 2)
                ddsdde(3, 1) = ddsdde(1, 2)
                ddsdde(3, 2) = ddsdde(1, 2)
                ddsdde(4, 4) = (1.0d0-2.0d0*prat_el) * tmp
                ddsdde(5, 5) = ddsdde(4, 4)
                ddsdde(6, 6) = ddsdde(4, 4)
            end if

            dEvec = voigt2vec(dEmat, 6)
            dSvec = 0.0d0
            do i = 1, 6
                do j = 1, 6
                    dSvec(i) = dSvec(i) + ddsdde(i, j) * dEvec(j)
                end do
            end do
            if ((ndim .eq. 2) .and. (plane_type .eq. 's')) then
                dSvec(3:5) = 0.0d0
            end if
            dSmat = voigt2mat(dSvec)
            S1mat = S0mat + dSmat
            call calc_Svm(S1mat, smises1)
            isv1(1) = 0.0d0
        end if

    end subroutine EL_model

end module constitutive_law