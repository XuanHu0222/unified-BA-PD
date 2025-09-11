program main_pwh_BHPD
    ! =====================================================
    ! SUB-HORIZON-BASED ELASTICITY MODEL
    ! BOND-ASSOCIATED SUB-HORIZON
    ! =====================================================
    use const
    use dat
    use math
    use preprocess
    use model_BHPD
    use int_halfstep
    use output

    implicit none
    ! =====================================================
    ! a plate with hole under fixed displacement boundary condition
    ! within the elasticity branch
    !
    ! This is a quasi-static problem, so loading in the first 1000 steps
    ! and then relaxing until the solution converges
    !
    ! =====================================================
    real(8) :: prop_in(4), dens_in, kbulk_in, mu_in, kappa_in
    real(8) :: dt_max, du, rel_tol, geom_err, du_err, u_deno
    real(8) :: Lmin, Lmax, Wmin, Wmax, a, theta_val, r_val, r_a, a_r
    integer :: run_t1, run_t2, run_t_rate
    real(8) :: run_dt, run_t_tot 
    integer :: tot_step, crt_step, prnt_step, i, ind, j, totelmt, n_bnode, tt
    integer, allocatable :: conn(:, :)
    real(8), allocatable :: disp_old(:, :)
    ! =============================================
    ! SET MATERIAL PROPERTIES AND CONSTITUTIVE LAW PARAMENTERS
    ! =============================================
    ndim = 2
    plane_type = 's'
    prop_in(:) = 0.0d0
    prop_in(1) = 1.0d6; prop_in(2) = 0.3d0; prop_in(3) = 1.0d20;
    ! =============================================
    ! SET RUNNING PARAMETERS
    ! =============================================
    dt_max = 1.0d0
    du = 10.0
    rel_tol = 1.0d-6
    tot_step = 2500
    crt_step = 1000
    prnt_step = 100
    ! =============================================
    ! BUILD GEOMETRIC MODEL
    ! =============================================
    ! import data from 'pwh_node.dat' and 'pwh_elmt.dat'
    open(10, file='pwh_node.dat', status='old')
    open(11, file='pwh_elmt.dat', status='old')
    read(10, *) totnode, maxfam, space, delta
    geom_err = 0.01*space
    maxfam = maxfam + 1
    call init_dat(totnode, maxfam)
    do i = 1, totnode
        read(10, *) coord(i, 1), coord(i, 2), vol_h(i), numfam(i), nodefam(i, 1:numfam(i))
    end do
    do i = 1, totnode
        do ind = 1, numfam(i)
            j = nodefam(i, ind)
            vol(i, ind) = vol_h(j)
        end do
    end do
    do i = 1, totnode
        vol(i, numfam(i)+1) = vol_h(i)
        do ind = 1, numfam(i)
            vol_h(i) = vol_h(i) + vol(i, ind)
        end do
    end do
    ! surface correction is not used in this problem.
    ! call calc_surf_correction()
    read(11, *) totelmt
    allocate(conn(totelmt, 4))
    do i = 1, totelmt
        read(11, *) conn(i, 1), conn(i, 2), conn(i, 3), conn(i, 4)
    end do
    close(10)
    close(11)
    ! =============================================
    ! SETUP BOUNDARY CONDITIONS
    ! =============================================
    ! initialize displacement on the boundary
    bdisp(:, :) = 0.0d0 
    Lmin = minval(coord(:, 1))
    Lmax = maxval(coord(:, 1))
    Wmin = minval(coord(:, 2))
    Wmax = maxval(coord(:, 2))
    a = 0.4733d0
    mu_in = prop_in(1) / (2.0d0*(1.0d0 + prop_in(2)))
    kappa_in = (3.0d0-prop_in(2)) / (1.0d0+prop_in(2))
    do i = 1, totnode
        if (abs(coord(i, 1) - Lmin) < geom_err .or. abs(coord(i, 1) - Lmax) < geom_err .or. &
            abs(coord(i, 2) - Wmin) < geom_err .or. abs(coord(i, 2) - Wmax) < geom_err) then
            is_disp_bound(i, 1) = 1
            is_disp_bound(i, 2) = 1
            r_val = sqrt(coord(i, 1)**2 + coord(i, 2)**2)
            theta_val = acos(coord(i, 1) / r_val)
            if (coord(i, 2) < 0.0d0) theta_val = -theta_val
            r_a = r_val / a
            a_r = a / r_val
            bdisp(i, 1) = du*a/(8.0d0*mu_in) * &
                          (r_a*(kappa_in+1.0d0)*cos(theta_val) + &
                           2.0d0*a_r*((1.0+kappa_in)*cos(theta_val)+cos(3.0d0*theta_val)) - &
                           2.0d0*a_r**3*cos(3.0d0*theta_val))
            bdisp(i, 2) = du*a/(8.0d0*mu_in) * &
                          (r_a*(kappa_in-3.0d0)*sin(theta_val) + &
                           2.0d0*a_r*((1.0-kappa_in)*sin(theta_val)+sin(3.0d0*theta_val)) - &
                           2.0d0*a_r**3*sin(3.0d0*theta_val))
        end if
    end do
    ! =============================================
    ! INITIALIZE NOSB MODEL
    ! =============================================
    call init_EL(1, 4, 2.015*space)
    call set_prop(1, prop_in(:))
    ! =============================================
    ! INITIALIZE INTEGRATOR SOLVER
    ! =============================================
    if ((ndim == 2) .and. (plane_type == 's')) then
        kbulk_in = prop_in(1) / (2.0d0*(1.0d0 - prop_in(2)))
    else
        kbulk_in = prop_in(1) / (3.0d0*(1.0d0 - 2.0d0*prop_in(2)))
    end if
    dens_in = (pi**2 * dt_max**2 * kbulk_in / space**2) * 5.0d0
    call init_halfstep(dens_in, dt_max, 1.00d0)
    ! =============================================
    ! RUN THE SIMULATION
    ! =============================================
    call displmesh2vtk(0, totelmt, conn)
    open(12, file='running.log', status='unknown')
    allocate(disp_old(totnode, 3))
    run_t_tot = 0.0d0
    call system_clock(COUNT_RATE=run_t_rate)
    call system_clock(COUNT=run_t1)
    tt = 0
    do while (.true.)
        tt = tt + 1
        if (tt == crt_step+1) then
            bdisp(:, :) = 0.0d0
        end if
        call integrator_halfstep(tt)
        call calc_gradF_BA()
        call calc_PK1_BA()
        call calc_pForce_BA()
        gradFold_BA(:, :) = gradF_BA(:, :)
        if (mod(tt, prnt_step) == 0) then
            call system_clock(COUNT=run_t2)
            run_dt = real(run_t2 - run_t1) / real(run_t_rate)
            run_t_tot = run_t_tot + run_dt
            run_t1 = run_t2
            write(*, '(A, I7, A, E10.3)')  '*** current time step is', tt, ', ELAPSED_TIME=', run_dt
            write(12, '(A, I7, A, E10.3)') '*** current time step is', tt, ', ELAPSED_TIME=', run_dt
            write(*, '(A, I7, A)')         '    *** dump output files at time step = ', tt, ' ***'
            write(12, '(A, I7, A)')        '    *** dump output files at time step = ', tt, ' ***'
            call displmesh2vtk(tt, totelmt, conn)
            ! calculate the displacement error
            if (tt .gt. crt_step) then
                du_err = 0.0d0
                u_deno = 0.0d0
                do i = 1, totnode
                    do j = 1, ndim
                        du_err = du_err + (disp(i, j) - disp_old(i, j))**2
                        u_deno = u_deno + disp(i, j)**2
                    end do
                end do
                du_err = sqrt(du_err) / sqrt(u_deno)
                write(*,'(A, E10.3, A)')   '    *** ERR_REL=', dabs(du_err), ' ***'
                write(12,'(A, E10.3, A)')  '    *** ERR_REL=', dabs(du_err), ' ***'
                if (du_err < rel_tol) then
                    write(*, '(A, I7, A)') '    *** convergence at time step = ', tt, ' ***'
                    write(12, '(A, I7, A)')'    *** convergence at time step = ', tt, ' ***'
                    exit
                end if
            end if
        end if
        disp_old(:, :) = disp(:, :)
    end do
    write(*, '(A, E10.3, A)')              '*** TOTAL_ELAPSED_TIME = ', run_t_tot, ' ***'
    write(12, '(A, E10.3, A)')             '*** TOTAL_ELAPSED_TIME = ', run_t_tot, ' ***'
    close(12)
    pause
end program main_pwh_BHPD
