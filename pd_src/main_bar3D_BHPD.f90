program main_bar3D_BHPD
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
    ! a 3D bar under fixed displacement boundary condition
    ! within the elasticity branch
    !
    ! This is a dynamic problem, fixing the displacement at the first 0.05 seconds
    ! and then enabling free vibration until 0.35 seconds.
    !
    ! =====================================================
    real(8) :: prop_in(4), dens_in, kbulk_in, mu_in, kappa_in
    real(8) :: dt_max, du, rel_tol, geom_err, du_err, u_deno
    real(8) :: Lmin, Lmax, Wmin, Wmax, a, theta_val, r_val, r_a, a_r
    integer :: run_t1, run_t2, run_t_rate
    real(8) :: run_dt, run_t_tot 
    integer :: tot_step, crt_step, prnt_step, uz_step, uz_idx, i, ind, j, totelmt, n_fix, n_load, tt
    integer, allocatable :: conn(:, :), idx_fix(:), idx_load(:)
    real(8), allocatable :: disp_old(:, :)
    ! =============================================
    ! SET MATERIAL PROPERTIES AND CONSTITUTIVE LAW PARAMENTERS
    ! =============================================
    ndim = 3
    plane_type = 'x'
    prop_in(:) = 0.0d0
    prop_in(1) = 1.0d6; prop_in(2) = 0.0d0; prop_in(3) = 1.0d20;
    ! =============================================
    ! SET RUNNING PARAMETERS
    ! =============================================
    dt_max = 1.0d-4
    du = 0.0
    tot_step = 3500
    crt_step = 500
    ! prnt_step = 50
    ! tot_step = 200
    ! crt_step = 500
    prnt_step = 10
    uz_step = 10
    uz_idx = 0
    ! =============================================
    ! BUILD GEOMETRIC MODEL
    ! =============================================
    ! import data from 'bar3D_node.dat' and 'bar3D_elmt.dat'
    open(10, file='bar3D_node.dat', status='old')
    open(11, file='bar3D_elmt.dat', status='old')
    read(10, *) totnode, maxfam, space, delta
    geom_err = 0.01*space
    maxfam = maxfam + 1
    call init_dat(totnode, maxfam)
    do i = 1, totnode
        read(10, *) coord(i, 1), coord(i, 2), coord(i, 3), vol_h(i), numfam(i), nodefam(i, 1:numfam(i))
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
    allocate(conn(totelmt, 8))
    do i = 1, totelmt
        read(11, *) conn(i, 1), conn(i, 2), conn(i, 3), conn(i, 4), &
                    conn(i, 5), conn(i, 6), conn(i, 7), conn(i, 8)
    end do
    close(10)
    close(11)
    ! =============================================
    ! SETUP BOUNDARY CONDITIONS
    ! =============================================
    ! initialize displacement on the boundary
    bdisp(:, :) = 0.0d0 
    Lmin = minval(coord(:, 3))
    Lmax = maxval(coord(:, 3))
    n_fix = 0
    n_load = 0
    mu_in = prop_in(1) / (2.0d0*(1.0d0 + prop_in(2)))
    kappa_in = (3.0d0-prop_in(2)) / (1.0d0+prop_in(2))
    do i = 1, totnode
        if (abs(coord(i, 3) - Lmin) < geom_err) n_fix = n_fix + 1
        if (abs(coord(i, 3) - Lmax) < geom_err) n_load = n_load + 1
        if ((abs(coord(i, 1) - 0.0d0) < geom_err) .and. &
            (abs(coord(i, 2) - 0.0d0) < geom_err) .and. & 
            (abs(coord(i, 3) - 7.5d0) < geom_err)) then
            uz_idx = i
        end if
    end do
    allocate(idx_fix(n_fix), idx_load(n_load))
    ind = 0
    do i = 1, totnode
        if (abs(coord(i, 3) - Lmin) < geom_err) then
            ind = ind + 1
            idx_fix(ind) = i
            is_disp_bound(i, :) = 1
            bdisp(i, :) = 0.0d0
        end if
    end do
    ind = 0
    do i = 1, totnode
        if (abs(coord(i, 3) - Lmax) < geom_err) then
            ind = ind + 1
            idx_load(ind) = i
            is_disp_bound(i, 3) = 1
            bdisp(i, 3) = 0.0d0
        end if
    end do
    ! =============================================
    ! INITIALIZE NOSB MODEL
    ! =============================================
    call init_EL(1, 4, 3.015*space)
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
    call init_halfstep(dens_in, dt_max, 0.05d0)
    ! =============================================
    ! RUN THE SIMULATION
    ! =============================================
    call displmesh2vtk(0, totelmt, conn)
    open(12, file='running.log', status='unknown')
    open(13, file='uz.log', status='unknown')
    run_t_tot = 0.0d0
    call system_clock(COUNT_RATE=run_t_rate)
    call system_clock(COUNT=run_t1)
    do tt = 1, tot_step
        if (tt .le. crt_step) then
            do i = 1, n_load
                j = idx_load(i)
                disp(j, 3) = 0.01d0 * sin(40.0d0 * pi * real(tt) * dt_max)
                ! bdisp(j, 3) = 0.0d0
            end do
        elseif (tt .eq. crt_step+1) then
            do i = 1, n_load
                j = idx_load(i)
                is_disp_bound(j, 3) = 0
                ! bdisp(j, 3) = 0.0d0
            end do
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
        end if
        if (mod(tt, uz_step) == 0) then
            write(13, '(I7, 2E12.3)') tt, real(tt)*dt_max, disp(uz_idx, 3)
        end if
    end do
    write(*, '(A, E10.3, A)')              '*** TOTAL_ELAPSED_TIME = ', run_t_tot, ' ***'
    write(12, '(A, E10.3, A)')             '*** TOTAL_ELAPSED_TIME = ', run_t_tot, ' ***'
    close(12)
    close(13)
    pause
end program main_bar3D_BHPD
