!> build_rk_tables_from_boozer fills the compact RK tables of the native CUDA
!> path from the Boozer splines of a VMEC file. At random points away from the
!> axis the tables reproduce the splines to the accuracy of block-cubic
!> interpolation in single precision; a wrong layout or period gives O(1)
!> errors.
program test_boozer_rk_tables_vmec
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_coordinates_mod, only: use_B_r, use_del_tp_B
    use boozer_sub, only: get_boozer_coordinates, sync_boozer_state, &
                          splint_boozer_coord, build_rk_tables_from_boozer, &
                          BOOZER_LEGACY, boozer_state
    use boozer_rk_tables, only: rk_tables_ready, splint_boozer_rk_table_device
    implicit none

    integer, parameter :: n_points = 2000
    real(dp), parameter :: twopi = 2.0_dp*acos(-1.0_dp)
    ! Measured at 97 x 49 x 97, the resolution SIMPLE uses: |B| 9.0e-4,
    ! dB/ds 3.7e-2 and dB/dangle 4.6e-2 of their maxima, profiles 4.9e-2.
    real(dp), parameter :: tol_bmod = 2.0e-3_dp, tol_dbmod = 1.0e-1_dp, &
                           tol_profile = 1.0e-1_dp
    real(dp) :: A_theta, A_phi, dA_theta, dA_phi, d2A_phi, d3A_phi
    real(dp) :: B_th, dB_th, d2B_th, B_ph, dB_ph, d2B_ph, Bmod, B_r
    real(dp) :: dBmod(3), d2Bmod(6), dB_r(3), d2B_r(6)
    real(dp) :: t_aphi, t_daphi, t_bth, t_dbth, t_bph, t_dbph, t_bmod, t_dbmod(3)
    real(dp) :: u(3), s, theta, phi
    real(dp) :: err_bmod, err_ds, err_ang, err_profile, scale_ang, scale_ds
    real(dp) :: ref_profile(6), tab_profile(6)
    integer :: i

    if (rk_tables_ready) then
        print *, 'FAIL: RK tables reported before construction'
        error stop 1
    end if
    use_B_r = .false.
    use_del_tp_B = .false.
    call get_boozer_coordinates("wout_li383.nc", construction=BOOZER_LEGACY)
    call sync_boozer_state
    call build_rk_tables_from_boozer(97, 49, 97)
    if (.not. rk_tables_ready) then
        print *, 'FAIL: RK tables not ready after construction'
        error stop 1
    end if

    err_bmod = 0.0_dp
    err_ds = 0.0_dp
    err_ang = 0.0_dp
    err_profile = 0.0_dp
    scale_ang = 0.0_dp
    scale_ds = 0.0_dp
    call random_seed(put=[(12345 + i, i=1, 64)])
    do i = 1, n_points
        call random_number(u)
        ! Near the axis dB/ds grows like 1/sqrt(s), which cubics in s miss.
        s = 0.05_dp + 0.9_dp*u(1)
        theta = twopi*u(2)
        ! Several field periods test the periodic wrap of the table.
        phi = 3.0_dp*twopi/real(boozer_state%nper, dp)*u(3)
        call splint_boozer_coord(s, theta, phi, 0, A_theta, A_phi, dA_theta, &
                                 dA_phi, d2A_phi, d3A_phi, B_th, dB_th, d2B_th, &
                                 B_ph, dB_ph, d2B_ph, Bmod, dBmod, d2Bmod, &
                                 B_r, dB_r, d2B_r)
        call splint_boozer_rk_table_device(s, theta, phi, t_aphi, t_daphi, &
                                           t_bth, t_dbth, t_bph, t_dbph, &
                                           t_bmod, t_dbmod)
        err_bmod = max(err_bmod, abs(t_bmod - Bmod)/Bmod)
        err_ds = max(err_ds, abs(t_dbmod(1) - dBmod(1)))
        err_ang = max(err_ang, maxval(abs(t_dbmod(2:3) - dBmod(2:3))))
        scale_ds = max(scale_ds, abs(dBmod(1)))
        scale_ang = max(scale_ang, maxval(abs(dBmod(2:3))))
        ref_profile = [A_phi, dA_phi, B_th, dB_th, B_ph, dB_ph]
        tab_profile = [t_aphi, t_daphi, t_bth, t_dbth, t_bph, t_dbph]
        err_profile = max(err_profile, maxval(abs(tab_profile - ref_profile) &
                                              /max(abs(ref_profile), 1.0e-30_dp)))
    end do
    err_ds = err_ds/scale_ds
    err_ang = err_ang/scale_ang
    print '(a,4es10.2)', 'relative errors |B|, dB/ds, dB/dangle, profiles:', &
        err_bmod, err_ds, err_ang, err_profile
    if (err_bmod > tol_bmod .or. err_ds > tol_dbmod .or. err_ang > tol_dbmod &
        .or. err_profile > tol_profile) then
        print *, 'FAIL: RK tables deviate from the Boozer splines'
        error stop 1
    end if
    print *, 'PASS'
end program test_boozer_rk_tables_vmec
