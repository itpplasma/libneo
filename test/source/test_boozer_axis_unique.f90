!> |B| in Boozer coordinates does not depend on theta on the axis, where it is the |B| of
!> the VMEC field. The toroidal angles agree in the symmetry plane phi = 0.
program test_boozer_axis_unique
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_coordinates_mod, only: use_B_r, use_del_tp_B
    use boozer_sub, only: get_boozer_coordinates, splint_boozer_coord, &
                          BOOZER_LEGACY, BOOZER_HYBRID
    use field_vmec, only: vmec_field_t, create_vmec_field
    implicit none

    !> Next to the axis |B| varies by about rho times the inverse aspect ratio.
    real(dp), parameter :: RHO = 1.0e-9_dp, UNIQUE = 1.0e-8_dp
    !> The two constructions interpolate the Fourier amplitudes in s differently.
    real(dp), parameter :: AXIS_VALUE = 1.0e-3_dp
    integer, parameter :: CONSTRUCTIONS(2) = [BOOZER_LEGACY, BOOZER_HYBRID], ANGLES = 7
    type(vmec_field_t) :: field
    real(dp) :: bmod(ANGLES), spread, defect, Acov(3), hcov(3), axis
    real(dp) :: Ath, Aph, dAth, dAph, d2Aph, d3Aph, Bt, dBt, d2Bt, Bp, dBp, d2Bp
    real(dp) :: dBm(3), d2Bm(6), Br, dBr(3), d2Br(6)
    integer :: i, j

    use_B_r = .false.
    use_del_tp_B = .false.
    do i = 1, size(CONSTRUCTIONS)
        call get_boozer_coordinates("wout.nc", construction=CONSTRUCTIONS(i))
        call create_vmec_field(field)
        call field%evaluate_rho([0.0_dp, 0.0_dp, 0.0_dp], Acov, hcov, axis)
        do j = 1, ANGLES
            call splint_boozer_coord(RHO**2, 0.9_dp*j, 0.0_dp, 0, &
                                     Ath, Aph, dAth, dAph, d2Aph, d3Aph, &
                                     Bt, dBt, d2Bt, Bp, dBp, d2Bp, &
                                     bmod(j), dBm, d2Bm, Br, dBr, d2Br)
        end do
        spread = maxval(bmod)/minval(bmod) - 1.0_dp
        defect = bmod(1)/axis - 1.0_dp
        print '(a,i2,a,es10.2,a,es10.2)', 'construction', CONSTRUCTIONS(i), &
            '  spread', spread, '  against VMEC', defect
        if (spread > UNIQUE .or. abs(defect) > AXIS_VALUE) then
            print *, 'FAIL'
            error stop 1
        end if
    end do
end program test_boozer_axis_unique
