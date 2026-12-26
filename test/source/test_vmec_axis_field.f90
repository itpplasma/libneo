!> The field of vmec_field_t on the axis is the limit of the field next to it, in
!> coordinates (rho = sqrt(s), theta, phi). |B| and the Cartesian components of A and h
!> there do not depend on theta.
program test_vmec_axis_field
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use field_vmec, only: vmec_field_t, create_vmec_field
    use new_vmec_stuff_mod, only: netcdffile
    use spline_vmec_sub, only: spline_vmec_data
    implicit none

    ! The extrapolation from rho and 2 rho is wrong by O(rho**2). Rounding of the
    ! sqrt(g) = O(rho**2) next to the axis stays far below that.
    real(dp), parameter :: RHO = 1.0e-3_dp, TOLERANCE = 1.0e-4_dp
    type(vmec_field_t) :: field
    real(dp) :: axis(13), near(13), far(13), first(13), theta, phi, scale(13), flux
    integer :: i, k
    logical :: failed

    netcdffile = "wout.nc"
    call spline_vmec_data
    call create_vmec_field(field)
    theta = 0.0_dp
    phi = 0.0_dp
    call at_radius(1.0_dp, far)
    flux = far(2)
    failed = .false.
    do k = 0, 3
        phi = 0.4_dp*k
        do i = 0, 7
            theta = 0.8_dp*i
            call at_radius(0.0_dp, axis)
            if (i == 0) first = axis
            call at_radius(RHO, near)
            call at_radius(2.0_dp*RHO, far)
            ! A vanishes like rho**2 and is compared to the flux through the plasma,
            ! the lengths h to the major radius h_phi, and Cartesian components accordingly.
            scale = [flux, flux, flux, axis(6), axis(6), axis(6), axis(7), &
                     spread(flux/axis(6), 1, 3), 1.0_dp, 1.0_dp, 1.0_dp]
            if (any(abs(axis - (2.0_dp*near - far)) > TOLERANCE*abs(scale)) .or. &
                any(abs(axis(6:) - first(6:)) > 1.0e-12_dp*abs(scale(6:)))) then
                print *, "theta, phi", theta, phi
                print *, "axis ", axis
                print *, "limit", 2.0_dp*near - far
                failed = .true.
            end if
        end do
    end do
    if (failed) error stop "field on the axis is not the limit of the field next to it"

contains

    subroutine at_radius(r, value)
        real(dp), intent(in) :: r
        real(dp), intent(out) :: value(13)

        call field%evaluate_rho([r, theta, phi], value(1:3), value(4:6), value(7))
        call field%evaluate_cart([r, theta, phi], value(8:10), value(11:13), value(7))
    end subroutine at_radius

end program test_vmec_axis_field
