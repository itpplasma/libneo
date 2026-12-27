!> Two nodes per period of the highest VMEC mode are too few for |B| over the Boozer
!> angles. The table must refine itself until d|B|/dtheta_B, which gives the radial drift,
!> agrees with a table of eight nodes per period. The field is that of the file, since two
!> nodes per period of its modes also leave an error in the splines of a solved lambda.
program test_boozer_angle_grid
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_sub, only: get_boozer_coordinates, splint_boozer_coord, sfl_quality_config_t
    use equilibrium_files, only: remove_radial_current
    use periodic_grid, only: DERIVATIVE_LIMIT
    implicit none
    integer, parameter :: COUNT = 2000
    type(sfl_quality_config_t) :: coarse
    real(dp) :: slopes(COUNT, 2), error

    remove_radial_current = .false.
    coarse%allow_poor_equilibrium = .true.
    coarse%override_reason = 'test_boozer_angle_grid: coarse public fixture'
    call get_boozer_coordinates('wout_li383.nc', quality=coarse, grid_refinment=2)
    slopes(:, 1) = poloidal_slopes()
    call get_boozer_coordinates('wout_li383.nc', quality=coarse, grid_refinment=8)
    slopes(:, 2) = poloidal_slopes()
    error = norm2(slopes(:, 1) - slopes(:, 2))/norm2(slopes(:, 2))
    print '(a,es9.2)', 'relative error of d|B|/dtheta_B ', error
    if (.not. error < 2*DERIVATIVE_LIMIT) error stop 'the angular grid is too coarse'

contains

    !> d|B|/dtheta_B at points spread evenly over the volume.
    function poloidal_slopes() result(slope)
        real(dp) :: slope(COUNT)
        real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)
        real(dp), parameter :: ROTATION(3) = 1.2207440846057596_dp**[-1, -2, -3]
        real(dp) :: x(3), a(6), b(12), r(6), bmod, db(3), d2b(6), br, dbr(3), d2br(6)
        integer :: i

        do i = 1, COUNT
            x = modulo(i*ROTATION, 1.0_dp)*[0.9_dp, TWOPI, TWOPI]
            call splint_boozer_coord(x(1), x(2), x(3), 0, a(1), a(2), a(3), a(4), a(5), &
                                     a(6), b(1), b(2), b(3), b(4), b(5), b(6), &
                                     bmod, db, d2b, br, dbr, d2br, r(1))
            slope(i) = db(2)
        end do
    end function poloidal_slopes
end program test_boozer_angle_grid
