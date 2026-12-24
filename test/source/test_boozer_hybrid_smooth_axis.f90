program test_boozer_hybrid_smooth_axis
    !> |B| of a regular field has an m = 1 part proportional to rho next to the
    !> magnetic axis. |B| rebuilt from the harmonics of R, Z and lambda violates this
    !> on the first surfaces, |B| after hybrid_smooth_axis does not. Away from the
    !> axis both agree.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_hybrid, only: boozer_hybrid_t, hybrid_surface_t, boozer_hybrid_init, &
                             hybrid_surface, hybrid_grid, hybrid_smooth_axis
    implicit none

    integer, parameter :: nt = 24, np = 24
    real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)
    type(boozer_hybrid_t) :: raw, smooth
    real(dp) :: theta(nt), phi(np), hs, slope_raw, slope_smooth, bulk
    real(dp), dimension(nt, np) :: a, b
    integer :: i

    call boozer_hybrid_init(raw, 'wout.nc', 16, 8)
    call boozer_hybrid_init(smooth, 'wout.nc', 16, 8)
    call hybrid_smooth_axis(smooth, 'wout.nc')
    theta = [(TWOPI*real(i - 1, dp)/real(nt, dp), i=1, nt)]
    phi = [(TWOPI*real(i - 1, dp)/real(np*raw%nfp, dp), i=1, np)]
    hs = 1.0_dp/real(raw%ns - 1, dp)

    slope_raw = first_mode(raw, 0.1_dp*hs)/first_mode(raw, 2.0_dp*hs)
    slope_smooth = first_mode(smooth, 0.1_dp*hs)/first_mode(smooth, 2.0_dp*hs)
    call sample(raw, 0.5_dp, a)
    call sample(smooth, 0.5_dp, b)
    bulk = maxval(abs(b/a - 1.0_dp))
    print '(3(a,es10.3))', 'm = 1 part of |B| over rho, s = hs/10 against 2 hs: raw ', &
        slope_raw, ', smooth ', slope_smooth, '; change of |B| at s = 0.5 ', bulk

    if (abs(slope_smooth - 1.0_dp) > 0.2_dp*abs(slope_raw - 1.0_dp)) &
        error stop 'FAIL: |B| not regular'
    if (bulk > 1.0e-6_dp) error stop 'FAIL: |B| changed away from the axis'

contains

    subroutine sample(h, s, bmod)
        type(boozer_hybrid_t), intent(in) :: h
        real(dp), intent(in) :: s
        real(dp), intent(out) :: bmod(nt, np)
        type(hybrid_surface_t) :: sv
        real(dp) :: values(5, nt, np), shifts(2, nt, np)

        call hybrid_surface(h, s, sv, with_spectrum=.false.)
        call hybrid_grid(h, sv, theta, phi, values, shifts, .false.)
        bmod = values(1, :, :)
    end subroutine sample

    !> Toroidal average of the cos(theta) part of |B| divided by rho.
    real(dp) function first_mode(h, s)
        type(boozer_hybrid_t), intent(in) :: h
        real(dp), intent(in) :: s
        real(dp) :: bmod(nt, np)

        call sample(h, s, bmod)
        first_mode = 2.0_dp*sum(matmul(cos(theta), bmod))/real(nt*np, dp)/sqrt(s)
    end function first_mode

end program test_boozer_hybrid_smooth_axis
