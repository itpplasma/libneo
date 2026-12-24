program test_axis_healing_smooth
    !> axis_healing = 'smooth' resamples a Fourier amplitude c(s) of poloidal mode
    !> number m from the s grid to the rho = sqrt(s) grid. A regular amplitude is
    !> c = rho**m * P(s) with P smooth.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use new_vmec_stuff_mod, only: ns_s, s_axis_heal
    use spline_vmec_sub, only: s_to_rho_smooth
    implicit none

    integer, parameter :: ns = 201, nrho = 201, modes(6) = [0, 1, 2, 3, 7, 12]
    real(dp) :: s(ns), rho(nrho), arr(ns), noise(ns), out(nrho), noisy(nrho)
    real(dp) :: reference(nrho), rough, rough_in
    integer :: i, k, m

    ns_s = 5
    s_axis_heal = 1.0e-2_dp
    s = [(real(i - 1, dp)/real(ns - 1, dp), i=1, ns)]
    rho = [(real(i - 1, dp)/real(nrho - 1, dp), i=1, nrho)]

    do k = 1, size(modes)
        m = modes(k)

        ! A quintic P is in the space of the fit and of the quintic spline.
        arr = sqrt(s)**m*profile(s)
        reference = rho**m*profile(rho**2)
        call s_to_rho_smooth(m, ns, nrho, arr, out, .true.)
        call expect(maxval(abs(out - reference)) < 1.0e-11_dp, 'regular amplitude', m)

        ! Alternating errors on the surfaces next to the axis, as VMEC leaves them.
        noise = 0.0_dp
        noise(2:5) = 1.0e-4_dp*[1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp]
        call s_to_rho_smooth(m, ns, nrho, arr + noise, noisy, .true.)
        rough = maxval(abs(fourth_difference(noisy - out)))
        rough_in = maxval(abs(fourth_difference(noise)))
        call expect(rough < 0.05_dp*rough_in, 'error next to the axis', m)

        ! Data beyond 8*s_axis_heal are interpolated, not fitted.
        arr(ns/2) = arr(ns/2) + 1.0e-3_dp
        call s_to_rho_smooth(m, ns, nrho, arr, out, .true.)
        i = nint(sqrt(s(ns/2))*real(nrho - 1, dp)) + 1
        call expect(abs(out(i) - reference(i)) > 5.0e-4_dp, 'local data off the axis', m)
        call expect(maxval(abs(out(:20) - reference(:20))) < 1.0e-9_dp, &
                    'axis independent of the bulk', m)
    end do

    ! Without axis_value the first entry of m = 0 is ignored: VMEC stores no value there.
    arr = profile(s)
    arr(1) = 0.0_dp
    call s_to_rho_smooth(0, ns, nrho, arr, out, .false.)
    call expect(maxval(abs(out - profile(rho**2))) < 1.0e-11_dp, 'missing axis value', 0)

    print *, 'smooth axis healing: all checks passed'

contains

    elemental function profile(x) result(p)
        real(dp), intent(in) :: x
        real(dp) :: p
        p = 1.0_dp + x*(-0.7_dp + x*(0.4_dp + x*(0.3_dp + x*(-0.2_dp + 0.1_dp*x))))
    end function profile

    pure function fourth_difference(y) result(d)
        real(dp), intent(in) :: y(:)
        real(dp) :: d(size(y) - 4)
        integer :: n
        n = size(y)
        d = y(1:n - 4) - 4.0_dp*y(2:n - 3) + 6.0_dp*y(3:n - 2) - 4.0_dp*y(4:n - 1) + y(5:n)
    end function fourth_difference

    subroutine expect(ok, label, mode)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        integer, intent(in) :: mode
        if (ok) return
        print *, 'FAIL [', label, '] m =', mode
        error stop 1
    end subroutine expect

end program test_axis_healing_smooth
