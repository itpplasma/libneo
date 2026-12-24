!> Compares the native DESC and GVEC sources with the evaluation of the codes
!> themselves on small states that use every coefficient (see generate_*.py).
program test_equilibrium_sources
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: equilibrium_t, harmonics_t, vmec_state_t, &
                                allocate_harmonics, EQ_PI
    use equilibrium_files, only: open_equilibrium, equilibrium_format, &
                                 FORMAT_UNKNOWN, FORMAT_DESC, FORMAT_GVEC

    implicit none

    integer, parameter :: NQ = 7
    character(len=7), parameter :: QUANTITY(NQ) = &
        [character(len=7) :: 'R', 'Z', 'lambda', '|B|', 'B^phi', 'iota', 'p']
    !> Coefficients are stored to double precision, so the differences are
    !> round-off, at most 1e-14 in a sum over the modes.
    real(dp), parameter :: TOL = 1.0e-13_dp
    !> iota from the current uses angular quadrature on 24 poloidal and 5
    !> toroidal points, DESC 49 and 25. |B| follows iota.
    real(dp), parameter :: TOL_CURRENT = 2.0e-9_dp

    character(len=512) :: dir
    integer :: failures

    call get_command_argument(1, dir)
    failures = 0
    call compare('desc_asymmetric', '.h5', FORMAT_DESC, .true., &
                 [TOL, TOL, TOL, TOL, TOL, TOL, TOL])
    call compare('desc_current', '.h5', FORMAT_DESC, .false., &
                 [TOL, TOL, TOL, TOL_CURRENT, TOL, TOL_CURRENT, TOL])
    call compare('gvec_state', '.dat', FORMAT_GVEC, .true., &
                 [TOL, TOL, TOL, TOL, TOL, TOL, TOL])
    call check_rejected()
    if (failures > 0) error stop 'test_equilibrium_sources FAILED'
    print *, 'test_equilibrium_sources: all checks passed'

contains

    subroutine compare(name, suffix, format, lasym, tolerance)
        character(len=*), intent(in) :: name, suffix
        integer, intent(in) :: format
        logical, intent(in) :: lasym
        real(dp), intent(in) :: tolerance(NQ)
        class(equilibrium_t), allocatable :: eq
        type(vmec_state_t) :: st
        type(harmonics_t) :: h
        real(dp) :: x(3), ref(NQ), val(NQ), err(NQ), scale(NQ), j
        integer :: unit, ios, q

        call open_equilibrium(trim(dir)//'/'//name//suffix, eq)
        call check(equilibrium_format(trim(dir)//'/'//name//suffix) == format, &
                   name//' format')
        call check(eq%lasym .eqv. lasym, name//' symmetry')
        err = 0.0_dp
        scale = 0.0_dp
        open (newunit=unit, file=trim(dir)//'/'//name//'.txt', status='old', action='read')
        read (unit, *)
        do
            read (unit, *, iostat=ios) x, ref
            if (ios /= 0) exit
            call evaluate(eq, x, val)
            err = max(err, abs(val - ref))
            scale = max(scale, abs(ref))
        end do
        close (unit)
        do q = 1, NQ
            print '(a,2x,a,2x,es9.2)', name, QUANTITY(q), err(q)/scale(q)
            call check(err(q) <= tolerance(q)*scale(q), name//' '//trim(QUANTITY(q)))
        end do

        ! state() holds the same functions, R on the full and lambda on the half mesh. Its
        ! radii may differ from j/10 by rounding.
        eq%ns_state = 11
        call eq%state(st)
        call allocate_harmonics(h, st%mnmax)
        j = 3.0_dp
        call eq%harmonics(j/10.0_dp, h)
        call check(maxval(abs(st%rmnc(:, 3) - h%rc)) <= TOL*maxval(abs(h%rc)), name//' state R')
        call eq%harmonics((j - 0.5_dp)/10.0_dp, h)
        call check(maxval(abs(st%lmns(:, 3) - h%ls)) <= TOL*maxval(abs(h%ls)), &
                   name//' state lambda')
        call check(abs(st%phi(10) - eq%phiedge) <= TOL*abs(eq%phiedge), name//' state flux')
    end subroutine compare

    !> B = psi' ((iota - lambda_phi) e_theta + (1 + lambda_theta) e_phi)/sqrt(g).
    subroutine evaluate(eq, x, val)
        class(equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: val(NQ)
        type(harmonics_t) :: h
        real(dp) :: r(4), z(4), l(4), iota, pressure, psi, sqrtg, b_theta, b_phi

        call allocate_harmonics(h, size(eq%xm))
        call eq%harmonics(x(1), h)
        call eq%profiles(x(1), iota, pressure)
        r = jet(eq, x, h%rc, h%rs, h%drc, h%drs)
        z = jet(eq, x, h%zc, h%zs, h%dzc, h%dzs)
        l = jet(eq, x, h%lc, h%ls, h%dlc, h%dls)
        psi = eq%phiedge/(2.0_dp*EQ_PI)
        sqrtg = r(1)*(r(2)*z(3) - r(3)*z(2))
        b_theta = psi*(iota - l(4))/sqrtg
        b_phi = psi*(1.0_dp + l(3))/sqrtg
        val = [r(1), z(1), l(1), &
               sqrt((r(3)*b_theta + r(4)*b_phi)**2 + (z(3)*b_theta + z(4)*b_phi)**2 &
                    + (r(1)*b_phi)**2), b_phi, iota, pressure]
    end subroutine evaluate

    !> Value and s, theta, phi derivatives.
    function jet(eq, x, c, s, dc, ds) result(f)
        class(equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: x(3)
        real(dp), dimension(:), intent(in) :: c, s, dc, ds
        real(dp) :: f(4), co, si
        integer :: k

        f = 0.0_dp
        do k = 1, size(eq%xm)
            co = cos(eq%xm(k)*x(2) - eq%xn(k)*x(3))
            si = sin(eq%xm(k)*x(2) - eq%xn(k)*x(3))
            f(1) = f(1) + c(k)*co + s(k)*si
            f(2) = f(2) + dc(k)*co + ds(k)*si
            f(3) = f(3) + eq%xm(k)*(s(k)*co - c(k)*si)
            f(4) = f(4) - eq%xn(k)*(s(k)*co - c(k)*si)
        end do
    end function jet

    !> Unreadable input and a state on other coordinates than (R, Z, phi).
    subroutine check_rejected()
        class(equilibrium_t), allocatable :: eq
        character(len=:), allocatable :: message
        character(len=4096) :: line
        integer :: in, out, ios, n

        call open_equilibrium('no_such_file', eq, message)
        call check(index(message, 'not a readable') > 0, 'missing file')
        call check(equilibrium_format(trim(dir)//'/gvec_state.txt') == FORMAT_UNKNOWN, &
                   'text file')
        open (newunit=in, file=trim(dir)//'/gvec_state.dat', status='old', action='read')
        open (newunit=out, file='gvec_hmap2.dat', status='replace', action='write')
        n = 0
        do
            read (in, '(a)', iostat=ios) line
            if (ios /= 0) exit
            n = n + 1
            if (n == 8) line = '2,7,9,5,2'
            write (out, '(a)') trim(line)
        end do
        close (in)
        close (out)
        call open_equilibrium('gvec_hmap2.dat', eq, message)
        call check(index(message, 'hmap') > 0, 'GVEC hmap 2')
    end subroutine check_rejected

    subroutine check(ok, label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label

        if (ok) return
        print *, 'FAIL: ', label
        failures = failures + 1
    end subroutine check

end program test_equilibrium_sources
