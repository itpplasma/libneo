!> The operation libneo_boozer_spectrum on a DESC state in memory: value against
!> the transform of the file, JVP against central differences, VJP against the
!> JVP, and rejected input. Also the registry of equilibria in memory.
program test_boozer_operation
    use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_size_t, c_ptr, c_loc, &
                                           c_char, c_null_char
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_operation, only: libneo_boozer_spectrum_value, &
                                libneo_boozer_spectrum_jvp, libneo_boozer_spectrum_vjp
    use boozer_vmec_ad, only: boozer_ad_context_t, boozer_spectrum_t, boozer_ad_init, &
                              boozer_ad_primal
    use equilibrium_base, only: equilibrium_t, vmec_state_t
    use equilibrium_files, only: open_equilibrium, register_equilibrium, &
                                 release_equilibrium
    use equilibrium_mesh, only: mesh_equilibrium_t

    implicit none

    integer, parameter :: NSURF = 2, MBOZ = 7, NBOZ = 4
    integer, parameter :: MNBOZ = NBOZ + 1 + (MBOZ - 1)*(2*NBOZ + 1)
    integer, parameter :: NY = 3*MNBOZ*NSURF + 3*NSURF
    character(len=512) :: dir
    class(equilibrium_t), allocatable :: eq
    type(vmec_state_t) :: st
    integer(c_int64_t) :: ints(6)
    !> xm, xn, s, then the state rmnc, zmns, lmns, iotas, phiedge
    real(dp), allocatable, target :: fixed(:), x(:), xd(:), xb(:), zero(:), work(:)
    real(dp), target :: y(NY), yd(NY), yb(NY), unused(NY)
    real(dp) :: left, right, scale
    integer :: nx, nfix, code
    integer, parameter :: OFFSET(7) = [0, MNBOZ*NSURF, 2*MNBOZ*NSURF, 3*MNBOZ*NSURF, &
                                       3*MNBOZ*NSURF + NSURF, 3*MNBOZ*NSURF + 2*NSURF, NY]
    character(len=256) :: message
    logical :: failed

    failed = .false.
    call get_command_argument(1, dir)
    call open_equilibrium(trim(dir)//'/desc_boozer.h5', eq)
    call eq%state(st)
    call pack_state()

    code = value(x, y)
    call check(code == 0, 'value: '//trim(message))
    call check_value()

    call smooth_direction()
    code = jvp(x, xd, y, yd)
    call check(code == 0, 'jvp: '//trim(message))
    call check_differences()

    call random_number(yb)
    yb = yb - 0.5_dp
    code = vjp(x, yb, xb)
    call check(code == 0, 'vjp: '//trim(message))
    left = dot_product(yb, yd)
    right = dot_product(xb, xd)
    ! Both sums can cancel for a random yb, so the rounding error is relative to the norms.
    scale = max(norm2(yb)*norm2(yd), norm2(xb)*norm2(xd))
    print '(a,2es9.2)', 'adjoint identity ', abs(left - right)/scale, abs(left)/scale
    call check(abs(left - right) < 1.0e-16_dp*scale, 'adjoint identity')

    call check_rejected()
    call check_registry()
    if (failed) error stop 'test_boozer_operation FAILED'
    print *, 'test_boozer_operation: all checks passed'

contains

    subroutine pack_state()
        integer :: n

        ints = [integer(c_int64_t) :: st%ns, st%mnmax, NSURF, st%nfp, MBOZ, NBOZ]
        n = st%ns*st%mnmax
        nfix = 2*st%mnmax + NSURF
        nx = 3*n + st%ns + 1
        allocate (fixed(nfix), x(nx), xd(nx), xb(nx), zero(nfix), work(nfix))
        zero = 0.0_dp
        fixed = [real(st%xm, dp), real(st%xn, dp), 0.25_dp, 0.8_dp]
        x = [reshape(st%rmnc, [n]), reshape(st%zmns, [n]), reshape(st%lmns, [n]), &
             st%iotas, st%phi(st%ns - 1)]
    end subroutine pack_state

    !> One random factor per harmonic. Radially rough directions change the
    !> derivatives in s, and with them the field, too much for differences.
    subroutine smooth_direction()
        real(dp) :: factor(st%mnmax, 3)
        integer :: i, j, n

        call random_number(factor)
        n = st%mnmax*st%ns
        do i = 1, 3
            do j = 0, st%ns - 1
                xd((i - 1)*n + j*st%mnmax + 1:(i - 1)*n + (j + 1)*st%mnmax) = &
                    (factor(:, i) - 0.5_dp) &
                    *x((i - 1)*n + j*st%mnmax + 1:(i - 1)*n + (j + 1)*st%mnmax)
            end do
        end do
        xd(3*n + 1:) = 0.3_dp*x(3*n + 1:)
    end subroutine smooth_direction

    !> Fourth-order differences: truncation (h**4 = 1.6e-11 times the fifth
    !> derivative) and round-off (1e-15/h) stay below 1e-8.
    subroutine check_differences()
        real(dp), parameter :: H = 2.0e-3_dp
        real(dp), parameter :: WEIGHT(4) = [1.0_dp, -8.0_dp, 8.0_dp, -1.0_dp]/12.0_dp
        integer, parameter :: STEP(4) = [-2, -1, 1, 2]
        real(dp) :: d(NY), shifted(NY), err
        integer :: i, first, last

        d = 0.0_dp
        do i = 1, 4
            code = value(x + STEP(i)*H*xd, shifted)
            call check(code == 0, 'shifted value')
            d = d + WEIGHT(i)*shifted/H
        end do
        do i = 1, 6
            first = OFFSET(i) + 1
            last = OFFSET(i + 1)
            err = maxval(abs(d(first:last) - yd(first:last)))/maxval(abs(yd(first:last)))
            print '(a,i0,a,es9.2)', 'output ', i, ': JVP against differences ', err
            call check(err < 1.0e-8_dp, 'JVP against differences')
        end do
    end subroutine check_differences

    function input_pointers(a, b) result(p)
        real(dp), intent(in), target :: a(:), b(:)
        type(c_ptr) :: p(8)
        integer :: n

        n = st%ns*st%mnmax
        p = [c_loc(a(1)), c_loc(a(st%mnmax + 1)), c_loc(a(2*st%mnmax + 1)), &
             c_loc(b(1)), c_loc(b(n + 1)), c_loc(b(2*n + 1)), c_loc(b(3*n + 1)), &
             c_loc(b(nx))]
    end function input_pointers

    function output_pointers(a) result(p)
        real(dp), intent(in), target :: a(:)
        type(c_ptr) :: p(6)
        integer :: i

        p = [(c_loc(a(OFFSET(i) + 1)), i=1, 6)]
    end function output_pointers

    integer function value(a, b)
        real(dp), intent(in), target :: a(:)
        real(dp), intent(inout), target :: b(:)

        message = ''
        value = libneo_boozer_spectrum_value(ints, input_pointers(fixed, a), &
            output_pointers(b), message, int(len(message), c_size_t))
        call trim_message()
    end function value

    integer function jvp(a, ad, b, bd)
        real(dp), intent(in), target :: a(:), ad(:)
        real(dp), intent(inout), target :: b(:), bd(:)

        jvp = libneo_boozer_spectrum_jvp(ints, input_pointers(fixed, a), &
            input_pointers(zero, ad), output_pointers(b), output_pointers(bd), message, &
            int(len(message), c_size_t))
        call trim_message()
    end function jvp

    integer function vjp(a, bb, ab)
        real(dp), intent(in), target :: a(:), bb(:)
        real(dp), intent(inout), target :: ab(:)

        vjp = libneo_boozer_spectrum_vjp(ints, input_pointers(fixed, a), &
            output_pointers(bb), input_pointers(work, ab), message, &
            int(len(message), c_size_t))
        call trim_message()
    end function vjp

    subroutine trim_message()
        integer :: n

        n = index(message, c_null_char)
        if (n > 0) message(n:) = ''
    end subroutine trim_message

    subroutine check_value()
        type(boozer_ad_context_t) :: ctx
        type(boozer_spectrum_t) :: sp
        real(dp) :: ref(NY)

        call boozer_ad_init(ctx, trim(dir)//'/desc_boozer.h5', MBOZ, NBOZ)
        call boozer_ad_primal(ctx, [0.25_dp, 0.8_dp], sp)
        ref = [reshape(sp%bmnc, [MNBOZ*NSURF]), reshape(sp%numns, [MNBOZ*NSURF]), &
               reshape(sp%gradsmnc, [MNBOZ*NSURF]), sp%iota, sp%g, sp%i]
        call check(all(y == ref), 'value against the file')
    end subroutine check_value

    subroutine check_rejected()
        integer(c_int64_t) :: saved(6)

        saved = ints
        fixed(nfix) = 1.5_dp
        code = value(x, unused)
        call check(code == 1 .and. index(message, '(0, 1]') > 0, 's outside the plasma')
        fixed(nfix) = 0.8_dp
        ints(1) = 3
        code = value(x, unused)
        call check(code == 1, 'too few surfaces')
        ints = saved
        zero(1) = 1.0_dp
        code = jvp(x, xd, unused, unused)
        call check(code == 4, 'derivative in xm')
        zero(1) = 0.0_dp
    end subroutine check_rejected

    subroutine check_registry()
        type(mesh_equilibrium_t) :: mesh
        class(equilibrium_t), allocatable :: found
        type(vmec_state_t) :: copy
        character(len=:), allocatable :: text
        type(boozer_ad_context_t) :: ctx
        type(boozer_spectrum_t) :: sp

        call mesh%set_state(st)
        call register_equilibrium('live', mesh)
        call open_equilibrium('live', found, text)
        call check(len(text) == 0, 'registered name')
        call found%state(copy)
        call check(all(copy%zmns == st%zmns) .and. all(copy%phi == st%phi), &
                   'registered state')
        call boozer_ad_init(ctx, 'live', MBOZ, NBOZ)
        call boozer_ad_primal(ctx, [0.25_dp, 0.8_dp], sp)
        call check(all(reshape(sp%bmnc, [MNBOZ*NSURF]) == y(:OFFSET(2))), &
                   'spectrum of the registered state')
        call release_equilibrium('live')
        call open_equilibrium('live', found, text)
        call check(len(text) > 0, 'released name')
    end subroutine check_registry

    subroutine check(ok, label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label

        if (ok) return
        print *, 'FAIL: ', label
        failed = .true.
    end subroutine check

end program test_boozer_operation
