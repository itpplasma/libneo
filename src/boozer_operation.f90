!> Boozer spectrum of an equilibrium in memory as one operation with value, JVP
!> and VJP behind the C contract fortad.op.v1, which JAX, PyTorch and Warp call
!> through the Python package fortad.
!>
!> The state follows vmec_state_t for a stellarator-symmetric equilibrium: rmnc and
!> zmns (m) on ns surfaces s_j = (j - 1)/(ns - 1), lmns and iotas on the half mesh
!> s_(j-3/2) with an unused first surface, xn including nfp, theta counterclockwise.
!> A producer (VMEC++, DESC, MILCA) supplies the state and its own derivative.
!>
!> Outputs on each requested surface s in (0, 1]: harmonics of |B| (T), of
!> nu = phi_Boozer - phi (rad) and of |grad s| (1/m) with the modes
!> m = 0..mboz-1, |n| <= nboz (n >= 0 for m = 0, n fastest), iota, and the covariant
!> components G = B_phi and I = B_theta (T m).
module boozer_operation
    use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_size_t, c_ptr, c_char, &
                                           c_null_char, c_f_pointer
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use equilibrium_base, only: vmec_state_t
    use boozer_vmec_ad, only: boozer_ad_context_t, boozer_spectrum_t, &
                              boozer_wout_tangent_t, boozer_ad_init_state, &
                              boozer_ad_primal, boozer_ad_jvp, boozer_ad_vjp, &
                              wout_tangent_alloc, spectrum_alloc

    implicit none
    private

    public :: libneo_boozer_spectrum_value, libneo_boozer_spectrum_jvp
    public :: libneo_boozer_spectrum_vjp, libneo_boozer_spectrum_describe

    integer, parameter :: OP_OK = 0, OP_INVALID_INPUT = 1, OP_DERIVATIVE_UNAVAILABLE = 4
    !> Fewest surfaces of the quintic radial splines.
    integer, parameter :: NS_MIN = 9
    character(len=*), parameter :: NL = achar(10)
    character(len=*), parameter :: DESCRIPTION = &
        'fortad.op.v1'//NL//'op libneo_boozer_spectrum'//NL//'version 1'//NL// &
        'int ns'//NL//'int mnmax'//NL//'int nsurf'//NL//'int nfp'//NL//'int mboz'//NL// &
        'int nboz'//NL// &
        'in xm real64 mnmax'//NL//'fixed xm'//NL// &
        'in xn real64 mnmax'//NL//'fixed xn'//NL// &
        'in s real64 nsurf'//NL//'fixed s'//NL// &
        'in rmnc real64 mnmax,ns'//NL//'in zmns real64 mnmax,ns'//NL// &
        'in lmns real64 mnmax,ns'//NL//'in iotas real64 ns'//NL//'in phiedge real64'//NL// &
        'out bmnc real64 nboz+1+(mboz-1)*(2*nboz+1),nsurf'//NL// &
        'out numns real64 nboz+1+(mboz-1)*(2*nboz+1),nsurf'//NL// &
        'out gradsmnc real64 nboz+1+(mboz-1)*(2*nboz+1),nsurf'//NL// &
        'out iota real64 nsurf'//NL//'out g real64 nsurf'//NL//'out i real64 nsurf'//NL// &
        'end'//NL

    type :: input_t
        real(dp), pointer, dimension(:) :: xm, xn, s, iotas
        real(dp), pointer, dimension(:, :) :: rmnc, zmns, lmns
        real(dp), pointer :: phiedge
    end type input_t

    type :: output_t
        real(dp), pointer, dimension(:, :) :: bmnc, numns, gradsmnc
        real(dp), pointer, dimension(:) :: iota, g, i
    end type output_t

contains

    integer(c_int) function libneo_boozer_spectrum_value(ints, inputs, outputs, message, &
                                                         capacity) &
            bind(c, name='libneo_boozer_spectrum_value') result(code)
        integer(c_int64_t), intent(in) :: ints(6)
        type(c_ptr), intent(in) :: inputs(8), outputs(6)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(boozer_ad_context_t) :: ctx
        type(boozer_spectrum_t) :: spectrum
        type(input_t) :: x

        call prepare(ints, inputs, ctx, x, code, message, capacity)
        if (code /= OP_OK) return
        call boozer_ad_primal(ctx, x%s, spectrum)
        call store(ints, outputs, spectrum)
    end function libneo_boozer_spectrum_value

    integer(c_int) function libneo_boozer_spectrum_jvp(ints, inputs, input_tangents, &
                                                       outputs, output_tangents, message, &
                                                       capacity) &
            bind(c, name='libneo_boozer_spectrum_jvp') result(code)
        integer(c_int64_t), intent(in) :: ints(6)
        type(c_ptr), intent(in) :: inputs(8), input_tangents(8), outputs(6), &
                                   output_tangents(6)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(boozer_ad_context_t) :: ctx
        type(boozer_wout_tangent_t) :: tangent
        type(boozer_spectrum_t) :: spectrum, spectrum_d
        type(input_t) :: x, xd

        call prepare(ints, inputs, ctx, x, code, message, capacity)
        if (code /= OP_OK) return
        call associate_input(ints, input_tangents, xd)
        if (any(xd%xm /= 0.0_dp) .or. any(xd%xn /= 0.0_dp) .or. any(xd%s /= 0.0_dp)) then
            code = OP_DERIVATIVE_UNAVAILABLE
            call put(message, capacity, &
                     'libneo_boozer_spectrum: no derivative in xm, xn and s')
            return
        end if
        call wout_tangent_alloc(ctx, tangent)
        tangent%rmnc = xd%rmnc
        tangent%zmns = xd%zmns
        tangent%lmns = xd%lmns
        tangent%iotas = xd%iotas
        tangent%phiedge = xd%phiedge
        call boozer_ad_jvp(ctx, x%s, tangent, spectrum, spectrum_d)
        call store(ints, outputs, spectrum)
        call store(ints, output_tangents, spectrum_d)
    end function libneo_boozer_spectrum_jvp

    integer(c_int) function libneo_boozer_spectrum_vjp(ints, inputs, output_cotangents, &
                                                       input_cotangents, message, &
                                                       capacity) &
            bind(c, name='libneo_boozer_spectrum_vjp') result(code)
        integer(c_int64_t), intent(in) :: ints(6)
        type(c_ptr), intent(in) :: inputs(8), output_cotangents(6), input_cotangents(8)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(boozer_ad_context_t) :: ctx
        type(boozer_wout_tangent_t) :: adjoint
        type(boozer_spectrum_t) :: spectrum_b
        type(input_t) :: x, xb
        type(output_t) :: yb

        call prepare(ints, inputs, ctx, x, code, message, capacity)
        if (code /= OP_OK) return
        call associate_output(ints, output_cotangents, yb)
        call spectrum_alloc(ctx, size(x%s), spectrum_b)
        spectrum_b%bmnc = yb%bmnc
        spectrum_b%numns = yb%numns
        spectrum_b%gradsmnc = yb%gradsmnc
        spectrum_b%iota = yb%iota
        spectrum_b%g = yb%g
        spectrum_b%i = yb%i
        call boozer_ad_vjp(ctx, x%s, spectrum_b, adjoint)
        call associate_input(ints, input_cotangents, xb)
        xb%xm = 0.0_dp
        xb%xn = 0.0_dp
        xb%s = 0.0_dp
        xb%rmnc = adjoint%rmnc
        xb%zmns = adjoint%zmns
        xb%lmns = adjoint%lmns
        xb%iotas = adjoint%iotas
        xb%phiedge = adjoint%phiedge
    end function libneo_boozer_spectrum_vjp

    integer(c_int) function libneo_boozer_spectrum_describe(buffer, capacity, required) &
            bind(c, name='libneo_boozer_spectrum_describe') result(code)
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required

        required = len(DESCRIPTION) + 1
        code = 1
        if (capacity < required) return
        call put(buffer, capacity, DESCRIPTION)
        code = 0
    end function libneo_boozer_spectrum_describe

    subroutine prepare(ints, inputs, ctx, x, code, message, capacity)
        integer(c_int64_t), intent(in) :: ints(6)
        type(c_ptr), intent(in) :: inputs(8)
        type(boozer_ad_context_t), intent(out) :: ctx
        type(input_t), intent(out) :: x
        integer(c_int), intent(out) :: code
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), intent(in) :: capacity
        type(vmec_state_t) :: st
        integer :: n

        code = OP_INVALID_INPUT
        if (ints(1) < NS_MIN .or. any(ints(2:5) < 1) .or. ints(6) < 0 &
            .or. any(ints > huge(1))) then
            call put(message, capacity, 'libneo_boozer_spectrum: needs ns >= 9, mnmax, '// &
                     'nsurf, nfp, mboz >= 1 and nboz >= 0')
            return
        end if
        call associate_input(ints, inputs, x)
        if (any(x%xm < 0.0_dp) .or. any(x%xm /= anint(x%xm)) .or. &
            any(modulo(x%xn, real(ints(4), dp)) /= 0.0_dp)) then
            call put(message, capacity, 'libneo_boozer_spectrum: xm must be integers '// &
                     '>= 0 and xn multiples of nfp')
            return
        end if
        if (any(.not. (x%s > 0.0_dp .and. x%s <= 1.0_dp))) then
            call put(message, capacity, 'libneo_boozer_spectrum: s must lie in (0, 1]')
            return
        end if
        if (.not. (all(ieee_is_finite(x%rmnc)) .and. all(ieee_is_finite(x%zmns)) .and. &
                   all(ieee_is_finite(x%lmns(:, 2:))) .and. &
                   all(ieee_is_finite(x%iotas(2:))) .and. ieee_is_finite(x%phiedge))) then
            call put(message, capacity, 'libneo_boozer_spectrum: the state is not finite')
            return
        end if
        if (x%phiedge == 0.0_dp) then
            call put(message, capacity, 'libneo_boozer_spectrum: phiedge is zero')
            return
        end if

        n = int(ints(1)) - 1
        st%ns = n + 1
        st%mnmax = int(ints(2))
        st%nfp = int(ints(4))
        allocate (st%xm(st%mnmax), st%xn(st%mnmax))
        st%xm = nint(x%xm)
        st%xn = nint(x%xn)
        allocate (st%rmnc(st%mnmax, 0:n), st%zmns(st%mnmax, 0:n), st%lmns(st%mnmax, 0:n))
        allocate (st%rmns(st%mnmax, 0:n), st%zmnc(st%mnmax, 0:n), st%lmnc(st%mnmax, 0:n), &
                  source=0.0_dp)
        allocate (st%phi(0:n), st%iotas(0:n), st%presf(0:n), source=0.0_dp)
        st%rmnc = x%rmnc
        st%zmns = x%zmns
        st%lmns(:, 0) = 0.0_dp
        st%lmns(:, 1:) = x%lmns(:, 2:)
        st%iotas(1:) = x%iotas(2:)
        st%phi(n) = x%phiedge
        call boozer_ad_init_state(ctx, st, int(ints(5)), int(ints(6)))
        code = OP_OK
        call put(message, capacity, '')
    end subroutine prepare

    subroutine associate_input(ints, pointers, x)
        integer(c_int64_t), intent(in) :: ints(6)
        type(c_ptr), intent(in) :: pointers(8)
        type(input_t), intent(out) :: x

        call c_f_pointer(pointers(1), x%xm, [ints(2)])
        call c_f_pointer(pointers(2), x%xn, [ints(2)])
        call c_f_pointer(pointers(3), x%s, [ints(3)])
        call c_f_pointer(pointers(4), x%rmnc, [ints(2), ints(1)])
        call c_f_pointer(pointers(5), x%zmns, [ints(2), ints(1)])
        call c_f_pointer(pointers(6), x%lmns, [ints(2), ints(1)])
        call c_f_pointer(pointers(7), x%iotas, [ints(1)])
        call c_f_pointer(pointers(8), x%phiedge)
    end subroutine associate_input

    subroutine associate_output(ints, pointers, y)
        integer(c_int64_t), intent(in) :: ints(6)
        type(c_ptr), intent(in) :: pointers(6)
        type(output_t), intent(out) :: y
        integer(c_int64_t) :: mnboz

        mnboz = ints(6) + 1 + (ints(5) - 1)*(2*ints(6) + 1)
        call c_f_pointer(pointers(1), y%bmnc, [mnboz, ints(3)])
        call c_f_pointer(pointers(2), y%numns, [mnboz, ints(3)])
        call c_f_pointer(pointers(3), y%gradsmnc, [mnboz, ints(3)])
        call c_f_pointer(pointers(4), y%iota, [ints(3)])
        call c_f_pointer(pointers(5), y%g, [ints(3)])
        call c_f_pointer(pointers(6), y%i, [ints(3)])
    end subroutine associate_output

    subroutine store(ints, pointers, spectrum)
        integer(c_int64_t), intent(in) :: ints(6)
        type(c_ptr), intent(in) :: pointers(6)
        type(boozer_spectrum_t), intent(in) :: spectrum
        type(output_t) :: y

        call associate_output(ints, pointers, y)
        y%bmnc = spectrum%bmnc
        y%numns = spectrum%numns
        y%gradsmnc = spectrum%gradsmnc
        y%iota = spectrum%iota
        y%g = spectrum%g
        y%i = spectrum%i
    end subroutine store

    !> Null-terminated text, cut to the capacity.
    subroutine put(buffer, capacity, text)
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), intent(in) :: capacity
        character(len=*), intent(in) :: text
        integer :: k, n

        if (capacity < 1) return
        n = int(min(int(len(text), c_size_t), capacity - 1))
        do k = 1, n
            buffer(k) = text(k:k)
        end do
        buffer(n + 1) = c_null_char
    end subroutine put

end module boozer_operation
