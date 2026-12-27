!> lambda of an equilibrium file from its surfaces and iota.
!>
!> On a surface with the metric g and the Jacobian sqrt(g), the field
!>
!>     sqrt(g) B^theta = psi' (iota - d_phi lambda), sqrt(g) B^phi = psi' (1 + d_theta lambda)
!>
!> has no radial current if lambda minimizes the integral of B**2 sqrt(g) over the angles.
!> Every file field exceeds that minimum by the integral of |delta B|**2 sqrt(g), so the
!> difference of the two integrals is the exact error of the field for these surfaces.
!> VMEC takes as few modes for lambda as for R and Z. This solution takes more.
module equilibrium_lambda
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: vmec_state_t

    implicit none
    private

    public :: solve_lambda, register_consistent_equilibrium

    real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)

contains

    !> Opens file and registers it under name with lambda from solve_lambda. field_error is
    !> the root mean square of delta B relative to B over the plasma.
    subroutine register_consistent_equilibrium(file, name, field_error)
        use equilibrium_base, only: equilibrium_t
        use equilibrium_files, only: open_equilibrium, register_equilibrium
        use equilibrium_mesh, only: mesh_equilibrium_t
        character(len=*), intent(in) :: file, name
        real(dp), intent(out), optional :: field_error
        class(equilibrium_t), allocatable :: source
        type(mesh_equilibrium_t) :: solved
        type(vmec_state_t) :: st
        real(dp) :: error

        call open_equilibrium(trim(file), source)
        call source%state(st)
        call solve_lambda(st, error)
        call solved%set_state(st)
        solved%phiedge = source%phiedge
        call register_equilibrium(name, solved)
        if (present(field_error)) field_error = error
    end subroutine register_consistent_equilibrium

    !> Replaces lambda. The mode list grows to half as many modes again and three more in
    !> both angles, with the additional amplitudes of R and Z zero.
    subroutine solve_lambda(st, field_error)
        type(vmec_state_t), intent(inout) :: st
        real(dp), intent(out) :: field_error
        type(vmec_state_t) :: wide
        real(dp) :: excess, energy, part(2)
        integer :: j

        call widen(st, wide)
        excess = 0.0_dp
        energy = 0.0_dp
        !$omp parallel do schedule(dynamic) private(part) reduction(+:excess, energy)
        ! The first surface keeps its lambda, since its metric is extrapolated from the second.
        do j = 2, st%ns - 1
            call solve_surface(wide, j, part)
            excess = excess + part(1)
            energy = energy + part(2)
        end do
        !$omp end parallel do
        field_error = sqrt(max(excess, 0.0_dp)/energy)
        st = wide
    end subroutine solve_lambda

    subroutine widen(st, wide)
        type(vmec_state_t), intent(in) :: st
        type(vmec_state_t), intent(out) :: wide
        integer, allocatable :: at(:)
        integer :: m_max, n_max, k, m, n

        m_max = maxval(abs(st%xm))
        n_max = maxval(abs(st%xn))/st%nfp
        m_max = m_max + (m_max + 1)/2 + 3
        if (n_max > 0) n_max = n_max + (n_max + 1)/2 + 3
        wide = st
        wide%mnmax = n_max + 1 + m_max*(2*n_max + 1)
        deallocate (wide%xm, wide%xn, wide%rmnc, wide%rmns, wide%zmnc, wide%zmns, &
                    wide%lmnc, wide%lmns)
        allocate (wide%xm(wide%mnmax), wide%xn(wide%mnmax), at(st%mnmax))
        k = 0
        do m = 0, m_max
            do n = merge(0, -n_max, m == 0), n_max
                k = k + 1
                wide%xm(k) = m
                wide%xn(k) = n*st%nfp
            end do
        end do
        do k = 1, st%mnmax
            n = st%xn(k)/st%nfp
            at(k) = n + 1
            if (st%xm(k) > 0) at(k) = n_max + 1 + (st%xm(k) - 1)*(2*n_max + 1) + n + n_max + 1
        end do
        call spread_modes(st%rmnc, wide%rmnc)
        call spread_modes(st%rmns, wide%rmns)
        call spread_modes(st%zmnc, wide%zmnc)
        call spread_modes(st%zmns, wide%zmns)
        call spread_modes(st%lmnc, wide%lmnc)
        call spread_modes(st%lmns, wide%lmns)

    contains

        subroutine spread_modes(x, y)
            real(dp), intent(in) :: x(:, 0:)
            real(dp), allocatable, intent(out) :: y(:, :)

            allocate (y(wide%mnmax, 0:st%ns - 1), source=0.0_dp)
            y(at, :) = x
        end subroutine spread_modes
    end subroutine widen

    !> lambda between the surfaces j - 1 and j. part returns the excess of the energy of the
    !> file and the energy, both with the factor psi'**2.
    subroutine solve_surface(st, j, part)
        use equilibrium_consistency, only: surface_metric
        type(vmec_state_t), intent(inout) :: st
        integer, intent(in) :: j
        real(dp), intent(out) :: part(2)
        !> Fourier coefficients <a cos(k theta - l nfp phi)> and with sin of g_tt/sqrt(g),
        !> g_tp/sqrt(g) and g_pp/sqrt(g).
        real(dp), allocatable :: a(:, :, :), fc(:, :, :), fs(:, :, :)
        real(dp), allocatable :: matrix(:, :), rhs(:), old(:), m(:), n(:)
        integer, allocatable :: l(:)
        integer :: k, i, m_max, n_max, nt, np, modes, unknowns, info, half
        real(dp) :: old_energy, new_energy
        external :: dposv

        m_max = maxval(st%xm)
        n_max = maxval(abs(st%xn))/st%nfp
        nt = 6*m_max + 5
        np = merge(6*n_max + 5, 1, n_max > 0)
        allocate (a(nt, np, 3))
        call surface_metric(st, j, a)
        call coefficients

        modes = st%mnmax - 1  ! without the constant
        half = merge(2, 1, st%lasym)
        unknowns = half*modes
        allocate (m(modes), n(modes), l(modes))
        m = st%xm(2:)
        n = st%xn(2:)
        l = st%xn(2:)/st%nfp
        allocate (matrix(unknowns, unknowns), rhs(unknowns), old(unknowns))
        ! The gradient of lambda is (m, -n) cos(alpha) for the sine amplitudes and
        ! -(m, -n) sin(alpha) for the cosine amplitudes.
        do k = 1, modes
            do i = 1, k
                matrix(i, k) = 0.5_dp*(form(i, k, -1, fc) + form(i, k, 1, fc))
                if (half == 1) cycle
                matrix(modes + i, modes + k) = 0.5_dp*(form(i, k, -1, fc) - form(i, k, 1, fc))
                matrix(i, modes + k) = -0.5_dp*(form(i, k, 1, fs) + form(i, k, -1, fs))
                matrix(k, modes + i) = -0.5_dp*(form(i, k, 1, fs) - form(i, k, -1, fs))
            end do
            rhs(k) = drive(k, fc)
            if (half == 2) rhs(modes + k) = -drive(k, fs)
        end do
        old(:modes) = st%lmns(2:, j)
        if (half == 2) old(modes + 1:) = st%lmnc(2:, j)
        old_energy = energy(old)
        block
            real(dp), allocatable :: factor(:, :), x(:)
            allocate (factor, source=matrix)
            allocate (x, source=rhs)
            call dposv('U', unknowns, 1, factor, unknowns, x, unknowns, info)
            if (info /= 0) error stop 'solve_lambda: the metric is not positive definite'
            new_energy = energy(x)
            st%lmns(2:, j) = x(:modes)
            if (half == 2) st%lmnc(2:, j) = x(modes + 1:)
        end block
        part = [old_energy - new_energy, new_energy]

    contains

        !> Sum over the angles of the metric form of the two mode gradients at k +- i.
        pure real(dp) function form(i, k, sign, f)
            integer, intent(in) :: i, k, sign
            real(dp), intent(in) :: f(-2*m_max:, -2*n_max:, :)
            integer :: p, q

            p = nint(m(k)) + sign*nint(m(i))
            q = l(k) + sign*l(i)
            form = m(i)*m(k)*f(p, q, 3) + (m(i)*n(k) + n(i)*m(k))*f(p, q, 2) &
                   + n(i)*n(k)*f(p, q, 1)
        end function form

        !> Minus the form of a mode gradient and the field without lambda.
        pure real(dp) function drive(k, f)
            integer, intent(in) :: k
            real(dp), intent(in) :: f(-2*m_max:, -2*n_max:, :)
            integer :: p

            p = nint(m(k))
            drive = -(m(k)*(st%iotas(j)*f(p, l(k), 2) + f(p, l(k), 3)) &
                      + n(k)*(st%iotas(j)*f(p, l(k), 1) + f(p, l(k), 2)))
        end function drive

        real(dp) function energy(x)
            real(dp), intent(in) :: x(:)
            real(dp) :: y(size(x))
            integer :: c

            do c = 1, unknowns
                y(c) = dot_product(matrix(:c, c), x(:c)) &
                       + dot_product(matrix(c, c + 1:), x(c + 1:))
            end do
            energy = dot_product(x, y) - 2.0_dp*dot_product(x, rhs) &
                     + st%iotas(j)**2*fc(0, 0, 1) + 2.0_dp*st%iotas(j)*fc(0, 0, 2) &
                     + fc(0, 0, 3)
        end function energy

        subroutine coefficients
            real(dp) :: ct(nt, -2*m_max:2*m_max), s_t(nt, -2*m_max:2*m_max)
            real(dp) :: cp(np, -2*n_max:2*n_max), s_p(np, -2*n_max:2*n_max)
            real(dp) :: half_c(-2*m_max:2*m_max, np), half_s(-2*m_max:2*m_max, np)
            integer :: p, q

            allocate (fc(-2*m_max:2*m_max, -2*n_max:2*n_max, 3))
            allocate (fs(-2*m_max:2*m_max, -2*n_max:2*n_max, 3))
            do p = -2*m_max, 2*m_max
                ct(:, p) = [(cos(TWOPI*p*(q - 1)/nt), q=1, nt)]
                s_t(:, p) = [(sin(TWOPI*p*(q - 1)/nt), q=1, nt)]
            end do
            do p = -2*n_max, 2*n_max
                cp(:, p) = [(cos(TWOPI*p*(q - 1)/np), q=1, np)]
                s_p(:, p) = [(sin(TWOPI*p*(q - 1)/np), q=1, np)]
            end do
            do q = 1, 3
                half_c = matmul(transpose(ct), a(:, :, q))/(nt*np)
                half_s = matmul(transpose(s_t), a(:, :, q))/(nt*np)
                fc(:, :, q) = matmul(half_c, cp) + matmul(half_s, s_p)
                fs(:, :, q) = matmul(half_s, cp) - matmul(half_c, s_p)
            end do
        end subroutine coefficients
    end subroutine solve_surface

end module equilibrium_lambda
