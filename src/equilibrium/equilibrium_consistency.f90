!> Radial current of an equilibrium file.
!>
!> An equilibrium has no current across its surfaces, since J x B = grad p. A file with too
!> few modes of lambda has one, and it changes the radial drift of a guiding centre by
!>
!>     v_par**2/(Omega B) (d_theta B_phi - d_phi B_theta)/sqrt(g).
!>
!> The two constructions of Boozer coordinates then differ. The Jacobian route keeps the
!> length element B dl of the field lines, and the covariant route does not.
module equilibrium_consistency
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: vmec_state_t

    implicit none
    private

    public :: radial_current_drift, surface_metric, surface_field_strength, &
              current_falls

    !> Two quasi-axisymmetric files above it lost 20 to 40 % more alpha particles than with
    !> enough modes. Below it more modes did not change the losses.
    real(dp), parameter, public :: LARGE_RADIAL_CURRENT = 0.01_dp

    integer, parameter :: SURFACES = 10
    real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)

contains

    !> Radial drift by the radial current relative to the grad-B drift, root mean square
    !> over the plasma, from the harmonics on the half mesh.
    function radial_current_drift(st) result(ratio)
        type(vmec_state_t), intent(in) :: st
        real(dp) :: ratio
        real(dp), allocatable :: d_theta(:, :), d_phi(:, :)
        real(dp) :: part(2, SURFACES)
        integer :: n_max, n_theta, n_phi, k

        ! The covariant components are products of three amplitudes over the Jacobian.
        n_max = maxval(abs(st%xn))/st%nfp
        n_theta = 6*maxval(abs(st%xm)) + 5
        n_phi = merge(6*n_max + 5, 1, n_max > 0)
        allocate (d_theta(n_theta, n_theta), d_phi(n_phi, n_phi))
        call differentiation(1, d_theta)
        call differentiation(st%nfp, d_phi)
        !$omp parallel do schedule(dynamic)
        do k = 1, SURFACES
            call surface_drifts(st, max(2, nint((k - 0.5_dp)/SURFACES*(st%ns - 1) &
                                                + 0.5_dp)), d_theta, d_phi, part(:, k))
        end do
        !$omp end parallel do
        ratio = sqrt(sum(part(1, :))/max(sum(part(2, :)), tiny(1.0_dp)))
    end function radial_current_drift

    !> Whether the radial current of solved is smaller than that of st on every surface whose
    !> lambda was solved. The grid is not the one of the solution, so that a lambda which
    !> fits only its own grid, as next to crossing surfaces, does not pass.
    logical function current_falls(st, solved)
        type(vmec_state_t), intent(in) :: st, solved
        real(dp), allocatable :: d_theta(:, :), d_phi(:, :)
        real(dp) :: before(2), after(2)
        integer :: n_max, n_theta, n_phi, j

        n_max = maxval(abs(solved%xn))/solved%nfp
        n_theta = 8*maxval(abs(solved%xm)) + 7
        n_phi = merge(8*n_max + 7, 1, n_max > 0)
        allocate (d_theta(n_theta, n_theta), d_phi(n_phi, n_phi))
        call differentiation(1, d_theta)
        call differentiation(st%nfp, d_phi)
        current_falls = .true.
        !$omp parallel do schedule(dynamic) private(before, after) &
        !$omp& reduction(.and.:current_falls)
        do j = 2, st%ns - 1
            call surface_drifts(st, j, d_theta, d_phi, before)
            call surface_drifts(solved, j, d_theta, d_phi, after)
            current_falls = current_falls .and. after(1) < before(1)
        end do
        !$omp end parallel do
    end function current_falls

    !> Volume integrals of the squared drifts by the radial current and by grad B per ds at
    !> s = (j - 1/2)/(ns - 1), with a common factor.
    subroutine surface_drifts(st, j, d_theta, d_phi, square)
        type(vmec_state_t), intent(in) :: st
        integer, intent(in) :: j
        real(dp), intent(in) :: d_theta(:, :), d_phi(:, :)
        real(dp), intent(out) :: square(2)
        real(dp), allocatable :: a(:, :, :)
        real(dp), allocatable, dimension(:, :) :: sqg, up_t, up_p, B_theta, B_phi, log_B, &
                                                  current, gradient
        integer :: nt, np

        nt = size(d_theta, 1)
        np = size(d_phi, 1)
        allocate (a(nt, np, 3), sqg(nt, np), up_t(nt, np), up_p(nt, np), B_theta(nt, np), &
                  B_phi(nt, np), log_B(nt, np), current(nt, np), gradient(nt, np))
        call surface_metric(st, j, a, sqg)
        ! sqrt(g) B^theta and sqrt(g) B^phi over psi'
        call synthesize(st, st%lmnc(:, j), st%lmns(:, j), 0, -1, up_t)
        call synthesize(st, st%lmnc(:, j), st%lmns(:, j), 1, 0, up_p)
        up_t = st%iotas(j) + up_t
        up_p = 1.0_dp + up_p
        B_theta = a(:, :, 1)*up_t + a(:, :, 2)*up_p
        B_phi = a(:, :, 2)*up_t + a(:, :, 3)*up_p
        log_B = 0.5_dp*log((up_t*B_theta + up_p*B_phi)/sqg)
        current = matmul(d_theta, B_phi) - matmul(B_theta, transpose(d_phi))
        gradient = B_theta*matmul(log_B, transpose(d_phi)) - B_phi*matmul(d_theta, log_B)
        ! (drift/(sqrt(g) B))**2 times the volume element sqrt(g)
        sqg = exp(-2.0_dp*log_B)/sqg
        square = [sum(sqg*current**2), sum(sqg*gradient**2)]/size(sqg)
    end subroutine surface_drifts

    !> |B| at s = (j - 1/2)/(ns - 1) on a uniform grid of theta and of one field period of phi.
    subroutine surface_field_strength(st, j, B)
        type(vmec_state_t), intent(in) :: st
        integer, intent(in) :: j
        real(dp), intent(out) :: B(:, :)
        real(dp), allocatable :: a(:, :, :)
        real(dp), allocatable, dimension(:, :) :: sqg, up_t, up_p

        allocate (a(size(B, 1), size(B, 2), 3))
        allocate (sqg, up_t, up_p, mold=B)
        call surface_metric(st, j, a, sqg)
        call synthesize(st, st%lmnc(:, j), st%lmns(:, j), 0, -1, up_t)
        call synthesize(st, st%lmnc(:, j), st%lmns(:, j), 1, 0, up_p)
        up_t = st%iotas(j) + up_t
        up_p = 1.0_dp + up_p
        B = abs(st%phi(st%ns - 1))/TWOPI*sqrt((a(:, :, 1)*up_t**2 &
            + 2.0_dp*a(:, :, 2)*up_t*up_p + a(:, :, 3)*up_p**2)/sqg)
    end subroutine surface_field_strength

    !> g_tt, g_tp and g_pp over |sqrt(g)| between the surfaces j - 1 and j on a uniform grid
    !> of theta and of one field period of phi.
    subroutine surface_metric(st, j, a, sqg, regular)
        type(vmec_state_t), intent(in) :: st
        integer, intent(in) :: j
        real(dp), intent(out) :: a(:, :, :)
        real(dp), intent(out), optional :: sqg(:, :)
        !> sqrt(g) has the same sign everywhere. Otherwise surfaces cross.
        logical, intent(out), optional :: regular
        real(dp), allocatable, dimension(:) :: c, s, c_s, s_s
        real(dp), allocatable, dimension(:, :) :: R, R_s, R_t, R_p, Z_s, Z_t, Z_p
        integer :: nt, np

        nt = size(a, 1)
        np = size(a, 2)
        allocate (c(st%mnmax), s(st%mnmax), c_s(st%mnmax), s_s(st%mnmax))
        allocate (R(nt, np), R_s(nt, np), R_t(nt, np), R_p(nt, np), Z_s(nt, np), &
                  Z_t(nt, np), Z_p(nt, np))
        call between_surfaces(st%rmnc, c, c_s)
        call between_surfaces(st%rmns, s, s_s)
        call synthesize(st, c, s, 0, 0, R)
        call synthesize(st, c_s, s_s, 0, 0, R_s)
        call synthesize(st, c, s, 1, 0, R_t)
        call synthesize(st, c, s, 0, 1, R_p)
        call between_surfaces(st%zmnc, c, c_s)
        call between_surfaces(st%zmns, s, s_s)
        call synthesize(st, c_s, s_s, 0, 0, Z_s)
        call synthesize(st, c, s, 1, 0, Z_t)
        call synthesize(st, c, s, 0, 1, Z_p)
        ! R_s serves as |sqrt(g)| from here on.
        R_s = R*(R_t*Z_s - R_s*Z_t)
        if (present(regular)) regular = minval(R_s)*maxval(R_s) > 0.0_dp
        R_s = abs(R_s)
        a(:, :, 1) = (R_t**2 + Z_t**2)/R_s
        a(:, :, 2) = (R_t*R_p + Z_t*Z_p)/R_s
        a(:, :, 3) = (R**2 + R_p**2 + Z_p**2)/R_s
        if (present(sqg)) sqg = R_s

    contains

        !> Value and slope between the surfaces. Odd m vary like sqrt(s) there.
        subroutine between_surfaces(x, mean, slope)
            real(dp), intent(in) :: x(:, 0:)
            real(dp), intent(out) :: mean(:), slope(:)
            real(dp) :: hs, inner, outer, root
            integer :: k, odd

            hs = 1.0_dp/(st%ns - 1)
            do k = 1, st%mnmax
                odd = modulo(st%xm(k), 2)
                outer = x(k, j)/sqrt(j*hs)**odd
                ! On the axis, odd amplitudes over sqrt(s) are extrapolated.
                inner = outer
                if (j > 1 .or. odd == 0) inner = x(k, j - 1)/sqrt((j - 1)*hs)**odd
                root = sqrt((j - 0.5_dp)*hs)**odd
                mean(k) = 0.5_dp*(inner + outer)*root
                slope(k) = (outer - inner)/hs*root + mean(k)*odd/((2*j - 1)*hs)
            end do
        end subroutine between_surfaces
    end subroutine surface_metric

    !> Sum of c cos(m theta - n phi) + s sin(m theta - n phi), or its derivative over theta
    !> (dt = 1) or phi (dphi = 1, with the opposite sign for -1).
    subroutine synthesize(st, c, s, dt, dphi, f)
        type(vmec_state_t), intent(in) :: st
        real(dp), intent(in) :: c(:), s(:)
        integer, intent(in) :: dt, dphi
        real(dp), intent(out) :: f(:, :)
        complex(dp), allocatable :: amplitude(:, :), e_theta(:, :), e_phi(:, :)
        integer :: k, l, m, n, m_max, n_max, nt, np

        nt = size(f, 1)
        np = size(f, 2)
        m_max = maxval(abs(st%xm))
        n_max = maxval(abs(st%xn))/st%nfp
        allocate (amplitude(0:m_max, -n_max:n_max), source=(0.0_dp, 0.0_dp))
        allocate (e_theta(nt, 0:m_max), e_phi(-n_max:n_max, np))
        do k = 1, st%mnmax
            m = st%xm(k)
            n = st%xn(k)/st%nfp
            amplitude(m, n) = cmplx(c(k), -s(k), dp)
            if (dt == 1) amplitude(m, n) = amplitude(m, n)*cmplx(0.0_dp, m, dp)
            if (dphi /= 0) amplitude(m, n) = amplitude(m, n) &
                                             *cmplx(0.0_dp, -dphi*st%xn(k), dp)
        end do
        do m = 0, m_max
            e_theta(:, m) = [(exp(cmplx(0.0_dp, TWOPI*m*(l - 1)/nt, dp)), l=1, nt)]
        end do
        do l = 1, np
            e_phi(:, l) = [(exp(cmplx(0.0_dp, -TWOPI*n*(l - 1)/np, dp)), n=-n_max, n_max)]
        end do
        f = real(matmul(e_theta, matmul(amplitude, e_phi)), dp)
    end subroutine synthesize

    !> Derivative of the trigonometric interpolant on an odd number of points of 2 pi/nfp.
    pure subroutine differentiation(nfp, d)
        integer, intent(in) :: nfp
        real(dp), intent(out) :: d(:, :)
        integer :: i, j, n

        n = size(d, 1)
        d = 0.0_dp
        do j = 1, n
            do i = 1, n
                if (i /= j) d(i, j) = 0.5_dp*nfp*(1 - 2*modulo(i - j, 2)) &
                                      /sin(0.5_dp*TWOPI*(i - j)/n)
            end do
        end do
    end subroutine differentiation

end module equilibrium_consistency
