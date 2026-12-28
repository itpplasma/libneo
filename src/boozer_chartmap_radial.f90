module boozer_chartmap_radial
    !> Covariant radial component of B from the geometry of a Boozer map.
    !>
    !> A Boozer map stores the covariant angular components B_theta and B_phi, which
    !> are flux functions, but not the radial one. It follows from the geometry: in
    !> Boozer coordinates B = B^phi (e_phi + iota e_theta), and B.B = B^phi (B_phi +
    !> iota B_theta) gives B^phi, so that
    !>
    !>   B_rho = e_rho . (e_phi + iota e_theta) B^2/(B_phi + iota B_theta).
    !>
    !> This holds for either handedness of the coordinates and with a radial current.

    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_chartmap_types, only: boozer_chartmap_data_t
    use spl_three_to_five_sub, only: spl_per, spl_reg

    implicit none
    private
    public :: radial_field_from_geometry

contains

    subroutine radial_field_from_geometry(d, iota, radial_order, angular_order, &
            b_rho, grad_s)
        type(boozer_chartmap_data_t), intent(in) :: d
        real(dp), intent(in) :: iota(:) !< on d%rho
        integer, intent(in) :: radial_order, angular_order
        !> With the periodic end planes of d%Bmod, in units of B times length.
        real(dp), intent(out) :: b_rho(:, :, :)
        real(dp), intent(out) :: grad_s(:, :, :) !< |grad s|, 1/length

        !> R, phi - (+-1)*zeta and Z: periodic in both angles, unlike x and y.
        real(dp), allocatable :: cyl(:, :, :, :), e_rho(:, :, :, :), e_theta(:, :, :, :), &
            e_phi(:, :, :, :)
        real(dp) :: winding, metric(3), along(3), normal(3), denominator, bmod2
        integer :: i, j, k, iq

        if (.not. (allocated(d%x) .and. allocated(d%y) .and. allocated(d%z))) &
            error stop 'the radial field of a Boozer map needs its geometry x, y, z'

        allocate (cyl(d%n_rho, d%n_theta, d%n_phi, 3))
        allocate (e_rho, e_theta, e_phi, mold=cyl)
        call periodic_cylindrical(d, cyl, winding)

        !$omp parallel do collapse(2) private(iq, j, k)
        do iq = 1, 3
            do k = 1, d%n_phi
                do j = 1, d%n_theta
                    call line_derivative(cyl(:, j, k, iq), d%h_rho, .false., radial_order, &
                        e_rho(:, j, k, iq))
                end do
            end do
        end do
        !$omp parallel do collapse(2) private(iq, i, k)
        do iq = 1, 3
            do k = 1, d%n_phi
                do i = 1, d%n_rho
                    call line_derivative(cyl(i, :, k, iq), d%h_theta, .true., angular_order, &
                        e_theta(i, :, k, iq))
                end do
            end do
        end do
        !$omp parallel do collapse(2) private(iq, i, j)
        do iq = 1, 3
            do j = 1, d%n_theta
                do i = 1, d%n_rho
                    call line_derivative(cyl(i, j, :, iq), d%h_phi, .true., angular_order, &
                        e_phi(i, j, :, iq))
                end do
            end do
        end do
        e_phi(:, :, :, 2) = e_phi(:, :, :, 2) + winding

        !$omp parallel do private(i, j, k, metric, along, normal, denominator, bmod2)
        do k = 1, d%n_phi
            do j = 1, d%n_theta
                do i = 1, d%n_rho
                    metric = [1.0_dp, cyl(i, j, k, 1)**2, 1.0_dp]
                    along = e_phi(i, j, k, :) + iota(i)*e_theta(i, j, k, :)
                    bmod2 = d%Bmod(i, j, k)**2
                    denominator = d%B_phi(i) + iota(i)*d%B_theta(i)
                    b_rho(i, j, k) = bmod2/denominator &
                        *sum(metric*e_rho(i, j, k, :)*along)
                    normal = cylindrical_cross(e_theta(i, j, k, :), e_phi(i, j, k, :), &
                        cyl(i, j, k, 1))
                    ! The Jacobian of (s, theta, phi) is torflux/B^phi.
                    grad_s(i, j, k) = sqrt(sum(normal**2)) &
                        *abs(bmod2/(denominator*d%torflux))
                end do
            end do
        end do
    end subroutine radial_field_from_geometry

    !> R, phi - winding*zeta and Z with periodic end planes. winding = -1 for a map
    !> whose zeta runs against the geometric toroidal angle.
    subroutine periodic_cylindrical(d, cyl, winding)
        type(boozer_chartmap_data_t), intent(in) :: d
        real(dp), intent(out) :: cyl(:, :, :, :)
        real(dp), intent(out) :: winding

        integer :: i, j, k, nt, np
        real(dp) :: step, turn, zeta
        real(dp), allocatable :: shift(:, :, :)

        nt = d%n_theta - 1
        np = d%n_phi - 1
        turn = 0.0_dp
        do k = 2, np
            turn = turn + atan2( &
                d%x(1, 1, k - 1)*d%y(1, 1, k) - d%y(1, 1, k - 1)*d%x(1, 1, k), &
                d%x(1, 1, k - 1)*d%x(1, 1, k) + d%y(1, 1, k - 1)*d%y(1, 1, k))
        end do
        winding = sign(1.0_dp, turn)

        allocate (shift(d%n_rho, nt, np))
        do k = 1, np
            zeta = winding*d%h_phi*real(k - 1, dp)
            shift(:, :, k) = atan2(d%y(:, :, k)*cos(zeta) - d%x(:, :, k)*sin(zeta), &
                d%x(:, :, k)*cos(zeta) + d%y(:, :, k)*sin(zeta))
        end do
        ! Continue the angle from point to point, so that no branch cut remains.
        do k = 1, np
            do j = 1, nt
                do i = 1, d%n_rho
                    if (i > 1) then
                        step = shift(i, j, k) - shift(i - 1, j, k)
                    else if (j > 1) then
                        step = shift(i, j, k) - shift(i, j - 1, k)
                    else if (k > 1) then
                        step = shift(i, j, k) - shift(i, j, k - 1)
                    else
                        step = 0.0_dp
                    end if
                    shift(i, j, k) = shift(i, j, k) &
                        - 8.0_dp*atan(1.0_dp)*anint(step/(8.0_dp*atan(1.0_dp)))
                end do
            end do
        end do

        cyl(:, 1:nt, 1:np, 1) = sqrt(d%x**2 + d%y**2)
        cyl(:, 1:nt, 1:np, 2) = shift
        cyl(:, 1:nt, 1:np, 3) = d%z
        cyl(:, nt + 1, 1:np, :) = cyl(:, 1, 1:np, :)
        cyl(:, :, np + 1, :) = cyl(:, :, 1, :)
    end subroutine periodic_cylindrical

    !> Derivative at the nodes of the spline through them.
    subroutine line_derivative(values, h, periodic, order, derivative)
        real(dp), intent(in) :: values(:), h
        logical, intent(in) :: periodic
        integer, intent(in) :: order
        real(dp), intent(out) :: derivative(:)

        real(dp) :: coeff(0:order, size(values))

        coeff(0, :) = values
        if (periodic) then
            call spl_per(order, size(values), h, coeff)
        else
            call spl_reg(order, size(values), h, coeff)
        end if
        derivative = coeff(1, :)
        ! The last node has no interval of its own.
        if (periodic) then
            derivative(size(values)) = derivative(1)
        else
            derivative(size(values)) = end_slope(coeff(:, size(values) - 1), h)
        end if
    end subroutine line_derivative

    pure real(dp) function end_slope(c, h) result(slope)
        real(dp), intent(in) :: c(0:), h
        integer :: n

        slope = 0.0_dp
        do n = ubound(c, 1), 1, -1
            slope = slope*h + real(n, dp)*c(n)
        end do
    end function end_slope

    !> Cross product of vectors given by their components (dR, dphi, dZ), in the local
    !> orthonormal frame.
    pure function cylindrical_cross(a, b, r) result(c)
        real(dp), intent(in) :: a(3), b(3), r
        real(dp) :: c(3)

        c = [r*(a(2)*b(3) - a(3)*b(2)), a(3)*b(1) - a(1)*b(3), r*(a(1)*b(2) - a(2)*b(1))]
    end function cylindrical_cross
end module boozer_chartmap_radial
