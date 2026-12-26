!> Number of nodes of a periodic spline table from the error of its derivative. Drifts
!> follow the derivative of |B| over the angles, so its relative error is the relative
!> error of the radial drift. Straight-field-line angles are compressed at high beta and
!> then need many more nodes than the Fourier modes of the equilibrium suggest.
module periodic_grid
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use spl_three_to_five_sub, only: spl_per

    implicit none
    private
    public :: periodic_lines_t, resolve_angles, derivative_error

    !> Limit of the relative error of the derivative. The losses of 16384 alphas in 100 ms
    !> changed by 5 percent at 1e-2 in two of six stellarators, by less than 1 at 3e-3 and
    !> not significantly at 1e-3.
    real(dp), parameter, public :: DERIVATIVE_LIMIT = 2.0e-3_dp

    !> The finer grid has at most this many times the points of the first one.
    integer, parameter :: MOST_REFINEMENT = 8

    !> Periodic functions to be tabulated, along the poloidal or the toroidal angle.
    type, abstract :: periodic_lines_t
        logical :: poloidal = .true.
    contains
        procedure(sample_lines), deferred :: sample
    end type periodic_lines_t

    abstract interface
        !> values(i, :) of all lines at (i - 1)/size(values, 1) of the period.
        subroutine sample_lines(self, values)
            import :: periodic_lines_t, dp
            class(periodic_lines_t), intent(inout) :: self
            real(dp), intent(out) :: values(:, :)
        end subroutine sample_lines
    end interface

contains

    !> Raises the numbers of intervals of both angles in steps of an eighth until splines
    !> of the lines keep DERIVATIVE_LIMIT. The poloidal angle comes first, since it is the
    !> one that is compressed. Warns if the largest grid does not suffice.
    subroutine resolve_angles(lines, lines_count, order, n_theta, n_phi)
        class(periodic_lines_t), intent(inout) :: lines
        integer, intent(in) :: lines_count, order
        integer, intent(inout) :: n_theta, n_phi
        integer :: first(2)
        real(dp) :: error(2)

        first = [n_theta, n_phi]
        lines%poloidal = .true.
        call refine(MOST_REFINEMENT*n_theta, n_theta, error(1))
        lines%poloidal = .false.
        call refine((MOST_REFINEMENT*first(1)*n_phi)/n_theta, n_phi, error(2))
        if (any([n_theta, n_phi] > first)) &
            print '(a,i0,a,i0)', ' Finer grid of the angles: ', n_theta, ' x ', n_phi
        if (any(error > DERIVATIVE_LIMIT)) print '(a,2es9.1)', &
            ' WARNING: the grid does not resolve the angles, relative error of the '// &
            'derivatives of |B|:', error

    contains

        subroutine refine(most, n, error)
            integer, intent(in) :: most
            integer, intent(inout) :: n
            real(dp), intent(out) :: error
            real(dp), allocatable :: values(:, :)

            do
                if (allocated(values)) deallocate (values)
                allocate (values(2*n, lines_count))
                call lines%sample(values)
                error = derivative_error(values, order)
                if (error <= DERIVATIVE_LIMIT .or. n >= most) exit
                n = min(most, n + max(1, n/8))
            end do
        end subroutine refine
    end subroutine resolve_angles

    !> Mean over all lines of the relative root-mean-square error of the derivative of a
    !> spline through every second value, from the spline through all values.
    function derivative_error(values, order) result(error)
        real(dp), intent(in) :: values(:, :)
        integer, intent(in) :: order
        real(dp) :: error
        real(dp) :: fine(0:order, size(values, 1) + 1), coarse(0:order, size(values, 1)/2 + 1)
        real(dp) :: exact, difference, total
        integer :: i, j, n

        n = size(values, 1)
        total = 0.0_dp
        do j = 1, size(values, 2)
            fine(0, :) = [values(:, j), values(1, j)]
            coarse(0, :) = fine(0, 1:n + 1:2)
            call spl_per(order, n + 1, 1.0_dp, fine)
            call spl_per(order, n/2 + 1, 2.0_dp, coarse)
            exact = 0.0_dp
            difference = 0.0_dp
            do i = 1, n
                associate (d => slope(fine(:, i), 0.5_dp), &
                           c => slope(coarse(:, (i + 1)/2), 0.5_dp + modulo(i - 1, 2)))
                    exact = exact + d**2
                    difference = difference + (c - d)**2
                end associate
            end do
            total = total + sqrt(difference/max( &
                    exact, tiny(1.0_dp), n*(1.0e-10_dp*maxval(abs(values(:, j))))**2))
        end do
        error = total/size(values, 2)
    end function derivative_error

    pure function slope(c, x) result(d)
        real(dp), intent(in) :: c(0:), x
        real(dp) :: d
        integer :: k

        d = 0.0_dp
        do k = ubound(c, 1), 1, -1
            d = d*x + k*c(k)
        end do
    end function slope

end module periodic_grid
