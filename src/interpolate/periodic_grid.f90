!> Number of nodes of a periodic spline table from the error of its derivative. Drifts
!> follow the derivative of |B| over the angles, so its relative error is the relative
!> error of the radial drift. Straight-field-line angles are compressed at high beta and
!> then need many more nodes than the Fourier modes of the equilibrium suggest.
module periodic_grid
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use spl_three_to_five_sub, only: spl_per

    implicit none
    private
    public :: periodic_lines_t, table_intervals, derivative_error

    !> Limit of the relative error of the derivative. Losses of alpha particles change by
    !> about the same fraction: 18 percent for an error of 20 percent and 6 for 6.
    real(dp), parameter, public :: DERIVATIVE_LIMIT = 1.0e-2_dp

    !> Periodic functions to be tabulated along one angle.
    type, abstract :: periodic_lines_t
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

    !> Number of intervals, starting from first and rising in steps of a quarter, for which
    !> splines of the lines keep DERIVATIVE_LIMIT, at most 8*first.
    integer function table_intervals(lines, lines_count, first, order) result(n)
        class(periodic_lines_t), intent(inout) :: lines
        integer, intent(in) :: lines_count, first, order
        real(dp), allocatable :: values(:, :)

        n = first
        do
            if (allocated(values)) deallocate (values)
            allocate (values(2*n, lines_count))
            call lines%sample(values)
            if (derivative_error(values, order) <= DERIVATIVE_LIMIT .or. n >= 8*first) exit
            n = min(8*first, n + max(1, n/4))
        end do
    end function table_intervals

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
