!> Grid of a periodic table for angles x = t + c*sin(t), compressed 1/(1 - c) times. The
!> derivative of cos(t(x)) is known, so the error on the chosen grid is measured directly.
!> The steep place lies at another phase of the grid in every line, as in a real table.
module compressed_lines
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use periodic_grid, only: periodic_lines_t
    implicit none
    real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp), PHASE = 0.7_dp
    integer, parameter :: LINES_COUNT = 8

    type, extends(periodic_lines_t) :: compressed_t
        real(dp) :: c = 0.0_dp
    contains
        procedure :: sample
    end type compressed_t

contains

    subroutine sample(self, values)
        class(compressed_t), intent(inout) :: self
        real(dp), intent(out) :: values(:, :)
        real(dp) :: c
        integer :: i, j

        c = merge(self%c, 0.0_dp, self%poloidal)
        do j = 1, size(values, 2)
            do i = 1, size(values, 1)
                values(i, j) = cos(source_angle(c, TWOPI*(i - 1)/size(values, 1) + PHASE*j))
            end do
        end do
    end subroutine sample

    pure real(dp) function source_angle(c, x_any) result(t)
        real(dp), intent(in) :: c, x_any
        real(dp) :: x, low, high
        integer :: k

        x = modulo(x_any, TWOPI)
        low = 0.0_dp
        high = TWOPI
        do k = 1, 60
            t = 0.5_dp*(low + high)
            if (t + c*sin(t) < x) then
                low = t
            else
                high = t
            end if
        end do
    end function source_angle
end module compressed_lines

program test_periodic_grid
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use compressed_lines, only: compressed_t, source_angle, TWOPI, PHASE, LINES_COUNT
    use periodic_grid, only: resolve_angles, DERIVATIVE_LIMIT
    use spl_three_to_five_sub, only: spl_per
    implicit none
    integer, parameter :: FIRST = 20
    type(compressed_t) :: lines
    real(dp) :: error
    integer :: n, n_phi

    n = FIRST
    n_phi = FIRST
    call resolve_angles(lines, LINES_COUNT, 5, n, n_phi)
    if (n /= FIRST .or. n_phi /= FIRST) error stop 'a resolved function keeps its grid'
    lines%c = 0.8_dp
    call resolve_angles(lines, LINES_COUNT, 5, n, n_phi)
    if (n_phi /= FIRST) error stop 'the toroidal angle is not compressed'
    error = true_error(lines, n)
    print '(a,i0,2(a,es9.2))', 'intervals ', n, ' error ', error, ' on the first grid ', &
        true_error(lines, FIRST)
    if (true_error(lines, FIRST) < 4*DERIVATIVE_LIMIT) error stop 'the case needs no refinement'
    ! The step of an eighth lowers the error about 1.125**5 = 1.8 times.
    if (error > 1.1_dp*DERIVATIVE_LIMIT) error stop 'the chosen grid misses the limit'
    if (error < DERIVATIVE_LIMIT/4) error stop 'the chosen grid is too fine'
    ! Such a compression stops at the largest grid.
    lines%c = 0.999_dp
    n = FIRST
    call resolve_angles(lines, LINES_COUNT, 5, n, n_phi)
    if (n /= 8*FIRST .or. n_phi /= FIRST) error stop 'the grid exceeds its limit'

contains

    real(dp) function true_error(lines, n) result(error)
        type(compressed_t), intent(inout) :: lines
        integer, intent(in) :: n
        integer, parameter :: PARTS = 7
        real(dp) :: values(n, LINES_COUNT), c(0:5, n + 1), h, u, t, exact, difference, total
        integer :: i, j, k

        lines%poloidal = .true.
        call lines%sample(values)
        h = TWOPI/n
        error = 0.0_dp
        do j = 1, LINES_COUNT
            c(0, :) = [values(:, j), values(1, j)]
            call spl_per(5, n + 1, h, c)
            difference = 0.0_dp
            total = 0.0_dp
            do i = 1, n
                do k = 1, PARTS
                    u = h*(k - 0.5_dp)/PARTS
                    t = source_angle(lines%c, h*(i - 1) + u + PHASE*j)
                    exact = -sin(t)/(1.0_dp + lines%c*cos(t))
                    difference = difference + (c(1, i) + u*(2*c(2, i) + u*(3*c(3, i) + &
                                               u*(4*c(4, i) + u*5*c(5, i)))) - exact)**2
                    total = total + exact**2
                end do
            end do
            error = error + sqrt(difference/total)/LINES_COUNT
        end do
    end function true_error
end program test_periodic_grid
