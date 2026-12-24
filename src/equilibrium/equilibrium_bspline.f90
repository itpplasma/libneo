!> Clamped B-splines on an arbitrary knot sequence and interpolation with them.
module equilibrium_bspline
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none
    private

    public :: bspline_t

    !> Coefficients of size(knots) - degree - 1 functions, second index the curve.
    type :: bspline_t
        integer :: degree = 0
        real(dp), allocatable :: knots(:), coef(:, :)
    contains
        procedure :: clamp
        procedure :: interpolate
        procedure :: not_a_knot
        procedure :: value
    end type bspline_t

contains

    !> Knots of splines with continuity degree - 1 on the given breakpoints.
    subroutine clamp(self, degree, breaks)
        class(bspline_t), intent(inout) :: self
        integer, intent(in) :: degree
        real(dp), intent(in) :: breaks(:)
        integer :: n

        n = size(breaks)
        self%degree = degree
        if (allocated(self%knots)) deallocate (self%knots)
        allocate (self%knots(n + 2*degree))
        self%knots(1:degree) = breaks(1)
        self%knots(degree + 1:degree + n) = breaks
        self%knots(degree + n + 1:) = breaks(n)
    end subroutine clamp

    !> Coefficients of the curve through (x_i, y_i), one x per basis function.
    subroutine interpolate(self, x, y)
        class(bspline_t), intent(inout) :: self
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: a(size(x), size(x)), b(size(x)), row(size(x))
        real(dp) :: v(0:self%degree), dv(0:self%degree), f
        integer :: i, j, first, pivot, n

        n = size(x)
        a = 0.0_dp
        do i = 1, n
            call basis(self, x(i), first, v, dv)
            a(i, first:first + self%degree) = v
        end do
        b = y
        do i = 1, n
            pivot = i - 1 + maxloc(abs(a(i:, i)), dim=1)
            row = a(i, :); a(i, :) = a(pivot, :); a(pivot, :) = row
            f = b(i); b(i) = b(pivot); b(pivot) = f
            do j = i + 1, n
                if (a(j, i) == 0.0_dp) cycle
                f = a(j, i)/a(i, i)
                a(j, i:) = a(j, i:) - f*a(i, i:)
                b(j) = b(j) - f*b(i)
            end do
        end do
        do i = n, 1, -1
            b(i) = (b(i) - dot_product(a(i, i + 1:), b(i + 1:)))/a(i, i)
        end do
        if (allocated(self%coef)) deallocate (self%coef)
        allocate (self%coef(n, 1))
        self%coef(:, 1) = b
    end subroutine interpolate

    !> Cubic C2 interpolation with the not-a-knot condition at both ends.
    subroutine not_a_knot(self, x, y)
        class(bspline_t), intent(inout) :: self
        real(dp), intent(in) :: x(:), y(:)
        integer :: n

        n = size(x)
        call self%clamp(3, [x(1), x(3:n - 2), x(n)])
        call self%interpolate(x, y)
    end subroutine not_a_knot

    !> Value and derivative of every curve at x.
    pure subroutine value(self, x, f, df)
        class(bspline_t), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(out) :: f(:), df(:)
        real(dp) :: v(0:self%degree), dv(0:self%degree)
        integer :: first, k

        call basis(self, x, first, v, dv)
        do k = 1, size(f)
            f(k) = dot_product(v, self%coef(first:first + self%degree, k))
            df(k) = dot_product(dv, self%coef(first:first + self%degree, k))
        end do
    end subroutine value

    !> The degree + 1 functions that do not vanish at x (Cox-de Boor).
    pure subroutine basis(self, x, first, v, dv)
        class(bspline_t), intent(in) :: self
        real(dp), intent(in) :: x
        integer, intent(out) :: first
        real(dp), intent(out) :: v(0:self%degree), dv(0:self%degree)
        real(dp) :: low(0:self%degree), left, right, w
        integer :: i, j, p, last

        p = self%degree
        last = size(self%knots) - p - 1
        i = p + 1
        do while (i < last)
            if (x < self%knots(i + 1)) exit
            i = i + 1
        end do
        first = i - p
        v = 0.0_dp
        v(0) = 1.0_dp
        dv = 0.0_dp
        do j = 1, p
            low = v
            v = 0.0_dp
            do last = 0, j - 1
                left = self%knots(i - j + 1 + last)
                right = self%knots(i + 1 + last)
                w = low(last)/(right - left)
                v(last) = v(last) + (right - x)*w
                v(last + 1) = v(last + 1) + (x - left)*w
                if (j < p) cycle
                dv(last) = dv(last) - real(p, dp)*w
                dv(last + 1) = dv(last + 1) + real(p, dp)*w
            end do
        end do
    end subroutine basis

end module equilibrium_bspline
