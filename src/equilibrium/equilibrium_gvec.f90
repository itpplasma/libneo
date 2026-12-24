!> GVEC state file (..._State_....dat) as equilibrium_t.
!>
!> GVEC expands X1, X2, lambda in B-splines of rho = sqrt(s) times cos and sin of
!> m theta - n zeta, n including the field periods, and stores toroidal and
!> poloidal flux divided by 2 pi. Its map hmap = 1 is R = X1, Z = X2,
!> phi = -zeta, so (m, n) becomes (m, -n), and iota and the toroidal flux change
!> sign.
module equilibrium_gvec
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: equilibrium_t, harmonics_t, EQ_PI
    use equilibrium_bspline, only: bspline_t

    implicit none
    private

    public :: gvec_equilibrium_t

    integer, parameter :: HMAP_CYLINDRICAL = 1, SIN_ONLY = 1

    type :: gvec_field_t
        type(bspline_t) :: radial
        !> Target mode and whether the curve multiplies the sine.
        integer, allocatable :: mode(:)
        logical, allocatable :: sine(:)
    end type gvec_field_t

    type, extends(equilibrium_t) :: gvec_equilibrium_t
        private
        type(gvec_field_t) :: x1, x2, la
        type(bspline_t) :: iota, pressure
    contains
        procedure :: load
        procedure :: harmonics
        procedure :: profiles
    end type gvec_equilibrium_t

contains

    subroutine load(self, file, message)
        class(gvec_equilibrium_t), intent(inout) :: self
        character(len=*), intent(in) :: file
        character(len=:), allocatable, intent(out) :: message
        integer, allocatable :: mn1(:, :), mn2(:, :), mnl(:, :)
        real(dp), allocatable :: breaks(:), profile(:, :)
        integer :: unit, ios, nelem, grid, deg_gp, nyquist(2), hmap
        integer, dimension(6) :: b1, b2, bl
        integer :: i, m, n, mmax, nmax

        message = ''
        open (newunit=unit, file=trim(file), status='old', action='read', iostat=ios)
        if (ios /= 0) then
            message = 'cannot open '//trim(file)
            return
        end if
        read (unit, *, iostat=ios)
        read (unit, *, iostat=ios)
        read (unit, *, iostat=ios)
        read (unit, *, iostat=ios) nelem, grid
        if (ios /= 0) then
            message = trim(file)//' is not a GVEC state file'
            close (unit)
            return
        end if
        allocate (breaks(0:nelem))
        read (unit, *, iostat=ios)
        read (unit, *, iostat=ios) breaks
        read (unit, *, iostat=ios)
        if (ios == 0) read (unit, *, iostat=ios) self%nfp, deg_gp, nyquist, hmap
        read (unit, *, iostat=ios)
        if (ios == 0) read (unit, *, iostat=ios) b1
        read (unit, *, iostat=ios)
        if (ios == 0) read (unit, *, iostat=ios) b2
        read (unit, *, iostat=ios)
        if (ios == 0) read (unit, *, iostat=ios) bl
        if (ios /= 0) then
            message = 'incomplete GVEC header in '//trim(file)
        else if (hmap /= HMAP_CYLINDRICAL) then
            message = 'GVEC hmap other than 1: the surfaces are not given in (R, Z) at '// &
                      'fixed cylindrical angle'
        else if (b1(3) /= b1(2) - 1 .or. b2(3) /= b2(2) - 1 .or. bl(3) /= bl(2) - 1) then
            message = 'GVEC radial basis without full continuity'
        end if
        if (len(message) > 0) then
            close (unit)
            return
        end if

        call read_field(unit, breaks, b1, self%x1, mn1, ios)
        call read_field(unit, breaks, b2, self%x2, mn2, ios)
        call read_field(unit, breaks, bl, self%la, mnl, ios)
        allocate (profile(5, b1(1)))
        read (unit, *, iostat=i)
        read (unit, *, iostat=i) profile
        close (unit)
        if (ios /= 0 .or. i /= 0) then
            message = 'incomplete GVEC state in '//trim(file)
            return
        end if

        ! rho, Phi/(2 pi), chi/(2 pi), iota, pressure at the interpolation points
        self%phiedge = -2.0_dp*EQ_PI*profile(2, b1(1))
        call self%iota%clamp(b1(2), breaks)
        call self%iota%interpolate(profile(1, :), -profile(4, :))
        call self%pressure%clamp(b1(2), breaks)
        call self%pressure%interpolate(profile(1, :), profile(5, :))

        self%lasym = b1(5) == SIN_ONLY .or. b1(5) == 3 .or. b2(5) /= SIN_ONLY
        mmax = max(maxval(mn1(1, :)), maxval(mn2(1, :)), maxval(mnl(1, :)))
        nmax = max(maxval(abs(mn1(2, :))), maxval(abs(mn2(2, :))), &
                   maxval(abs(mnl(2, :))))/self%nfp
        allocate (self%xm(nmax + 1 + mmax*(2*nmax + 1)), self%xn(nmax + 1 + mmax*(2*nmax + 1)))
        i = 0
        do m = 0, mmax
            do n = merge(0, -nmax, m == 0), nmax
                i = i + 1
                self%xm(i) = m
                self%xn(i) = n*self%nfp
            end do
        end do
        call map_modes(self%x1, mn1)
        call map_modes(self%x2, mn2)
        call map_modes(self%la, mnl)

    contains

        !> cos(-n zeta) = cos(n phi') and sin(m theta - n zeta) = sin(m theta + n phi),
        !> with m = 0 folded onto n >= 0.
        subroutine map_modes(field, mn)
            type(gvec_field_t), intent(inout) :: field
            integer, intent(in) :: mn(:, :)
            integer :: k, mm, nn

            allocate (field%mode(size(mn, 2)))
            do k = 1, size(mn, 2)
                mm = mn(1, k)
                nn = -mn(2, k)/self%nfp
                if (mm == 0 .and. nn < 0) then
                    nn = -nn
                    if (field%sine(k)) field%radial%coef(:, k) = -field%radial%coef(:, k)
                end if
                if (mm == 0) then
                    field%mode(k) = nn + 1
                else
                    field%mode(k) = nmax + 1 + (mm - 1)*(2*nmax + 1) + nn + nmax + 1
                end if
            end do
        end subroutine map_modes
    end subroutine load

    !> head = nbase, degree, continuity, modes, sin_cos, exclude_mn_zero. With both
    !> parities the sines come first, without (m, n) = (0, 0).
    subroutine read_field(unit, breaks, head, field, mn, ios)
        integer, intent(in) :: unit, head(6)
        real(dp), intent(in) :: breaks(0:)
        type(gvec_field_t), intent(out) :: field
        integer, allocatable, intent(out) :: mn(:, :)
        integer, intent(inout) :: ios
        integer :: k, status

        call field%radial%clamp(head(2), breaks)
        allocate (field%radial%coef(head(1), head(4)), mn(2, head(4)), field%sine(head(4)))
        read (unit, *, iostat=status)
        if (status /= 0) ios = status
        do k = 1, head(4)
            read (unit, *, iostat=status) mn(:, k), field%radial%coef(:, k)
            if (status /= 0) then
                ios = status
                return
            end if
            field%sine(k) = head(5) == SIN_ONLY
            if (head(5) == 3) field%sine(k) = k <= (head(4) - 1 + head(6))/2
        end do
        if (size(field%radial%knots) - head(2) - 1 /= head(1)) ios = 1
    end subroutine read_field

    subroutine harmonics(self, s, h)
        class(gvec_equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: s
        type(harmonics_t), intent(inout) :: h

        call evaluate(self%x1, s, h%rc, h%rs, h%drc, h%drs)
        call evaluate(self%x2, s, h%zc, h%zs, h%dzc, h%dzs)
        call evaluate(self%la, s, h%lc, h%ls, h%dlc, h%dls)
    end subroutine harmonics

    subroutine evaluate(field, s, c, sn, dc, dsn)
        type(gvec_field_t), intent(in) :: field
        real(dp), intent(in) :: s
        real(dp), intent(out) :: c(:), sn(:), dc(:), dsn(:)
        real(dp), dimension(size(field%mode)) :: f, df
        real(dp) :: rho
        integer :: k

        rho = sqrt(s)
        call field%radial%value(rho, f, df)
        df = df/(2.0_dp*max(rho, tiny(1.0_dp)))
        c = 0.0_dp; sn = 0.0_dp; dc = 0.0_dp; dsn = 0.0_dp
        do k = 1, size(field%mode)
            if (field%sine(k)) then
                sn(field%mode(k)) = sn(field%mode(k)) + f(k)
                dsn(field%mode(k)) = dsn(field%mode(k)) + df(k)
            else
                c(field%mode(k)) = c(field%mode(k)) + f(k)
                dc(field%mode(k)) = dc(field%mode(k)) + df(k)
            end if
        end do
    end subroutine evaluate

    subroutine profiles(self, s, iota, pressure)
        class(gvec_equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: s
        real(dp), intent(out) :: iota, pressure
        real(dp) :: f(1), df(1)

        call self%iota%value(sqrt(s), f, df)
        iota = f(1)
        call self%pressure%value(sqrt(s), f, df)
        pressure = f(1)
    end subroutine profiles

end module equilibrium_gvec
