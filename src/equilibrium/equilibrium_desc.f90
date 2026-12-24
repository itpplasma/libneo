!> DESC output file (HDF5) as equilibrium_t.
!>
!> DESC expands R, Z, lambda in Z_l^m(rho) F_m(theta) F_n(N zeta), rho = sqrt(s),
!> F_k = cos(k x) for k >= 0 and sin(|k| x) for k < 0, with the Zernike radial
!> polynomials (P Jacobi polynomials)
!>
!>   Z_l^m = rho^|m| (-1)^j P_j^(|m|, 0)(1 - 2 rho^2),  j = (l - |m|)/2.
!>
!> The products are combined to cos and sin of m theta - n N phi. The toroidal
!> field B^phi = Psi (1 + lambda_theta)/(2 pi sqrt(g)) follows the sign of sqrt(g).
!> DESC keeps sqrt(g) > 0, a clockwise theta: theta, lambda and iota then change
!> sign. Older files with sqrt(g) < 0 have VMEC's theta and the opposite flux.
module equilibrium_desc
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: equilibrium_t, harmonics_t, iota_from_current, EQ_PI
    use equilibrium_bspline, only: bspline_t
    use fortio_hdf5_reader, only: hdf5_file_t
    use fortio_status, only: fortio_status_t

    implicit none
    private

    public :: desc_equilibrium_t

    real(dp), parameter :: E_CHARGE = 1.602176634e-19_dp

    type :: desc_profile_t
        logical :: given = .false.
        !> Power series sum_k c_k rho**power_k, or a spline in rho.
        integer, allocatable :: power(:)
        real(dp), allocatable :: c(:)
        type(bspline_t) :: spline
    contains
        procedure :: value => profile_value
    end type desc_profile_t

    type, extends(equilibrium_t) :: desc_equilibrium_t
        private
        !> Coefficients (field, j, mode), field = rc, rs, zc, zs, lc, ls.
        real(dp), allocatable :: coef(:, :, :)
        real(dp) :: orientation = 1.0_dp
        type(desc_profile_t) :: iota, current, pressure
        type(desc_profile_t) :: density, te, ti, charge
    contains
        procedure :: load
        procedure :: harmonics
        procedure :: profiles
    end type desc_equilibrium_t

contains

    subroutine load(self, file, message)
        class(desc_equilibrium_t), intent(inout) :: self
        character(len=*), intent(in) :: file
        character(len=:), allocatable, intent(out) :: message
        type(hdf5_file_t) :: h
        type(fortio_status_t) :: status
        character(len=:), allocatable :: root
        character(len=16) :: number
        real(dp), allocatable :: v(:)
        integer, allocatable :: lmn(:, :, :), count(:)
        integer :: i, k, f, m, n, jmax, mmax, nmax, last
        character(len=1), parameter :: name(3) = ['R', 'Z', 'L']

        message = ''
        call h%open(trim(file), status)
        if (.not. status%ok()) then
            message = 'cannot open '//trim(file)
            return
        end if
        ! A family holds the continuation steps, the last one is the solution.
        root = '/'
        last = -1
        do
            write (number, '(i0)') last + 1
            if (.not. present_in('/_equilibria/'//trim(number))) exit
            last = last + 1
        end do
        if (last >= 0) then
            write (number, '(i0)') last
            root = '/_equilibria/'//trim(number)//'/'
        end if
        if (.not. present_in(root//'_R_lmn')) then
            message = trim(file)//' holds no DESC equilibrium'
            call h%close(status)
            return
        end if

        call numbers(root//'_NFP', v)
        self%nfp = nint(v(1))
        call numbers(root//'_Psi', v)
        self%phiedge = v(1)

        jmax = 0; mmax = 0; nmax = 0
        allocate (count(3))
        do f = 1, 3
            call numbers(root//'_'//name(f)//'_basis/_modes', v)
            count(f) = size(v)/3
            if (.not. allocated(lmn)) allocate (lmn(3, 4*count(1) + 4, 3), source=0)
            if (count(f) > size(lmn, 2)) then
                message = 'inconsistent DESC bases in '//trim(file)
                exit
            end if
            lmn(:, :count(f), f) = reshape(nint(v), [3, count(f)])
            jmax = max(jmax, maxval((lmn(1, :, f) - abs(lmn(2, :, f)))/2))
            mmax = max(mmax, maxval(abs(lmn(2, :, f))))
            nmax = max(nmax, maxval(abs(lmn(3, :, f))))
        end do
        if (len(message) > 0) then
            call h%close(status)
            return
        end if
        allocate (self%xm(nmax + 1 + mmax*(2*nmax + 1)), self%xn(nmax + 1 + mmax*(2*nmax + 1)))
        i = 0
        do m = 0, mmax
            do n = merge(0, -nmax, m == 0), nmax
                i = i + 1
                self%xm(i) = m
                self%xn(i) = n*self%nfp
            end do
        end do
        allocate (self%coef(6, 0:jmax, i), source=0.0_dp)
        do f = 1, 3
            call numbers(root//'_'//name(f)//'_lmn', v)
            do k = 1, count(f)
                call add_product(2*f - 1, lmn(1, k, f), lmn(2, k, f), lmn(3, k, f), v(k))
            end do
        end do
        self%lasym = any(self%coef([2, 3, 5], :, :) /= 0.0_dp)

        call read_profile('_iota', self%iota)
        call read_profile('_current', self%current)
        call read_profile('_pressure', self%pressure)
        call read_profile('_electron_density', self%density)
        call read_profile('_electron_temperature', self%te)
        call read_profile('_ion_temperature', self%ti)
        call read_profile('_atomic_number', self%charge)
        call h%close(status)
        if (len(message) > 0) return
        if (.not. (self%iota%given .or. self%current%given)) then
            message = 'DESC file without iota and current profile'
            return
        end if

        self%orientation = 1.0_dp
        if (cross_section(self) < 0.0_dp) then
            self%orientation = -1.0_dp
            self%coef([2, 4], :, :) = -self%coef([2, 4], :, :)
            self%coef(5, :, :) = -self%coef(5, :, :)
            call reflect_modes()
        else
            self%phiedge = -self%phiedge
        end if

    contains

        function present_in(path) result(found)
            character(len=*), intent(in) :: path
            logical :: found

            call h%exists(path, found, status)
            if (.not. status%ok()) then
                found = .false.
                call status%clear()
            end if
        end function present_in

        subroutine numbers(path, values)
            character(len=*), intent(in) :: path
            real(dp), allocatable, intent(out) :: values(:)

            call h%read_numeric_r64_flat(path, values, status)
            if (.not. status%ok()) then
                message = 'cannot read '//path//' in '//trim(file)//': '//status%message
                if (allocated(values)) deallocate (values)
                allocate (values(1), source=0.0_dp)
                call status%clear()
            end if
        end subroutine numbers

        integer function mode_index(mm, nn)
            integer, intent(in) :: mm, nn

            if (mm == 0) then
                mode_index = nn + 1
            else
                mode_index = nmax + 1 + (mm - 1)*(2*nmax + 1) + nn + nmax + 1
            end if
        end function mode_index

        !> cos a cos b = (C- + C+)/2, sin a sin b = (C- - C+)/2,
        !> sin a cos b = (S- + S+)/2, cos a sin b = (S+ - S-)/2 with
        !> C-+, S-+ the cosine and sine of a -+ b, a = m theta, b = n N phi.
        subroutine add_product(field, l, mm, nn, value)
            integer, intent(in) :: field, l, mm, nn
            real(dp), intent(in) :: value
            integer :: j, ma, na

            ma = abs(mm)
            na = abs(nn)
            j = (l - ma)/2
            if (mm >= 0 .and. nn >= 0) then
                call add(field, j, ma, na, 0.5_dp*value, .false.)
                call add(field, j, ma, -na, 0.5_dp*value, .false.)
            else if (mm < 0 .and. nn < 0) then
                call add(field, j, ma, na, 0.5_dp*value, .false.)
                call add(field, j, ma, -na, -0.5_dp*value, .false.)
            else if (mm < 0) then
                call add(field, j, ma, na, 0.5_dp*value, .true.)
                call add(field, j, ma, -na, 0.5_dp*value, .true.)
            else
                call add(field, j, ma, na, -0.5_dp*value, .true.)
                call add(field, j, ma, -na, 0.5_dp*value, .true.)
            end if
        end subroutine add_product

        subroutine add(field, j, mm, nn, value, sine)
            integer, intent(in) :: field, j, mm, nn
            real(dp), intent(in) :: value
            logical, intent(in) :: sine
            real(dp) :: w
            integer :: kk, row

            w = value
            row = field + merge(1, 0, sine)
            if (mm == 0 .and. nn < 0) then
                if (sine) w = -w
                kk = mode_index(0, -nn)
            else
                kk = mode_index(mm, nn)
            end if
            self%coef(row, j, kk) = self%coef(row, j, kk) + w
        end subroutine add

        !> theta -> -theta: cos(-m theta - n phi) = cos(m theta + n phi) and
        !> sin(-m theta - n phi) = -sin(m theta + n phi). The sign of the sines and
        !> of lambda is applied by the caller, m = 0 keeps its sines.
        subroutine reflect_modes()
            real(dp) :: tmp(6, 0:jmax)
            integer :: a, b

            do m = 1, mmax
                do n = 1, nmax
                    a = mode_index(m, n)
                    b = mode_index(m, -n)
                    tmp = self%coef(:, :, a)
                    self%coef(:, :, a) = self%coef(:, :, b)
                    self%coef(:, :, b) = tmp
                end do
            end do
            do n = 0, nmax
                a = mode_index(0, n)
                self%coef([2, 4], :, a) = -self%coef([2, 4], :, a)
                self%coef(6, :, a) = -self%coef(6, :, a)
            end do
        end subroutine reflect_modes

        subroutine read_profile(item, p)
            character(len=*), intent(in) :: item
            type(desc_profile_t), intent(inout) :: p
            character(len=:), allocatable :: class, method
            real(dp), allocatable :: modes(:), knots(:), params(:)
            integer :: q

            if (.not. present_in(root//item//'/__class__')) return
            call h%read_text_scalar(root//item//'/__class__', class, status)
            call numbers(root//item//'/_params', params)
            if (len(message) > 0) return
            if (index(class, 'PowerSeriesProfile') > 0) then
                call numbers(root//item//'/_basis/_modes', modes)
                allocate (p%power(size(params)), p%c(size(params)))
                do q = 1, size(params)
                    p%power(q) = nint(modes(3*q - 2))
                end do
                p%c = params
            else if (index(class, 'SplineProfile') > 0) then
                call h%read_text_scalar(root//item//'/_method', method, status)
                if (index(method, 'cubic2') == 0 .or. size(params) < 5) then
                    message = 'DESC spline profile '//item//' with method '//method
                    return
                end if
                call numbers(root//item//'/_knots', knots)
                call p%spline%not_a_knot(knots, params)
            else
                message = 'DESC profile '//item//' of type '//class
                return
            end if
            p%given = .true.
        end subroutine read_profile
    end subroutine load

    pure real(dp) function profile_value(self, rho) result(f)
        class(desc_profile_t), intent(in) :: self
        real(dp), intent(in) :: rho
        real(dp) :: v(1), dv(1)

        if (allocated(self%c)) then
            f = sum(self%c*rho**self%power)
        else
            call self%spline%value(rho, v, dv)
            f = v(1)
        end if
    end function profile_value

    !> Mean signed area of the boundary cross-section, > 0 for a
    !> counterclockwise theta, up to a positive factor.
    real(dp) function cross_section(self) result(area)
        class(desc_equilibrium_t), intent(in) :: self
        real(dp), dimension(6, size(self%xm)) :: a, da
        integer :: k

        call amplitudes(self, 1.0_dp, a, da)
        area = 0.0_dp
        do k = 1, size(self%xm)
            area = area + self%xm(k)*(a(1, k)*a(4, k) - a(2, k)*a(3, k))
        end do
    end function cross_section

    subroutine amplitudes(self, s, a, da)
        class(desc_equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: s
        real(dp), intent(out) :: a(:, :), da(:, :)
        real(dp), dimension(0:ubound(self%coef, 2)) :: p, dp_ds
        real(dp) :: r, dr, am, x, a1, a2, a3, a4
        integer :: i, j, k, m

        i = -1
        do k = 1, size(self%xm)
            m = self%xm(k)
            if (m /= i) then
                ! P_j^(m, 0)(1 - 2 s) (-1)^j and its s derivative
                i = m
                am = real(m, dp)
                x = 1.0_dp - 2.0_dp*s
                p(0) = 1.0_dp
                dp_ds(0) = 0.0_dp
                if (ubound(p, 1) >= 1) then
                    p(1) = -(am + 1.0_dp + 0.5_dp*(am + 2.0_dp)*(x - 1.0_dp))
                    dp_ds(1) = am + 2.0_dp
                end if
                do j = 2, ubound(p, 1)
                    a1 = 2.0_dp*j*(j + am)*(2.0_dp*j + am - 2.0_dp)
                    a2 = (2.0_dp*j + am - 1.0_dp)*am**2
                    a3 = (2.0_dp*j + am - 1.0_dp)*(2.0_dp*j + am)*(2.0_dp*j + am - 2.0_dp)
                    a4 = 2.0_dp*(j + am - 1.0_dp)*(j - 1.0_dp)*(2.0_dp*j + am)
                    p(j) = (-(a2 + a3*x)*p(j - 1) - a4*p(j - 2))/a1
                    dp_ds(j) = (-(a2 + a3*x)*dp_ds(j - 1) + 2.0_dp*a3*p(j - 1) &
                                - a4*dp_ds(j - 2))/a1
                end do
                r = sqrt(s)**m
                dr = 0.0_dp
                if (m == 2) then
                    dr = 1.0_dp
                else if (m > 0) then
                    dr = 0.5_dp*am*sqrt(max(s, tiny(1.0_dp)))**(m - 2)
                end if
                dp_ds = r*dp_ds + dr*p
                p = r*p
            end if
            a(:, k) = matmul(self%coef(:, :, k), p)
            da(:, k) = matmul(self%coef(:, :, k), dp_ds)
        end do
    end subroutine amplitudes

    subroutine harmonics(self, s, h)
        class(desc_equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: s
        type(harmonics_t), intent(inout) :: h
        real(dp), dimension(6, size(self%xm)) :: a, da

        call amplitudes(self, s, a, da)
        h%rc = a(1, :); h%rs = a(2, :); h%zc = a(3, :)
        h%zs = a(4, :); h%lc = a(5, :); h%ls = a(6, :)
        h%drc = da(1, :); h%drs = da(2, :); h%dzc = da(3, :)
        h%dzs = da(4, :); h%dlc = da(5, :); h%dls = da(6, :)
    end subroutine harmonics

    subroutine profiles(self, s, iota, pressure)
        class(desc_equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: s
        real(dp), intent(out) :: iota, pressure
        real(dp), parameter :: S_AXIS = 1.0e-4_dp
        real(dp) :: rho, zeff

        rho = sqrt(s)
        if (self%iota%given) then
            iota = self%orientation*self%iota%value(rho)
        else if (s >= S_AXIS) then
            iota = from_current(s)
        else
            ! 0/0 at the axis, where iota is even in rho
            iota = from_current(S_AXIS) + (from_current(2*S_AXIS) - from_current(S_AXIS)) &
                   *(s - S_AXIS)/S_AXIS
        end if
        pressure = 0.0_dp
        if (self%pressure%given) then
            pressure = self%pressure%value(rho)
        else if (self%density%given .and. self%te%given .and. self%ti%given) then
            zeff = 1.0_dp
            if (self%charge%given) zeff = self%charge%value(rho)
            pressure = E_CHARGE*self%density%value(rho) &
                       *(self%te%value(rho) + self%ti%value(rho)/zeff)
        end if

    contains

        real(dp) function from_current(x)
            real(dp), intent(in) :: x

            from_current = iota_from_current(self, x, &
                self%orientation*self%current%value(sqrt(x)))
        end function from_current
    end subroutine profiles

end module equilibrium_desc
