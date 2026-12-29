!> |B| next to the magnetic axis from VMEC's bmnc.
!>
!> VMEC's radial differences leave errors in the harmonics of R and Z on the first
!> surfaces that cancel in VMEC's own |B| but not in |B| rebuilt from radial splines
!> of R, Z and lambda. There bmnc is regular, bmnc = rho**|m| P(s), and is used
!> instead. If lambda of the file was solved again, bmnc is not its field, and |B| on the
!> half mesh of the new state takes its place.
module vmec_axis_bmod
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use spl_three_to_five_sub, only: spl_reg
    use spline_vmec_sub, only: smooth_axis_amplitude, smooth_axis_blend

    implicit none
    private

    public :: axis_bmod_t, axis_bmod_init, axis_bmod_blend

    integer, parameter :: M_MAX = 50

    type :: axis_bmod_t
        real(dp) :: s_first = 0.0_dp, hs = 0.0_dp
        !> The rebuilt |B| is used alone from here on, 0 if there is no bmnc.
        real(dp) :: s_outer = 0.0_dp
        integer, allocatable :: xm(:), xn(:)
        !> Spline coefficients in s of bmnc/rho**|m| and bmns/rho**|m| (T).
        real(dp), allocatable :: bc(:, :, :), bs(:, :, :)
    end type axis_bmod_t

contains

    subroutine axis_bmod_init(b, wout_file)
        use nctools_module, only: nc_open, nc_close, nc_get, nc_inq_dim
        use netcdf, only: nf90_inq_varid, NF90_NOERR
        use equilibrium_files, only: equilibrium_format, FORMAT_VMEC, radial_current_removed
        use equilibrium_base, only: vmec_state_t
        type(axis_bmod_t), intent(out) :: b
        character(len=*), intent(in) :: wout_file
        integer :: ncid, lens(2), lasym, varid
        real(dp), allocatable :: buf(:, :), axm(:), axn(:)
        type(vmec_state_t) :: st
        logical :: removed

        if (equilibrium_format(wout_file) /= FORMAT_VMEC) return
        call nc_open(trim(wout_file), ncid)
        if (nf90_inq_varid(ncid, 'bmnc', varid) == NF90_NOERR) then
            call nc_inq_dim(ncid, 'bmnc', lens)
            allocate (buf(lens(1), lens(2)), axm(lens(1)), axn(lens(1)))
            call nc_get(ncid, 'xm_nyq', axm)
            call nc_get(ncid, 'xn_nyq', axn)
            allocate (b%xm(lens(1)), b%xn(lens(1)))
            b%xm = nint(axm)
            b%xn = nint(axn)
            b%hs = 1.0_dp/real(lens(2) - 1, dp)
            b%s_first = 0.5_dp*b%hs
            removed = radial_current_removed(wout_file, st)
            call nc_get(ncid, 'bmnc', buf)
            if (removed) call half_mesh_field(b, st, buf)
            call fit(b, buf(:, 2:), b%bc)
            call nc_get(ncid, 'lasym__logical__', lasym)
            if (lasym == 1) then
                call nc_get(ncid, 'bmns', buf)
                if (removed) call half_mesh_field(b, st, buf, sine=.true.)
                call fit(b, buf(:, 2:), b%bs)
            end if
        end if
        call nc_close(ncid)
    end subroutine axis_bmod_init

    !> Harmonics of |B| of st in the modes and on the half mesh of b, which st may refine by
    !> an odd factor. The first surface of st keeps its lambda, so the file its harmonics.
    subroutine half_mesh_field(b, st, harmonics, sine)
        use equilibrium_base, only: vmec_state_t
        use equilibrium_consistency, only: surface_field_strength
        type(axis_bmod_t), intent(in) :: b
        type(vmec_state_t), intent(in) :: st
        real(dp), intent(inout) :: harmonics(:, :)
        logical, intent(in), optional :: sine
        real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)
        real(dp), allocatable :: field(:, :), theta(:), phi(:)
        real(dp) :: shift
        integer :: nt, np, j, k, l, n_max, factor

        factor = (st%ns - 1)/(size(harmonics, 2) - 1)
        n_max = maxval(abs(st%xn))/st%nfp
        nt = 6*maxval(st%xm) + 5
        np = merge(6*n_max + 5, 1, n_max > 0)
        allocate (field(nt, np), theta(nt), phi(np))
        theta = [(TWOPI*(l - 1)/nt, l=1, nt)]
        phi = [(TWOPI*(l - 1)/(np*st%nfp), l=1, np)]
        shift = 0.0_dp
        if (present(sine)) shift = merge(0.25_dp*TWOPI, 0.0_dp, sine)
        !$omp parallel do private(field, k, l)
        do j = merge(1, 2, factor > 1), size(harmonics, 2) - 1
            call surface_field_strength(st, factor*(j - 1) + (factor + 1)/2, field)
            do k = 1, size(b%xm)
                harmonics(k, j + 1) = 0.0_dp
                do l = 1, np
                    harmonics(k, j + 1) = harmonics(k, j + 1) + sum(field(:, l) &
                        *cos(b%xm(k)*theta - b%xn(k)*phi(l) - shift))
                end do
                harmonics(k, j + 1) = harmonics(k, j + 1)/(nt*np)
                if (b%xm(k) /= 0 .or. b%xn(k) /= 0) &
                    harmonics(k, j + 1) = 2.0_dp*harmonics(k, j + 1)
            end do
        end do
        !$omp end parallel do
    end subroutine half_mesh_field

    subroutine fit(b, c, coef)
        type(axis_bmod_t), intent(inout) :: b
        real(dp), intent(in) :: c(:, :)
        real(dp), allocatable, intent(out) :: coef(:, :, :)
        real(dp) :: g(size(c, 2)), work(0:5, size(c, 2))
        integer :: k, n_fit

        allocate (coef(0:5, size(c, 2), size(c, 1)))
        do k = 1, size(c, 1)
            call smooth_axis_amplitude(min(abs(b%xm(k)), M_MAX), b%s_first, b%hs, &
                                       c(k, :), .true., g, n_fit)
            work(0, :) = g
            call spl_reg(5, size(g), b%hs, work)
            coef(:, :, k) = work
        end do
        b%s_outer = b%s_first + b%hs*real(n_fit - 1, dp)
    end subroutine fit

    !> Blends |B| on the grid theta x phi (theta fastest) of the surface s.
    subroutine axis_bmod_blend(b, s, theta, phi, bmod)
        type(axis_bmod_t), intent(in) :: b
        real(dp), intent(in) :: s, theta(:), phi(:)
        real(dp), intent(inout) :: bmod(:)
        real(dp), allocatable :: axis(:, :)
        real(dp) :: weight
        integer :: k

        if (s >= b%s_outer) return
        allocate (axis(size(theta), size(phi)))
        axis = 0.0_dp
        do k = 1, size(b%xm)
            call add_mode(b%bc(:, :, k), 0.0_dp)
            if (allocated(b%bs)) call add_mode(b%bs(:, :, k), 0.25_dp)
        end do
        weight = smooth_axis_blend(s, b%s_outer)
        bmod = weight*bmod + (1.0_dp - weight)*reshape(axis, [size(axis)])

    contains

        !> Adds c cos(m theta - n phi - 2 pi shift).
        subroutine add_mode(coef, shift)
            real(dp), intent(in) :: coef(0:, :), shift
            real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)
            real(dp) :: c, t
            integer :: i, j

            i = max(1, min(size(coef, 2) - 1, 1 + floor((s - b%s_first)/b%hs)))
            t = s - b%s_first - b%hs*real(i - 1, dp)
            c = coef(5, i)
            do j = 4, 0, -1
                c = coef(j, i) + t*c
            end do
            c = c*sqrt(s)**min(abs(b%xm(k)), M_MAX)
            do j = 1, size(phi)
                axis(:, j) = axis(:, j) + c*cos(real(b%xm(k), dp)*theta &
                                              - real(b%xn(k), dp)*phi(j) - TWOPI*shift)
            end do
        end subroutine add_mode
    end subroutine axis_bmod_blend

end module vmec_axis_bmod
