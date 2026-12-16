program test_chartmap_axis_winding
    ! A tube around the (5,2) cinquefoil knot: one field period of zeta turns
    ! the chart by 2*2pi/5 about z (axis_winding = 2), or by -2*2pi/5 when zeta
    ! runs the other way (axis_winding = -2). Positions, bases and the
    ! inverse map must hold in every field period, not only in the stored one.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use libneo_coordinates, only: coordinate_system_t, chartmap_coordinate_system_t, &
                                  make_chartmap_coordinate_system
    use netcdf
    implicit none

    real(dp), parameter :: pi = acos(-1.0_dp), period = 2.0_dp*pi/5.0_dp
    real(dp), parameter :: scale = 1000.0_dp, minor = 80.0_dp

    call check_knot(2)
    call check_knot(-2)

contains

    subroutine check_knot(winding)
        integer, intent(in) :: winding
        class(coordinate_system_t), allocatable :: coords
        real(dp) :: u(3), x(3), xa(3), basis(3, 3), fd(3), xp(3), xm(3), rec(3)
        real(dp) :: err_pos, err_basis, err_inv
        integer :: k, j, ierr

        call write_knot('cinquefoil_chart.nc', winding)
        call make_chartmap_coordinate_system(coords, 'cinquefoil_chart.nc')
        select type (coords)
        type is (chartmap_coordinate_system_t)
            if (coords%axis_winding /= winding) error stop 'axis_winding not read'
            err_pos = 0.0_dp
            err_basis = 0.0_dp
            err_inv = 0.0_dp
            do k = 0, 9
                u = [0.25_dp + 0.05_dp*k, 0.37_dp + 0.6_dp*k, 0.11_dp + 0.7_dp*k]
                call coords%evaluate_cart(u, x)
                call tube(u(1), u(2), sign(1, winding)*u(3), xa)
                err_pos = max(err_pos, norm2(x - xa)/minor)
                call coords%covariant_basis(u, basis)
                do j = 1, 3
                    xp = 0.0_dp
                    xm = 0.0_dp
                    call shifted(coords, u, j, 1.0e-5_dp, xp)
                    call shifted(coords, u, j, -1.0e-5_dp, xm)
                    fd = (xp - xm)/2.0e-5_dp
                    err_basis = max(err_basis, norm2(basis(:, j) - fd)/scale)
                end do
                call coords%from_cart(x, rec, ierr)
                if (ierr /= 0) then
                    print *, 'inverse failed at', u
                    error stop 'Cartesian inverse failed on the knot'
                end if
                call coords%evaluate_cart(rec, xp)
                err_inv = max(err_inv, norm2(xp - x)/scale)
            end do
            print '(a,3es10.2)', 'position, basis, inverse errors:', err_pos, err_basis, &
                err_inv
    if (err_pos > 1.0e-3_dp) error stop 'knot positions wrong away from the stored period'
      if (err_basis > 1.0e-6_dp) error stop 'knot basis disagrees with finite differences'
            if (err_inv > 1.0e-9_dp) error stop 'knot inverse does not round-trip'
            u = [0.5_dp, 1.0_dp, period - 1.0e-7_dp]
            call coords%evaluate_cart(u, xp)
            u(3) = period + 1.0e-7_dp
            call coords%evaluate_cart(u, xm)
      if (norm2(xp - xm) > 1.0e-3_dp) error stop 'knot chart jumps at a field-period seam'
            print '(a,i0,a)', 'PASS: chartmap with axis_winding = ', winding, &
                ' on the cinquefoil knot'
        class default
            error stop 'Unexpected chartmap coordinate type'
        end select
    end subroutine check_knot

    subroutine shifted(c, u, j, h, x)
        type(chartmap_coordinate_system_t), intent(in) :: c
        real(dp), intent(in) :: u(3), h
        integer, intent(in) :: j
        real(dp), intent(out) :: x(3)
        real(dp) :: v(3)

        v = u
        v(j) = v(j) + h
        call c%evaluate_cart(v, x)
    end subroutine shifted

    subroutine tube(rho, theta, zeta, x)
        real(dp), intent(in) :: rho, theta, zeta
        real(dp), intent(out) :: x(3)
        real(dp) :: axis(3), t(3), n(3), b(3)

       axis = scale*[cos(2*zeta) + 0.1_dp*cos(3*zeta), sin(2*zeta) - 0.1_dp*sin(3*zeta), &
                      0.2_dp*sin(5*zeta)]
        t = [-2*sin(2*zeta) - 0.3_dp*sin(3*zeta), 2*cos(2*zeta) - 0.3_dp*cos(3*zeta), &
             cos(5*zeta)]
        t = t/norm2(t)
        n = [-4*cos(2*zeta) - 0.9_dp*cos(3*zeta), -4*sin(2*zeta) + 0.9_dp*sin(3*zeta), &
             -5*sin(5*zeta)]
        n = n - t*dot_product(t, n)
        n = n/norm2(n)
        b = [t(2)*n(3) - t(3)*n(2), t(3)*n(1) - t(1)*n(3), t(1)*n(2) - t(2)*n(1)]
        x = axis + minor*rho*(cos(theta)*n + sin(theta)*b)
    end subroutine tube

    subroutine check(status)
        integer, intent(in) :: status
        if (status /= nf90_noerr) then
            print *, nf90_strerror(status)
            error stop 1
        end if
    end subroutine check

    subroutine write_knot(path, winding_value)
        character(*), intent(in) :: path
        integer, intent(in) :: winding_value
        integer, parameter :: nr = 9, nt = 32, nz = 48
        real(dp) :: rho(nr), theta(nt), zeta(nz), xyz(nr, nt, nz, 3)
        integer :: nc, dims(3), vars(3), pos(3), nfp, winding, i, j, l
        character(len=5), parameter :: names(3) = ['rho  ', 'theta', 'zeta ']
        character(len=1), parameter :: axes(3) = ['x', 'y', 'z']

        rho = [(real(i - 1, dp)/(nr - 1), i=1, nr)]
        theta = [(2.0_dp*pi*real(i - 1, dp)/nt, i=1, nt)]
        zeta = [(period*real(i - 1, dp)/nz, i=1, nz)]
        do l = 1, nz
            do j = 1, nt
                do i = 1, nr
                    call tube(rho(i), theta(j), sign(1, winding_value)*zeta(l), &
                              xyz(i, j, l, :))
                end do
            end do
        end do
        call check(nf90_create(path, nf90_clobber, nc))
        call check(nf90_put_att(nc, nf90_global, 'zeta_convention', 'boozer'))
        call check(nf90_def_dim(nc, 'rho', nr, dims(1)))
        call check(nf90_def_dim(nc, 'theta', nt, dims(2)))
        call check(nf90_def_dim(nc, 'zeta', nz, dims(3)))
        do i = 1, 3
            call check(nf90_def_var(nc, trim(names(i)), nf90_double, [dims(i)], vars(i)))
            call check(nf90_def_var(nc, axes(i), nf90_double, dims, pos(i)))
            call check(nf90_put_att(nc, pos(i), 'units', 'cm'))
        end do
        call check(nf90_def_var(nc, 'num_field_periods', nf90_int, nfp))
        call check(nf90_def_var(nc, 'axis_winding', nf90_int, winding))
        call check(nf90_enddef(nc))
        call check(nf90_put_var(nc, vars(1), rho))
        call check(nf90_put_var(nc, vars(2), theta))
        call check(nf90_put_var(nc, vars(3), zeta))
        call check(nf90_put_var(nc, nfp, 5))
        call check(nf90_put_var(nc, winding, winding_value))
        do i = 1, 3
            call check(nf90_put_var(nc, pos(i), xyz(:, :, :, i)))
        end do
        call check(nf90_close(nc))
    end subroutine write_knot
end program test_chartmap_axis_winding
