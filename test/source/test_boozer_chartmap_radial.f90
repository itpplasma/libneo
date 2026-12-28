!> Covariant radial field that a Boozer map yields from its geometry.
!>
!> 1. An analytic non-axisymmetric map. |B| follows from the Jacobian, so that B_s =
!>    B . e_s with B = B^phi (e_phi + iota e_theta), B^phi = torflux/sqrt(g), is known
!>    without the formula under test, which uses |B|**2/(B_phi + iota B_theta).
!> 2. A VMEC file against the conversion that wrote its map. B_s is only 4e-5 of
!>    B_phi in this nearly quasi-axisymmetric field, so an error of 1e-6 in the
!>    toroidal angle of the map changes it by several per cent.
program test_boozer_chartmap_radial
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use boozer_coordinates_mod, only: use_B_r
    use boozer_sub, only: get_boozer_coordinates, splint_boozer_coord, &
        build_boozer_from_chartmap
    use boozer_chartmap, only: export_boozer_chartmap, load_boozer_from_chartmap
    use boozer_chartmap_types, only: boozer_chartmap_data_t
    use new_vmec_stuff_mod, only: vmec_B_scale, vmec_RZ_scale
    implicit none

    real(dp), parameter :: twopi = 8.0_dp*atan(1.0_dp)
    integer, parameter :: n_points = 60, nfp = 2
    character(len=8), parameter :: label(5) = [character(len=8) :: &
        'B_s', 'dB_s/ds', 'dB_s/dth', 'dB_s/dph', '|grad s|']
    !> The quintic splines of the 41 x 48 x 48 map resolve all five to 3e-7.
    real(dp), parameter :: tol_analytic(5) = 1.0e-6_dp
    real(dp), parameter :: tol_vmec(5) = [0.12_dp, 0.2_dp, 0.12_dp, 0.12_dp, 2e-4_dp]
    real(dp) :: points(3, n_points), want(5, n_points), got(5, n_points)
    type(boozer_chartmap_data_t) :: d
    integer :: i
    logical :: failed

    failed = .false.
    call spread_points(points)
    use_B_r = .true.

    do i = 1, n_points
        want(:, i) = exact(points(:, i))
    end do
    call analytic_map(41, 48, 48, d)
    call build_boozer_from_chartmap(d)
    call sample(points, got)
    call compare('analytic', got, tol_analytic)

    ! The mirror image reverses zeta against the geometric toroidal angle.
    call analytic_map(41, 48, 48, d)
    d%y = -d%y
    call build_boozer_from_chartmap(d)
    call sample(points, got)
    call compare('mirrored', got, tol_analytic)

    ! B scales with b, lengths with c: B_s with b*c, |grad s| with 1/c.
    vmec_B_scale = 2.0_dp
    vmec_RZ_scale = 3.0_dp
    call analytic_map(41, 48, 48, d)
    call build_boozer_from_chartmap(d)
    call sample(points, got)
    got(1:4, :) = got(1:4, :)/6.0_dp
    got(5, :) = got(5, :)*3.0_dp
    call compare('scaled', got, tol_analytic)
    vmec_B_scale = 1.0_dp
    vmec_RZ_scale = 1.0_dp

    call get_boozer_coordinates('wout.nc')
    call sample(points, want)
    call export_boozer_chartmap('radial_map.nc')
    call load_boozer_from_chartmap('radial_map.nc')
    call sample(points, got)
    call compare('VMEC', got, tol_vmec)

    use_B_r = .false.
    call load_boozer_from_chartmap('radial_map.nc')
    call sample(points, got)
    if (any(abs(got(1:4, :)) > 0.0_dp)) then
        print *, 'FAIL: B_s without use_B_r'
        failed = .true.
    end if
    if (failed) error stop 'test_boozer_chartmap_radial failed'
    print *, 'PASS'

contains

    subroutine spread_points(p)
        real(dp), intent(out) :: p(:, :)
        integer :: k

        do k = 1, size(p, 2)
            p(1, k) = 0.05_dp + 0.9_dp*modulo(0.754877666_dp*k, 1.0_dp)
            p(2, k) = twopi*modulo(0.569840291_dp*k, 1.0_dp)
            p(3, k) = twopi*modulo(0.438579021_dp*k, 1.0_dp)
        end do
    end subroutine spread_points

    pure real(dp) function iota_at(s)
        real(dp), intent(in) :: s

        iota_at = 0.7_dp + 0.4_dp*s
    end function iota_at

    !> Cartesian position in cm. u = (s, theta, zeta).
    pure function position(u) result(x)
        real(dp), intent(in) :: u(3)
        real(dp) :: x(3), rho, big_r, phi

        rho = sqrt(u(1))
        big_r = 500.0_dp + 90.0_dp*rho*cos(u(2)) + 12.0_dp*rho*cos(u(2) - nfp*u(3)) &
            + 15.0_dp*cos(nfp*u(3)) + 6.0_dp*u(1)*sin(2.0_dp*u(2))
        phi = u(3) + 0.03_dp*rho*sin(u(2) - nfp*u(3)) + 0.02_dp*u(1)*cos(nfp*u(3))
        x = [big_r*cos(phi), big_r*sin(phi), 110.0_dp*rho*sin(u(2)) &
            + 9.0_dp*rho*sin(u(2) - nfp*u(3)) + 14.0_dp*sin(nfp*u(3))]
    end function position

    !> Eighth-order difference.
    pure function basis(u, direction) result(e)
        real(dp), intent(in) :: u(3)
        integer, intent(in) :: direction
        real(dp) :: e(3), v(3), h
        real(dp), parameter :: w(4) = &
            [4.0_dp/5.0_dp, -1.0_dp/5.0_dp, 4.0_dp/105.0_dp, -1.0_dp/280.0_dp]
        integer :: k

        h = 2.0e-3_dp
        if (direction == 1) h = 2.0e-2_dp*u(1)
        e = 0.0_dp
        do k = 1, 4
            v = u
            v(direction) = u(direction) + k*h
            e = e + w(k)/h*position(v)
            v(direction) = u(direction) - k*h
            e = e - w(k)/h*position(v)
        end do
    end function basis

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)

        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    !> torflux of the analytic map, G cm^2. (s, theta, zeta) is left-handed and
    !> B_phi > 0, so that the flux is negative.
    pure real(dp) function flux()
        flux = -1.0e8_dp
    end function flux

    pure real(dp) function radial(u)
        real(dp), intent(in) :: u(3)
        real(dp) :: e(3, 3)

        e(:, 1) = basis(u, 1)
        e(:, 2) = basis(u, 2)
        e(:, 3) = basis(u, 3)
        radial = dot_product(e(:, 1), e(:, 3) + iota_at(u(1))*e(:, 2)) &
            *flux()/dot_product(e(:, 1), cross(e(:, 2), e(:, 3)))
    end function radial

    !> B_s, its derivatives and |grad s|.
    pure function exact(u) result(q)
        real(dp), intent(in) :: u(3)
        real(dp) :: q(5), h(3), v(3), n(3)
        integer :: k

        q(1) = radial(u)
        h = [1.0e-3_dp*u(1), 1.0e-3_dp, 1.0e-3_dp]
        do k = 1, 3
            v = 0.0_dp
            v(k) = h(k)
            q(1 + k) = (8.0_dp*(radial(u + v) - radial(u - v)) &
                - radial(u + 2.0_dp*v) + radial(u - 2.0_dp*v))/(12.0_dp*h(k))
        end do
        n = cross(basis(u, 2), basis(u, 3))
        q(5) = norm2(n)/abs(dot_product(basis(u, 1), n))
    end function exact

    subroutine analytic_map(n_rho, n_theta, n_phi, map)
        integer, intent(in) :: n_rho, n_theta, n_phi
        type(boozer_chartmap_data_t), intent(out) :: map
        real(dp) :: u(3), x(3), jacobian
        integer :: j, k, l

        map%n_rho = n_rho
        map%n_s = n_rho
        map%n_theta = n_theta + 1
        map%n_phi = n_phi + 1
        map%nfp = nfp
        map%torflux = flux()
        map%rmajor = 5.0_dp
        allocate (map%rho(n_rho), map%s(n_rho), map%A_phi(n_rho))
        allocate (map%B_theta(n_rho), map%B_phi(n_rho))
        map%rho = [(0.1_dp + 0.9_dp*real(j - 1, dp)/real(n_rho - 1, dp), j=1, n_rho)]
        map%s = [(0.01_dp + 0.99_dp*real(j - 1, dp)/real(n_rho - 1, dp), j=1, n_rho)]
        map%h_rho = map%rho(2) - map%rho(1)
        map%h_s = map%s(2) - map%s(1)
        map%h_theta = twopi/real(n_theta, dp)
        map%h_phi = twopi/real(nfp*n_phi, dp)
        map%A_phi = -flux()*(0.7_dp*map%s + 0.2_dp*map%s**2)
        map%B_theta = 4.0e5_dp*map%rho**2
        map%B_phi = 2.0e7_dp - 3.0e5_dp*map%rho**2
        allocate (map%Bmod(n_rho, n_theta + 1, n_phi + 1))
        allocate (map%x(n_rho, n_theta, n_phi), map%y(n_rho, n_theta, n_phi))
        allocate (map%z(n_rho, n_theta, n_phi))
        do l = 1, n_phi + 1
            do k = 1, n_theta + 1
                do j = 1, n_rho
                    u = [map%rho(j)**2, map%h_theta*real(k - 1, dp), map%h_phi*real(l - 1, dp)]
                    jacobian = dot_product(basis(u, 1), cross(basis(u, 2), basis(u, 3)))
                    map%Bmod(j, k, l) = sqrt((map%B_phi(j) + iota_at(u(1))*map%B_theta(j)) &
                        *flux()/jacobian)
                    if (k > n_theta .or. l > n_phi) cycle
                    x = position(u)
                    map%x(j, k, l) = x(1)
                    map%y(j, k, l) = x(2)
                    map%z(j, k, l) = x(3)
                end do
            end do
        end do
    end subroutine analytic_map

    !> B_s, its three derivatives and |grad s| of the loaded field.
    subroutine sample(p, q)
        real(dp), intent(in) :: p(:, :)
        real(dp), intent(out) :: q(:, :)
        real(dp) :: ath, aph, dath, daph, d2aph, d3aph, bth, dbth, d2bth, bph, dbph, d2bph
        real(dp) :: bmod, dbmod(3), d2bmod(6), br, dbr(3), d2br(6), gss
        integer :: k

        do k = 1, size(p, 2)
            gss = 0.0_dp
            call splint_boozer_coord(p(1, k), p(2, k), p(3, k), 0, ath, aph, dath, daph, &
                d2aph, d3aph, bth, dbth, d2bth, bph, dbph, d2bph, bmod, dbmod, d2bmod, &
                br, dbr, d2br, gss)
            q(1, k) = br
            q(2:4, k) = dbr
            q(5, k) = gss
        end do
    end subroutine sample

    subroutine compare(name, values, tol)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: values(:, :), tol(:)
        real(dp) :: err
        integer :: k

        do k = 1, 5
            err = sqrt(sum((values(k, :) - want(k, :))**2)/sum(want(k, :)**2))
            print '(a, 1x, a, a, es10.2)', name, label(k), ' relative rms difference', err
            ! The bit pattern orders NaN above every finite number, also when the
            ! compiler assumes that there is none.
            if (transfer(err, 0_int64) >= transfer(tol(k), 0_int64)) then
                print *, 'FAIL: ', name, ' ', label(k)
                failed = .true.
            end if
        end do
    end subroutine compare
end program test_boozer_chartmap_radial
