module neo_biotsavart
implicit none

integer, parameter :: dp = kind(1.0d0)
real(dp), parameter :: clight = 2.99792458d10
integer, parameter :: block_size = 128


!> Filamentary coils as a polygonal chain. Current zero marks end of one coil.
type coils_t
    real(dp), dimension(:), allocatable :: x, y, z, current
end type coils_t


contains


recursive subroutine coils_init(x, y, z, current, coils)
    real(dp), intent(in) :: x(:), y(:), z(:), current(:)
    type(coils_t), intent(out) :: coils

    integer :: n_points

    n_points = size(x)
    call allocate_coils_data(coils, n_points)

    coils%x = x
    coils%y = y
    coils%z = z
    coils%current = current
end subroutine coils_init


recursive subroutine coils_deinit(coils)
    type(coils_t), intent(inout) :: coils

    call deallocate_coils_data(coils)
end subroutine coils_deinit


recursive subroutine load_coils_from_file(filename, coils)
    character(*), intent(in) :: filename
    type(coils_t), intent(out) :: coils

    integer :: unit
    integer :: i, n_points

    open(newunit=unit, file=filename, status="old", action="read")
    read(unit, *) n_points
    call allocate_coils_data(coils, n_points)
    do i = 1, n_points
        read(unit, *) coils%x(i), coils%y(i), coils%z(i), coils%current(i)
    end do
    close(unit)
end subroutine load_coils_from_file


recursive subroutine save_coils_to_file(filename, coils)
    character(*), intent(in) :: filename
    type(coils_t), intent(in) :: coils

    integer :: unit
    integer :: i, n_points

    n_points = size(coils%x)
    open(newunit=unit, file=filename, status="replace", action="write")
    write(unit, *) n_points
    do i = 1, n_points
        write(unit, *) coils%x(i), coils%y(i), coils%z(i), coils%current(i)
    end do
    close(unit)
end subroutine save_coils_to_file


recursive subroutine allocate_coils_data(coils, n_points)
    type(coils_t), intent(out) :: coils
    integer, intent(in) :: n_points

    allocate(coils%x(n_points), coils%y(n_points), coils%z(n_points))
    allocate(coils%current(n_points))
end subroutine allocate_coils_data


recursive subroutine deallocate_coils_data(coils)
    type(coils_t), intent(inout) :: coils

    deallocate(coils%x, coils%y, coils%z, coils%current)
end subroutine deallocate_coils_data


!> B per unit I/c of the straight segment from p_i to p_f, with r_i = x - p_i,
!> r_f = x - p_f and their lengths d_i, d_f.
pure function segment_field(r_i, r_f, d_i, d_f) result(B)
    real(dp), intent(in) :: r_i(3), r_f(3), d_i, d_f
    real(dp) :: B(3), c

    c = (d_i + d_f)/(d_i*d_f*(d_i*d_f + dot_product(r_i, r_f)))
    B(1) = c*(r_i(2)*r_f(3) - r_i(3)*r_f(2))
    B(2) = c*(r_i(3)*r_f(1) - r_i(1)*r_f(3))
    B(3) = c*(r_i(1)*r_f(2) - r_i(2)*r_f(1))
end function segment_field

! Not pure below, because nvfortran accepts no directives in pure procedures.

!> Vectors r(k) = x - p(first + k), k = 0..n, from the points of a block to x and
!> their lengths d(k). Consecutive segments share a point.
subroutine point_distances(coils, x, first, n, rx, ry, rz, d)
    type(coils_t), intent(in) :: coils
    real(dp), intent(in) :: x(3)
    integer, intent(in) :: first, n
    real(dp), intent(out) :: rx(0:block_size), ry(0:block_size), rz(0:block_size)
    real(dp), intent(out) :: d(0:block_size)

    integer :: k

    !$omp simd
    do k = 0, n
        rx(k) = x(1) - coils%x(first + k)
        ry(k) = x(2) - coils%y(first + k)
        rz(k) = x(3) - coils%z(first + k)
        d(k) = sqrt(rx(k)**2 + ry(k)**2 + rz(k)**2)
    end do
end subroutine point_distances

!> A of straight segments dl of length l (Hanson and Hirshman 2002),
!> A = sum I/c dl/l log((1 + e)/(1 - e)), e = l/(d_i + d_f).
!> Segments with e**2 <= 0.01 take log((1 + e)/(1 - e)) = 2 e (1 + e**2/3 + ...)
!> up to e**14/15. The relative remainder is below 6e-18, and l is not needed.
function compute_vector_potential(coils, x) result(A)
    type(coils_t), intent(in) :: coils
    real(dp), intent(in) :: x(3)

    real(dp), parameter :: e2_series = 0.01_dp
    real(dp) :: A(3)
    real(dp), dimension(0:block_size) :: rx, ry, rz, d
    real(dp), dimension(block_size) :: dx, dy, dz, l2, c
    real(dp) :: a1, a2, a3, s, e2, e2_max, l
    integer :: first, n, k

    a1 = 0.0_dp
    a2 = 0.0_dp
    a3 = 0.0_dp
    do first = 1, size(coils%x) - 1, block_size
        n = min(block_size, size(coils%x) - first)
        call point_distances(coils, x, first, n, rx, ry, rz, d)
        e2_max = 0.0_dp
        !$omp simd private(s, e2) reduction(max:e2_max)
        do k = 1, n
            dx(k) = rx(k - 1) - rx(k)
            dy(k) = ry(k - 1) - ry(k)
            dz(k) = rz(k - 1) - rz(k)
            l2(k) = dx(k)**2 + dy(k)**2 + dz(k)**2
            s = 1.0_dp/(d(k - 1) + d(k))
            e2 = l2(k)*s*s
            e2_max = max(e2_max, e2)
            c(k) = 2.0_dp*s*(1.0_dp + e2*(1.0_dp/3 + e2*(1.0_dp/5 &
                   + e2*(1.0_dp/7 + e2*(1.0_dp/9 + e2*(1.0_dp/11 &
                   + e2*(1.0_dp/13 + e2*(1.0_dp/15))))))))
        end do
        if (e2_max > e2_series) then
            do k = 1, n
                s = d(k - 1) + d(k)
                if (l2(k) <= e2_series*s*s .or. &
                    coils%current(first + k - 1) == 0.0_dp) cycle
                l = sqrt(l2(k))
                c(k) = log((s + l)/(s - l))/l
            end do
        end if
        !$omp simd private(s) reduction(+:a1, a2, a3)
        do k = 1, n
            s = coils%current(first + k - 1)*c(k)
            a1 = a1 + s*dx(k)
            a2 = a2 + s*dy(k)
            a3 = a3 + s*dz(k)
        end do
    end do
    A = [a1, a2, a3]/clight
end function compute_vector_potential

!> B of straight segments (Hanson and Hirshman 2002),
!> B = sum I/c (d_i + d_f)/(d_i d_f (d_i d_f + r_i.r_f)) r_i x r_f.
function compute_magnetic_field(coils, x) result(B)
    type(coils_t), intent(in) :: coils
    real(dp), intent(in) :: x(3)

    real(dp) :: B(3)
    real(dp), dimension(0:block_size) :: rx, ry, rz, d
    real(dp) :: b1, b2, b3, c, dd, denominator
    integer :: first, n, k

    b1 = 0.0d0
    b2 = 0.0d0
    b3 = 0.0d0
    do first = 1, size(coils%x) - 1, block_size
        n = min(block_size, size(coils%x) - first)
        call point_distances(coils, x, first, n, rx, ry, rz, d)
        !$omp simd private(c, dd, denominator) reduction(+:b1, b2, b3)
        do k = 1, n
            dd = d(k - 1)*d(k)
            denominator = dd*(dd + rx(k - 1)*rx(k) + ry(k - 1)*ry(k) &
                              + rz(k - 1)*rz(k))
            ! x may lie on the line that joins two coils.
            if (coils%current(first + k - 1) == 0.0d0) denominator = 1.0d0
            c = coils%current(first + k - 1)*(d(k - 1) + d(k))/denominator
            b1 = b1 + c*(ry(k - 1)*rz(k) - rz(k - 1)*ry(k))
            b2 = b2 + c*(rz(k - 1)*rx(k) - rx(k - 1)*rz(k))
            b3 = b3 + c*(rx(k - 1)*ry(k) - ry(k - 1)*rx(k))
        end do
    end do
    B = [b1, b2, b3]/clight
end function compute_magnetic_field

!> A, B and their Jacobians dA(i, j) = dA_i/dx_j, dB(i, j) = dB_i/dx_j, summed
!> over the segments with the generated exact segment leaf.
subroutine compute_field_jacobian(coils, x, A, dA, B, dB)
    type(coils_t), intent(in) :: coils
    real(dp), intent(in) :: x(3)
    real(dp), intent(out) :: A(3), dA(3, 3), B(3), dB(3, 3)

    real(dp) :: seg_a(3), seg_b(3), jac_a(3, 3), jac_b(3, 3), c
    integer :: i

    A = 0.0d0
    B = 0.0d0
    dA = 0.0d0
    dB = 0.0d0
    do i = 1, size(coils%x) - 1
        if (coils%current(i) == 0.0d0) cycle
        call biotsavart_segment_jacobian(x(1), x(2), x(3), &
                                         coils%x(i), coils%y(i), coils%z(i), &
                                     coils%x(i + 1), coils%y(i + 1), coils%z(i + 1), &
                         seg_a(1), seg_a(2), seg_a(3), seg_b(1), seg_b(2), seg_b(3), &
       jac_a(1, 1), jac_a(1, 2), jac_a(1, 3), jac_a(2, 1), jac_a(2, 2), jac_a(2, 3), &
                                         jac_a(3, 1), jac_a(3, 2), jac_a(3, 3), &
       jac_b(1, 1), jac_b(1, 2), jac_b(1, 3), jac_b(2, 1), jac_b(2, 2), jac_b(2, 3), &
                                         jac_b(3, 1), jac_b(3, 2), jac_b(3, 3))
        c = coils%current(i)/clight
        A = A + c*seg_a
        B = B + c*seg_b
        dA = dA + c*jac_a
        dB = dB + c*jac_b
    end do
end subroutine compute_field_jacobian

include '../generated/biotsavart_segment_leaves.inc'

end module neo_biotsavart
