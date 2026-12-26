module bc_file
    !> Reader for Boozer-coordinate .bc ASCII files (Strumberger/NEO-2 format).
    !>
    !> Returns the raw file quantities without unit conversion: currents stay
    !> in the file's [A] columns and no derived major radius is computed.
    !> Consumers apply their own conventions (e.g. -mu0/(2 pi) factors).

    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    private
    public :: bc_data_t, read_bc_file

    integer, parameter :: max_header_lines = 100

    type :: bc_data_t
        integer :: m0b, n0b, nsurf, nper, nmode
        real(dp) :: flux !< toroidal flux [Tm^2] from global header
        real(dp) :: a, R !< minor/major radius [m] from global header
        integer, allocatable :: m(:), n(:) !< mode numbers, n without nper
        real(dp), allocatable :: s(:) !< per-surface normalized toroidal flux
        real(dp), allocatable :: iota(:)
        real(dp), allocatable :: Jpol_over_nper(:), Itor(:) !< [A]
        real(dp), allocatable :: rmnc(:, :), zmns(:, :) !< (nsurf, nmode) [m]
        real(dp), allocatable :: vmns(:, :) !< (nsurf, nmode) [ ]
        real(dp), allocatable :: bmnc(:, :) !< (nsurf, nmode) [T]
        !> Stellarator-asymmetric terms, zero in a six-column file.
        real(dp), allocatable :: rmns(:, :), zmnc(:, :), vmnc(:, :), bmns(:, :)
        !> False for a ten-column file (m n rmnc rmns zmnc zmns vmnc vmns bmnc bmns).
        logical :: symmetric = .true.
    end type bc_data_t

contains

    !> Surfaces may list different (m, n) sets. The mode table is their union
    !! in order of first appearance, and a harmonic a surface does not list is
    !! zero there.
    subroutine read_bc_file(filename, d)
        character(len=*), intent(in) :: filename
        type(bc_data_t), intent(out) :: d

        integer, parameter :: max_rows = 10000000
        integer :: iunit, ios, isurf, k, nrows, nlisted, m_int, n_int
        integer, allocatable :: row_surf(:), row_m(:), row_n(:), slot(:)
        real(dp) :: surf_vals(6), row(8), probe(10)
        real(dp), allocatable :: rows(:, :)
        character(len=512) :: line

        open (newunit=iunit, file=trim(filename), status='old', &
              action='read', iostat=ios)
        if (ios /= 0) then
            print *, "bc_file: cannot open file: ", trim(filename)
            error stop
        end if

        call next_matching_line(iunit, line, is_global_header, &
                                "global header (m0b n0b nsurf nper flux a R)")
        read (line, *) d%m0b, d%n0b, d%nsurf, d%nper, d%flux, d%a, d%R
        allocate (d%s(d%nsurf), d%iota(d%nsurf))
        allocate (d%Jpol_over_nper(d%nsurf), d%Itor(d%nsurf))
        allocate (row_surf(1024), row_m(1024), row_n(1024), rows(8, 1024))

        nrows = 0
        do isurf = 1, d%nsurf
            call next_matching_line(iunit, line, is_real_row_6, &
                                    "surface parameter line")
            read (line, *) surf_vals
            call store_surface_params(d, isurf, surf_vals)
            call next_matching_line(iunit, line, is_mode_row, "mode table row")
            if (isurf == 1) then
                read (line, *, iostat=ios) probe
                d%symmetric = ios /= 0
            end if
            nlisted = 0
            do
                call read_mode_row(d, line, m_int, n_int, row, ios)
                if (ios /= 0) exit
                nrows = nrows + 1
                if (nrows > max_rows) error stop "bc_file: mode tables too large"
                if (nrows > size(row_m)) call grow(row_surf, row_m, row_n, rows)
                row_surf(nrows) = isurf
                row_m(nrows) = m_int
                row_n(nrows) = n_int
                rows(:, nrows) = row
                nlisted = nlisted + 1
                read (iunit, '(A)', iostat=ios) line
                if (ios /= 0) exit
            end do
            if (nlisted == 0) error stop "bc_file: empty mode table"
        end do
        close (iunit)

        call collect_modes(row_m(1:nrows), row_n(1:nrows), slot, d%m, d%n)
        d%nmode = size(d%m)
        allocate (d%rmnc(d%nsurf, d%nmode), d%zmns(d%nsurf, d%nmode), source=0.0_dp)
        allocate (d%vmns(d%nsurf, d%nmode), d%bmnc(d%nsurf, d%nmode), source=0.0_dp)
        allocate (d%rmns(d%nsurf, d%nmode), d%zmnc(d%nsurf, d%nmode), source=0.0_dp)
        allocate (d%vmnc(d%nsurf, d%nmode), d%bmns(d%nsurf, d%nmode), source=0.0_dp)
        do k = 1, nrows
            call store_mode(d, row_surf(k), slot(k), rows(:, k))
        end do
    end subroutine read_bc_file

    !> Distinct (m, n) in order of first appearance and the position of every row there.
    subroutine collect_modes(row_m, row_n, slot, m, n)
        integer, intent(in) :: row_m(:), row_n(:)
        integer, allocatable, intent(out) :: slot(:), m(:), n(:)

        integer, allocatable :: first(:)
        integer :: k, j, nmode

        allocate (slot(size(row_m)), first(size(row_m)))
        nmode = 0
        j = 0
        do k = 1, size(row_m)
            ! Surfaces mostly list the modes in the same order.
            j = mod(j, max(nmode, 1)) + 1
            if (.not. same_mode(j)) then
                do j = 1, nmode
                    if (same_mode(j)) exit
                end do
            end if
            if (j > nmode) then
                nmode = j
                first(nmode) = k
            end if
            slot(k) = j
        end do
        ! source= with a vector subscript gets the lower bound 0 from gfortran.
        allocate (m(nmode), n(nmode))
        m = row_m(first(1:nmode))
        n = row_n(first(1:nmode))

    contains

        logical function same_mode(j)
            integer, intent(in) :: j

            same_mode = .false.
            if (j <= nmode) same_mode = row_m(first(j)) == row_m(k) .and. &
                                        row_n(first(j)) == row_n(k)
        end function same_mode
    end subroutine collect_modes

    !> One mode row as (rmnc, zmns, vmns, bmnc, rmns, zmnc, vmnc, bmns); the
    !! asymmetric four are zero in a six-column file.
    subroutine read_mode_row(d, line, m_int, n_int, row, ios)
        type(bc_data_t), intent(in) :: d
        character(len=512), intent(in) :: line
        integer, intent(out) :: m_int, n_int, ios
        real(dp), intent(out) :: row(8)

        real(dp) :: full(8)

        row = 0
        if (d%symmetric) then
            read (line, *, iostat=ios) m_int, n_int, row(1:4)
        else
            ! File order: rmnc rmns zmnc zmns vmnc vmns bmnc bmns.
            read (line, *, iostat=ios) m_int, n_int, full
            row = [full(1), full(4), full(6), full(7), &
                   full(2), full(3), full(5), full(8)]
        end if
    end subroutine read_mode_row

    subroutine store_mode(d, isurf, imode, row)
        type(bc_data_t), intent(inout) :: d
        integer, intent(in) :: isurf, imode
        real(dp), intent(in) :: row(8)

        d%rmnc(isurf, imode) = row(1)
        d%zmns(isurf, imode) = row(2)
        d%vmns(isurf, imode) = row(3)
        d%bmnc(isurf, imode) = row(4)
        d%rmns(isurf, imode) = row(5)
        d%zmnc(isurf, imode) = row(6)
        d%vmnc(isurf, imode) = row(7)
        d%bmns(isurf, imode) = row(8)
    end subroutine store_mode

    subroutine store_surface_params(d, isurf, surf_vals)
        type(bc_data_t), intent(inout) :: d
        integer, intent(in) :: isurf
        real(dp), intent(in) :: surf_vals(6)

        d%s(isurf) = surf_vals(1)
        d%iota(isurf) = surf_vals(2)
        d%Jpol_over_nper(isurf) = surf_vals(3)
        d%Itor(isurf) = surf_vals(4)
    end subroutine store_surface_params

    !> Advance to the next line for which matches() is true, skipping headers
    !! and comments. Aborts with what_expected in the message on EOF.
    subroutine next_matching_line(iunit, line, matches, what_expected)
        integer, intent(in) :: iunit
        character(len=512), intent(out) :: line
        interface
            logical function matches(line)
                character(len=512), intent(in) :: line
            end function matches
        end interface
        character(len=*), intent(in) :: what_expected

        integer :: ios, tries

        do tries = 1, max_header_lines
            read (iunit, '(A)', iostat=ios) line
            if (ios /= 0) then
                print *, "bc_file: unexpected end of file, expected ", &
                    what_expected
                error stop
            end if
            if (matches(line)) return
        end do
        print *, "bc_file: could not find ", what_expected
        error stop
    end subroutine next_matching_line

    logical function is_global_header(line)
        character(len=512), intent(in) :: line

        integer :: ios, ints(4)
        real(dp) :: reals(3)

        read (line, *, iostat=ios) ints, reals
        is_global_header = (ios == 0)
    end function is_global_header

    logical function is_real_row_6(line)
        character(len=512), intent(in) :: line

        integer :: ios
        real(dp) :: vals(6)

        read (line, *, iostat=ios) vals
        is_real_row_6 = (ios == 0)
    end function is_real_row_6

    logical function is_mode_row(line)
        character(len=512), intent(in) :: line

        integer :: ios, ints(2)
        real(dp) :: vals(4)

        read (line, *, iostat=ios) ints, vals
        is_mode_row = (ios == 0)
    end function is_mode_row

    subroutine grow(row_surf, row_m, row_n, rows)
        integer, allocatable, intent(inout) :: row_surf(:), row_m(:), row_n(:)
        real(dp), allocatable, intent(inout) :: rows(:, :)

        integer, allocatable :: i_new(:)
        real(dp), allocatable :: rows_new(:, :)
        integer :: n_old

        n_old = size(row_m)
        allocate (i_new(2*n_old))
        i_new(1:n_old) = row_surf
        call move_alloc(i_new, row_surf)
        allocate (i_new(2*n_old))
        i_new(1:n_old) = row_m
        call move_alloc(i_new, row_m)
        allocate (i_new(2*n_old))
        i_new(1:n_old) = row_n
        call move_alloc(i_new, row_n)
        allocate (rows_new(8, 2*n_old))
        rows_new(:, 1:n_old) = rows
        call move_alloc(rows_new, rows)
    end subroutine grow

end module bc_file
