!> Opens an equilibrium of any supported format as equilibrium_t. The format
!> follows from the file content.
!>
!> register_equilibrium gives an equilibrium in memory, for example from a solver
!> called through its API, a name. Every reader that takes a file name takes that
!> name as well. Register and release outside parallel regions.
!>
!> open_equilibrium always measures the radial current of the equilibrium and warns if it
!> is large. No setting turns that off. It then solves lambda of a VMEC file again, see
!> remove_radial_current.
module equilibrium_files
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: equilibrium_t, vmec_state_t
    use equilibrium_vmec, only: vmec_equilibrium_t
    use equilibrium_desc, only: desc_equilibrium_t
    use equilibrium_gvec, only: gvec_equilibrium_t

    implicit none
    private

    public :: open_equilibrium, equilibrium_format
    public :: register_equilibrium, release_equilibrium
    public :: radial_current_removed
    public :: FORMAT_UNKNOWN, FORMAT_VMEC, FORMAT_DESC, FORMAT_GVEC, FORMAT_MEMORY

    integer, parameter :: FORMAT_UNKNOWN = 0, FORMAT_VMEC = 1, FORMAT_DESC = 2, &
                          FORMAT_GVEC = 3, FORMAT_MEMORY = 4

    type :: entry_t
        character(len=:), allocatable :: name
        class(equilibrium_t), allocatable :: eq
        type(entry_t), pointer :: next => null()
    end type entry_t

    type(entry_t), pointer, save :: registry => null()

    !> Whether lambda of a VMEC file with a large radial current is solved again with more
    !> modes. .false. keeps the field of the file.
    logical, public, save :: remove_radial_current = .true.

    !> The solved lambda comes with more surfaces than the file has. .true. gives it on the
    !> surfaces of the file, for the check of their number and for derivatives by the file.
    logical, public, save :: keep_file_surfaces = .false.

    !> Smallest number of radial intervals for the solution of lambda.
    integer, parameter :: SOLUTION_INTERVALS = 200

    !> Lambda of the last file for the readers that open it several times.
    type(vmec_state_t), save :: repaired_from, repaired
    character(len=:), allocatable, save :: repaired_file

    !> Radial drift by the radial current of the last opened equilibrium relative to its
    !> grad-B drift (equilibrium_consistency), -1 before.
    real(dp), public, protected :: radial_current = -1.0_dp
    !> Whether the last opened equilibrium has another lambda than its file.
    logical, public, protected :: lambda_solved = .false.
    !> Largest m and n of the last opened file. They set the angular grid of the splines, also
    !> after lambda got more modes.
    integer, public, protected :: file_modes(2) = 0
    character(len=:), allocatable, save :: warned_file
    real(dp), save :: warned_current

contains

    !> Stores a copy of eq under name and replaces an earlier one.
    subroutine register_equilibrium(name, eq)
        character(len=*), intent(in) :: name
        class(equilibrium_t), intent(in) :: eq
        type(entry_t), pointer :: entry

        call release_equilibrium(name)
        allocate (entry)
        entry%name = trim(name)
        allocate (entry%eq, source=eq)
        entry%next => registry
        registry => entry
    end subroutine register_equilibrium

    subroutine release_equilibrium(name)
        character(len=*), intent(in) :: name
        type(entry_t), pointer :: entry, previous

        previous => null()
        entry => registry
        do while (associated(entry))
            if (entry%name == trim(name)) then
                if (associated(previous)) then
                    previous%next => entry%next
                else
                    registry => entry%next
                end if
                deallocate (entry)
                return
            end if
            previous => entry
            entry => entry%next
        end do
    end subroutine release_equilibrium

    function find(name) result(entry)
        character(len=*), intent(in) :: name
        type(entry_t), pointer :: entry

        entry => registry
        do while (associated(entry))
            if (entry%name == trim(name)) return
            entry => entry%next
        end do
    end function find

    integer function equilibrium_format(file) result(format)
        use fortio_hdf5_reader, only: hdf5_file_t
        use fortio_status, only: fortio_status_t
        character(len=*), intent(in) :: file
        type(hdf5_file_t) :: h
        type(fortio_status_t) :: status
        character(len=8) :: head
        integer :: unit, ios

        format = FORMAT_UNKNOWN
        if (associated(find(file))) then
            format = FORMAT_MEMORY
            return
        end if
        head = ''
        open (newunit=unit, file=trim(file), access='stream', status='old', &
              action='read', iostat=ios)
        if (ios /= 0) return
        read (unit, iostat=ios) head
        close (unit)
        if (ios /= 0) return
        if (head(1:3) == 'CDF') then
            format = FORMAT_VMEC
        else if (head == '## MHD3D') then
            format = FORMAT_GVEC
        else if (head(2:4) == 'HDF') then
            ! netCDF-4 files are HDF5 as well
            call h%open(trim(file), status)
            if (.not. status%ok()) return
            if (holds('/rmnc')) then
                format = FORMAT_VMEC
            else if (holds('/_equilibria') .or. holds('/_R_lmn')) then
                format = FORMAT_DESC
            end if
            call h%close(status)
        end if

    contains

        function holds(path) result(found)
            character(len=*), intent(in) :: path
            logical :: found

            call h%exists(path, found, status)
            found = found .and. status%ok()
            call status%clear()
        end function holds
    end function equilibrium_format

    !> Without message, a failure stops the program.
    subroutine open_equilibrium(file, eq, message)
        use equilibrium_consistency, only: LARGE_RADIAL_CURRENT
        character(len=*), intent(in) :: file
        class(equilibrium_t), allocatable, intent(out) :: eq
        character(len=:), allocatable, intent(out), optional :: message
        character(len=:), allocatable :: text
        type(entry_t), pointer :: entry
        integer :: format

        lambda_solved = .false.
        text = ''
        format = equilibrium_format(file)
        select case (format)
        case (FORMAT_MEMORY)
            entry => find(file)
            allocate (eq, source=entry%eq)
        case (FORMAT_VMEC)
            allocate (vmec_equilibrium_t :: eq)
        case (FORMAT_DESC)
            allocate (desc_equilibrium_t :: eq)
        case (FORMAT_GVEC)
            allocate (gvec_equilibrium_t :: eq)
        case default
            text = trim(file)//' is not a readable VMEC, DESC or GVEC equilibrium'
        end select
        if (allocated(eq) .and. format /= FORMAT_MEMORY) call eq%load(file, text)
        if (present(message)) then
            message = text
        else if (len(text) > 0) then
            print *, 'open_equilibrium: ', text
            error stop 'open_equilibrium failed'
        end if
        if (len(text) > 0) return
        call check_radial_current(trim(file), eq)
        if (.not. remove_radial_current .or. radial_current <= LARGE_RADIAL_CURRENT) return
        select type (eq)
        type is (vmec_equilibrium_t)
            call repair(trim(file), eq)
            if (keep_file_surfaces) call restrict(eq)
        end select
    end subroutine open_equilibrium

    !> Readers open a file several times. The warning appears once per file and value.
    subroutine check_radial_current(file, eq)
        use, intrinsic :: iso_fortran_env, only: error_unit
        use equilibrium_base, only: vmec_state_t
        use equilibrium_consistency, only: LARGE_RADIAL_CURRENT, radial_current_drift
        character(len=*), intent(in) :: file
        class(equilibrium_t), intent(in) :: eq
        type(vmec_state_t) :: st

        call eq%state(st)
        file_modes = [maxval(abs(st%xm)), maxval(abs(st%xn))]
        radial_current = radial_current_drift(st)
        if (radial_current <= LARGE_RADIAL_CURRENT) return
        if (allocated(warned_file)) then
            if (warned_file == file .and. radial_current == warned_current) return
            deallocate (warned_file)
        end if
        allocate (warned_file, source=file)
        warned_current = radial_current
        write (error_unit, '(a,f0.1,a)') 'WARNING: '//file//' has a radial current, '// &
            'which changes the radial drift by ', 100.0_dp*radial_current, &
            ' % of the grad-B drift.'
        write (error_unit, '(a)') 'An equilibrium has none. Orbits, losses and Boozer '// &
            'coordinates can be wrong. Solve with more poloidal and toroidal modes.'
    end subroutine check_radial_current

    !> Takes the solved lambda if it lowers the radial current of every surface.
    subroutine repair(file, eq)
        use, intrinsic :: iso_fortran_env, only: error_unit
        use equilibrium_consistency, only: current_falls, radial_current_drift
        use equilibrium_lambda, only: solve_lambda
        character(len=*), intent(in) :: file
        type(vmec_equilibrium_t), intent(inout) :: eq
        type(vmec_state_t) :: st, refined
        real(dp) :: field_error
        integer :: crossing
        logical :: good

        call eq%state(st)
        if (allocated(repaired_file)) then
            if (repaired_file == file .and. same_state(st, repaired_from)) then
                call eq%set_state(repaired)
                lambda_solved = repaired%mnmax > repaired_from%mnmax
                return
            end if
            deallocate (repaired_file)
        end if
        repaired_from = st
        call refine(eq, st)
        refined = st
        call solve_lambda(st, field_error, crossing)
        good = crossing == 0
        if (good) good = current_falls(refined, st)
        if (good) then
            write (error_unit, '(a,f0.2,a,es8.1,a)') 'Lambda is solved again with more '// &
                'modes. This changes B by ', 100.0_dp*field_error, &
                ' % and leaves', 100.0_dp*radial_current_drift(st), ' % of the drift.'
            write (error_unit, '(a)') 'The switch remove_radial_current = .false. keeps '// &
                'the field of the file.'
        else
            write (error_unit, '(a)') 'The field of the file is kept, since no lambda '// &
                'removes the current. Its surfaces probably cross.'
            st = repaired_from
        end if
        repaired = st
        lambda_solved = good
        allocate (repaired_file, source=file)
        call eq%set_state(st)
    end subroutine repair

    !> Lambda is solved with straight lines of R and Z between the surfaces, and orbits see
    !> their splines. The two metrics agree only on a fine mesh. On a coarse one the solved
    !> field gets a radial current back in the splines. The odd refinement keeps the half
    !> mesh of the file.
    subroutine refine(eq, st)
        use equilibrium_base, only: sampled_state
        type(vmec_equilibrium_t), intent(inout) :: eq
        type(vmec_state_t), intent(inout) :: st
        type(vmec_state_t) :: fine
        integer :: factor

        factor = (SOLUTION_INTERVALS + st%ns - 2)/(st%ns - 1)
        factor = factor + modulo(factor + 1, 2)
        if (factor == 1) return
        eq%ns_state = factor*(st%ns - 1) + 1
        call sampled_state(eq, fine)
        fine%rmajor = st%rmajor
        fine%raxis_cc = st%raxis_cc
        fine%raxis_cs = st%raxis_cs
        fine%zaxis_cc = st%zaxis_cc
        fine%zaxis_cs = st%zaxis_cs
        st = fine
    end subroutine refine

    !> Puts the repaired state on the surfaces of the file.
    subroutine restrict(eq)
        type(vmec_equilibrium_t), intent(inout) :: eq
        type(vmec_state_t) :: st
        integer :: factor, j, n
        integer, allocatable :: full(:), half(:)

        if (repaired%ns == repaired_from%ns) return
        st = repaired
        n = repaired_from%ns - 1
        factor = (st%ns - 1)/n
        full = [(factor*j, j=0, n)]
        half = [0, (factor*(j - 1) + (factor + 1)/2, j=1, n)]
        st%ns = repaired_from%ns
        call select_surfaces(st%rmnc, full)
        call select_surfaces(st%rmns, full)
        call select_surfaces(st%zmnc, full)
        call select_surfaces(st%zmns, full)
        call select_surfaces(st%lmnc, half)
        call select_surfaces(st%lmns, half)
        st%phi = repaired_from%phi
        st%iotas = repaired_from%iotas
        st%iotaf = repaired_from%iotaf
        st%presf = repaired_from%presf
        call eq%set_state(st)
    end subroutine restrict

    pure subroutine select_surfaces(c, rows)
        real(dp), allocatable, intent(inout) :: c(:, :)
        integer, intent(in) :: rows(0:)
        real(dp), allocatable :: selected(:, :)

        allocate (selected(size(c, 1), 0:ubound(rows, 1)))
        selected(:, :) = c(:, rows)
        call move_alloc(selected, c)
    end subroutine select_surfaces

    pure logical function same_state(a, b)
        type(vmec_state_t), intent(in) :: a, b

        same_state = a%ns == b%ns .and. a%mnmax == b%mnmax .and. a%nfp == b%nfp &
                     .and. (a%lasym .eqv. b%lasym)
        if (.not. same_state) return
        same_state = all(a%xm == b%xm) .and. all(a%xn == b%xn) &
                     .and. all(a%rmnc == b%rmnc) .and. all(a%rmns == b%rmns) &
                     .and. all(a%zmnc == b%zmnc) .and. all(a%zmns == b%zmns) &
                     .and. all(a%lmnc == b%lmnc) .and. all(a%lmns == b%lmns) &
                     .and. all(a%phi == b%phi) .and. all(a%iotas == b%iotas) &
                     .and. all(a%iotaf == b%iotaf) .and. all(a%presf == b%presf)
    end function same_state

    !> Whether the last opening of file replaced its lambda. st is then its state.
    logical function radial_current_removed(file, st) result(removed)
        character(len=*), intent(in) :: file
        type(vmec_state_t), intent(out) :: st

        removed = .false.
        if (.not. remove_radial_current .or. .not. allocated(repaired_file)) return
        if (repaired_file /= trim(file) .or. repaired%mnmax == repaired_from%mnmax) return
        removed = .true.
        st = repaired
    end function radial_current_removed

end module equilibrium_files
