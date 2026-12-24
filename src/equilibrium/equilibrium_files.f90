!> Opens an equilibrium of any supported format as equilibrium_t. The format
!> follows from the file content.
!>
!> register_equilibrium gives an equilibrium in memory, for example from a solver
!> called through its API, a name. Every reader that takes a file name takes that
!> name as well. Register and release outside parallel regions.
module equilibrium_files
    use equilibrium_base, only: equilibrium_t
    use equilibrium_vmec, only: vmec_equilibrium_t
    use equilibrium_desc, only: desc_equilibrium_t
    use equilibrium_gvec, only: gvec_equilibrium_t

    implicit none
    private

    public :: open_equilibrium, equilibrium_format
    public :: register_equilibrium, release_equilibrium
    public :: FORMAT_UNKNOWN, FORMAT_VMEC, FORMAT_DESC, FORMAT_GVEC, FORMAT_MEMORY

    integer, parameter :: FORMAT_UNKNOWN = 0, FORMAT_VMEC = 1, FORMAT_DESC = 2, &
                          FORMAT_GVEC = 3, FORMAT_MEMORY = 4

    type :: entry_t
        character(len=:), allocatable :: name
        class(equilibrium_t), allocatable :: eq
        type(entry_t), pointer :: next => null()
    end type entry_t

    type(entry_t), pointer, save :: registry => null()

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
        character(len=*), intent(in) :: file
        class(equilibrium_t), allocatable, intent(out) :: eq
        character(len=:), allocatable, intent(out), optional :: message
        character(len=:), allocatable :: text
        type(entry_t), pointer :: entry
        integer :: format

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
    end subroutine open_equilibrium

end module equilibrium_files
