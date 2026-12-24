!> Opens an equilibrium file of any supported format as equilibrium_t. The format
!> follows from the file content.
module equilibrium_files
    use equilibrium_base, only: equilibrium_t
    use equilibrium_vmec, only: vmec_equilibrium_t
    use equilibrium_desc, only: desc_equilibrium_t
    use equilibrium_gvec, only: gvec_equilibrium_t

    implicit none
    private

    public :: open_equilibrium, equilibrium_format
    public :: FORMAT_UNKNOWN, FORMAT_VMEC, FORMAT_DESC, FORMAT_GVEC

    integer, parameter :: FORMAT_UNKNOWN = 0, FORMAT_VMEC = 1, FORMAT_DESC = 2, &
                          FORMAT_GVEC = 3

contains

    integer function equilibrium_format(file) result(format)
        use fortio_hdf5_reader, only: hdf5_file_t
        use fortio_status, only: fortio_status_t
        character(len=*), intent(in) :: file
        type(hdf5_file_t) :: h
        type(fortio_status_t) :: status
        character(len=8) :: head
        integer :: unit, ios

        format = FORMAT_UNKNOWN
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

        logical function holds(path)
            character(len=*), intent(in) :: path

            call h%exists(path, holds, status)
            holds = holds .and. status%ok()
            call status%clear()
        end function holds
    end function equilibrium_format

    !> Without message, a failure stops the program.
    subroutine open_equilibrium(file, eq, message)
        character(len=*), intent(in) :: file
        class(equilibrium_t), allocatable, intent(out) :: eq
        character(len=:), allocatable, intent(out), optional :: message
        character(len=:), allocatable :: text

        text = ''
        select case (equilibrium_format(file))
        case (FORMAT_VMEC)
            allocate (vmec_equilibrium_t :: eq)
        case (FORMAT_DESC)
            allocate (desc_equilibrium_t :: eq)
        case (FORMAT_GVEC)
            allocate (gvec_equilibrium_t :: eq)
        case default
            text = trim(file)//' is not a readable VMEC, DESC or GVEC equilibrium'
        end select
        if (allocated(eq)) call eq%load(file, text)
        if (present(message)) then
            message = text
        else if (len(text) > 0) then
            print *, 'open_equilibrium: ', text
            error stop 'open_equilibrium failed'
        end if
    end subroutine open_equilibrium

end module equilibrium_files
