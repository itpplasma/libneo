!> VMEC wout file as equilibrium_t.
module equilibrium_vmec
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: vmec_state_t
    use equilibrium_mesh, only: mesh_equilibrium_t

    implicit none
    private

    public :: vmec_equilibrium_t

    type, extends(mesh_equilibrium_t) :: vmec_equilibrium_t
    contains
        procedure :: load
    end type vmec_equilibrium_t

contains

    subroutine load(self, file, message)
        use nctools_module, only: nc_open, nc_close, nc_get, nc_inq_dim
        class(vmec_equilibrium_t), intent(inout) :: self
        character(len=*), intent(in) :: file
        character(len=:), allocatable, intent(out) :: message
        real(dp), allocatable :: axm(:), axn(:)
        type(vmec_state_t) :: st
        integer :: ncid, lens(2), n, lasym, naxis

        message = ''
        call nc_open(trim(file), ncid)
        call nc_inq_dim(ncid, 'rmnc', lens)
        call nc_inq_dim(ncid, 'raxis_cc', naxis)
        st%mnmax = lens(1)
        st%ns = lens(2)
        n = st%ns - 1
        call nc_get(ncid, 'nfp', st%nfp)
        call nc_get(ncid, 'lasym__logical__', lasym)
        st%lasym = lasym == 1
        call nc_get(ncid, 'Rmajor_p', st%rmajor)
        ! VMEC divides the signed volume by the area, and the volume is negative for
        ! a boundary traversed in the other poloidal direction.
        st%rmajor = abs(st%rmajor)
        allocate (axm(st%mnmax), axn(st%mnmax), st%xm(st%mnmax), st%xn(st%mnmax))
        call nc_get(ncid, 'xm', axm)
        call nc_get(ncid, 'xn', axn)
        st%xm = nint(axm)
        st%xn = nint(axn)
        allocate (st%phi(0:n), st%iotaf(0:n), st%iotas(0:n), st%presf(0:n))
        call nc_get(ncid, 'phi', st%phi)
        call nc_get(ncid, 'iotaf', st%iotaf)
        call nc_get(ncid, 'iotas', st%iotas)
        call nc_get(ncid, 'presf', st%presf)
        allocate (st%rmnc(st%mnmax, 0:n), st%zmns(st%mnmax, 0:n), st%lmns(st%mnmax, 0:n))
        allocate (st%rmns(st%mnmax, 0:n), st%zmnc(st%mnmax, 0:n), st%lmnc(st%mnmax, 0:n), &
                  source=0.0_dp)
        call nc_get(ncid, 'rmnc', st%rmnc)
        call nc_get(ncid, 'zmns', st%zmns)
        call nc_get(ncid, 'lmns', st%lmns)
        allocate (st%raxis_cc(0:naxis - 1), st%zaxis_cs(0:naxis - 1))
        allocate (st%raxis_cs(0:naxis - 1), st%zaxis_cc(0:naxis - 1), source=0.0_dp)
        call nc_get(ncid, 'raxis_cc', st%raxis_cc)
        call nc_get(ncid, 'zaxis_cs', st%zaxis_cs)
        if (st%lasym) then
            call nc_get(ncid, 'rmns', st%rmns)
            call nc_get(ncid, 'zmnc', st%zmnc)
            call nc_get(ncid, 'lmnc', st%lmnc)
            call nc_get(ncid, 'raxis_cs', st%raxis_cs)
            call nc_get(ncid, 'zaxis_cc', st%zaxis_cc)
        end if
        call nc_close(ncid)
        call self%set_state(st)
    end subroutine load

end module equilibrium_vmec
