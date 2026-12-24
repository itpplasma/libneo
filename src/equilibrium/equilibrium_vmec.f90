!> VMEC wout file as equilibrium_t. state() returns the stored arrays.
module equilibrium_vmec
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: equilibrium_t, vmec_state_t, harmonics_t
    use spl_three_to_five_sub, only: spl_reg

    implicit none
    private

    public :: vmec_equilibrium_t

    type, extends(equilibrium_t) :: vmec_equilibrium_t
        type(vmec_state_t) :: stored
    contains
        procedure :: load
        procedure :: harmonics
        procedure :: profiles
        procedure :: state
    end type vmec_equilibrium_t

contains

    subroutine load(self, file, message)
        use nctools_module, only: nc_open, nc_close, nc_get, nc_inq_dim
        class(vmec_equilibrium_t), intent(inout) :: self
        character(len=*), intent(in) :: file
        character(len=:), allocatable, intent(out) :: message
        real(dp), allocatable :: axm(:), axn(:)
        integer :: ncid, lens(2), n, lasym, naxis

        message = ''
        call nc_open(trim(file), ncid)
        call nc_inq_dim(ncid, 'rmnc', lens)
        call nc_inq_dim(ncid, 'raxis_cc', naxis)
        associate (st => self%stored)
            st%mnmax = lens(1)
            st%ns = lens(2)
            n = st%ns - 1
            call nc_get(ncid, 'nfp', st%nfp)
            call nc_get(ncid, 'lasym__logical__', lasym)
            st%lasym = lasym == 1
            call nc_get(ncid, 'Rmajor_p', st%rmajor)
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
            self%nfp = st%nfp
            self%lasym = st%lasym
            self%phiedge = st%phi(n)
            self%ns_state = st%ns
            allocate (self%xm(st%mnmax), source=st%xm)
            allocate (self%xn(st%mnmax), source=st%xn)
        end associate
        call nc_close(ncid)
    end subroutine load

    subroutine state(self, st)
        class(vmec_equilibrium_t), intent(in) :: self
        type(vmec_state_t), intent(out) :: st

        st = self%stored
    end subroutine state

    subroutine harmonics(self, s, h)
        class(vmec_equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: s
        type(harmonics_t), intent(inout) :: h
        integer :: k, p

        do k = 1, size(self%xm)
            p = mod(abs(self%xm(k)), 2)
            call radial(self%stored%rmnc(k, :), p, .false., s, h%rc(k), h%drc(k))
            call radial(self%stored%zmns(k, :), p, .false., s, h%zs(k), h%dzs(k))
            call radial(self%stored%lmns(k, :), p, .true., s, h%ls(k), h%dls(k))
            if (.not. self%lasym) cycle
            call radial(self%stored%rmns(k, :), p, .false., s, h%rs(k), h%drs(k))
            call radial(self%stored%zmnc(k, :), p, .false., s, h%zc(k), h%dzc(k))
            call radial(self%stored%lmnc(k, :), p, .true., s, h%lc(k), h%dlc(k))
        end do
    end subroutine harmonics

    subroutine profiles(self, s, iota, pressure)
        class(vmec_equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: s
        real(dp), intent(out) :: iota, pressure
        real(dp) :: slope

        call radial(self%stored%iotas, 0, .true., s, iota, slope)
        call radial(self%stored%presf, 0, .false., s, pressure, slope)
    end subroutine profiles

    !> Quintic spline of c_j/sqrt(s_j)**parity times sqrt(s)**parity, at s > 0
    !> for odd parity.
    subroutine radial(c, parity, half, s, f, df)
        real(dp), intent(in) :: c(0:), s
        integer, intent(in) :: parity
        logical, intent(in) :: half
        real(dp), intent(out) :: f, df
        real(dp) :: coef(0:5, ubound(c, 1) + 1), hs, s0, t, v, dv, r
        integer :: first, i, j, k, n

        hs = 1.0_dp/real(ubound(c, 1), dp)
        first = merge(1, 0, half .or. parity == 1)
        s0 = real(first, dp)*hs - merge(0.5_dp*hs, 0.0_dp, half)
        n = ubound(c, 1) + 1 - first
        do j = 1, n
            coef(0, j) = c(first + j - 1)
            if (parity == 1) coef(0, j) = coef(0, j)/sqrt(s0 + real(j - 1, dp)*hs)
        end do
        call spl_reg(5, n, hs, coef(:, 1:n))
        i = max(1, min(n - 1, 1 + floor((s - s0)/hs)))
        t = s - s0 - real(i - 1, dp)*hs
        v = 0.0_dp
        dv = 0.0_dp
        do k = 5, 0, -1
            dv = v + t*dv
            v = coef(k, i) + t*v
        end do
        f = v
        df = dv
        if (parity == 0) return
        r = sqrt(s)
        f = v*r
        df = 0.0_dp
        if (r > 0.0_dp) df = dv*r + 0.5_dp*v/r
    end subroutine radial

end module equilibrium_vmec
