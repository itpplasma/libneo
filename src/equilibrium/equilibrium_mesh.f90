!> Equilibrium held as vmec_state_t. state() returns the stored arrays.
module equilibrium_mesh
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: equilibrium_t, vmec_state_t, harmonics_t
    use spl_three_to_five_sub, only: spl_reg

    implicit none
    private

    public :: mesh_equilibrium_t

    type, extends(equilibrium_t) :: mesh_equilibrium_t
        type(vmec_state_t) :: stored
    contains
        procedure :: load
        procedure :: set_state
        procedure :: harmonics
        procedure :: profiles
        procedure :: state
    end type mesh_equilibrium_t

contains

    !> The state comes from memory, see set_state.
    subroutine load(self, file, message)
        class(mesh_equilibrium_t), intent(inout) :: self
        character(len=*), intent(in) :: file
        character(len=:), allocatable, intent(out) :: message

        message = file//': an equilibrium in memory has no file'
        if (self%stored%ns > 0) message = file//': the equilibrium is already set'
    end subroutine load

    subroutine set_state(self, st)
        class(mesh_equilibrium_t), intent(inout) :: self
        type(vmec_state_t), intent(in) :: st

        self%stored = st
        self%nfp = st%nfp
        self%lasym = st%lasym
        self%phiedge = st%phi(st%ns - 1)
        self%ns_state = st%ns
        if (allocated(self%xm)) deallocate (self%xm, self%xn)
        allocate (self%xm(st%mnmax), source=st%xm)
        allocate (self%xn(st%mnmax), source=st%xn)
    end subroutine set_state

    subroutine state(self, st)
        class(mesh_equilibrium_t), intent(in) :: self
        type(vmec_state_t), intent(out) :: st

        st = self%stored
    end subroutine state

    subroutine harmonics(self, s, h)
        class(mesh_equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: s
        type(harmonics_t), intent(inout) :: h
        integer :: k, p

        do k = 1, size(self%xm)
            p = abs(self%xm(k))
            if (p > 3) p = 2 + mod(p, 2)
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
        class(mesh_equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: s
        real(dp), intent(out) :: iota, pressure
        real(dp) :: slope

        call radial(self%stored%iotas, 0, .true., s, iota, slope)
        call radial(self%stored%presf, 0, .false., s, pressure, slope)
    end subroutine profiles

    !> Quintic spline of c_j/sqrt(s_j)**power times sqrt(s)**power, at s > 0 for power = 1.
    !> A regular amplitude of the poloidal mode m is sqrt(s)**m times a smooth function of s,
    !> so power has the parity of m. Powers above 3 amplify the errors of the first surfaces.
    subroutine radial(c, power, half, s, f, df)
        real(dp), intent(in) :: c(0:), s
        integer, intent(in) :: power
        logical, intent(in) :: half
        real(dp), intent(out) :: f, df
        real(dp) :: coef(0:5, ubound(c, 1) + 1), hs, s0, t, v, dv, r
        integer :: first, i, j, k, n

        hs = 1.0_dp/real(ubound(c, 1), dp)
        first = merge(1, 0, half .or. power > 0)
        s0 = real(first, dp)*hs - merge(0.5_dp*hs, 0.0_dp, half)
        n = ubound(c, 1) + 1 - first
        do j = 1, n
            coef(0, j) = c(first + j - 1)
            if (power > 0) coef(0, j) = coef(0, j)/sqrt(s0 + real(j - 1, dp)*hs)**power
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
        if (power == 0) return
        r = sqrt(s)
        f = v*r**power
        df = 0.0_dp
        if (r > 0.0_dp) df = dv*r**power + 0.5_dp*power*v*r**(power - 2)
        if (power == 2) df = dv*s + v
    end subroutine radial

end module equilibrium_mesh
