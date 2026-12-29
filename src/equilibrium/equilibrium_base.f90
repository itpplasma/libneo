!> Nested-flux-surface equilibria behind one abstract type.
!>
!> A source (VMEC wout, DESC, GVEC, ...) extends equilibrium_t and evaluates its
!> own radial basis exactly:
!>
!>   R, Z, lambda = sum_k c_k(s) cos(m_k theta - n_k phi) + s_k(s) sin(...),
!>
!> s the normalized toroidal flux, phi the cylindrical angle, theta + lambda
!> the straight-field-line angle and n_k including the number of field periods.
!> All sources use VMEC's orientation: theta counterclockwise in the (R, Z)
!> plane, so (s, theta, phi) is left-handed, and iota and phiedge have VMEC's
!> signs.
!>
!> Consumers read vmec_state_t, the harmonics on VMEC's radial mesh. A VMEC file
!> supplies its stored arrays unchanged, every other source is evaluated on that
!> mesh.
module equilibrium_base
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none
    private

    public :: equilibrium_t, vmec_state_t, harmonics_t
    public :: allocate_harmonics, iota_from_current, sampled_state

    real(dp), parameter, public :: EQ_PI = acos(-1.0_dp)
    real(dp), parameter, public :: EQ_MU0 = 4.0e-7_dp*EQ_PI

    !> Amplitudes of one surface and their s derivatives, first index mode.
    type :: harmonics_t
        real(dp), allocatable, dimension(:) :: rc, rs, zc, zs, lc, ls
        real(dp), allocatable, dimension(:) :: drc, drs, dzc, dzs, dlc, dls
    end type harmonics_t

    !> Harmonics on the mesh s_j = j/(ns - 1), j = 0..ns-1, in m, T, Wb, Pa.
    !> lmnc, lmns and iotas are on the half mesh s_(j-1/2) with an unused row 0.
    type :: vmec_state_t
        integer :: ns = 0, mnmax = 0, nfp = 1
        logical :: lasym = .false.
        real(dp) :: rmajor = 0.0_dp
        integer, allocatable :: xm(:), xn(:)
        real(dp), allocatable, dimension(:, :) :: rmnc, rmns, zmnc, zmns, lmnc, lmns
        !> Enclosed toroidal flux, iota on the full and the half mesh, pressure.
        real(dp), allocatable, dimension(:) :: phi, iotaf, iotas, presf
        !> Magnetic axis, sum over n = 0..ntor of cos(n nfp phi), sin(n nfp phi):
        !> R = raxis_cc cos - raxis_cs sin, Z = zaxis_cc cos - zaxis_cs sin.
        real(dp), allocatable, dimension(:) :: raxis_cc, raxis_cs, zaxis_cc, zaxis_cs
    end type vmec_state_t

    type, abstract :: equilibrium_t
        integer :: nfp = 1
        logical :: lasym = .false.
        real(dp) :: phiedge = 0.0_dp
        integer, allocatable :: xm(:), xn(:)
        !> Mesh of state() for sources without a mesh of their own. The quintic
        !> radial splines of the consumers converge as ns**(-6).
        integer :: ns_state = 201
    contains
        !> Reads a file. message is empty on success and gives the reason otherwise.
        procedure(load_interface), deferred :: load
        procedure(harmonics_interface), deferred :: harmonics
        !> iota and pressure (Pa) at s.
        procedure(profiles_interface), deferred :: profiles
        procedure :: state => sampled_state
        procedure :: major_radius
    end type equilibrium_t

    abstract interface
        subroutine load_interface(self, file, message)
            import :: equilibrium_t
            class(equilibrium_t), intent(inout) :: self
            character(len=*), intent(in) :: file
            character(len=:), allocatable, intent(out) :: message
        end subroutine load_interface
        subroutine harmonics_interface(self, s, h)
            import :: equilibrium_t, harmonics_t, dp
            class(equilibrium_t), intent(in) :: self
            real(dp), intent(in) :: s
            type(harmonics_t), intent(inout) :: h
        end subroutine harmonics_interface
        subroutine profiles_interface(self, s, iota, pressure)
            import :: equilibrium_t, dp
            class(equilibrium_t), intent(in) :: self
            real(dp), intent(in) :: s
            real(dp), intent(out) :: iota, pressure
        end subroutine profiles_interface
    end interface

contains

    subroutine allocate_harmonics(h, n)
        type(harmonics_t), intent(out) :: h
        integer, intent(in) :: n

        allocate (h%rc(n), h%rs(n), h%zc(n), h%zs(n), h%lc(n), h%ls(n), source=0.0_dp)
        allocate (h%drc(n), h%drs(n), h%dzc(n), h%dzs(n), h%dlc(n), h%dls(n), source=0.0_dp)
    end subroutine allocate_harmonics

    !> The state on ns_state surfaces, evaluated from the radial basis of self.
    subroutine sampled_state(self, st)
        class(equilibrium_t), intent(in) :: self
        type(vmec_state_t), intent(out) :: st
        type(harmonics_t) :: h
        real(dp) :: hs, p
        integer :: j, k, n, ntor

        st%ns = self%ns_state
        st%mnmax = size(self%xm)
        st%nfp = self%nfp
        st%lasym = self%lasym
        st%rmajor = self%major_radius()
        n = st%ns - 1
        hs = 1.0_dp/real(n, dp)
        allocate (st%xm(st%mnmax), source=self%xm)
        allocate (st%xn(st%mnmax), source=self%xn)
        allocate (st%rmnc(st%mnmax, 0:n), st%rmns(st%mnmax, 0:n), source=0.0_dp)
        allocate (st%zmnc(st%mnmax, 0:n), st%zmns(st%mnmax, 0:n), source=0.0_dp)
        allocate (st%lmnc(st%mnmax, 0:n), st%lmns(st%mnmax, 0:n), source=0.0_dp)
        allocate (st%phi(0:n), st%iotaf(0:n), st%iotas(0:n), st%presf(0:n), source=0.0_dp)

        !$omp parallel do default(shared) private(j, h, p) schedule(dynamic)
        do j = 0, n
            call allocate_harmonics(h, st%mnmax)
            call self%harmonics(real(j, dp)*hs, h)
            st%rmnc(:, j) = h%rc
            st%rmns(:, j) = h%rs
            st%zmnc(:, j) = h%zc
            st%zmns(:, j) = h%zs
            st%phi(j) = self%phiedge*real(j, dp)*hs
            call self%profiles(real(j, dp)*hs, st%iotaf(j), st%presf(j))
            if (j == 0) cycle
            call self%harmonics((real(j, dp) - 0.5_dp)*hs, h)
            st%lmnc(:, j) = h%lc
            st%lmns(:, j) = h%ls
            call self%profiles((real(j, dp) - 0.5_dp)*hs, st%iotas(j), p)
        end do
        !$omp end parallel do

        ntor = maxval(abs(st%xn))/st%nfp
        allocate (st%raxis_cc(0:ntor), st%raxis_cs(0:ntor), source=0.0_dp)
        allocate (st%zaxis_cc(0:ntor), st%zaxis_cs(0:ntor), source=0.0_dp)
        do k = 1, st%mnmax
            if (st%xm(k) /= 0) cycle
            j = st%xn(k)/st%nfp
            st%raxis_cc(j) = st%rmnc(k, 0)
            st%raxis_cs(j) = st%rmns(k, 0)
            st%zaxis_cc(j) = st%zmnc(k, 0)
            st%zaxis_cs(j) = st%zmns(k, 0)
        end do
    end subroutine sampled_state

    !> VMEC's Rmajor_p, volume/(2 pi mean cross-section area).
    real(dp) function major_radius(self) result(rmajor)
        class(equilibrium_t), intent(in) :: self
        type(harmonics_t) :: h
        real(dp) :: area, volume, r, zt, c, s, theta, phi
        integer :: i, j, k, nt, np

        call allocate_harmonics(h, size(self%xm))
        call self%harmonics(1.0_dp, h)
        nt = 4*maxval(self%xm) + 8
        np = 4*(maxval(abs(self%xn))/self%nfp) + 1
        area = 0.0_dp
        volume = 0.0_dp
        do j = 1, np
            phi = 2*EQ_PI*real(j - 1, dp)/real(np*self%nfp, dp)
            do i = 1, nt
                theta = 2*EQ_PI*real(i - 1, dp)/real(nt, dp)
                r = 0.0_dp
                zt = 0.0_dp
                do k = 1, size(self%xm)
                    c = cos(self%xm(k)*theta - self%xn(k)*phi)
                    s = sin(self%xm(k)*theta - self%xn(k)*phi)
                    r = r + h%rc(k)*c + h%rs(k)*s
                    zt = zt + self%xm(k)*(h%zs(k)*c - h%zc(k)*s)
                end do
                area = area + r*zt
                volume = volume + 0.5_dp*r**2*zt
            end do
        end do
        rmajor = volume/area
    end function major_radius

    !> iota for the enclosed toroidal current (A), positive with B_theta > 0:
    !>
    !>   mu0 I/(2 pi) = <B_theta>, B_theta = B^theta g_tt + B^phi g_tp,
    !>   sqrt(g) B^theta = psi' (iota - lambda_p), sqrt(g) B^phi = psi' (1 + lambda_t),
    !>
    !> with psi' = phiedge/(2 pi) and |sqrt(g)|. Needs s > 0.
    real(dp) function iota_from_current(self, s, current) result(iota)
        class(equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: s, current
        type(harmonics_t) :: h
        real(dp), allocatable, dimension(:, :) :: ct, st, cp, sp
        real(dp), allocatable, dimension(:) :: r, rs, rt, rp, zs, zt, zp, lt, lp, jac, c, d
        real(dp) :: num, den
        integer :: i, j, k, nt, np, mmax

        call allocate_harmonics(h, size(self%xm))
        call self%harmonics(s, h)
        mmax = maxval(self%xm)
        nt = 4*mmax + 8
        np = 4*(maxval(abs(self%xn))/self%nfp) + 1
        allocate (ct(nt, size(self%xm)), st(nt, size(self%xm)))
        allocate (cp(np, size(self%xm)), sp(np, size(self%xm)))
        do k = 1, size(self%xm)
            do i = 1, nt
                ct(i, k) = cos(2*EQ_PI*self%xm(k)*(i - 1)/real(nt, dp))
                st(i, k) = sin(2*EQ_PI*self%xm(k)*(i - 1)/real(nt, dp))
            end do
            do j = 1, np
                cp(j, k) = cos(2*EQ_PI*(self%xn(k)/self%nfp)*(j - 1)/real(np, dp))
                sp(j, k) = sin(2*EQ_PI*(self%xn(k)/self%nfp)*(j - 1)/real(np, dp))
            end do
        end do
        allocate (r(nt), rs(nt), rt(nt), rp(nt), zs(nt), zt(nt), zp(nt), lt(nt), lp(nt))
        allocate (jac(nt), c(nt), d(nt))
        num = 0.0_dp
        den = 0.0_dp
        do j = 1, np
            r = 0.0_dp; rs = 0.0_dp; rt = 0.0_dp; rp = 0.0_dp
            zs = 0.0_dp; zt = 0.0_dp; zp = 0.0_dp; lt = 0.0_dp; lp = 0.0_dp
            do k = 1, size(self%xm)
                c = ct(:, k)*cp(j, k) + st(:, k)*sp(j, k)
                d = st(:, k)*cp(j, k) - ct(:, k)*sp(j, k)
                r = r + h%rc(k)*c + h%rs(k)*d
                rs = rs + h%drc(k)*c + h%drs(k)*d
                zs = zs + h%dzc(k)*c + h%dzs(k)*d
                rt = rt + self%xm(k)*(h%rs(k)*c - h%rc(k)*d)
                zt = zt + self%xm(k)*(h%zs(k)*c - h%zc(k)*d)
                lt = lt + self%xm(k)*(h%ls(k)*c - h%lc(k)*d)
                rp = rp - self%xn(k)*(h%rs(k)*c - h%rc(k)*d)
                zp = zp - self%xn(k)*(h%zs(k)*c - h%zc(k)*d)
                lp = lp - self%xn(k)*(h%ls(k)*c - h%lc(k)*d)
            end do
            jac = abs(r*(rs*zt - rt*zs))
            num = num + sum(((rt*rp + zt*zp)*(1.0_dp + lt) - (rt**2 + zt**2)*lp)/jac)
            den = den + sum((rt**2 + zt**2)/jac)
        end do
        num = num/real(nt*np, dp)
        den = den/real(nt*np, dp)
        iota = (EQ_MU0*current/self%phiedge - num)/den
    end function iota_from_current

end module equilibrium_base
