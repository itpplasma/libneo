!> Hybrid VMEC -> Boozer construction from VMEC's primary quantities, with
!> exact tangent (JVP) and adjoint (VJP).
!>
!> Only R, Z (full mesh), lambda (half-mesh lmns/lmnc, as stored), iota
!> (half-mesh iotas) and the edge toroidal flux are read. The derived wout
!> arrays bmnc, gmnc, bsub*, bsup*, buco, bvco and the full-mesh iotaf are
!> never used. The construction is
!>  radial   each harmonic c(s) is the quintic spline (spl_reg, libneo's end
!>           conditions) of c_j/s_j^(p/2), p = m mod 2, times s^(p/2): R, Z on
!>           the full mesh (the axis node dropped for odd m), lambda on the
!>           half mesh, iota the same spline of iotas;
!>  angular  exact Fourier synthesis and exact angular derivatives on the
!>           uniform grid theta_a = 2 pi a/n_theta, phi_b = 2 pi b/(N n_phi);
!>  field    |B|, the covariant B_theta, B_phi and |grad s| by the FortSym
!>           kernel boozer_hybrid_field (src/generated), scaled by psi';
!>  Boozer   covariant route: w the Fourier potential of (B_theta, B_phi)
!>           (w_mn = B_theta,mn/(i m), w_0n = B_phi,0n/(-i n N), as
!>           booz_xform), nu = (w - I lambda)/(iota I + G) including the
!>           -I lambda term, and the booz_xform quadrature
!>           f_mn = 2 < D f exp(i(m theta_B - n N phi_B)) > over the VMEC grid
!>           with D the Jacobian of the angle map, so nothing is
!>           re-interpolated.
!>  routes   the covariant route above is SFL_COVARIANT, the default; the
!>           submodule boozer_hybrid_routes adds SFL_JACOBIAN_B2 and
!>           SFL_JACOBIAN_CONST (magnetic differential equation in PEST
!>           angles), SFL_STRAIGHT_CURRENT (Hamada II from the covariant
!>           route and beta) and SFL_PEST, each with tangent and adjoint, and
!>           the route diagnostics (hybrid_surface_diag). They change only
!>           nu; the quadrature is the same. presf (full mesh, an input
!>           profile) is read for the p' /= 0 check of Hamada II.
!> Every stage is linear except the pointwise kernel, the quotient by
!> iota I + G and the phases and D of the quadrature, whose tangents are
!> written out; the linear stages have hand-written transposes.
!>
!> Sign: psi' = -phi_edge/(2 pi) is libneo's torflux (vmecinm_m), so G and I
!> carry the sign of the legacy construction; |B|, nu and |grad s| do not
!> depend on it. The reference is boozer_bench.primary (oracle and hybrid).
!> The grid of the default is n_theta = 4 max(mpol-1, mboz) + 8 and
!> n_phi = 4 max(ntor, nboz) + 8 (n_phi = 1 for axisymmetric files); the
!> other routes (submodule boozer_hybrid_routes) use 4 max(mpol-1, mboz, mnu)
!> + 8 and 4 max(ntor, nboz, nnu) + 8.
module boozer_hybrid
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use spl_three_to_five_sub, only: spl_reg
    use batch_interpolate_types, only: BatchSplineData2D
    use vmec_axis_bmod, only: axis_bmod_t, axis_bmod_init, axis_bmod_blend

    implicit none
    private

    public :: boozer_hybrid_t, hybrid_surface_t, boozer_hybrid_init
    public :: boozer_hybrid_init_state
    public :: hybrid_surface, hybrid_surface_jvp, hybrid_surface_vjp
    public :: hybrid_grid, hybrid_shifts, hybrid_covariant_radial
    public :: hybrid_field_kernel, hybrid_radial_row
    public :: hybrid_axis_row, boozer_axis_continuation_weights
    public :: hybrid_smooth_axis, invert_angle_map, angle_shift_t
    public :: hybrid_radial_second, hybrid_radial_second_t
    public :: hybrid_diag_t, hybrid_surface_diag
    public :: route_weight_kernel, route_radial_kernel, route_beta_kernel
    !> Shared with the routes submodule. GCC 12 otherwise omits their symbols
    !> from the parent object at -O3, leaving the submodule unable to link.
    public :: synth, synth_t, radial_amp, radial_amp_t, dft2, potential, potential_t
    public :: NSPEC, NHIN
    public :: SFL_COVARIANT, SFL_JACOBIAN_B2, SFL_JACOBIAN_CONST, SFL_STRAIGHT_CURRENT, &
              SFL_PEST, sfl_route_name

    integer, parameter :: NHIN = 10, NHOUT = 4, NSPEC = 6
    !> Straight-field-line routes, named by the condition they enforce:
    !> SFL_COVARIANT        Boozer, B_theta and B_phi flux functions ('boozer'),
    !> SFL_JACOBIAN_B2      Boozer, sqrt(g) B^2 flux function,
    !> SFL_JACOBIAN_CONST   Hamada I, sqrt(g) flux function ('hamada'),
    !> SFL_STRAIGHT_CURRENT Hamada II, current lines straight (needs p' /= 0),
    !> SFL_PEST             nu = 0.
    integer, parameter :: SFL_COVARIANT = 1, SFL_JACOBIAN_B2 = 2, SFL_JACOBIAN_CONST = 3, &
                          SFL_STRAIGHT_CURRENT = 4, SFL_PEST = 5
    !> Inputs of the radial field kernel sfl_radial_field beyond the ten of
    !> boozer_hybrid_field, and of sfl_beta.
    integer, parameter :: NRIN = 19, NBIN = 12
    real(dp), parameter :: MU0 = 16.0e-7_dp*atan(1.0_dp)
    integer, parameter :: ROW_FULL0 = 1, ROW_FULL1 = 2, ROW_HALF0 = 3, ROW_HALF1 = 4
    real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)
    complex(dp), parameter :: IU = (0.0_dp, 1.0_dp)
    !> Points of the angle grid whose phases are held at a time.
    integer, parameter :: BLOCK = 64

    !> Primaries of one wout file and the static tables of the transform.
    type :: boozer_hybrid_t
        integer :: ns = 0, mnmax = 0, nfp = 1, mmax = 0, nmax = 0
        integer :: nt = 0, np = 0, mboz = 0, nboz = 0, mnboz = 0
        logical :: lasym = .false., axisym = .false.
        real(dp) :: phiedge = 0.0_dp, rmajor = 0.0_dp
        !> Route and the nu truncation (0 <= m <= mnu, |n| <= nnu field-period
        !> harmonics) of the magnetic differential equation of the Jacobian
        !> routes. A mode with |iota m - n N| < res_exact max(1, m) is set to
        !> zero (as GVEC), one with |iota m - n N| < res_report is reported.
        integer :: route = SFL_COVARIANT, mnu = 0, nnu = 0
        real(dp) :: res_exact = 1.0e-10_dp, res_report = 1.0e-2_dp
        !> xn and xn_b include nfp; nmax counts field periods.
        integer, allocatable :: xm(:), xn(:), xm_b(:), xn_b(:)
        !> wout shapes (mnmax, 0:ns-1)
        real(dp), allocatable :: rmnc(:, :), zmns(:, :), lmns(:, :)
        real(dp), allocatable :: rmns(:, :), zmnc(:, :), lmnc(:, :), iotas(:)
        !> full-mesh pressure (Pa), an input profile; only Hamada II uses p'
        real(dp), allocatable :: presf(:)
        real(dp), allocatable :: theta(:), phi(:), km(:), kn(:)
        !> exp(i m theta_a) (nt, 0:mmax), i m exp(i m theta_a), exp(-i n N phi_b)
        !> (np, -nmax:nmax), and the DFT matrices exp(-2 pi i k a/n).
        complex(dp), allocatable :: et(:, :), det(:, :), ep(:, :)
        complex(dp), allocatable :: ft(:, :), fp(:, :)
        !> |B| next to the axis for hybrid_grid, set by hybrid_smooth_axis.
        type(axis_bmod_t) :: axis_bmod
    end type boozer_hybrid_t

    !> Primal state of one surface, kept for the tangent and the adjoint.
    !> nu, nu_t, nu_p are the potential of the route on the VMEC grid,
    !> theta* = theta + lambda + iota nu, phi* = phi + nu; nuc, nutc, nupc the
    !> covariant (Boozer) potential that the routes SFL_COVARIANT and
    !> SFL_STRAIGHT_CURRENT start from.
    type :: hybrid_surface_t
        real(dp) :: s = 0.0_dp, iota = 0.0_dp, ci = 0.0_dp, cg = 0.0_dp, ck = 0.0_dp
        !> rows rv, rd (0:ns-1, 4) and the second derivative rows rdd of the
        !> full mesh (0:ns-1, 2)
        real(dp), allocatable :: rv(:, :), rd(:, :), rdd(:, :)
        !> Scalar-primary continuation below the first positive source knot, indexed
        !> by m >= 2 and full/half mesh. The original four rows stay intact.
        real(dp), allocatable :: axis_rv(:, :, :), axis_rd(:, :, :), axis_rdd(:, :)
        real(dp), allocatable :: x(:, :), lam(:), f(:, :), jac(:, :, :)
        real(dp), allocatable :: nu(:), nut(:), nup(:), thb(:), phb(:), dj(:)
        real(dp), allocatable :: nuc(:), nutc(:), nupc(:)
        !> spec(1:6, k): bmnc, bmns, numnc, numns, gradsmnc, gradsmns
        real(dp), allocatable :: spec(:, :)
        !> Jacobian routes: density u = sqrt(g)_V (B^2), its Jacobian ju with
        !> respect to (R, R_s, R_t, Z_s, Z_t, |B|), the mean ubar, the right-hand
        !> side g = u/ubar - (1 + lambda_t) in the VMEC measure, the PEST phases
        !> emp (0:mnu, npt) = exp(i m theta_P), enp (np, -nnu:nnu) =
        !> exp(-i n N phi) on the phi grid, the analysis fmn and solution cmn (0:mnu, -nnu:nnu),
        !> the active-mode mask, d_theta_P and d_phi of nu and their derivatives.
        real(dp) :: ubar = 0.0_dp
        real(dp), allocatable :: u(:), ju(:, :), g(:), nuth(:), nuph(:), nutt(:), nutp(:)
        complex(dp), allocatable :: emp(:, :), enp(:, :), fmn(:, :), cmn(:, :)
        logical, allocatable :: active(:, :)
        integer :: n_zeroed = 0
        !> Hamada II: radial data y (9, npt) = (R_ss, R_st, R_sp, Z_ss, Z_st,
        !> Z_sp, lambda_s, lambda_st, lambda_sp), iota', the radial field kr
        !> (3, npt) = (B_s, d_s B_theta, d_s B_phi) with Jacobian jr, I', G',
        !> K' = (iota I + G)', nu_s of the covariant route, beta with Jacobian
        !> jb, the Boozer angle-map Jacobian db, <beta>_B, G' + iota I' and eta.
        real(dp) :: iotap = 0.0_dp, cip = 0.0_dp, cgp = 0.0_dp, ckp = 0.0_dp
        real(dp) :: bmean = 0.0_dp, den = 0.0_dp, pprime = 0.0_dp
        real(dp), allocatable :: y(:, :), kr(:, :), jr(:, :, :), nus(:), beta(:), jb(:, :)
        real(dp), allocatable :: db(:), eta(:)
    end type hybrid_surface_t

    !> Diagnostics of one surface (primal only, report). Each d_* is the
    !> relative variation (max - min)/|mean| of the property on the VMEC grid:
    !> d_jac of J* = sqrt(g)_V/D, d_jacb2 of J* B^2, d_cur of J* J^phi* (current
    !> lines straight: J^theta*/J^phi* = iota_J, and J* J^phi* = I'/mu0 in
    !> Hamada coordinates); d_cov = max(ptp B_theta*, ptp B_phi*)/(|G| + |iota I|).
    !> d_cur_n = ptp(J* J^phi*)/(|I'| + |G'|) (mu0 = 1) normalizes the current
    !> defect by the flux-function currents instead of their mean, which stays
    !> meaningful when the net toroidal current I' is small (quasi-isodynamic
    !> configurations); Hamada coordinates have J* J^phi* = I', J* J^theta* = -G'.
    !> defect is the property the route does not enforce (SFL_COVARIANT d_jacb2,
    !> SFL_JACOBIAN_B2 d_cov, SFL_JACOBIAN_CONST d_cur, SFL_STRAIGHT_CURRENT
    !> d_jac, SFL_PEST 0). nu_s in J^phi* = J^s nu_s + J^theta nu_t + J^phi
    !> (1 + nu_p) is a central difference of the route potential (step ds_fd).
    !> eps_fb is the averaged radial force balance of the covariant fluxes,
    !> |mu0 p' <sqrt g> + psi'(G' + iota I')| over the sum of the moduli (only
    !> with p' /= 0). The Jacobian routes list the modes with |iota m - n N| <
    !> res_report: res_m, res_n, res_dist = iota m - n N, res_f = |f_mn| (the
    !> resonant residual of the normalized right-hand side) and res_amp =
    !> |f_mn/(iota m - n N)| (zero for zeroed modes).
    type :: hybrid_diag_t
        real(dp) :: s = 0.0_dp, iota = 0.0_dp, ci = 0.0_dp, cg = 0.0_dp
        real(dp) :: cip = 0.0_dp, cgp = 0.0_dp, pprime = 0.0_dp, eps_fb = -1.0_dp
        real(dp) :: d_jac = 0.0_dp, d_jacb2 = 0.0_dp, d_cov = 0.0_dp, d_cur = 0.0_dp
        real(dp) :: d_cur_n = 0.0_dp
        real(dp) :: defect = 0.0_dp
        integer :: route = SFL_COVARIANT, n_zeroed = 0
        integer, allocatable :: res_m(:), res_n(:)
        real(dp), allocatable :: res_dist(:), res_f(:), res_amp(:)
    end type hybrid_diag_t

    !> Periodic differences between the angles of two coordinate systems on a surface.
    type, abstract :: angle_shift_t
    contains
        procedure(shift_at), deferred :: at
    end type angle_shift_t

    abstract interface
        !> gradient(j, i) is the derivative of value(i) over x(j).
        subroutine shift_at(self, x, value, gradient)
            import :: angle_shift_t, dp
            class(angle_shift_t), intent(in) :: self
            real(dp), intent(in) :: x(2)
            real(dp), intent(out) :: value(2), gradient(2, 2)
        end subroutine shift_at
    end interface

    type, extends(angle_shift_t) :: spline_shift_t
        type(BatchSplineData2D) :: spl
    contains
        procedure :: at => spline_shift
    end type spline_shift_t

    interface
        !> Exact radial covector of the covariant route, shared by Hamada II
        !> and the compatibility grid adapter.
        module subroutine hybrid_covariant_radial(h, sv)
            type(boozer_hybrid_t), intent(in) :: h
            type(hybrid_surface_t), intent(inout) :: sv
        end subroutine hybrid_covariant_radial
        !> FortSym kernels of the routes (gen/gen_sfl_route_kernels.f90):
        !> sqrt(g)_V and sqrt(g)_V |B|^2 with the Jacobian with respect to
        !> (R, R_s, R_t, Z_s, Z_t, |B|);
        pure module subroutine route_weight_kernel(x, f, jac)
            real(dp), intent(in) :: x(6)
            real(dp), intent(out) :: f(2), jac(2, 6)
        end subroutine route_weight_kernel
        !> (B_s, d_s B_theta, d_s B_phi) at psi' = 1 with the Jacobian with
        !> respect to (R, R_s, R_t, R_p, Z_s, Z_t, Z_p, lambda_t, lambda_p, iota,
        !> R_ss, R_st, R_sp, Z_ss, Z_st, Z_sp, lambda_st, lambda_sp, iota');
        pure module subroutine route_radial_kernel(x, f, jac)
            real(dp), intent(in) :: x(NRIN)
            real(dp), intent(out) :: f(3), jac(3, NRIN)
        end subroutine route_radial_kernel
        !> beta with the gradient with respect to (B_s, B_theta, B_phi,
        !> lambda_t, lambda_p, lambda_s, nu, nu_t, nu_p, nu_s, iota, iota').
        pure module subroutine route_beta_kernel(x, f, jac)
            real(dp), intent(in) :: x(NBIN)
            real(dp), intent(out) :: f, jac(NBIN)
        end subroutine route_beta_kernel
        !> Jacobian routes (SFL_JACOBIAN_B2, SFL_JACOBIAN_CONST): nu from the
        !> magnetic differential equation (iota d_thetaP + d_phi) nu = q/<q>_P - 1
        !> in PEST angles (submodule boozer_hybrid_routes).
        module subroutine route_mde(h, sv)
            type(boozer_hybrid_t), intent(in) :: h
            type(hybrid_surface_t), intent(inout) :: sv
        end subroutine route_mde
        module subroutine route_mde_jvp(h, sv, xd, lamd, fd, iota_d, nud, nutd, nupd)
            type(boozer_hybrid_t), intent(in) :: h
            type(hybrid_surface_t), intent(in) :: sv
            real(dp), intent(in) :: xd(:, :), lamd(:), fd(:, :), iota_d
            real(dp), intent(out) :: nud(:), nutd(:), nupd(:)
        end subroutine route_mde_jvp
        module subroutine route_mde_vjp(h, sv, nub, nutb, nupb, xb, lamb, fb, iotab)
            type(boozer_hybrid_t), intent(in) :: h
            type(hybrid_surface_t), intent(in) :: sv
            real(dp), intent(in) :: nub(:), nutb(:), nupb(:)
            real(dp), intent(inout) :: xb(:, :), lamb(:), fb(:, :), iotab
        end subroutine route_mde_vjp
        !> Hamada II (SFL_STRAIGHT_CURRENT): nu = nu_B + eta with
        !> eta = -(beta - <beta>_B)/(G' + iota I').
        module subroutine route_hamada2(h, sv)
            type(boozer_hybrid_t), intent(in) :: h
            type(hybrid_surface_t), intent(inout) :: sv
        end subroutine route_hamada2
        module subroutine route_hamada2_jvp(h, sv, rd, zd, ld, iod, xd, lamd, fd, iota_d, &
                                            ci_d, ckd, nud, nutd, nupd)
            type(boozer_hybrid_t), intent(in) :: h
            type(hybrid_surface_t), intent(in) :: sv
            real(dp), intent(in) :: rd(:, 0:), zd(:, 0:), ld(:, 0:), iod(0:)
            real(dp), intent(in) :: xd(:, :), lamd(:), fd(:, :), iota_d, ci_d, ckd
            real(dp), intent(inout) :: nud(:), nutd(:), nupd(:)
        end subroutine route_hamada2_jvp
        module subroutine route_hamada2_vjp(h, sv, nub, nutb, nupb, xb, lamb, fb, iotab, &
                                            cib, ckb, rb, zb, lb, iob)
            type(boozer_hybrid_t), intent(in) :: h
            type(hybrid_surface_t), intent(in) :: sv
            real(dp), intent(inout) :: nub(:), nutb(:), nupb(:)
            real(dp), intent(inout) :: xb(:, :), lamb(:), fb(:, :), iotab, cib, ckb
            real(dp), intent(inout) :: rb(:, 0:), zb(:, 0:), lb(:, 0:), iob(0:)
        end subroutine route_hamada2_vjp
        !> Diagnostics of surface s for the route of h.
        module subroutine hybrid_surface_diag(h, s, d, ds_fd)
            type(boozer_hybrid_t), intent(in) :: h
            real(dp), intent(in) :: s
            type(hybrid_diag_t), intent(out) :: d
            real(dp), intent(in), optional :: ds_fd
        end subroutine hybrid_surface_diag
    end interface

    !> Shared private operations need separate module procedures so that
    !> calls from this module and its routes submodule use the same definitions.
    interface
        module subroutine synth(h, ac, as, f, ft, fp)
            type(boozer_hybrid_t), intent(in) :: h
            real(dp), intent(in) :: ac(:), as(:)
            real(dp), intent(out) :: f(:, :)
            real(dp), intent(out), optional :: ft(:, :), fp(:, :)
        end subroutine synth
        module subroutine synth_t(h, fb, ftb, fpb, acb, asb)
            type(boozer_hybrid_t), intent(in) :: h
            real(dp), intent(in) :: fb(:, :)
            real(dp), intent(in), optional :: ftb(:, :), fpb(:, :)
            real(dp), intent(inout) :: acb(:), asb(:)
        end subroutine synth_t
        module subroutine radial_amp(h, sv, c, half, a, as)
            type(boozer_hybrid_t), intent(in) :: h
            type(hybrid_surface_t), intent(in) :: sv
            real(dp), intent(in) :: c(:, 0:)
            logical, intent(in) :: half
            real(dp), intent(out) :: a(:), as(:)
        end subroutine radial_amp
        module subroutine radial_amp_t(h, sv, ab, asb, half, cb)
            type(boozer_hybrid_t), intent(in) :: h
            type(hybrid_surface_t), intent(in) :: sv
            real(dp), intent(in) :: ab(:), asb(:)
            logical, intent(in) :: half
            real(dp), intent(inout) :: cb(:, 0:)
        end subroutine radial_amp_t
        module subroutine potential(h, bt, bp, w, wt, wp)
            type(boozer_hybrid_t), intent(in) :: h
            real(dp), intent(in) :: bt(:), bp(:)
            real(dp), intent(out) :: w(:), wt(:), wp(:)
        end subroutine potential
        module subroutine potential_t(h, wb, wtb, wpb, btb, bpb)
            type(boozer_hybrid_t), intent(in) :: h
            real(dp), intent(in) :: wb(:), wtb(:), wpb(:)
            real(dp), intent(inout) :: btb(:), bpb(:)
        end subroutine potential_t
        module function dft2(h, x, inverse) result(y)
            type(boozer_hybrid_t), intent(in) :: h
            complex(dp), intent(in) :: x(:, :)
            logical, intent(in) :: inverse
            complex(dp) :: y(h%nt, h%np)
        end function dft2
    end interface

    interface
        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dgemm
    end interface

contains

    include 'generated/boozer_hybrid_field_leaves.inc'
    include 'generated/boozer_axis_continuation_leaves.inc'

    !> |B|, B_theta, B_phi (VMEC covariant) and |grad s| at psi' = 1 and their
    !> Jacobian with respect to x = (R, R_s, R_t, R_p, Z_s, Z_t, Z_p,
    !> lambda_t, lambda_p, iota).
    pure subroutine hybrid_field_kernel(x, f, jac)
        real(dp), intent(in) :: x(NHIN)
        real(dp), intent(out) :: f(NHOUT), jac(NHOUT, NHIN)

        call boozer_hybrid_field(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), &
                                 x(9), x(10), &
                                 f(1), jac(1, 1), jac(1, 2), jac(1, 3), jac(1, 4), &
                                 jac(1, 5), jac(1, 6), jac(1, 7), jac(1, 8), &
                                 jac(1, 9), jac(1, 10), &
                                 f(2), jac(2, 1), jac(2, 2), jac(2, 3), jac(2, 4), &
                                 jac(2, 5), jac(2, 6), jac(2, 7), jac(2, 8), &
                                 jac(2, 9), jac(2, 10), &
                                 f(3), jac(3, 1), jac(3, 2), jac(3, 3), jac(3, 4), &
                                 jac(3, 5), jac(3, 6), jac(3, 7), jac(3, 8), &
                                 jac(3, 9), jac(3, 10), &
                                 f(4), jac(4, 1), jac(4, 2), jac(4, 3), jac(4, 4), &
                                 jac(4, 5), jac(4, 6), jac(4, 7), jac(4, 8), &
                                 jac(4, 9), jac(4, 10))
    end subroutine hybrid_field_kernel

    !> Read the primaries and build the tables. mboz, nboz as booz_xform
    !> (m = 0..mboz-1, |n| <= nboz field-period harmonics). n_theta and n_phi
    !> override the default grid.
    !> route selects the straight-field-line route (default SFL_COVARIANT);
    !> mnu, nnu (> 0) the nu truncation of the Jacobian routes (default
    !> 4 (mpol - 1) and 4 ntor), res_exact and res_report their resonance
    !> thresholds.
    subroutine boozer_hybrid_init(h, wout_file, mboz, nboz, n_theta, n_phi, route, &
                                  mnu, nnu, res_exact, res_report)
        use equilibrium_base, only: equilibrium_t, vmec_state_t
        use equilibrium_files, only: open_equilibrium
        type(boozer_hybrid_t), intent(out) :: h
        character(len=*), intent(in) :: wout_file
        integer, intent(in) :: mboz, nboz
        integer, intent(in), optional :: n_theta, n_phi, route, mnu, nnu
        real(dp), intent(in), optional :: res_exact, res_report
        class(equilibrium_t), allocatable :: source
        type(vmec_state_t) :: st

        call open_equilibrium(wout_file, source)
        call source%state(st)
        call boozer_hybrid_init_state(h, st, mboz, nboz, n_theta, n_phi, route, &
                                      mnu, nnu, res_exact, res_report)
    end subroutine boozer_hybrid_init

    !> The same for harmonics in memory. st is moved into h.
    subroutine boozer_hybrid_init_state(h, st, mboz, nboz, n_theta, n_phi, route, &
                                        mnu, nnu, res_exact, res_report)
        use equilibrium_base, only: vmec_state_t
        type(boozer_hybrid_t), intent(out) :: h
        type(vmec_state_t), intent(inout) :: st
        integer, intent(in) :: mboz, nboz
        integer, intent(in), optional :: n_theta, n_phi, route, mnu, nnu
        real(dp), intent(in), optional :: res_exact, res_report
        integer :: a, m, n, k

        call take_state(h, st)
        if (present(route)) h%route = route
        if (h%route < SFL_COVARIANT .or. h%route > SFL_PEST) &
            error stop 'boozer_hybrid_init: unknown route'
        ! 4 (mpol - 1), 4 ntor: the truncation error of nu is at round-off
        ! (1e-14 of B_00 on li383, QA and the sheared ellipstell; 2 (mpol - 1)
        ! leaves 3e-10 to 6e-8)
        h%mnu = 4*h%mmax
        h%nnu = 4*h%nmax
        if (present(mnu)) then
            if (mnu > 0) h%mnu = mnu
        end if
        if (present(nnu)) then
            if (nnu > 0) h%nnu = nnu
        end if
        if (h%axisym) h%nnu = 0
        if (present(res_exact)) h%res_exact = res_exact
        if (present(res_report)) h%res_report = res_report
        h%nt = 4*max(h%mmax, mboz) + 8
        h%np = 4*max(h%nmax, nboz) + 8
        if (h%route /= SFL_COVARIANT) then
            ! The PEST analysis and the truncated eta resolve nu up to mnu, nnu,
            ! and the spectrum in PEST angles is broader than in Boozer angles.
            ! With the default mnu, nnu, doubling this grid changes the spectra
            ! of all routes by 1e-15 of B_00 (test_sfl_routes).
            h%nt = 4*max(h%mmax, mboz, h%mnu) + 8
            h%np = 4*max(h%nmax, nboz, h%nnu) + 8
        end if
        if (present(n_theta)) then
            if (n_theta > 0) h%nt = n_theta
        end if
        if (present(n_phi)) then
            if (n_phi > 0) h%np = n_phi
        end if
        if (h%axisym) h%np = 1
        if (2*(mboz - 1) >= h%nt) error stop 'boozer_hybrid_init: mboz not resolved'
        if (.not. h%axisym .and. 2*nboz >= h%np) &
            error stop 'boozer_hybrid_init: nboz not resolved'
        if (h%route /= SFL_COVARIANT .and. (2*h%mnu >= h%nt .or. &
                                            (.not. h%axisym .and. 2*h%nnu >= h%np))) &
            error stop 'boozer_hybrid_init: mnu, nnu not resolved by the grid'
        h%mboz = mboz
        h%nboz = nboz
        h%mnboz = nboz + 1 + (mboz - 1)*(2*nboz + 1)
        allocate (h%xm_b(h%mnboz), h%xn_b(h%mnboz))
        k = 0
        do m = 0, mboz - 1
            do n = -nboz, nboz
                if (m == 0 .and. n < 0) cycle
                k = k + 1
                h%xm_b(k) = m
                h%xn_b(k) = n*h%nfp
            end do
        end do

        allocate (h%theta(h%nt), h%phi(h%np), h%km(h%nt), h%kn(h%np))
        do a = 1, h%nt
            h%theta(a) = TWOPI*real(a - 1, dp)/real(h%nt, dp)
            h%km(a) = real(fftfreq(a - 1, h%nt), dp)
        end do
        do a = 1, h%np
            h%phi(a) = TWOPI*real(a - 1, dp)/real(h%np*h%nfp, dp)
            h%kn(a) = real(fftfreq(a - 1, h%np)*h%nfp, dp)
        end do
        allocate (h%et(h%nt, 0:h%mmax), h%det(h%nt, 0:h%mmax))
        allocate (h%ep(h%np, -h%nmax:h%nmax))
        do m = 0, h%mmax
            h%et(:, m) = exp(IU*real(m, dp)*h%theta)
            h%det(:, m) = IU*real(m, dp)*h%et(:, m)
        end do
        do n = -h%nmax, h%nmax
            h%ep(:, n) = exp(-IU*real(n*h%nfp, dp)*h%phi)
        end do
        call dft_matrix(h%nt, h%ft)
        call dft_matrix(h%np, h%fp)
    end subroutine boozer_hybrid_init_state

    pure integer function fftfreq(k, n)
        integer, intent(in) :: k, n

        if (k < (n + 1)/2) then
            fftfreq = k
        else
            fftfreq = k - n
        end if
    end function fftfreq

    subroutine dft_matrix(n, f)
        integer, intent(in) :: n
        complex(dp), allocatable, intent(out) :: f(:, :)
        integer :: j, k

        allocate (f(n, n))
        do k = 1, n
            do j = 1, n
                f(k, j) = exp(-IU*TWOPI*real(mod((k - 1)*(j - 1), n), dp)/real(n, dp))
            end do
        end do
    end subroutine dft_matrix

    subroutine take_state(h, st)
        use equilibrium_base, only: vmec_state_t
        type(boozer_hybrid_t), intent(inout) :: h
        type(vmec_state_t), intent(inout) :: st

        h%mnmax = st%mnmax
        h%ns = st%ns
        h%nfp = st%nfp
        h%lasym = st%lasym
        h%rmajor = st%rmajor
        h%phiedge = st%phi(h%ns - 1)
        call move_alloc(st%xm, h%xm)
        call move_alloc(st%xn, h%xn)
        h%mmax = maxval(abs(h%xm))
        h%nmax = maxval(abs(h%xn))/h%nfp
        h%axisym = h%nmax == 0
        call move_alloc(st%iotas, h%iotas)
        call move_alloc(st%presf, h%presf)
        call move_alloc(st%rmnc, h%rmnc)
        call move_alloc(st%zmns, h%zmns)
        call move_alloc(st%lmns, h%lmns)
        call move_alloc(st%rmns, h%rmns)
        call move_alloc(st%zmnc, h%zmnc)
        call move_alloc(st%lmnc, h%lmnc)
    end subroutine take_state

    !> Rows (value, d/ds) of the quintic s-spline of c_j/s_j^(p/2) times
    !> s^(p/2), acting on the wout radial index 0:ns-1. half selects the half
    !> mesh (nodes (j - 1/2) h, j = 1..ns-1), otherwise the full mesh
    !> (nodes j h, with j = 0 dropped for p = 1).
    subroutine hybrid_radial_row(ns, s, half, p, rv, rd, rdd)
        integer, intent(in) :: ns, p
        real(dp), intent(in) :: s
        logical, intent(in) :: half
        real(dp), intent(out) :: rv(0:ns - 1), rd(0:ns - 1)
        real(dp), intent(out), optional :: rdd(0:ns - 1)
        real(dp) :: hs, x0, t, v, dv, ddv, r
        real(dp), allocatable :: coef(:, :)
        integer :: j0, nn, i, j, k

        hs = 1.0_dp/real(ns - 1, dp)
        if (half) then
            j0 = 1
            x0 = 0.5_dp*hs
        else if (p == 1) then
            j0 = 1
            x0 = hs
        else
            j0 = 0
            x0 = 0.0_dp
        end if
        nn = ns - j0
        i = max(0, min(nn - 2, floor((s - x0)/hs)))
        t = s - (x0 + real(i, dp)*hs)
        r = sqrt(s)
        allocate (coef(0:5, nn))
        rv = 0.0_dp
        rd = 0.0_dp
        if (present(rdd)) rdd = 0.0_dp
        do j = 1, nn
            coef = 0.0_dp
            coef(0, j) = 1.0_dp/sqrt(x0 + real(j - 1, dp)*hs)**p
            call spl_reg(5, nn, hs, coef)
            v = 0.0_dp
            dv = 0.0_dp
            do k = 5, 0, -1
                v = coef(k, i + 1) + t*v
            end do
            do k = 5, 1, -1
                dv = real(k, dp)*coef(k, i + 1) + t*dv
            end do
            rv(j0 + j - 1) = v*r**p
            rd(j0 + j - 1) = dv*r**p
            if (p == 1) rd(j0 + j - 1) = rd(j0 + j - 1) + 0.5_dp*v/r
            if (present(rdd)) then
                ddv = 0.0_dp
                do k = 5, 2, -1
                    ddv = real(k*(k - 1), dp)*coef(k, i + 1) + t*ddv
                end do
                rdd(j0 + j - 1) = ddv*r**p
                if (p == 1) rdd(j0 + j - 1) = rdd(j0 + j - 1) + dv/r - 0.25_dp*v/r**3
            end if
        end do
    end subroutine hybrid_radial_row

    !> Next to the axis, replaces R, Z and lambda by the weighted fit of
    !> axis_healing = 'smooth' and takes |B| of hybrid_grid from bmnc.
    subroutine hybrid_smooth_axis(h, wout_file)
        use spline_vmec_sub, only: smooth_axis_surfaces
        type(boozer_hybrid_t), intent(inout) :: h
        character(len=*), intent(in) :: wout_file
        real(dp) :: hs
        integer :: k, m

        call axis_bmod_init(h%axis_bmod, wout_file)
        hs = 1.0_dp/real(h%ns - 1, dp)
        do k = 1, h%mnmax
            m = abs(h%xm(k))
            call smooth_axis_surfaces(m, 0.0_dp, hs, h%rmnc(k, :), .true.)
            call smooth_axis_surfaces(m, 0.0_dp, hs, h%zmns(k, :), .true.)
            call smooth_axis_surfaces(m, 0.5_dp*hs, hs, h%lmns(k, 1:), .true.)
            if (.not. h%lasym) cycle
            call smooth_axis_surfaces(m, 0.0_dp, hs, h%rmns(k, :), .true.)
            call smooth_axis_surfaces(m, 0.0_dp, hs, h%zmnc(k, :), .true.)
            call smooth_axis_surfaces(m, 0.5_dp*hs, hs, h%lmnc(k, 1:), .true.)
        end do
    end subroutine hybrid_smooth_axis

    !> Scalar Fourier primaries R, Z and lambda must scale as rho**|m|.
    !> Below the first positive source knot, continue in that regular basis with a
    !> quadratic in s matching the parity spline's value and first two
    !> derivatives. Above the join the original operator is unchanged.
    subroutine hybrid_axis_row(ns, s, half, m, rv, rd, rdd)
        integer, intent(in) :: ns, m
        real(dp), intent(in) :: s
        logical, intent(in) :: half
        real(dp), intent(out) :: rv(0:ns - 1), rd(0:ns - 1)
        real(dp), intent(out), optional :: rdd(0:ns - 1)
        real(dp) :: anchor, w(3, 3), va(0:ns - 1), da(0:ns - 1), dda(0:ns - 1)

        if (s <= 0.0_dp) error stop 'hybrid_axis_row: s must be positive'
        anchor = 1.0_dp/real(ns - 1, dp)
        if (half) anchor = 0.5_dp*anchor
        if (abs(m) < 2 .or. s >= anchor) then
            call hybrid_radial_row(ns, s, half, mod(abs(m), 2), rv, rd, rdd)
            return
        end if
        call hybrid_radial_row(ns, anchor, half, mod(abs(m), 2), va, da, dda)
        call boozer_axis_continuation_weights(abs(m), s/anchor, w)
        rv = w(1, 1)*va + w(1, 2)*anchor*da + w(1, 3)*anchor**2*dda
        rd = w(2, 1)*va/anchor + w(2, 2)*da + w(2, 3)*anchor*dda
        if (present(rdd)) &
            rdd = w(3, 1)*va/anchor**2 + w(3, 2)*da/anchor + w(3, 3)*dda
    end subroutine hybrid_axis_row

    !> An even-parity spline reproduces constants, whose second derivative
    !> vanishes. Center its data before contraction to avoid cancellation of
    !> O(ns**2) weights on the major-radius component. Odd parity retains its
    !> s**(1/2) factor and the original row application.
    pure real(dp) function hybrid_radial_second(row, c, parity) result(value)
        real(dp), intent(in) :: row(0:), c(0:)
        integer, intent(in) :: parity
        integer :: anchor

        if (parity == 0) then
            anchor = maxloc(abs(row), dim=1) - 1
            value = dot_product(row, c - c(anchor))
        else
            value = dot_product(row, c)
        end if
    end function hybrid_radial_second

    !> Transpose of the same centered linear operator, including its anchor.
    pure subroutine hybrid_radial_second_t(row, parity, ab, cb)
        real(dp), intent(in) :: row(0:), ab
        integer, intent(in) :: parity
        real(dp), intent(inout) :: cb(0:)
        integer :: anchor

        cb = cb + ab*row
        if (parity == 0) then
            anchor = maxloc(abs(row), dim=1) - 1
            cb(anchor) = cb(anchor) - ab*sum(row)
        end if
    end subroutine hybrid_radial_second_t

    !> Field data x(1:10, point), lambda on the grid from harmonic arrays
    !> (linear in rc, zs, ls, rs, zc, lc for fixed rows) and iota.
    subroutine field_data(h, sv, rc, zs, ls, rs, zc, lc, io, x, lam, iota)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), intent(in) :: rc(:, 0:), zs(:, 0:), ls(:, 0:), io(0:)
        real(dp), intent(in) :: rs(:, 0:), zc(:, 0:), lc(:, 0:)
        real(dp), intent(out) :: x(:, :), lam(:), iota
        real(dp), dimension(h%mnmax) :: a1, a1s, a2, a2s
        real(dp), dimension(h%nt, h%np) :: f, ft, fp

        iota = dot_product(sv%rv(:, ROW_HALF0), io)
        call radial_amp(h, sv, rc, .false., a1, a1s)
        call radial_amp(h, sv, rs, .false., a2, a2s)
        call synth(h, a1, a2, f, ft, fp)
        x(1, :) = reshape(f, [h%nt*h%np])
        x(3, :) = reshape(ft, [h%nt*h%np])
        x(4, :) = reshape(fp, [h%nt*h%np])
        call synth(h, a1s, a2s, f)
        x(2, :) = reshape(f, [h%nt*h%np])
        call radial_amp(h, sv, zc, .false., a1, a1s)
        call radial_amp(h, sv, zs, .false., a2, a2s)
        call synth(h, a1, a2, f, ft, fp)
        x(6, :) = reshape(ft, [h%nt*h%np])
        x(7, :) = reshape(fp, [h%nt*h%np])
        call synth(h, a1s, a2s, f)
        x(5, :) = reshape(f, [h%nt*h%np])
        call radial_amp(h, sv, lc, .true., a1, a1s)
        call radial_amp(h, sv, ls, .true., a2, a2s)
        call synth(h, a1, a2, f, ft, fp)
        lam = reshape(f, [h%nt*h%np])
        x(8, :) = reshape(ft, [h%nt*h%np])
        x(9, :) = reshape(fp, [h%nt*h%np])
        x(10, :) = iota
    end subroutine field_data

    !> Transpose of field_data for the stellarator-symmetric arrays (the
    !> lasym arrays are held fixed): cotangents accumulated into rb, zb, lb, ib.
    subroutine field_data_t(h, sv, xb, lamb, rb, zb, lb, ib)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), intent(in) :: xb(:, :), lamb(:)
        real(dp), intent(inout) :: rb(:, 0:), zb(:, 0:), lb(:, 0:), ib(0:)
        real(dp), dimension(h%mnmax) :: acb, asb, acsb, assb
        integer :: nt, np

        nt = h%nt
        np = h%np
        ib = ib + sum(xb(10, :))*sv%rv(:, ROW_HALF0)
        call zero4()
        call synth_t(h, reshape(xb(1, :), [nt, np]), reshape(xb(3, :), [nt, np]), &
                     reshape(xb(4, :), [nt, np]), acb, asb)
        call synth_t(h, reshape(xb(2, :), [nt, np]), acb=acsb, asb=assb)
        ! R: cos = rmnc (acb), sin = rmns (held fixed)
        call radial_amp_t(h, sv, acb, acsb, .false., rb)
        call zero4()
        call synth_t(h, reshape(0.0_dp*xb(1, :), [nt, np]), reshape(xb(6, :), [nt, np]), &
                     reshape(xb(7, :), [nt, np]), acb, asb)
        call synth_t(h, reshape(xb(5, :), [nt, np]), acb=acsb, asb=assb)
        ! Z: sin = zmns (asb)
        call radial_amp_t(h, sv, asb, assb, .false., zb)
        call zero4()
        call synth_t(h, reshape(lamb, [nt, np]), reshape(xb(8, :), [nt, np]), &
                     reshape(xb(9, :), [nt, np]), acb, asb)
        acsb = 0.0_dp
        call radial_amp_t(h, sv, asb, acsb, .true., lb)

    contains

        subroutine zero4()
            acb = 0.0_dp
            asb = 0.0_dp
            acsb = 0.0_dp
            assb = 0.0_dp
        end subroutine zero4
    end subroutine field_data_t


    !> Primal transform of surface s; sv keeps the state for jvp/vjp. With
    !> with_spectrum = .false. only the potential of the route and the angle map are
    !> computed (no spectrum). With fields_only = .true. only the radial rows,
    !> the primaries x, lam, iota, the fields f with their Jacobian and the flux
    !> functions ci, cg, ck are computed.
    subroutine hybrid_surface(h, s, sv, with_spectrum, fields_only)
        type(boozer_hybrid_t), intent(in) :: h
        real(dp), intent(in) :: s
        type(hybrid_surface_t), intent(out) :: sv
        logical, intent(in), optional :: with_spectrum, fields_only
        real(dp) :: psip
        real(dp), allocatable :: w(:), wt(:), wp(:)
        integer :: p, npt, m

        if (s <= 0.0_dp) error stop 'hybrid_surface: s must be positive'
        npt = h%nt*h%np
        sv%s = s
        allocate (sv%rv(0:h%ns - 1, 4), sv%rd(0:h%ns - 1, 4), sv%rdd(0:h%ns - 1, 2))
        call hybrid_radial_row(h%ns, s, .false., 0, sv%rv(:, ROW_FULL0), sv%rd(:, ROW_FULL0), &
                               sv%rdd(:, ROW_FULL0))
        call hybrid_radial_row(h%ns, s, .false., 1, sv%rv(:, ROW_FULL1), sv%rd(:, ROW_FULL1), &
                               sv%rdd(:, ROW_FULL1))
        call hybrid_radial_row(h%ns, s, .true., 0, sv%rv(:, ROW_HALF0), sv%rd(:, ROW_HALF0))
        call hybrid_radial_row(h%ns, s, .true., 1, sv%rv(:, ROW_HALF1), sv%rd(:, ROW_HALF1))
        if (s < 1.0_dp/real(h%ns - 1, dp) .and. h%mmax >= 2) then
            allocate (sv%axis_rv(0:h%ns - 1, 2:h%mmax, 2), &
                      sv%axis_rd(0:h%ns - 1, 2:h%mmax, 2), &
                      sv%axis_rdd(0:h%ns - 1, 2:h%mmax))
            do m = 2, h%mmax
                call hybrid_axis_row(h%ns, s, .false., m, &
                    sv%axis_rv(:, m, 1), sv%axis_rd(:, m, 1), sv%axis_rdd(:, m))
                call hybrid_axis_row(h%ns, s, .true., m, &
                    sv%axis_rv(:, m, 2), sv%axis_rd(:, m, 2))
            end do
        end if
        allocate (sv%x(NHIN, npt), sv%lam(npt), sv%f(NHOUT, npt), sv%jac(NHOUT, NHIN, npt))
        call field_data(h, sv, h%rmnc, h%zmns, h%lmns, h%rmns, h%zmnc, h%lmnc, h%iotas, &
                        sv%x, sv%lam, sv%iota)
        psip = -h%phiedge/TWOPI
        do p = 1, npt
            call hybrid_field_kernel(sv%x(:, p), sv%f(:, p), sv%jac(:, :, p))
        end do
        sv%f(1, :) = abs(psip)*sv%f(1, :)
        sv%jac(1, :, :) = abs(psip)*sv%jac(1, :, :)
        sv%f(2:3, :) = psip*sv%f(2:3, :)
        sv%jac(2:3, :, :) = psip*sv%jac(2:3, :, :)

        sv%ci = sum(sv%f(2, :))/real(npt, dp)
        sv%cg = sum(sv%f(3, :))/real(npt, dp)
        sv%ck = sv%iota*sv%ci + sv%cg
        if (present(fields_only)) then
            if (fields_only) return
        end if
        allocate (sv%nu(npt), sv%nut(npt), sv%nup(npt), sv%thb(npt), sv%phb(npt))
        allocate (sv%dj(npt))
        select case (h%route)
        case (SFL_COVARIANT, SFL_STRAIGHT_CURRENT)
            allocate (w(npt), wt(npt), wp(npt))
            call potential(h, sv%f(2, :), sv%f(3, :), w, wt, wp)
            allocate (sv%nuc(npt), sv%nutc(npt), sv%nupc(npt))
            sv%nuc = (w - sv%ci*sv%lam)/sv%ck
            sv%nutc = (wt - sv%ci*sv%x(8, :))/sv%ck
            sv%nupc = (wp - sv%ci*sv%x(9, :))/sv%ck
            sv%nu = sv%nuc
            sv%nut = sv%nutc
            sv%nup = sv%nupc
            if (h%route == SFL_STRAIGHT_CURRENT) call route_hamada2(h, sv)
        case (SFL_JACOBIAN_B2, SFL_JACOBIAN_CONST)
            call route_mde(h, sv)
        case default
            sv%nu = 0.0_dp
            sv%nut = 0.0_dp
            sv%nup = 0.0_dp
        end select
        sv%thb = reshape(spread(h%theta, 2, h%np), [npt]) + sv%lam + sv%iota*sv%nu
        sv%phb = reshape(spread(h%phi, 1, h%nt), [npt]) + sv%nu
        sv%dj = (1.0_dp + sv%x(8, :) + sv%iota*sv%nut)*(1.0_dp + sv%nup) &
                - (sv%x(9, :) + sv%iota*sv%nup)*sv%nut
        if (present(with_spectrum)) then
            if (.not. with_spectrum) return
        end if
        call check_quadrature(h, sv)
        allocate (sv%spec(NSPEC, h%mnboz))
        call project(h, sv, reshape([sv%dj*sv%f(1, :), sv%dj*sv%nu, sv%dj*sv%f(4, :)], &
                                    [npt, 3]), sv%spec)
    end subroutine hybrid_surface

    !> Warns if the quadrature aliases the Boozer spectrum. The phase m theta_B - n N phi_B
    !> turns fastest where the slope of the angle map is largest. |B| has the right spectrum
    !> with 1.4 nodes per turn there, and is wrong by its own size with 0.9.
    subroutine check_quadrature(h, sv)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), parameter :: NODES = 1.4_dp
        real(dp), allocatable :: m_turns(:), n_turns(:)
        integer :: nt, np

        allocate (m_turns(size(sv%nut)), n_turns(size(sv%nut)))
        m_turns = real(h%mboz - 1, dp)*abs(1.0_dp + sv%x(8, :) + sv%iota*sv%nut)
        n_turns = real(h%nboz*h%nfp, dp)*abs(sv%nut)
        nt = ceiling(NODES*maxval(m_turns + n_turns))
        m_turns = real(h%mboz - 1, dp)*abs(sv%x(9, :) + sv%iota*sv%nup)/real(h%nfp, dp)
        n_turns = real(h%nboz, dp)*abs(1.0_dp + sv%nup)
        np = ceiling(NODES*maxval(m_turns + n_turns))
        if (nt <= h%nt .and. (np <= h%np .or. h%axisym)) return
        write (error_unit, '(a, f7.4, 2(a, i0))') &
            'WARNING: the Boozer spectrum at s = ', sv%s, &
            ' is wrong. The quadrature needs n_theta >= ', nt, ' and n_phi >= ', np
    end subroutine check_quadrature

    !> Covariant-route values on the grid theta x phi of Boozer angles. The rows are
    !> |B|, |grad s|, B_s, theta_B-theta and phi_B-phi, in SI. The angle map is inverted
    !> at every point and the source series is summed there. A spectrum in Boozer angles
    !> would need of the order of max(1/D) times more modes, and a quadrature grid finer
    !> by the largest slope of the map, both unknown in advance.
    subroutine hybrid_grid(h, sv, theta, phi, values, with_radial)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(inout) :: sv
        real(dp), intent(in) :: theta(:), phi(:)
        real(dp), intent(out) :: values(:, :, :)
        logical, intent(in) :: with_radial
        real(dp), allocatable :: u(:, :), x(:, :), v(:, :)
        integer :: j

        if (h%route /= SFL_COVARIANT) &
            error stop 'hybrid_grid: the compatibility grid supports only sfl_covariant'
        allocate (u(h%nt*h%np, 3), x(2, size(theta)*size(phi)))
        allocate (v(size(theta)*size(phi), 3))
        u(:, 1) = sv%f(1, :)
        call axis_bmod_blend(h%axis_bmod, sv%s, h%theta, h%phi, u(:, 1))
        u(:, 2) = sv%f(4, :)
        u(:, 3) = 0.0_dp
        if (with_radial) then
            if (.not. allocated(sv%beta)) call hybrid_covariant_radial(h, sv)
            u(:, 3) = sv%beta
        end if
        call source_angles(h, sv, theta, phi, x)
        call synth_points(h, u, x, v)
        do j = 1, 3
            values(j, :, :) = reshape(v(:, j), [size(theta), size(phi)])
        end do
        values(4, :, :) = spread(theta, 2, size(phi)) &
                          - reshape(x(1, :), [size(theta), size(phi)])
        values(5, :, :) = spread(phi, 1, size(theta)) &
                          - reshape(x(2, :), [size(theta), size(phi)])
    end subroutine hybrid_grid

    !> Boozer minus VMEC angles on the grid theta x phi of VMEC angles.
    subroutine hybrid_shifts(h, sv, theta, phi, shifts)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), intent(in) :: theta(:), phi(:)
        real(dp), intent(out) :: shifts(:, :, :)

        call resample_vmec(h, sv%lam + sv%iota*sv%nu, theta, phi, shifts(1, :, :))
        call resample_vmec(h, sv%nu, theta, phi, shifts(2, :, :))
    end subroutine hybrid_shifts

    !> VMEC angles x(:, p) of the points of the grid theta x phi of Boozer angles.
    !> Splines give x, a Newton step on the exact series removes their error.
    subroutine source_angles(h, sv, theta, phi, x)
        use batch_interpolate_2d, only: construct_batch_splines_2d_host, &
                                        destroy_batch_splines_2d
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), intent(in) :: theta(:), phi(:)
        real(dp), intent(out) :: x(:, :)
        !> The splines need at least this many intervals.
        integer, parameter :: MIN_INTERVALS = 8
        type(spline_shift_t) :: shift
        real(dp), allocatable :: closed(:, :, :), jac(:, :, :), exact(:, :), u(:, :)
        real(dp) :: b(2), rest(2), value(2), y(2)
        integer :: i, j, p, copies

        allocate (u(h%nt*h%np, 2))
        u(:, 1) = sv%lam + sv%iota*sv%nu
        u(:, 2) = sv%nu
        copies = (MIN_INTERVALS + h%np - 1)/h%np
        allocate (closed(h%nt + 1, copies*h%np + 1, 2))
        do j = 1, size(closed, 2)
            p = h%nt*modulo(j - 1, h%np)
            closed(:h%nt, j, :) = u(p + 1:p + h%nt, :)
        end do
        closed(h%nt + 1, :, :) = closed(1, :, :)
        call construct_batch_splines_2d_host([0.0_dp, 0.0_dp], &
            [TWOPI, TWOPI*real(copies, dp)/real(h%nfp, dp)], closed, [5, 5], &
            [.true., .true.], shift%spl)
        allocate (jac(2, 2, size(x, 2)), exact(size(x, 2), 2))
        do p = 1, size(x, 2)
            i = 1 + modulo(p - 1, size(theta))
            j = 1 + (p - 1)/size(theta)
            b = [theta(i), phi(j)]
            ! The neighbour in theta is a good start, except at the first point.
            if (i == 1) y = b
            call invert_angle_map(shift, b, y)
            x(:, p) = y
            call shift%at(y, value, jac(:, :, p))
        end do
        call synth_points(h, u, x, exact)
        do p = 1, size(x, 2)
            b = [theta(1 + modulo(p - 1, size(theta))), phi(1 + (p - 1)/size(theta))]
            rest = x(:, p) + exact(p, :) - b
            x(:, p) = x(:, p) - newton_step(rest, jac(:, :, p))
        end do
        call destroy_batch_splines_2d(shift%spl)
    end subroutine source_angles

    subroutine spline_shift(self, x, value, gradient)
        use batch_interpolate_2d, only: evaluate_batch_splines_2d_der
        class(spline_shift_t), intent(in) :: self
        real(dp), intent(in) :: x(2)
        real(dp), intent(out) :: value(2), gradient(2, 2)

        call evaluate_batch_splines_2d_der(self%spl, x, value, gradient)
    end subroutine spline_shift

    !> Root x of x + shift(x) = b, starting from x. The angle map of a flux surface is
    !> one to one and its Jacobian is positive, so the gradient of |x + shift - b|**2
    !> vanishes only at the root. Halving each Newton step until the residual falls by a
    !> quarter of that step therefore converges from every start, also where the slope of
    !> the map varies by a factor 100. A plain Newton iteration does not.
    subroutine invert_angle_map(shift, b, x)
        class(angle_shift_t), intent(in) :: shift
        real(dp), intent(in) :: b(2)
        real(dp), intent(inout) :: x(2)
        !> A step halved more often is below the rounding error of the angles.
        integer, parameter :: ITERATIONS = 200, HALVINGS = 60
        real(dp) :: value(2), gradient(2, 2), rest(2), step(2), trial(2), length, floor
        integer :: i, j

        floor = 4.0_dp*epsilon(1.0_dp)*(1.0_dp + maxval(abs(b)))
        call shift%at(x, value, gradient)
        rest = x + value - b
        do i = 1, ITERATIONS
            if (norm2(rest) <= floor) return
            step = newton_step(rest, gradient)
            length = 1.0_dp
            do j = 1, HALVINGS
                trial = x - length*step
                call shift%at(trial, value, gradient)
                value = trial + value - b
                if (norm2(value) <= (1.0_dp - 0.25_dp*length)*norm2(rest)) exit
                length = 0.5_dp*length
                ! The residual is at the rounding level.
                if (length*norm2(step) <= floor) return
            end do
            ! The angles of a lost marker are NaN.
            if (j > HALVINGS) return
            x = trial
            rest = value
        end do
    end subroutine invert_angle_map

    !> Solves the linearised map, (1 + gradient^T) step = rest.
    pure function newton_step(rest, gradient) result(step)
        real(dp), intent(in) :: rest(2), gradient(2, 2)
        real(dp) :: step(2), a, b, c, d

        a = 1.0_dp + gradient(1, 1)
        b = gradient(2, 1)
        c = gradient(1, 2)
        d = 1.0_dp + gradient(2, 2)
        step = [d*rest(1) - b*rest(2), a*rest(2) - c*rest(1)]/(a*d - b*c)
    end function newton_step

    !> Sums at the points x(:, p) the Fourier series through the values u on the
    !> source grid.
    subroutine synth_points(h, u, x, v)
        type(boozer_hybrid_t), intent(in) :: h
        real(dp), intent(in) :: u(:, :), x(:, :)
        real(dp), intent(out) :: v(:, :)
        !> Points per block, for the cache.
        integer, parameter :: BLOCK = 256
        complex(dp), allocatable :: c(:, :)
        real(dp), allocatable :: series(:, :, :, :), et(:, :), ep(:, :), rows(:, :, :, :)
        integer :: k, p, last, q, nk, np

        ! The harmonics -k are the complex conjugates of k.
        nk = h%nt/2 + 1
        np = h%np
        allocate (c(nk, np), series(2*nk, np, 2, size(u, 2)), rows(BLOCK, np, 2, size(u, 2)))
        allocate (et(BLOCK, 2*nk), ep(BLOCK, 2*np))
        do q = 1, size(u, 2)
            c = matmul(matmul(h%ft(:nk, :), reshape(u(:, q), [h%nt, np])), &
                       transpose(h%fp))/real(h%nt*np, dp)
            c(2:(h%nt + 1)/2, :) = 2.0_dp*c(2:(h%nt + 1)/2, :)
            series(:nk, :, 1, q) = real(c, dp)
            series(nk + 1:, :, 1, q) = -aimag(c)
            series(:nk, :, 2, q) = aimag(c)
            series(nk + 1:, :, 2, q) = real(c, dp)
        end do
        do p = 1, size(x, 2), BLOCK
            last = min(BLOCK, size(x, 2) - p + 1)
            call harmonics(x(1, p:p + last - 1), [(k, k=0, nk - 1)], et(:last, :))
            call harmonics(real(h%nfp, dp)*x(2, p:p + last - 1), &
                           nint(h%kn)/h%nfp, ep(:last, :))
            call dgemm('N', 'N', last, 2*np*size(u, 2), 2*nk, 1.0_dp, et, BLOCK, &
                       series, 2*nk, 0.0_dp, rows, BLOCK)
            do q = 1, size(u, 2)
                v(p:p + last - 1, q) = 0.0_dp
                do k = 1, np
                    v(p:p + last - 1, q) = v(p:p + last - 1, q) &
                        + rows(:last, k, 1, q)*ep(:last, k) &
                        - rows(:last, k, 2, q)*ep(:last, np + k)
                end do
            end do
        end do

    contains

        !> Columns cos(k x) and then sin(k x) for the integers k, by powers of exp(i x).
        subroutine harmonics(x, k, table)
            real(dp), intent(in) :: x(:)
            integer, intent(in) :: k(:)
            real(dp), intent(out) :: table(:, :)
            complex(dp) :: base(size(x)), power(size(x))
            integer :: j, m

            base = cmplx(cos(x), sin(x), dp)
            power = (1.0_dp, 0.0_dp)
            do m = 0, maxval(abs(k))
                do j = 1, size(k)
                    if (abs(k(j)) /= m) cycle
                    table(:, j) = real(power, dp)
                    table(:, size(k) + j) = sign(1, k(j))*aimag(power)
                end do
                power = power*base
            end do
        end subroutine harmonics
    end subroutine synth_points

    !> Fourier resampling on the source chart; no moving-node interpolation.
    subroutine resample_vmec(h, v, theta, phi, f)
        type(boozer_hybrid_t), intent(in) :: h
        real(dp), intent(in) :: v(:), theta(:), phi(:)
        real(dp), intent(out) :: f(:, :)
        complex(dp), allocatable :: et(:, :), ep(:, :), c(:, :)
        integer :: k

        allocate (et(size(theta), h%nt), ep(h%np, size(phi)))
        do k = 1, h%nt
            et(:, k) = exp(IU*h%km(k)*theta)
        end do
        do k = 1, h%np
            ep(k, :) = exp(IU*h%kn(k)*phi)
        end do
        allocate (c(h%nt, h%np))
        c = matmul(matmul(h%ft, reshape(v, [h%nt, h%np])), transpose(h%fp)) &
            /real(h%nt*h%np, dp)
        f = real(matmul(matmul(et, c), ep), dp)
    end subroutine resample_vmec

    !> cos(m theta_B) and sin(m theta_B), m = 0..mboz-1, of the points
    !> first..first+n-1 and for their phi_B the real waves cos(k N phi_B),
    !> k = 0..nboz, and -sin(k N phi_B), k = 1..nboz.
    subroutine phase_block(h, sv, first, n, cm, sm, waves)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        integer, intent(in) :: first, n
        real(dp), intent(out) :: cm(:, 0:), sm(:, 0:), waves(:, 0:)
        integer :: k, nb

        nb = h%nboz
        cm(:n, 0) = 1.0_dp
        sm(:n, 0) = 0.0_dp
        if (h%mboz > 1) then
            cm(:n, 1) = cos(sv%thb(first:first + n - 1))
            sm(:n, 1) = sin(sv%thb(first:first + n - 1))
        end if
        do k = 2, h%mboz - 1
            cm(:n, k) = cm(:n, k - 1)*cm(:n, 1) - sm(:n, k - 1)*sm(:n, 1)
            sm(:n, k) = sm(:n, k - 1)*cm(:n, 1) + cm(:n, k - 1)*sm(:n, 1)
        end do
        waves(:n, 0) = 1.0_dp
        if (nb < 1) return
        waves(:n, 1) = cos(real(h%nfp, dp)*sv%phb(first:first + n - 1))
        waves(:n, nb + 1) = -sin(real(h%nfp, dp)*sv%phb(first:first + n - 1))
        do k = 2, nb
            waves(:n, k) = waves(:n, k - 1)*waves(:n, 1) - waves(:n, nb + k - 1)*waves(:n, nb + 1)
            waves(:n, nb + k) = waves(:n, nb + k - 1)*waves(:n, 1) + waves(:n, k - 1)*waves(:n, nb + 1)
        end do
    end subroutine phase_block

    !> Rows per dgemm call. The transform runs in a parallel loop over surfaces,
    !> and OpenBLAS starts threads of its own above 2**18 multiplications.
    pure integer function rows_per_call(nb)
        integer, intent(in) :: nb

        rows_per_call = max(1, 2**18/(BLOCK*(2*nb + 1)))
    end function rows_per_call

    !> g = g + parts^T waves for n points.
    subroutine add_products(n, rows, nb, parts, waves, g)
        integer, intent(in) :: n, rows, nb
        real(dp), intent(in) :: parts(BLOCK, rows), waves(BLOCK, 0:2*nb)
        real(dp), intent(inout) :: g(rows, 0:2*nb)
        integer :: i, chunk

        chunk = rows_per_call(nb)
        do i = 1, rows, chunk
            call dgemm('T', 'N', min(chunk, rows - i + 1), 2*nb + 1, n, 1.0_dp, &
                       parts(1, i), BLOCK, waves, BLOCK, 1.0_dp, g(i, 0), rows)
        end do
    end subroutine add_products

    !> q = waves g^T for n points.
    subroutine transposed_products(n, rows, nb, waves, g, q)
        integer, intent(in) :: n, rows, nb
        real(dp), intent(in) :: waves(BLOCK, 0:2*nb), g(rows, 0:2*nb)
        real(dp), intent(out) :: q(BLOCK, rows)
        integer :: i, chunk

        chunk = rows_per_call(nb)
        do i = 1, rows, chunk
            call dgemm('N', 'T', n, min(chunk, rows - i + 1), 2*nb + 1, 1.0_dp, &
                       waves, BLOCK, g(i, 0), rows, 0.0_dp, q(1, i), BLOCK)
        end do
    end subroutine transposed_products

    !> Sums over the points of w exp(-i n N phi_B), n = -nb..nb, from the products g
    !> of the real parts (first half of the rows) and imaginary parts of w with the
    !> real waves. The conjugate waves of n and -n halve the operations.
    subroutine complex_sums(g, nb, a)
        integer, intent(in) :: nb
        real(dp), intent(in) :: g(:, 0:)
        complex(dp), intent(out) :: a(:, -nb:)
        integer :: n, r

        r = size(a, 1)
        a(:, 0) = cmplx(g(:r, 0), g(r + 1:, 0), dp)
        do n = 1, nb
            a(:, n) = cmplx(g(:r, n) - g(r + 1:, nb + n), g(r + 1:, n) + g(:r, nb + n), dp)
            a(:, -n) = cmplx(g(:r, n) + g(r + 1:, nb + n), g(r + 1:, n) - g(:r, nb + n), dp)
        end do
    end subroutine complex_sums

    !> Transpose of complex_sums: q = sum_n a_n exp(-i n N phi_B) is waves g^T.
    subroutine real_sums(a, nb, g)
        integer, intent(in) :: nb
        complex(dp), intent(in) :: a(:, -nb:)
        real(dp), intent(out) :: g(:, 0:)
        complex(dp) :: z(size(a, 1))
        integer :: n, r

        r = size(a, 1)
        g(:r, 0) = real(a(:, 0), dp)
        g(r + 1:, 0) = aimag(a(:, 0))
        do n = 1, nb
            z = a(:, n) + a(:, -n)
            g(:r, n) = real(z, dp)
            g(r + 1:, n) = aimag(z)
            z = IU*(a(:, n) - a(:, -n))
            g(:r, nb + n) = real(z, dp)
            g(r + 1:, nb + n) = aimag(z)
        end do
    end subroutine real_sums

    !> Mode weight of the quadrature: 2/npt, 1/npt for (0, 0), 0 for n /= 0 of
    !> an axisymmetric file.
    pure real(dp) function mode_weight(h, k)
        type(boozer_hybrid_t), intent(in) :: h
        integer, intent(in) :: k

        mode_weight = 2.0_dp/real(h%nt*h%np, dp)
        if (h%xm_b(k) == 0 .and. h%xn_b(k) == 0) mode_weight = 0.5_dp*mode_weight
        if (h%axisym .and. h%xn_b(k) /= 0) mode_weight = 0.0_dp
    end function mode_weight

    !> a_k(m, n) = sum_p (v_pk + i m vm_pk) exp(i m theta_B) exp(-i n N phi_B); the
    !> rows of a are m = 0..mboz-1 of field 1, then of field 2, and so on. The phases
    !> of a few points at a time stay in the cache.
    subroutine moments(h, sv, v, a, vm)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), intent(in) :: v(:, :)
        complex(dp), intent(out) :: a(:, -h%nboz:)
        real(dp), intent(in), optional :: vm(:, :)
        real(dp), allocatable :: cm(:, :), sm(:, :), waves(:, :), parts(:, :), g(:, :)
        real(dp) :: mv(BLOCK)
        integer :: k, m, r, row, first, last, n

        r = size(v, 2)*h%mboz
        allocate (cm(BLOCK, 0:h%mboz - 1), sm(BLOCK, 0:h%mboz - 1))
        allocate (waves(BLOCK, 0:2*h%nboz), parts(BLOCK, 2*r), g(2*r, 0:2*h%nboz))
        g = 0.0_dp
        mv = 0.0_dp
        do first = 1, size(v, 1), BLOCK
            last = min(first + BLOCK - 1, size(v, 1))
            n = last - first + 1
            call phase_block(h, sv, first, n, cm, sm, waves)
            row = 0
            do k = 1, size(v, 2)
                do m = 0, h%mboz - 1
                    row = row + 1
                    if (present(vm)) mv(:n) = real(m, dp)*vm(first:last, k)
                    parts(:n, row) = v(first:last, k)*cm(:n, m) - mv(:n)*sm(:n, m)
                    parts(:n, r + row) = v(first:last, k)*sm(:n, m) + mv(:n)*cm(:n, m)
                end do
            end do
            call add_products(n, 2*r, h%nboz, parts, waves, g)
        end do
        call complex_sums(g, h%nboz, a)
    end subroutine moments

    !> cos/sin parts spec(2k-1:2k, :) of the moments of the projected fields k
    !> (|B| D, nu D, |grad s| D).
    subroutine project(h, sv, u, spec)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), intent(in) :: u(:, :)
        real(dp), intent(out) :: spec(:, :)
        complex(dp), allocatable :: a(:, :)

        allocate (a(size(u, 2)*h%mboz, -h%nboz:h%nboz))
        call moments(h, sv, u, a)
        call select_modes(h, a, spec)
    end subroutine project

    subroutine select_modes(h, a, spec)
        type(boozer_hybrid_t), intent(in) :: h
        complex(dp), intent(in) :: a(:, -h%nboz:)
        real(dp), intent(out) :: spec(:, :)
        integer :: i, k
        complex(dp) :: z

        do i = 1, h%mnboz
            do k = 1, size(spec, 1)/2
                z = mode_weight(h, i)*a((k - 1)*h%mboz + h%xm_b(i) + 1, h%xn_b(i)/h%nfp)
                spec(2*k - 1, i) = real(z)
                spec(2*k, i) = aimag(z)
                if (h%xm_b(i) == 0 .and. h%xn_b(i) == 0) spec(2*k, i) = 0.0_dp
            end do
        end do
    end subroutine select_modes

    !> Tangent of project: u, u_d the integrands and their tangents, thb_d,
    !> phb_d the angle tangents,
    !> dS = sum_p [u_d + i m u thb_d] E + (-i n N) sum_p u phb_d E.
    subroutine project_jvp(h, sv, u, u_d, thb_d, phb_d, spec_d)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), intent(in) :: u(:, :), u_d(:, :), thb_d(:), phb_d(:)
        real(dp), intent(out) :: spec_d(:, :)
        complex(dp), allocatable :: a(:, :), an(:, :)
        integer :: n

        allocate (a(3*h%mboz, -h%nboz:h%nboz), an(3*h%mboz, -h%nboz:h%nboz))
        call moments(h, sv, u_d, a, u*spread(thb_d, 2, 3))
        call moments(h, sv, u*spread(phb_d, 2, 3), an)
        do n = -h%nboz, h%nboz
            a(:, n) = a(:, n) - IU*real(n*h%nfp, dp)*an(:, n)
        end do
        call select_modes(h, a, spec_d)
    end subroutine project_jvp

    !> Adjoint of project: cotangents of the integrands (ub) and of the angles
    !> (thbb, phbb, accumulated) from the mode cotangents spec_b.
    subroutine project_vjp(h, sv, u, spec_b, ub, thbb, phbb)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), intent(in) :: u(:, :), spec_b(:, :)
        real(dp), intent(out) :: ub(:, :)
        real(dp), intent(inout) :: thbb(:), phbb(:)
        complex(dp), allocatable :: sb(:, :)
        real(dp), allocatable :: cm(:, :), sm(:, :), waves(:, :)
        real(dp), allocatable :: g(:, :), gn(:, :), q(:, :), qn(:, :)
        complex(dp) :: z
        integer :: i, k, m, n, r, row, first, last

        r = 3*h%mboz
        allocate (sb(r, -h%nboz:h%nboz))
        sb = (0.0_dp, 0.0_dp)
        do k = 1, 3
            do i = 1, h%mnboz
                z = mode_weight(h, i)*cmplx(spec_b(2*k - 1, i), -spec_b(2*k, i), kind=dp)
                if (h%xm_b(i) == 0 .and. h%xn_b(i) == 0) &
                    z = mode_weight(h, i)*spec_b(2*k - 1, i)
                row = (k - 1)*h%mboz + h%xm_b(i) + 1
                sb(row, h%xn_b(i)/h%nfp) = sb(row, h%xn_b(i)/h%nfp) + z
            end do
        end do
        allocate (g(2*r, 0:2*h%nboz), gn(2*r, 0:2*h%nboz))
        call real_sums(sb, h%nboz, g)
        do n = -h%nboz, h%nboz
            sb(:, n) = -IU*real(n*h%nfp, dp)*sb(:, n)
        end do
        call real_sums(sb, h%nboz, gn)
        allocate (cm(BLOCK, 0:h%mboz - 1), sm(BLOCK, 0:h%mboz - 1))
        allocate (waves(BLOCK, 0:2*h%nboz), q(BLOCK, 2*r), qn(BLOCK, 2*r))
        ub = 0.0_dp
        do first = 1, size(u, 1), BLOCK
            last = min(first + BLOCK - 1, size(u, 1))
            n = last - first + 1
            call phase_block(h, sv, first, n, cm, sm, waves)
            call transposed_products(n, 2*r, h%nboz, waves, g, q)
            call transposed_products(n, 2*r, h%nboz, waves, gn, qn)
            row = 0
            do k = 1, 3
                do m = 0, h%mboz - 1
                    row = row + 1
                    ub(first:last, k) = ub(first:last, k) &
                        + cm(:n, m)*q(:n, row) - sm(:n, m)*q(:n, r + row)
                    thbb(first:last) = thbb(first:last) - real(m, dp)*u(first:last, k) &
                        *(cm(:n, m)*q(:n, r + row) + sm(:n, m)*q(:n, row))
                    phbb(first:last) = phbb(first:last) + u(first:last, k) &
                        *(cm(:n, m)*qn(:n, row) - sm(:n, m)*qn(:n, r + row))
                end do
            end do
        end do
    end subroutine project_vjp

    !> Tangent of the surface spectrum for tangents of rmnc, zmns, lmns (half
    !> mesh) and iotas at fixed phi_edge (the flux scaling is applied by the
    !> caller). spec_d as sv%spec; iota_d, ci_d, cg_d the profile tangents.
    subroutine hybrid_surface_jvp(h, sv, rd, zd, ld, iod, spec_d, iota_d, ci_d, cg_d)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), intent(in) :: rd(:, 0:), zd(:, 0:), ld(:, 0:), iod(0:)
        real(dp), intent(out) :: spec_d(:, :), iota_d, ci_d, cg_d
        real(dp), allocatable :: xd(:, :), lamd(:), fd(:, :), z0(:, :)
        real(dp), allocatable :: w(:), wt(:), wp(:), nud(:), nutd(:), nupd(:)
        real(dp), allocatable :: thbd(:), phbd(:), djd(:)
        real(dp) :: ckd
        integer :: p, npt

        npt = h%nt*h%np
        allocate (xd(NHIN, npt), lamd(npt), fd(NHOUT, npt), z0(h%mnmax, 0:h%ns - 1))
        allocate (w(npt), wt(npt), wp(npt), nud(npt), nutd(npt), nupd(npt))
        allocate (thbd(npt), phbd(npt), djd(npt))
        z0 = 0.0_dp
        call field_data(h, sv, rd, zd, ld, z0, z0, z0, iod, xd, lamd, iota_d)
        do p = 1, npt
            fd(:, p) = matmul(sv%jac(:, :, p), xd(:, p))
        end do
        ci_d = sum(fd(2, :))/real(npt, dp)
        cg_d = sum(fd(3, :))/real(npt, dp)
        ckd = iota_d*sv%ci + sv%iota*ci_d + cg_d
        select case (h%route)
        case (SFL_COVARIANT, SFL_STRAIGHT_CURRENT)
            call potential(h, fd(2, :), fd(3, :), w, wt, wp)
            nud = (w - ci_d*sv%lam - sv%ci*lamd - sv%nuc*ckd)/sv%ck
            nutd = (wt - ci_d*sv%x(8, :) - sv%ci*xd(8, :) - sv%nutc*ckd)/sv%ck
            nupd = (wp - ci_d*sv%x(9, :) - sv%ci*xd(9, :) - sv%nupc*ckd)/sv%ck
            if (h%route == SFL_STRAIGHT_CURRENT) &
                call route_hamada2_jvp(h, sv, rd, zd, ld, iod, xd, lamd, fd, iota_d, ci_d, &
                                       ckd, nud, nutd, nupd)
        case (SFL_JACOBIAN_B2, SFL_JACOBIAN_CONST)
            call route_mde_jvp(h, sv, xd, lamd, fd, iota_d, nud, nutd, nupd)
        case default
            nud = 0.0_dp
            nutd = 0.0_dp
            nupd = 0.0_dp
        end select
        thbd = lamd + iota_d*sv%nu + sv%iota*nud
        phbd = nud
        djd = (xd(8, :) + iota_d*sv%nut + sv%iota*nutd)*(1.0_dp + sv%nup) &
              + (1.0_dp + sv%x(8, :) + sv%iota*sv%nut)*nupd &
              - (xd(9, :) + iota_d*sv%nup + sv%iota*nupd)*sv%nut &
              - (sv%x(9, :) + sv%iota*sv%nup)*nutd
        call project_jvp(h, sv, reshape([sv%dj*sv%f(1, :), sv%dj*sv%nu, sv%dj*sv%f(4, :)], &
                                        [npt, 3]), &
                         reshape([djd*sv%f(1, :) + sv%dj*fd(1, :), djd*sv%nu + sv%dj*nud, &
                                  djd*sv%f(4, :) + sv%dj*fd(4, :)], [npt, 3]), &
                         thbd, phbd, spec_d)
    end subroutine hybrid_surface_jvp

    !> Adjoint of hybrid_surface_jvp: cotangents accumulated into rb, zb, lb, iob.
    subroutine hybrid_surface_vjp(h, sv, spec_b, iota_b, ci_b, cg_b, rb, zb, lb, iob)
        type(boozer_hybrid_t), intent(in) :: h
        type(hybrid_surface_t), intent(in) :: sv
        real(dp), intent(in) :: spec_b(:, :), iota_b, ci_b, cg_b
        real(dp), intent(inout) :: rb(:, 0:), zb(:, 0:), lb(:, 0:), iob(0:)
        real(dp), allocatable :: xb(:, :), lamb(:), fb(:, :), ub(:, :), thbb(:), phbb(:)
        real(dp), allocatable :: djb(:), nub(:), nutb(:), nupb(:), ab(:), bqb(:), cb(:)
        real(dp) :: iotab, cib, cgb, ckb
        integer :: p, npt

        npt = h%nt*h%np
        allocate (xb(NHIN, npt), lamb(npt), fb(NHOUT, npt), ub(npt, 3), thbb(npt))
        allocate (phbb(npt), djb(npt), nub(npt), nutb(npt), nupb(npt))
        allocate (ab(npt), bqb(npt), cb(npt))
        xb = 0.0_dp
        fb = 0.0_dp
        thbb = 0.0_dp
        phbb = 0.0_dp
        call project_vjp(h, sv, reshape([sv%dj*sv%f(1, :), sv%dj*sv%nu, sv%dj*sv%f(4, :)], &
                                        [npt, 3]), spec_b, ub, thbb, phbb)
        djb = ub(:, 1)*sv%f(1, :) + ub(:, 2)*sv%nu + ub(:, 3)*sv%f(4, :)
        fb(1, :) = ub(:, 1)*sv%dj
        nub = ub(:, 2)*sv%dj
        fb(4, :) = ub(:, 3)*sv%dj
        ! theta_B = theta + lambda + iota nu, phi_B = phi + nu
        lamb = thbb
        iotab = iota_b + sum(thbb*sv%nu)
        nub = nub + sv%iota*thbb + phbb
        ! D = A B - C nu_t
        ab = djb*(1.0_dp + sv%nup)
        bqb = djb*(1.0_dp + sv%x(8, :) + sv%iota*sv%nut)
        cb = -djb*sv%nut
        nutb = -djb*(sv%x(9, :) + sv%iota*sv%nup) + sv%iota*ab
        xb(8, :) = xb(8, :) + ab
        iotab = iotab + sum(ab*sv%nut) + sum(cb*sv%nup)
        nupb = bqb + sv%iota*cb
        xb(9, :) = xb(9, :) + cb
        cib = ci_b
        cgb = cg_b
        ckb = 0.0_dp
        select case (h%route)
        case (SFL_COVARIANT, SFL_STRAIGHT_CURRENT)
            if (h%route == SFL_STRAIGHT_CURRENT) &
                call route_hamada2_vjp(h, sv, nub, nutb, nupb, xb, lamb, fb, iotab, cib, ckb, &
                                       rb, zb, lb, iob)
            ! nu = (w - I lambda)/K and its derivatives
            cib = cib - (sum(nub*sv%lam) + sum(nutb*sv%x(8, :)) &
                         + sum(nupb*sv%x(9, :)))/sv%ck
            lamb = lamb - sv%ci*nub/sv%ck
            xb(8, :) = xb(8, :) - sv%ci*nutb/sv%ck
            xb(9, :) = xb(9, :) - sv%ci*nupb/sv%ck
            ckb = ckb - (sum(nub*sv%nuc) + sum(nutb*sv%nutc) + sum(nupb*sv%nupc))/sv%ck
            call potential_t(h, nub/sv%ck, nutb/sv%ck, nupb/sv%ck, fb(2, :), fb(3, :))
        case (SFL_JACOBIAN_B2, SFL_JACOBIAN_CONST)
            call route_mde_vjp(h, sv, nub, nutb, nupb, xb, lamb, fb, iotab)
        end select
        iotab = iotab + ckb*sv%ci
        cib = cib + ckb*sv%iota
        cgb = cgb + ckb
        fb(2, :) = fb(2, :) + cib/real(npt, dp)
        fb(3, :) = fb(3, :) + cgb/real(npt, dp)
        do p = 1, npt
            xb(:, p) = xb(:, p) + matmul(fb(:, p), sv%jac(:, :, p))
        end do
        xb(10, :) = xb(10, :) + iotab/real(npt, dp)
        call field_data_t(h, sv, xb, lamb, rb, zb, lb, iob)
    end subroutine hybrid_surface_vjp

    !> Name of a route as in the design (sfl_covariant, ...), blank padded.
    pure function sfl_route_name(route) result(name)
        integer, intent(in) :: route
        character(len=20) :: name

        select case (route)
        case (SFL_COVARIANT)
            name = 'sfl_covariant'
        case (SFL_JACOBIAN_B2)
            name = 'sfl_jacobian_b2'
        case (SFL_JACOBIAN_CONST)
            name = 'sfl_jacobian_const'
        case (SFL_STRAIGHT_CURRENT)
            name = 'sfl_straight_current'
        case (SFL_PEST)
            name = 'sfl_pest'
        case default
            name = 'unknown'
        end select
    end function sfl_route_name

end module boozer_hybrid
