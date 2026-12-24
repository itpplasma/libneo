module neo_island_measure
    !! Poincare sections, periodic points, island width and phase of any field.
    !!
    !! A field line obeys dR/dphi = R B_R/B_phi, dZ/dphi = R B_Z/B_phi. The return
    !! map over `turns` toroidal turns is P, a periodic point solves P(x) = x.
    !! Greene's residue (2 - tr DP)/4 is in (0, 1) at an O point and negative at an
    !! X point. The helical phase of a point about the axis is m theta - n phi with
    !! theta = atan2(Z - Z_ax, R - R_ax).
    !!
    !! The width is the distance between the two edges of libration along the chord
    !! from the axis through the O point. A line circulates once its poloidal angle has
    !! passed a full turn relative to the island. The angle is that about the field
    !! line of the axis, followed between returns to the section, so that a helical
    !! axis and lines that turn by half a turn or more per return are no exception.
    !! An island may span more than 2 pi/m in theta.
    !! The width is an estimate for a finite time. The report has its change with
    !! the tolerance and the duration.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_ode, only: ode_problem_t, ode_workspace_t, ode_solution_t, &
        ode_integrate
    use fortnum_ode_cash_karp, only: cash_karp_step
    use fortnum_multiroot, only: multiroot_hybrid
    use fortnum_status, only: fortnum_status_t
    implicit none
    private
    public :: line_field_t, trace_options_t, island_point_t, island_width_t
    public :: field_line_trace, map_stability, periodic_point, symmetry_point
    public :: libration_edge, island_width, poincare_section

    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: samples = 16 ! of the angle about the axis per turn

    type, abstract :: line_field_t
    contains
        procedure(sample_i), deferred :: sample
    end type line_field_t

    abstract interface
        subroutine sample_i(self, x, b, status)
            !! Field b = (B_R, B_phi, B_Z) at x = (R, phi, Z), right-handed cylindrical.
            !! status is not 0 outside the domain of the field.
            import :: line_field_t, dp
            class(line_field_t), intent(in) :: self
            real(dp), intent(in) :: x(3)
            real(dp), intent(out) :: b(3)
            integer, intent(out) :: status
        end subroutine sample_i
    end interface

    type :: trace_options_t
        real(dp) :: rtol = 1.0e-8_dp, atol = 1.0e-10_dp
        real(dp) :: max_step = 2*pi/128
        real(dp) :: map_delta = 1.0e-3_dp, root_tol = 1.0e-7_dp
        integer :: max_steps = 200000
        !! Nonzero selects a fixed Cash-Karp schedule of this many steps per
        !! turn, for explicit step ladders rather than tolerance control.
        integer :: fixed_steps = 0
    end type trace_options_t

    type :: island_point_t
        real(dp) :: x(2) = 0, closure = huge(1.0_dp)
        real(dp) :: residue = 0, determinant = 0, phase = 0
        real(dp) :: position_error = huge(1.0_dp), residue_error = huge(1.0_dp)
        real(dp) :: phase_error = huge(1.0_dp)
        !! 0: converged; 1: input or domain; 2: trace; 3: unresolved root.
        integer :: status = 1
    end type island_point_t

    type :: island_width_t
        !! edge: distances of the two libration edges from the chord origin
        !! [m]; metres: full width. trace_error: change under tightened
        !! tolerances; duration_error: change when the trace is doubled;
        !! scan_error: bisection interval left.
        real(dp) :: edge(2) = 0, metres = 0
        real(dp) :: trace_error = 0, duration_error = 0, scan_error = 0
        integer :: status = 1
    end type island_width_t

    ! Field line of the axis, sampled over the whole trace, and the poloidal turns of
    ! the island about it per return to the section.
    type :: reference_t
        real(dp), allocatable :: axis(:, :)
        real(dp) :: phi0 = 0, turns = 0
        integer :: per_map = 1, winding = 0
    end type reference_t

    ! Callback state passed to fortnum as ctx. Module procedures with a context
    ! instead of internal procedures: Flang passes those through stack
    ! trampolines, which macOS on arm64 cannot execute.
    type :: line_context_t
        class(line_field_t), pointer :: field => null()
        integer, pointer :: fault => null()
    end type line_context_t

    type :: map_context_t
        class(line_field_t), pointer :: field => null()
        real(dp) :: phi0 = 0.0_dp
        integer :: turns = 0
        type(trace_options_t) :: options
        integer, pointer :: fault => null()
    end type map_context_t

contains

    subroutine field_line_trace(field, start, phi0, turns, opt, finish, status)
        !! Follow a line from (R, Z) = start on phi0 over `turns` toroidal
        !! turns.
        class(line_field_t), intent(in), target :: field
        real(dp), intent(in) :: start(2), phi0, turns
        type(trace_options_t), intent(in) :: opt
        real(dp), intent(out) :: finish(2)
        integer, intent(out) :: status
        type(ode_problem_t) :: problem
        type(ode_workspace_t) :: work
        type(ode_solution_t) :: sol
        type(fortnum_status_t) :: stat
        real(dp) :: k1(2), k2(2), k3(2), k4(2), k5(2), k6(2), tmp(2)
        real(dp) :: next(2), err(2), h, phi
        integer :: j, count, nfev
        ! gfortran takes everything behind a class(*), intent(in) context as unchanged
        ! by the call. volatile keeps it from using the old value of a flag set there.
        integer, target, volatile :: fault
        type(line_context_t) :: context

        finish = start
        status = 1
        fault = 0
        context = line_context_t(field=field, fault=fault)
        if (abs(turns) <= tiny(1.0_dp) .or. opt%max_step <= 0 .or. opt%rtol <= 0 &
            .or. opt%atol <= 0 .or. opt%fixed_steps < 0) return
        if (opt%fixed_steps > 0) then
            count = max(1, nint(abs(turns)*opt%fixed_steps))
            h = 2*pi*turns/count
            nfev = 0
            do j = 1, count
                phi = phi0 + h*(j - 1)
                call cash_karp_step(line_context_rhs, phi, finish, h, .false., k1, k2, &
                                    k3, k4, k5, k6, tmp, next, err, nfev, ctx=context)
                if (fault /= 0) exit
                finish = next
            end do
        else
            problem%rhs => line_context_rhs
            problem%t0 = phi0
            problem%t1 = phi0 + 2*pi*turns
            allocate (problem%y0, source=start)
            problem%rtol = opt%rtol
            problem%atol = opt%atol
            problem%hmax = opt%max_step
            problem%max_steps = opt%max_steps
            call ode_integrate(problem, work, sol, stat, ctx=context)
            if (stat%code /= 0) fault = 2
            if (fault == 0) finish = sol%y(:, size(sol%t))
        end if
        status = 0
        if (fault /= 0 .or. .not. all(ieee_is_finite(finish))) status = 2
    end subroutine field_line_trace

    subroutine line_context_rhs(t, y, dy, ctx)
        real(dp), intent(in) :: t, y(:)
        real(dp), intent(out) :: dy(:)
        class(*), intent(in), optional :: ctx
        real(dp) :: b(3)
        integer :: st
        dy = 0
        select type (ctx)
        type is (line_context_t)
            if (ctx%fault /= 0) return
            call ctx%field%sample([y(1), t, y(2)], b, st)
            if (st /= 0 .or. y(1) <= 0 .or. .not. all(ieee_is_finite(b)) &
                .or. abs(b(2)) <= tiny(1.0_dp)) then
                ctx%fault = 1
                return
            end if
            dy = y(1)*b([1, 3])/b(2)
        end select
    end subroutine line_context_rhs

    subroutine reference_build(field, origin, inside, phi0, turns, map_turns, opt, &
                               ref, status)
        !! inside: a point of the island on the section of phi0.
        class(line_field_t), intent(in) :: field
        real(dp), intent(in) :: origin(2), inside(2), phi0, turns, map_turns
        type(trace_options_t), intent(in) :: opt
        type(reference_t), intent(out) :: ref
        integer, intent(out) :: status
        real(dp) :: angle, span
        integer :: k, maps

        status = 1
        if (map_turns <= 0 .or. turns <= 0) return
        maps = max(1, nint(turns/map_turns))
        ref%per_map = ceiling(samples*map_turns)
        ref%turns = map_turns/ref%per_map
        ref%phi0 = phi0
        allocate (ref%axis(2, 0:maps*ref%per_map))
        ref%axis(:, 0) = origin
        do k = 1, ubound(ref%axis, 2)
            call field_line_trace(field, ref%axis(:, k - 1), &
                                  phi0 + 2*pi*(k - 1)*ref%turns, ref%turns, opt, &
                                  ref%axis(:, k), status)
            if (status /= 0) return
        end do
        call poloidal_turns(field, inside, ref, opt, .false., angle, span, status)
        ref%winding = nint(angle/(2*pi*maps))
    end subroutine reference_build

    subroutine poloidal_turns(field, start, ref, opt, stop_early, angle, span, status)
        !! angle: poloidal angle passed about the axis. span: its range over the returns
        !! to the section after the turns of the island are taken off. stop_early ends
        !! the trace once span exceeds a full turn.
        class(line_field_t), intent(in) :: field
        real(dp), intent(in) :: start(2)
        type(reference_t), intent(in) :: ref
        type(trace_options_t), intent(in) :: opt
        logical, intent(in) :: stop_early
        real(dp), intent(out) :: angle, span
        integer, intent(out) :: status
        real(dp) :: x(2), next(2), d(2), old(2), lo, hi, slip
        integer :: k

        angle = 0
        span = 0
        status = 1
        x = start
        old = x - ref%axis(:, 0)
        if (norm2(old) <= tiny(1.0_dp)) return
        lo = 0
        hi = 0
        do k = 1, ubound(ref%axis, 2)
            call field_line_trace(field, x, ref%phi0 + 2*pi*(k - 1)*ref%turns, &
                                  ref%turns, opt, next, status)
            if (status /= 0) return
            x = next
            d = x - ref%axis(:, k)
            angle = angle + atan2(old(1)*d(2) - old(2)*d(1), dot_product(old, d))
            old = d
            if (mod(k, ref%per_map) /= 0) cycle
            slip = angle - 2*pi*ref%winding*(k/ref%per_map)
            lo = min(lo, slip)
            hi = max(hi, slip)
            span = hi - lo
            if (stop_early .and. span > 2*pi) return
        end do
    end subroutine poloidal_turns

    subroutine map_stability(field, root, phi0, turns, opt, jac, closure, status)
        !! Central-difference Jacobian of the return map and its closure
        !! |P(root) - root| [m].
        class(line_field_t), intent(in) :: field
        real(dp), intent(in) :: root(2), phi0, turns
        type(trace_options_t), intent(in) :: opt
        real(dp), intent(out) :: jac(2, 2), closure
        integer, intent(out) :: status
        real(dp) :: finish(2), plus(2), minus(2), x(2)
        integer :: j, statuses(2)

        jac = 0
        closure = huge(1.0_dp)
        status = 1
        if (opt%map_delta <= 0) return
        call field_line_trace(field, root, phi0, turns, opt, finish, status)
        if (status /= 0) return
        closure = norm2(finish - root)
        statuses = 0
        !$omp parallel do default(shared) private(j, x, plus, minus) schedule(static)
        do j = 1, 2
            x = root
            x(j) = x(j) + opt%map_delta
            call field_line_trace(field, x, phi0, turns, opt, plus, statuses(j))
            if (statuses(j) /= 0) cycle
            x(j) = root(j) - opt%map_delta
            call field_line_trace(field, x, phi0, turns, opt, minus, statuses(j))
            if (statuses(j) /= 0) cycle
            jac(:, j) = (plus - minus)/(2*opt%map_delta)
        end do
        !$omp end parallel do
        status = maxval(statuses)
    end subroutine map_stability

    subroutine periodic_point(field, seed, phi0, turns, centre, m, n, opt, report, &
                              bracket)
        !! Newton (Powell hybrid) for P(x) = x from seed, solved twice: with
        !! opt and with tightened tolerances, half the step and half the
        !! difference step. The differences give the reported errors. If Newton
        !! fails, it starts again from the symmetry point within bracket.
        class(line_field_t), intent(in), target :: field
        real(dp), intent(in) :: seed(2), phi0, centre(2)
        integer, intent(in) :: turns, m, n
        type(trace_options_t), intent(in) :: opt
        type(island_point_t), intent(out) :: report
        real(dp), intent(in), optional :: bracket(2)
        type(trace_options_t) :: tight
        type(fortnum_status_t) :: stat
        real(dp) :: roots(2, 2), jac(2, 2), res(2), closure, residues(2), phases(2)
        integer :: lev, st
        integer, target, volatile :: fault
        type(map_context_t) :: context

        report = island_point_t()
        tight = opt
        if (turns < 1 .or. opt%map_delta <= 0 .or. opt%root_tol <= 0) return
        roots(:, 1) = seed
        roots(:, 2) = seed
        do lev = 1, 2
            if (lev == 2) then
                tight%rtol = opt%rtol/8
                tight%atol = opt%atol/8
                tight%max_step = opt%max_step/2
                tight%map_delta = opt%map_delta/2
                tight%fixed_steps = 2*opt%fixed_steps
                roots(:, 2) = roots(:, 1)
            end if
            fault = 0
            context = map_context_t(field=field, phi0=phi0, turns=turns, &
                                    options=tight, fault=fault)
            call newton()
            if (unsolved() .and. present(bracket)) then
                call symmetry_point(field, bracket, phi0, real(turns, dp), tight, &
                                    roots(:, lev), st)
                if (st /= 0) then
                    report%status = st
                    return
                end if
                fault = 0
                call newton()
            end if
            if (unsolved()) then
                report%status = 3
                return
            end if
            roots(:, lev) = report%x
            call map_stability(field, report%x, phi0, real(turns, dp), tight, jac, &
                               closure, st)
            if (st /= 0) then
                report%status = st
                return
            end if
            report%closure = closure
            residues(lev) = (2 - jac(1, 1) - jac(2, 2))/4
            report%determinant = jac(1, 1)*jac(2, 2) - jac(1, 2)*jac(2, 1)
            phases(lev) = m*atan2(report%x(2) - centre(2), report%x(1) - centre(1)) &
                          - n*phi0
        end do
        report%residue = residues(2)
        report%phase = atan2(sin(phases(2)), cos(phases(2)))
        report%position_error = norm2(roots(:, 2) - roots(:, 1)) + opt%root_tol
        report%residue_error = abs(residues(2) - residues(1))
        report%phase_error = abs(atan2(sin(phases(2) - phases(1)), &
                                       cos(phases(2) - phases(1))))
        if (norm2(report%x - centre) > report%position_error) then
            report%phase_error = report%phase_error + abs(m)*report%position_error &
                                 /(norm2(report%x - centre) - report%position_error)
        else
            report%phase_error = huge(1.0_dp)
        end if
        report%status = 0
        if (report%closure > opt%root_tol) report%status = 3
    contains
        subroutine newton()
            call multiroot_hybrid(map_residual, 2, roots(:, lev), report%x, stat, &
                                  xtol=tight%root_tol/10, ftol=tight%root_tol, &
                                  max_iter=30, ctx=context)
            call map_residual(report%x, res, jac, context)
        end subroutine newton

        logical function unsolved()
            unsolved = fault /= 0 .or. norm2(res) > tight%root_tol
        end function unsolved
    end subroutine periodic_point

    subroutine symmetry_point(field, bracket, phi0, turns, opt, root, status)
        !! Bisection for Z = 0 after half the turns, from Z = 0 on phi0 and R in
        !! bracket. In a field that is reversible there the point is periodic.
        class(line_field_t), intent(in) :: field
        real(dp), intent(in) :: bracket(2), phi0, turns
        type(trace_options_t), intent(in) :: opt
        real(dp), intent(out) :: root(2)
        integer, intent(out) :: status
        real(dp) :: a, b, fa, fb, finish(2)

        a = bracket(1)
        b = bracket(2)
        root = [a, 0.0_dp]
        call field_line_trace(field, root, phi0, turns/2, opt, finish, status)
        if (status /= 0) return
        fa = finish(2)
        call field_line_trace(field, [b, 0.0_dp], phi0, turns/2, opt, finish, status)
        if (status /= 0) return
        fb = finish(2)
        status = 3
        if (fa*fb > 0) return
        do while (abs(b - a) >= opt%root_tol)
            root(1) = (a + b)/2
            if (root(1) <= min(a, b) .or. root(1) >= max(a, b)) exit
            call field_line_trace(field, root, phi0, turns/2, opt, finish, status)
            if (status /= 0) return
            if (fa*finish(2) <= 0) then
                b = root(1)
            else
                a = root(1)
                fa = finish(2)
            end if
        end do
        root(1) = (a + b)/2
        status = 0
    end subroutine symmetry_point

    subroutine map_residual(x, f, jacobian, ctx)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f(:), jacobian(:, :)
        class(*), intent(in), optional :: ctx
        real(dp) :: finish(2), defect
        integer :: j, ierr, st
        f = 0
        jacobian = 0
        select type (ctx)
        type is (map_context_t)
            call field_line_trace(ctx%field, x, ctx%phi0, real(ctx%turns, dp), &
                                  ctx%options, finish, ierr)
            f = finish - x
            call map_stability(ctx%field, x, ctx%phi0, real(ctx%turns, dp), &
                               ctx%options, jacobian, defect, st)
            if (ierr /= 0 .or. st /= 0) ctx%fault = 1
            do j = 1, 2
                jacobian(j, j) = jacobian(j, j) - 1
            end do
        end select
    end subroutine map_residual

    subroutine libration_edge(field, outside, inside, origin, direction, phi0, &
                              turns, map_turns, opt, edge, status, scans)
        !! Bisect between a circulating point at distance `outside` and a
        !! librating one at `inside` along origin + s direction (unit vector).
        !! origin lies on the axis, a line returns to its lobe after map_turns.
        class(line_field_t), intent(in) :: field
        real(dp), intent(in) :: outside, inside, origin(2), direction(2)
        real(dp), intent(in) :: phi0, turns, map_turns
        type(trace_options_t), intent(in) :: opt
        real(dp), intent(out) :: edge
        integer, intent(out) :: status
        integer, intent(in), optional :: scans
        type(reference_t) :: ref
        real(dp) :: a, b
        integer :: j, count

        a = outside
        b = inside
        count = 12
        if (present(scans)) count = scans
        edge = a
        status = 1
        if (abs(norm2(direction) - 1) > 1.0e-12_dp .or. count < 1) return
        call reference_build(field, origin, origin + b*direction, phi0, turns, &
                             map_turns, opt, ref, status)
        if (status /= 0) return
        if (.not. circulates(a)) then
            if (status == 0) status = 3
            return
        end if
        if (circulates(b)) status = 3
        if (status /= 0) return
        do j = 1, count
            edge = (a + b)/2
            if (circulates(edge)) then
                a = edge
            else
                b = edge
            end if
            if (status /= 0) return
        end do
        edge = (a + b)/2
    contains
        logical function circulates(s)
            real(dp), intent(in) :: s
            real(dp) :: angle, span
            call poloidal_turns(field, origin + s*direction, ref, opt, .true., angle, &
                                span, status)
            circulates = span > 2*pi
        end function circulates
    end subroutine libration_edge

    subroutine island_width(field, outside, inside, origin, direction, phi0, &
                            turns, map_turns, opt, report, scans)
        !! Both edges at three levels: opt, tightened tolerances, and
        !! tightened tolerances with twice the duration. The width is that of
        !! the tightened level; the others give trace and duration errors.
        class(line_field_t), intent(in) :: field
        real(dp), intent(in) :: outside(2), inside, origin(2), direction(2)
        real(dp), intent(in) :: phi0, turns, map_turns
        type(trace_options_t), intent(in) :: opt
        type(island_width_t), intent(out) :: report
        integer, intent(in), optional :: scans
        type(trace_options_t) :: tights(3)
        real(dp) :: edges(2, 3), widths(3)
        integer :: lev, i, j, statuses(2, 3), count

        report = island_width_t()
        count = 12
        if (present(scans)) count = scans
        if (count < 1 .or. count > 24) return
        tights(1) = opt
        tights(2) = opt
        tights(2)%rtol = opt%rtol/8
        tights(2)%atol = opt%atol/8
        tights(2)%max_step = opt%max_step/2
        tights(2)%fixed_steps = 2*opt%fixed_steps
        tights(3) = tights(2)
        statuses = 0
        ! Six independent edge scans, longest first.
        !$omp parallel do default(shared) private(i, lev, j) schedule(dynamic, 1)
        do i = 1, 6
            lev = 3 - (i - 1)/2
            j = 1 + mod(i - 1, 2)
            call libration_edge(field, outside(j), inside, origin, direction, phi0, &
                                turns*merge(2, 1, lev == 3), map_turns, tights(lev), &
                                edges(j, lev), statuses(j, lev), scans=count)
        end do
        !$omp end parallel do
        do lev = 1, 3
            if (any(statuses(:, lev) /= 0)) then
                report%status = maxval(statuses(:, lev))
                return
            end if
            widths(lev) = abs(edges(2, lev) - edges(1, lev))
        end do
        report%edge = edges(:, 2)
        report%metres = widths(2)
        report%trace_error = abs(widths(2) - widths(1))
        report%duration_error = abs(widths(3) - widths(2))
        report%scan_error = sum(abs(outside - inside))/2**count
        report%status = 0
    end subroutine island_width

    subroutine poincare_section(field, starts, phi0, turns, crossings, points, &
                                statuses, opt)
        !! points(:, k, j): (R, Z) of start j after k maps of `turns` turns.
        !! A failed line keeps its last valid point and a nonzero status.
        class(line_field_t), intent(in) :: field
        real(dp), intent(in) :: starts(:, :), phi0, turns
        integer, intent(in) :: crossings
        real(dp), intent(out) :: points(:, :, :)
        integer, intent(out) :: statuses(:)
        type(trace_options_t), intent(in) :: opt
        real(dp) :: x(2), next(2)
        integer :: j, k

        statuses = 1
        points = 0
        if (size(points, 1) /= 2 .or. size(points, 2) /= crossings &
            .or. size(points, 3) /= size(starts, 2)) return
        !$omp parallel do default(shared) private(j, k, x, next) schedule(dynamic, 1)
        do j = 1, size(starts, 2)
            x = starts(:, j)
            statuses(j) = 0
            do k = 1, crossings
                call field_line_trace(field, x, phi0 + 2*pi*(k - 1)*turns, &
                                      turns, opt, next, statuses(j))
                if (statuses(j) /= 0) exit
                x = next
                points(:, k, j) = x
            end do
            if (statuses(j) /= 0) points(:, k:, j) = spread(x, 2, crossings - k + 1)
        end do
        !$omp end parallel do
    end subroutine poincare_section
end module neo_island_measure
