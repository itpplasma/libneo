!> Prints the radial current of a file before and after solve_lambda and the field error,
!> then the radial current, the nodes of the splines and |B| next to the axis of what
!> open_equilibrium gives. The current is that of the radial splines, on seven times as many
!> surfaces.
program test_solve_lambda
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: equilibrium_t, vmec_state_t, sampled_state
    use equilibrium_consistency, only: radial_current_drift
    use equilibrium_files, only: open_equilibrium, radial_current, remove_radial_current, &
                                 lambda_solved
    use equilibrium_lambda, only: solve_lambda
    use new_vmec_stuff_mod, only: netcdffile, n_theta, n_phi
    use spline_vmec_sub, only: spline_vmec_data
    use vmec_axis_bmod, only: axis_bmod_t, axis_bmod_init, axis_bmod_blend
    implicit none
    character(len=512) :: file
    class(equilibrium_t), allocatable :: eq
    type(vmec_state_t) :: st, given
    type(axis_bmod_t) :: b
    real(dp) :: before, error, field(1), axis(2)
    integer :: crossing, k

    call get_command_argument(1, file)
    remove_radial_current = .false.
    call open_equilibrium(trim(file), eq)
    before = radial_current
    call eq%state(given)
    st = given
    call solve_lambda(st, error, crossing)
    print '(a,2es14.6,a,es14.6,a,i5)', 'current', before, radial_current_drift(st), &
        '  field error', error, '  crossing', crossing
    netcdffile = file
    do k = 1, 2
        remove_radial_current = k == 2
        call open_equilibrium(trim(file), eq)
        eq%ns_state = 7*(given%ns - 1) + 1
        call sampled_state(eq, st)
        call axis_bmod_init(b, trim(file))
        call spline_vmec_data()
        field = 0.0_dp
        ! Below half the first surface of the blend its weight on the axis field is 1.
        call axis_bmod_blend(b, 2.5_dp*b%hs, [0.3_dp], [0.1_dp], field)
        axis(k) = field(1)
        print '(a,l2,a,l2,a,es14.6,a,i7)', 'open: remove', remove_radial_current, &
            '  solved', lambda_solved, '  current', radial_current_drift(st), &
            '  nodes', n_theta*n_phi
    end do
    print '(a,2es22.14)', 'axis', axis
end program test_solve_lambda
