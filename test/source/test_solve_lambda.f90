!> Prints the radial current of a file before and after solve_lambda and the field error.
program test_solve_lambda
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use equilibrium_base, only: equilibrium_t
    use equilibrium_files, only: open_equilibrium, radial_current
    use equilibrium_lambda, only: register_consistent_equilibrium
    implicit none
    character(len=512) :: file
    class(equilibrium_t), allocatable :: eq
    integer(8) :: start, finish, rate
    real(dp) :: before, error

    call get_command_argument(1, file)
    call system_clock(start, rate)
    call register_consistent_equilibrium(trim(file), 'solved', error)
    call system_clock(finish)
    before = radial_current
    call open_equilibrium('solved', eq)
    print '(a,2es14.6,a,es14.6,a,f8.3,a)', 'current', before, radial_current, &
        '  field error', error, '  time', real(finish - start)/rate, ' s'
end program test_solve_lambda
