!> Opens the equilibrium of the argument and prints its radial current.
program test_radial_current
    use equilibrium_base, only: equilibrium_t
    use equilibrium_files, only: open_equilibrium, radial_current
    implicit none
    character(len=512) :: file
    class(equilibrium_t), allocatable :: eq
    integer(8) :: start, finish, rate

    call get_command_argument(1, file)
    call open_equilibrium(trim(file), eq)
    call system_clock(start, rate)
    call open_equilibrium(trim(file), eq)
    call system_clock(finish)
    print '(a,es14.6,a,f8.4,a)', 'radial current', radial_current, '  time', &
        real(finish - start)/rate, ' s'
end program test_radial_current
