!> |B| in Boozer angles from a DESC file through get_boozer_coordinates and
!> through an exported and reloaded chartmap, against DESC's own transform.
program test_equilibrium_boozer
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_sub, only: get_boozer_coordinates, splint_boozer_coord
    use libneo_coordinates, only: detect_refcoords_file_type, refcoords_file_unknown, &
                                  refcoords_file_chartmap, refcoords_file_vmec_wout
    use boozer_chartmap, only: export_boozer_chartmap, load_boozer_from_chartmap

    implicit none

    real(dp), parameter :: GAUSS_PER_T = 1.0e4_dp
    !> The quintic radial splines on 201 surfaces and DESC's 16 x 16 Boozer modes
    !> leave 1.3e-8.
    real(dp), parameter :: TOL = 1.0e-7_dp
    character(len=512) :: dir
    logical :: failed

    call get_command_argument(1, dir)
    failed = .false.
    call get_boozer_coordinates(trim(dir)//'/desc_boozer.h5', 5, 5, 5)
    call compare('direct')
    call export_boozer_chartmap('desc_boozer_chartmap.nc')
    call load_boozer_from_chartmap('desc_boozer_chartmap.nc')
    call compare('chartmap')
    call detect(trim(dir)//'/desc_boozer.h5', refcoords_file_vmec_wout)
    call detect(trim(dir)//'/gvec_state.dat', refcoords_file_vmec_wout)
    call detect('desc_boozer_chartmap.nc', refcoords_file_chartmap)
    call detect(trim(dir)//'/gvec_state.txt', refcoords_file_unknown)
    if (failed) error stop 'test_equilibrium_boozer FAILED'
    print *, 'test_equilibrium_boozer: all checks passed'

contains

    !> Consumers choose their reader by this type.
    subroutine detect(file, expected)
        character(len=*), intent(in) :: file
        integer, intent(in) :: expected
        character(len=2048) :: message
        integer :: found, ierr

        call detect_refcoords_file_type(file, found, ierr, message)
        if (found == expected) return
        print *, 'FAIL: type of ', file, ': ', found, trim(message)
        failed = .true.
    end subroutine detect

    subroutine compare(label)
        character(len=*), intent(in) :: label
        real(dp) :: s, theta, phi, ref, err(4)
        real(dp) :: A_theta, A_phi, dA_theta_dr, dA_phi_dr, d2A_phi_dr2, d3A_phi_dr3
        real(dp) :: B_vt, dB_vt, d2B_vt, B_vp, dB_vp, d2B_vp, Bmod, B_r
        real(dp) :: dBmod(3), dB_r(3), d2Bmod(6), d2B_r(6)
        integer :: unit, ios, n

        err = 0.0_dp
        n = 0
        open (newunit=unit, file=trim(dir)//'/desc_boozer.txt', status='old', action='read')
        read (unit, *)
        do
            read (unit, *, iostat=ios) s, theta, phi, ref
            if (ios /= 0) exit
            call splint_boozer_coord(s, theta, phi, 0, A_theta, A_phi, dA_theta_dr, &
                dA_phi_dr, d2A_phi_dr2, d3A_phi_dr3, B_vt, dB_vt, d2B_vt, B_vp, dB_vp, &
                d2B_vp, Bmod, dBmod, d2Bmod, B_r, dB_r, d2B_r)
            err(n/12 + 1) = max(err(n/12 + 1), abs(Bmod/GAUSS_PER_T/ref - 1.0_dp))
            n = n + 1
        end do
        close (unit)
        print '(a10,a,4es10.2)', label, ' relative |B| error per surface', err
        if (n /= 48 .or. any(err > TOL)) failed = .true.
    end subroutine compare

end program test_equilibrium_boozer
