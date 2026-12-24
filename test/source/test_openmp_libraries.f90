program test_openmp_libraries
    !> The interpolate and vmec_support libraries are compiled with OpenMP: module
    !> data declared threadprivate is private, and the parallel spline construction
    !> gives the same bits for every number of threads.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use omp_lib, only: omp_get_thread_num, omp_set_num_threads
    use chamb_mod, only: rnegflag
    use batch_interpolate, only: BatchSplineData3D, construct_batch_splines_3d
    implicit none

    integer, parameter :: n(3) = [12, 15, 17], nq = 2
    type(BatchSplineData3D) :: serial, threaded
    real(dp) :: y(n(1), n(2), n(3), nq), t(3)
    integer :: i, j, k, seen

    seen = 0
    !$omp parallel num_threads(4) reduction(+:seen)
    rnegflag = .false.
    !$omp barrier
    if (omp_get_thread_num() == 0) rnegflag = .true.
    !$omp barrier
    if (rnegflag) seen = seen + 1
    !$omp end parallel
    if (seen /= 1) error stop 'rnegflag of one thread is visible in the others'

    do k = 1, n(3)
        do j = 1, n(2)
            do i = 1, n(1)
                t = 8.0_dp*atan(1.0_dp)*real([0, j - 1, k - 1], dp)/real(n - 1, dp)
                y(i, j, k, 1) = exp(0.1_dp*i)*cos(t(2)) + sin(t(2) - 2.0_dp*t(3))
                y(i, j, k, 2) = 0.3_dp*i**2 + cos(t(3))*sin(3.0_dp*t(2))
            end do
        end do
    end do
    call build(1, serial)
    call build(4, threaded)
    if (any(serial%coeff /= threaded%coeff)) &
        error stop 'spline coefficients depend on the number of threads'

    print *, 'OpenMP in the libraries: all checks passed'

contains

    subroutine build(threads, spl)
        integer, intent(in) :: threads
        type(BatchSplineData3D), intent(inout) :: spl

        call omp_set_num_threads(threads)
        call construct_batch_splines_3d([0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp, 1.0_dp], &
                                        y, [5, 5, 3], [.false., .true., .true.], spl)
    end subroutine build

end program test_openmp_libraries
