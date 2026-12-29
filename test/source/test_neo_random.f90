program test_neo_random
    !> Reference bits: the intrinsics of gfortran 16.2 (libgfortran, xoshiro256**).
    use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
    use neo_random, only: random_number, random_seed
    implicit none

    integer, parameter :: seed(8) = [8460, 16379, 24298, 32217, 40136, 48055, &
                                     55974, 63893]
    integer(int64), parameter :: thread_bits(3, 4) = reshape([ &
        int(z'3FE0C79ED759EAD2', int64), int(z'3FBD4ACB647C7318', int64), &
        int(z'3FE709B7ADE61A94', int64), &
        int(z'3FEB329DD5699FF5', int64), int(z'3FE63E78A2492233', int64), &
        int(z'3FE982781C3D9DBB', int64), &
        int(z'3FE3442097E448D0', int64), int(z'3FEC33946436BE79', int64), &
        int(z'3FEEE89DFC8263CA', int64), &
        int(z'3FDA4AC540893C80', int64), int(z'3FC9F56C11B0FB08', int64), &
        int(z'3FC52AC9FB0F1094', int64)], [3, 4])
    integer(int32), parameter :: single_bits(3) = [ &
        int(z'3E96C420', int32), int(z'3DF509D8', int32), int(z'3EE3F65C', int32)]
    integer, parameter :: seed_after_ten(8) = [1744928183, -529472942, 435527663, &
                                               -920487247, -317887196, 1083718103, &
                                               1853738651, -1857422618]

    call test_reference_draws
    call test_streams_of_threads
    call test_seeds_of_threads
    call test_seed_from_entropy

contains

    subroutine test_reference_draws
        integer :: n, words(8)
        real(real64) :: x(3), y(2, 2)
        real(real32) :: z(3)

        call random_seed(size=n)
        if (n /= 8) error stop "seed size"
        call random_seed(put=seed)
        call random_seed(get=words)
        if (any(words /= seed)) error stop "seed is not returned"
        call random_number(x)
        if (any(transfer(x, 0_int64, 3) /= thread_bits(:, 1))) &
            error stop "double precision draws"
        call random_number(z)
        if (any(transfer(z, 0_int32, 3) /= single_bits)) &
            error stop "single precision draws"
        call random_number(y)
        call random_seed(get=words)
        if (any(words /= seed_after_ten)) error stop "state after ten draws"
    end subroutine test_reference_draws

    ! The k-th thread to draw after seeding starts 2**128*(k-1) draws ahead.
    subroutine test_streams_of_threads
        !$ use omp_lib, only: omp_get_num_threads
        real(real64) :: x(3, 4)
        integer :: i, n_threads

        n_threads = 1
        call random_seed(put=seed)
        !$omp parallel do ordered num_threads(4) schedule(static, 1)
        do i = 1, 4
            !$omp ordered
            !$ if (i == 1) n_threads = omp_get_num_threads()
            call random_number(x(:, i))
            !$omp end ordered
        end do
        !$omp end parallel do
        if (n_threads /= 4) return
        do i = 1, 4
            if (any(transfer(x(:, i), 0_int64, 3) /= thread_bits(:, i))) &
                error stop "stream of a thread"
        end do
    end subroutine test_streams_of_threads

    ! Threads that seed at the same time each get the seed that they gave.
    subroutine test_seeds_of_threads
        integer :: i, words(8), n_wrong

        n_wrong = 0
        !$omp parallel do num_threads(4) schedule(static, 1) private(words) &
        !$omp reduction(+:n_wrong)
        do i = 1, 100000
            call random_seed(put=seed + i)
            call random_seed(get=words)
            if (any(words /= seed + i)) n_wrong = n_wrong + 1
        end do
        !$omp end parallel do
        if (n_wrong > 0) error stop "a thread has the seed of another"
    end subroutine test_seeds_of_threads

    subroutine test_seed_from_entropy
        real(real64) :: first(2)

        call random_seed()
        call random_number(first(1))
        call random_seed()
        call random_number(first(2))
        if (first(1) == first(2)) error stop "random_seed() repeats a stream"
    end subroutine test_seed_from_entropy

end program test_neo_random
