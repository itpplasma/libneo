module neo_random
    !> random_number and random_seed with the same numbers from every compiler:
    !> the intrinsics of gfortran, elsewhere its generator xoshiro256** with one
    !> stream per thread. The additive lagged Fibonacci generator of nvfortran
    !> (x_n = x_{n-5} + x_{n-17}, one stream shared by all threads) correlates
    !> successive draws and biases Monte Carlo collisions.
#ifdef __GFORTRAN__
    implicit none
    private

    intrinsic :: random_number, random_seed
    public :: random_number, random_seed
#else
    use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
    implicit none
    private

    public :: random_number, random_seed

    ! libgfortran XORs the seed with these words, so that a zero seed is valid.
    integer(int64), parameter :: seed_key(4) = [ &
        int(z'bd0c5b6e50c2df49', int64), int(z'd46061cd46e1df38', int64), &
        int(z'bb4f4d4ed6103544', int64), int(z'114a583d0756ad39', int64)]
    ! Advances the state by 2**128 draws (Blackman and Vigna, xoshiro256**).
    integer(int64), parameter :: jump_polynomial(4) = [ &
        int(z'180ec6d33cfd0aba', int64), int(z'd5a61266f0c9392c', int64), &
        int(z'a9582618e03fc9aa', int64), int(z'39abdc4529b1661c', int64)]

    integer(int64), save :: master_state(4) = 0_int64
    integer, save :: streams_started = 0
    logical, save :: master_ready = .false.

    integer(int64), save :: state(4) = 0_int64
    logical, save :: state_ready = .false.
    !$omp threadprivate(state, state_ready)

    interface random_number
        module procedure random_real32, random_real64
    end interface random_number

contains

    impure elemental subroutine random_real32(harvest)
        real(real32), intent(out) :: harvest

        integer(int64) :: bits

        call next_bits(bits)
        harvest = real(shiftr(bits, 40), real32)*2.0_real32**(-24)
    end subroutine random_real32

    impure elemental subroutine random_real64(harvest)
        real(real64), intent(out) :: harvest

        integer(int64) :: bits

        call next_bits(bits)
        harvest = real(shiftr(bits, 11), real64)*2.0_real64**(-53)
    end subroutine random_real64

    subroutine random_seed(size, put, get)
        integer, intent(out), optional :: size
        integer, intent(in), optional :: put(:)
        integer, intent(out), optional :: get(:)

        if (present(size)) then
            size = 8
        else if (present(put)) then
            if (ubound(put, 1) < 8) error stop "random_seed: put needs 8 words"
            !$omp critical (neo_random_master)
            master_state = ieor(words_to_state(put(1:8)), seed_key)
            master_ready = .true.
            ! In the same critical section, or a thread gets the seed of another.
            state = master_state
            streams_started = 1
            !$omp end critical (neo_random_master)
            state_ready = .true.
        else if (present(get)) then
            if (ubound(get, 1) < 8) error stop "random_seed: get needs 8 words"
            if (.not. state_ready) call start_stream
            get(1:8) = state_to_words(ieor(state, seed_key))
        else
            !$omp critical (neo_random_master)
            master_ready = .false.
            !$omp end critical (neo_random_master)
            call start_stream
        end if
    end subroutine random_seed

    subroutine next_bits(bits)
        integer(int64), intent(out) :: bits

        if (.not. state_ready) call start_stream
        bits = ishftc(state(2)*5_int64, 7)*9_int64
        call advance(state)
    end subroutine next_bits

    pure subroutine advance(s)
        integer(int64), intent(inout) :: s(4)

        integer(int64) :: t

        t = shiftl(s(2), 17)
        s(3) = ieor(s(3), s(1))
        s(4) = ieor(s(4), s(2))
        s(2) = ieor(s(2), s(3))
        s(1) = ieor(s(1), s(4))
        s(3) = ieor(s(3), t)
        s(4) = ishftc(s(4), 45)
    end subroutine advance

    subroutine start_stream
        integer :: jumps, i

        !$omp critical (neo_random_master)
        if (.not. master_ready) then
            call entropy_state(master_state)
            master_ready = .true.
            streams_started = 0
        end if
        state = master_state
        jumps = streams_started
        streams_started = streams_started + 1
        !$omp end critical (neo_random_master)
        do i = 1, jumps
            call jump(state)
        end do
        state_ready = .true.
    end subroutine start_stream

    pure subroutine jump(s)
        integer(int64), intent(inout) :: s(4)

        integer(int64) :: jumped(4)
        integer :: i, bit

        jumped = 0_int64
        do i = 1, 4
            do bit = 0, 63
                if (btest(jump_polynomial(i), bit)) jumped = ieor(jumped, s)
                call advance(s)
            end do
        end do
        s = jumped
    end subroutine jump

    subroutine entropy_state(s)
        integer(int64), intent(out) :: s(4)

        integer(int64) :: clock
        integer :: unit, ios

        open (newunit=unit, file="/dev/urandom", access="stream", &
              form="unformatted", action="read", status="old", iostat=ios)
        if (ios == 0) then
            read (unit, iostat=ios) s
            close (unit)
        end if
        if (ios /= 0) then
            call system_clock(clock)
            s = ieor(clock, seed_key)
        end if
    end subroutine entropy_state

    ! libgfortran stores the eight seed words in reverse order.
    pure function words_to_state(words) result(s)
        integer, intent(in) :: words(8)
        integer(int64) :: s(4)

        s = transfer(int(words(8:1:-1), int32), s)
    end function words_to_state

    pure function state_to_words(s) result(words)
        integer(int64), intent(in) :: s(4)
        integer :: words(8)

        integer(int32) :: reversed(8)

        reversed = transfer(s, reversed)
        words = reversed(8:1:-1)
    end function state_to_words
#endif

end module neo_random
