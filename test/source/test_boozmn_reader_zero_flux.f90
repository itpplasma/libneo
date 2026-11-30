!> A boozmn without toroidal flux (phi_b = 0, as written by booz_xform's
!> Python read_wout without flux=True) must stop the loader with a message
!> instead of building splines with zero flux. The test passes on that message.
program test_boozmn_reader_zero_flux
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozmn_file, only: boozmn_data_t, write_boozmn
    use boozmn_reader, only: load_boozer_from_boozmn

    implicit none

    character(len=*), parameter :: path = 'boozmn_reader_zero_flux.nc'
    integer, parameter :: ns_full = 5, nsurf = 3, nmode = 2
    type(boozmn_data_t) :: b

    b%ns = ns_full
    b%nfp = 1
    b%nmodes = nmode
    b%nsurf = nsurf
    b%asym = .false.
    allocate (b%jlist(nsurf), b%ixm(nmode), b%ixn(nmode))
    allocate (b%iota(ns_full), b%buco(ns_full), b%bvco(ns_full), b%phi(ns_full))
    allocate (b%bmnc(nmode, nsurf), b%zmns(nmode, nsurf), b%pmns(nmode, nsurf))
    allocate (b%rmnc(nmode, nsurf), source=0.0_dp)
    b%jlist = [2, 3, 4]
    b%ixm = [0, 1]
    b%ixn = [0, 0]
    b%iota = 0.5_dp
    b%buco = 0.0_dp
    b%bvco = 0.2_dp
    b%phi = 0.0_dp
    b%bmnc(1, :) = 2.0_dp
    b%bmnc(2, :) = 0.1_dp
    b%rmnc(1, :) = 2.0_dp
    b%zmns = 0.0_dp
    b%pmns = 0.0_dp
    call write_boozmn(path, b)

    call load_boozer_from_boozmn(path)
    print *, 'loader accepted a boozmn with zero toroidal flux'
end program test_boozmn_reader_zero_flux
