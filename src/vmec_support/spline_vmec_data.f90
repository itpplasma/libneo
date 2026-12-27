module spline_vmec_sub
   use iso_fortran_env, only: dp => real64
   use spl_three_to_five_sub

   implicit none

   !> rho**|m| is divided out up to this power in the smooth axis healing.
   integer, parameter, private :: m_smooth_max = 50
   !> Largest number of spline coefficients in one direction.
   integer, parameter, private :: N_MAX = 6

contains

   subroutine spline_vmec_data
      use vmec_alloc_sub, only: new_allocate_vmec_stuff, new_deallocate_vmec_stuff
      call new_allocate_vmec_stuff
      call initialize_vmec_data_and_arrays
      call setup_poloidal_flux_splines
      call setup_angular_grid_and_fourier_synthesis
      call new_deallocate_vmec_stuff

      call spline_over_phi
      call spline_over_theta
      call spline_over_s
   end subroutine spline_vmec_data

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine initialize_vmec_data_and_arrays
      use new_vmec_stuff_mod, only: ns_A, ns_s, ns_tp, rmnc, zmns, almns, rmns, zmnc, almnc, &
                                    aiota, phi, sps, axm, axn, s, nsurfm, nstrm, kpar
      use vmecin_sub, only: vmecin
      use vector_potentail_mod, only: ns, hs, torflux

      print *, 'Splining VMEC data: ns_A = ', ns_A, '  ns_s = ', ns_s, '  ns_tp = ', ns_tp

      call vmecin(rmnc, zmns, almns, rmns, zmnc, almnc, aiota, phi, sps, axm, axn, s, &
                  nsurfm, nstrm, kpar, torflux)

      ns = kpar + 1
      hs = s(2) - s(1)
   end subroutine initialize_vmec_data_and_arrays

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine setup_poloidal_flux_splines
      use new_vmec_stuff_mod, only: ns_A, aiota
      use vector_potentail_mod, only: ns, hs, torflux, sA_phi
      use spl_three_to_five_sub, only: spl_reg

      integer :: i, is, k
      real(dp), dimension(:, :), allocatable :: splcoe

      allocate (splcoe(0:ns_A, ns))

      splcoe(0, :) = aiota

      call spl_reg(ns_A - 1, ns, hs, splcoe(0:ns_A - 1, :))

      do i = ns_A, 1, -1
         splcoe(i, :) = splcoe(i - 1, :)/dble(i)
      end do

      splcoe(0, 1) = 0.d0
      do is = 1, ns - 1
         splcoe(0, is + 1) = splcoe(ns_A, is)
         do k = ns_A - 1, 0, -1
            splcoe(0, is + 1) = splcoe(k, is) + hs*splcoe(0, is + 1)
         end do
      end do

      ! A_phi = -chi = -(poloidal flux/2pi) = -torflux * integral(iota ds), the
      ! toroidal covariant component A_zeta. The toroidal flux psi_tor sits on the
      ! poloidal component instead: A_theta = torflux*s (evaluate_vector_potential).
      if (allocated(sA_phi)) deallocate (sA_phi)
      allocate (sA_phi(ns_A + 1, ns))
      do k = 0, ns_A
         sA_phi(k + 1, :) = -torflux*splcoe(k, :)
      end do

      deallocate (splcoe)
   end subroutine setup_poloidal_flux_splines

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   !> Equidistant angle grid of the VMEC splines for the largest mode numbers
   !> m_max and n_max (n_max as in the wout xn, i.e. including the field periods).
   !> The phi grid spans one field period, so it resolves the per-period mode
   !> number n_max/nper as the theta grid resolves m_max (the legacy Boozer
   !> converter refines it nper times). Axisymmetric data (n_max = 0) are constant
   !> in phi; a short periodic grid keeps the angular splines and the Boozer grid
   !> well defined.
   pure subroutine vmec_angular_grid(m_max, n_max, multharm, nper, ns_tp, n_theta, &
                                     n_phi, h_theta, h_phi)
      integer, intent(in) :: m_max, n_max, multharm, nper, ns_tp
      integer, intent(out) :: n_theta, n_phi
      real(dp), intent(out) :: h_theta, h_phi
      real(dp) :: twopi

      n_theta = m_max*multharm + 1
      n_phi = (n_max/nper)*multharm + 1
      if (n_max == 0) n_phi = 2*ns_tp + 1
      twopi = 8.d0*atan2(1.d0, 1.d0)
      h_theta = twopi/dble(n_theta - 1)
      h_phi = twopi/dble((n_phi - 1)*nper)
   end subroutine vmec_angular_grid

   subroutine setup_angular_grid_and_fourier_synthesis
      use equilibrium_files, only: file_modes
      use new_vmec_stuff_mod, only: axm, axn, multharm, nper, nstrm, &
                                    n_theta, n_phi, h_theta, h_phi, sR, sZ, slam, ns_s, ns_tp
      use vector_potentail_mod, only: ns
      use vmec_alloc_sub, only: new_deallocate_vmec_stuff

      real(dp), dimension(:, :), allocatable :: almnc_rho, rmnc_rho, zmnc_rho
      real(dp), dimension(:, :), allocatable :: almns_rho, rmns_rho, zmns_rho

      integer :: i, m, n, is, i_theta, i_phi, m_max, n_max
      integer :: nsize_exp_imt, nsize_exp_inp, iexpt, iexpp
      real(dp) :: twopi, cosphase, sinphase
      complex(8) :: base_exp_imt, base_exp_inp, base_exp_inp_inv, expphase
      complex(8), dimension(:), allocatable :: exp_imt, exp_inp

      call perform_axis_healing(almnc_rho, rmnc_rho, zmnc_rho, almns_rho, rmns_rho, zmns_rho)

      ! Setup angular grid
      m_max = nint(maxval(axm))
      n_max = nint(maxval(axn))

      print *, 'VMEC ns = ', ns, ' m_max = ', m_max, ' n_max = ', n_max

      call vmec_angular_grid(file_modes(1), file_modes(2), multharm, nper, ns_tp, &
                             n_theta, n_phi, h_theta, h_phi)
      twopi = 8.d0*atan2(1.d0, 1.d0)

      ! Setup exponential arrays
      nsize_exp_imt = (n_theta - 1)*m_max
      nsize_exp_inp = (n_phi - 1)*n_max

      allocate (exp_imt(0:nsize_exp_imt), exp_inp(-nsize_exp_inp:nsize_exp_inp))

      base_exp_imt = exp(cmplx(0.d0, h_theta, kind=kind(0d0)))
      base_exp_inp = exp(cmplx(0.d0, h_phi, kind=kind(0d0)))
      base_exp_inp_inv = (1.d0, 0.d0)/base_exp_inp
      exp_imt(0) = (1.d0, 0.d0)
      exp_inp(0) = (1.d0, 0.d0)

      do i = 1, nsize_exp_imt
         exp_imt(i) = exp_imt(i - 1)*base_exp_imt
      end do

      do i = 1, nsize_exp_inp
         exp_inp(i) = exp_inp(i - 1)*base_exp_inp
         exp_inp(-i) = exp_inp(1 - i)*base_exp_inp_inv
      end do

      ! Allocate spline arrays
      if (allocated(sR)) deallocate (sR)
      allocate (sR(ns_tp + 1, ns_tp + 1, ns_s + 1, ns, n_theta, n_phi))
      if (allocated(sZ)) deallocate (sZ)
      allocate (sZ(ns_tp + 1, ns_tp + 1, ns_s + 1, ns, n_theta, n_phi))
      if (allocated(slam)) deallocate (slam)
      allocate (slam(ns_tp + 1, ns_tp + 1, ns_s + 1, ns, n_theta, n_phi))

      sR(1, 1, 1, :, :, :) = 0.d0
      sZ(1, 1, 1, :, :, :) = 0.d0
      slam(1, 1, 1, :, :, :) = 0.d0

      ! Fourier synthesis to real space
!$omp parallel private(m, n, i_theta, i_phi, i, is, iexpt, iexpp, expphase, cosphase, sinphase)
!$omp do
      do i_theta = 1, n_theta
         do i_phi = 1, n_phi
            do i = 1, nstrm
               m = nint(axm(i))
               n = nint(axn(i))
               iexpt = m*(i_theta - 1)
               iexpp = n*(i_phi - 1)
               expphase = exp_imt(iexpt)*exp_inp(-iexpp)
               cosphase = dble(expphase)
               sinphase = aimag(expphase)
               do is = 1, ns
                  sR(1, 1, 1, is, i_theta, i_phi) = sR(1, 1, 1, is, i_theta, i_phi) &
                                                    + rmnc_rho(i, is - 1)*cosphase &
                                                    + rmns_rho(i, is - 1)*sinphase
                  sZ(1, 1, 1, is, i_theta, i_phi) = sZ(1, 1, 1, is, i_theta, i_phi) &
                                                    + zmnc_rho(i, is - 1)*cosphase &
                                                    + zmns_rho(i, is - 1)*sinphase
                  slam(1, 1, 1, is, i_theta, i_phi) = slam(1, 1, 1, is, i_theta, i_phi) &
                                                      + almnc_rho(i, is - 1)*cosphase &
                                                      + almns_rho(i, is - 1)*sinphase
               end do
            end do
         end do
      end do
!$omp end do
!$omp end parallel

      deallocate (exp_imt, exp_inp)
      deallocate (almnc_rho, rmnc_rho, zmnc_rho, almns_rho, rmns_rho, zmns_rho)
   end subroutine setup_angular_grid_and_fourier_synthesis

   !ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine perform_axis_healing(almnc_rho, rmnc_rho, zmnc_rho, almns_rho, rmns_rho, zmns_rho)
      use new_vmec_stuff_mod, only: rmnc, zmns, almns, rmns, zmnc, almnc, &
                                    axm, axn, nstrm, nper, axis_healing_polyfit_degree, &
                                    raxis_cc, zaxis_cs, raxis_cs, zaxis_cc, ntor_axis
      use vector_potentail_mod, only: ns

      real(dp), dimension(:, :), allocatable, intent(out) :: almnc_rho, rmnc_rho, zmnc_rho
      real(dp), dimension(:, :), allocatable, intent(out) :: almns_rho, rmns_rho, zmns_rho
      integer :: i, m, nrho, nheal, i_anchor, n_idx
      real(dp) :: anc_rc, anc_zs, anc_rs, anc_zc
      character(len=16) :: mode, boundary

      nrho = ns
      allocate (almnc_rho(nstrm, 0:nrho - 1), rmnc_rho(nstrm, 0:nrho - 1), zmnc_rho(nstrm, 0:nrho - 1))
      allocate (almns_rho(nstrm, 0:nrho - 1), rmns_rho(nstrm, 0:nrho - 1), zmns_rho(nstrm, 0:nrho - 1))

      call resolve_axis_healing_mode(mode, boundary)

      select case (trim(mode))
      case ('polyfit')
         i_anchor = axis_anchor_index(ns)
         print *, 'VMEC axis healing: polyfit, rho**m * poly(s) below s = ', &
            dble(i_anchor - 1)/dble(ns - 1), ' degree ', axis_healing_polyfit_degree
         do i = 1, nstrm
            m = nint(abs(axm(i)))
            ! Pin the m=0 geometry amplitudes to the exact magnetic axis
            ! (raxis_cc/zaxis_cs); lambda has no axis value, m/=0 ignores it.
            anc_rc = 0.0d0; anc_zs = 0.0d0; anc_rs = 0.0d0; anc_zc = 0.0d0
            if (m == 0 .and. allocated(raxis_cc)) then
               n_idx = nint(axn(i))/nper
               if (n_idx >= 0 .and. n_idx <= ntor_axis) then
                  anc_rc = raxis_cc(n_idx); anc_zs = zaxis_cs(n_idx)
                  anc_rs = raxis_cs(n_idx); anc_zc = zaxis_cc(n_idx)
               end if
            end if
            call s_to_rho_polyfit(m, ns, nrho, i_anchor, axis_healing_polyfit_degree, rmnc(i, :), rmnc_rho(i, :), anchor=anc_rc)
            call s_to_rho_polyfit(m, ns, nrho, i_anchor, axis_healing_polyfit_degree, zmnc(i, :), zmnc_rho(i, :), anchor=anc_zc)
            call s_to_rho_polyfit(m, ns, nrho, i_anchor, axis_healing_polyfit_degree, almnc(i, :), almnc_rho(i, :))
            call s_to_rho_polyfit(m, ns, nrho, i_anchor, axis_healing_polyfit_degree, rmns(i, :), rmns_rho(i, :), anchor=anc_rs)
            call s_to_rho_polyfit(m, ns, nrho, i_anchor, axis_healing_polyfit_degree, zmns(i, :), zmns_rho(i, :), anchor=anc_zs)
            call s_to_rho_polyfit(m, ns, nrho, i_anchor, axis_healing_polyfit_degree, almns(i, :), almns_rho(i, :))
         end do

      case ('powerlaw')
         i_anchor = axis_anchor_index(ns)
         print *, 'VMEC axis healing: powerlaw, rho**m below s = ', &
            dble(i_anchor - 1)/dble(ns - 1)
         do i = 1, nstrm
            m = nint(abs(axm(i)))
            call s_to_rho_power_law(m, ns, nrho, i_anchor, rmnc(i, :), rmnc_rho(i, :))
            call s_to_rho_power_law(m, ns, nrho, i_anchor, zmnc(i, :), zmnc_rho(i, :))
            call s_to_rho_power_law(m, ns, nrho, i_anchor, almnc(i, :), almnc_rho(i, :))
            call s_to_rho_power_law(m, ns, nrho, i_anchor, rmns(i, :), rmns_rho(i, :))
            call s_to_rho_power_law(m, ns, nrho, i_anchor, zmns(i, :), zmns_rho(i, :))
            call s_to_rho_power_law(m, ns, nrho, i_anchor, almns(i, :), almns_rho(i, :))
         end do

      case ('smooth')
         do i = 1, nstrm
            m = nint(abs(axm(i)))
            call s_to_rho_smooth(m, ns, nrho, rmnc(i, :), rmnc_rho(i, :), .true.)
            call s_to_rho_smooth(m, ns, nrho, zmnc(i, :), zmnc_rho(i, :), .true.)
            call s_to_rho_smooth(m, ns, nrho, almnc(i, :), almnc_rho(i, :), .false.)
            call s_to_rho_smooth(m, ns, nrho, rmns(i, :), rmns_rho(i, :), .true.)
            call s_to_rho_smooth(m, ns, nrho, zmns(i, :), zmns_rho(i, :), .true.)
            call s_to_rho_smooth(m, ns, nrho, almns(i, :), almns_rho(i, :), .false.)
         end do

      case ('legacy', 'legacy_adaptive')
         do i = 1, nstrm
            m = nint(abs(axm(i)))
            if (trim(mode) == 'legacy') then
               nheal = min(m, 4)
            else
               call determine_nheal_for_axis(m, ns, rmnc(i, :), nheal)
            end if
            call s_to_rho_healaxis(m, ns, nrho, nheal, rmnc(i, :), rmnc_rho(i, :))
            call s_to_rho_healaxis(m, ns, nrho, nheal, zmnc(i, :), zmnc_rho(i, :))
            call s_to_rho_healaxis(m, ns, nrho, nheal, almnc(i, :), almnc_rho(i, :))
            call s_to_rho_healaxis(m, ns, nrho, nheal, rmns(i, :), rmns_rho(i, :))
            call s_to_rho_healaxis(m, ns, nrho, nheal, zmns(i, :), zmns_rho(i, :))
            call s_to_rho_healaxis(m, ns, nrho, nheal, almns(i, :), almns_rho(i, :))
         end do
      end select
   end subroutine perform_axis_healing

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine resolve_axis_healing_mode(mode, boundary)
      !> Resolves the axis-healing selector. The preferred inputs are the strings
      !> axis_healing ('smooth'|'legacy'|'legacy_adaptive'|'powerlaw'|'polyfit').
      !> When axis_healing is empty, a deprecated logical switch that differs from
      !> its default selects its mode with a warning, otherwise the mode is 'smooth'.
      !> Unknown values stop the run.
      use new_vmec_stuff_mod, only: axis_healing, old_axis_healing, &
                                    old_axis_healing_boundary, &
                                    axis_healing_power_law, axis_healing_polyfit

      character(len=*), intent(out) :: mode, boundary
      logical :: from_legacy

      from_legacy = .false.
      if (len_trim(axis_healing) > 0) then
         mode = to_lower(adjustl(axis_healing))
      else
         mode = 'smooth'
         if (.not. old_axis_healing) mode = 'legacy'
         if (.not. old_axis_healing_boundary) mode = 'legacy_adaptive'
         if (axis_healing_power_law) mode = 'powerlaw'
         if (axis_healing_polyfit) mode = 'polyfit'
         from_legacy = trim(mode) /= 'smooth'
      end if

      select case (trim(mode))
      case ('legacy')
         boundary = 'fixed'
      case ('legacy_adaptive')
         boundary = 'adaptive'
      case ('powerlaw', 'polyfit', 'smooth')
         boundary = ''
      case default
         print *, 'ERROR: unknown axis_healing = ''', trim(axis_healing), ''''
         error stop 'unknown axis_healing (use smooth|legacy|legacy_adaptive|powerlaw|polyfit)'
      end select

      if (from_legacy) then
         print *, 'WARNING: the switches old_axis_healing, old_axis_healing_boundary,'
         print *, '         axis_healing_power_law and axis_healing_polyfit are deprecated; set axis_healing=''', &
            trim(mode), ''' instead.'
      end if
   end subroutine resolve_axis_healing_mode

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   pure function to_lower(s) result(t)
      character(len=*), intent(in) :: s
      character(len=len(s)) :: t
      integer :: i, c
      t = s
      do i = 1, len_trim(s)
         c = iachar(s(i:i))
         if (c >= iachar('A') .and. c <= iachar('Z')) t(i:i) = achar(c + 32)
      end do
   end function to_lower

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine spline_over_phi
      use new_vmec_stuff_mod, only: ns_tp, n_theta, n_phi, h_phi, sR, sZ, slam
      use vector_potentail_mod, only: ns
      integer :: is, i_theta

      if (n_phi == 1) then
         print *, 'Spline not supported for a Phi period of 1, exiting...'
         call exit(-1)
      end if

!$omp parallel private(is, i_theta)
!$omp do
      do is = 1, ns
         do i_theta = 1, n_theta
            call spline_1d_periodic(sR(:, 1, 1, is, i_theta, :), ns_tp, h_phi)
            call spline_1d_periodic(sZ(:, 1, 1, is, i_theta, :), ns_tp, h_phi)
            call spline_1d_periodic(slam(:, 1, 1, is, i_theta, :), ns_tp, h_phi)
         end do
      end do
!$omp end do
!$omp end parallel
   end subroutine spline_over_phi

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine spline_over_theta
      use new_vmec_stuff_mod, only: ns_tp, n_phi, h_theta, sR, sZ, slam
      use vector_potentail_mod, only: ns
      integer :: is, i_phi, isp

!$omp parallel private(is, i_phi, isp)
!$omp do
      do is = 1, ns
         do i_phi = 1, n_phi
            do isp = 1, ns_tp + 1
               call spline_1d_periodic(sR(isp, :, 1, is, :, i_phi), ns_tp, h_theta)
               call spline_1d_periodic(sZ(isp, :, 1, is, :, i_phi), ns_tp, h_theta)
               call spline_1d_periodic(slam(isp, :, 1, is, :, i_phi), ns_tp, h_theta)
            end do
         end do
      end do
!$omp end do
!$omp end parallel
   end subroutine spline_over_theta

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine spline_over_s
      use new_vmec_stuff_mod, only: ns_s, ns_tp, n_theta, n_phi, sR, sZ, slam
      use vector_potentail_mod, only: hs
      integer :: i_theta, i_phi, ist, isp

!$omp parallel private(i_theta, i_phi, ist, isp)
!$omp do
      do i_theta = 1, n_theta
         do i_phi = 1, n_phi
            do ist = 1, ns_tp + 1
               do isp = 1, ns_tp + 1
                  call spline_1d_regular(sR(isp, ist, :, :, i_theta, i_phi), ns_s, hs)
                  call spline_1d_regular(sZ(isp, ist, :, :, i_theta, i_phi), ns_s, hs)
                  call spline_1d_regular(slam(isp, ist, :, :, i_theta, i_phi), ns_s, hs)
               end do
            end do
         end do
      end do
!$omp end do
!$omp end parallel
   end subroutine spline_over_s

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine spline_1d_periodic(data_array, ns_order, h_step)
      use spl_three_to_five_sub, only: spl_per

      real(dp), dimension(:, :), intent(inout) :: data_array
      integer, intent(in) :: ns_order
      real(dp), intent(in) :: h_step

      integer :: n_points
      real(dp), dimension(0:ns_order, size(data_array, 2)) :: splcoe

      n_points = size(data_array, 2)
      splcoe(0, :) = data_array(1, :)
      call spl_per(ns_order, n_points, h_step, splcoe)
      data_array(1:ns_order + 1, :) = splcoe(0:ns_order, :)
   end subroutine spline_1d_periodic

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine spline_1d_regular(data_array, ns_order, h_step)
      use spl_three_to_five_sub, only: spl_reg

      real(dp), dimension(:, :), intent(inout) :: data_array
      integer, intent(in) :: ns_order
      real(dp), intent(in) :: h_step

      integer :: n_points
      real(dp), dimension(0:ns_order, size(data_array, 2)) :: splcoe

      n_points = size(data_array, 2)
      splcoe(0, :) = data_array(1, :)
      call spl_reg(ns_order, n_points, h_step, splcoe)
      data_array(1:ns_order + 1, :) = splcoe(0:ns_order, :)
   end subroutine spline_1d_regular

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine deallocate_vmec_spline(mode)

      use new_vmec_stuff_mod, only: sR, sZ, slam

      integer :: mode

      if (mode .eq. 0) then
         deallocate (sR, sZ, slam)
      elseif (mode .eq. 1) then
         deallocate (sR, sZ)
      elseif (mode .eq. 2) then
         deallocate (slam)
      else
         print *, 'deallocate_vmec_spline: unknown mode'
      end if

   end subroutine deallocate_vmec_spline

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine evaluate_vector_potential(s, A_phi, A_theta, dA_phi_ds, dA_theta_ds)
      use vector_potentail_mod, only: ns, hs, torflux, sA_phi
      use new_vmec_stuff_mod, only: ns_A

      real(dp), intent(in) :: s
      real(dp), intent(out) :: A_phi, A_theta, dA_phi_ds, dA_theta_ds
      integer :: is, k
      real(dp) :: ds

      if (.not. allocated(sA_phi)) call spline_vmec_data

      A_theta = torflux*s
      dA_theta_ds = torflux

      is = max(0, min(ns - 1, int(s/hs))) + 1
      ds = s - real(is - 1, dp)*hs
      A_phi = sA_phi(ns_A + 1, is)
      dA_phi_ds = 0.0_dp
      do k = ns_A, 1, -1
         dA_phi_ds = A_phi + ds*dA_phi_ds
         A_phi = sA_phi(k, is) + ds*A_phi
      end do
   end subroutine evaluate_vector_potential

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine locate_map_cell(s, theta, varphi, order, is, i_theta, i_phi, &
                              powers_rho, powers_theta, powers_phi)
      !> Cell of the splines of R, Z and lambda and the powers of the distances from its
      !> corner. powers(k, d) is the d-th derivative of x**(k - 1).
      use vector_potentail_mod, only: ns, hs
      use new_vmec_stuff_mod, only: n_theta, n_phi, h_theta, h_phi, nper

      real(dp), intent(in) :: s, theta, varphi
      integer, intent(in) :: order
      integer, intent(out) :: is, i_theta, i_phi
      real(dp), intent(out) :: powers_rho(N_MAX, 0:order)
      real(dp), intent(out) :: powers_theta(N_MAX, 0:order)
      real(dp), intent(out) :: powers_phi(N_MAX, 0:order)

      real(dp), parameter :: TWOPI = 2.0_dp*3.14159265358979_dp

      call locate(sqrt(s), hs, ns - 1, is, powers_rho)
      call locate(modulo(theta, TWOPI), h_theta, n_theta, i_theta, powers_theta)
      call locate(modulo(varphi, TWOPI/real(nper, dp)), h_phi, n_phi, i_phi, &
                  powers_phi)

   contains

      pure subroutine locate(x, step, n, i, powers)
         real(dp), intent(in) :: x, step
         integer, intent(in) :: n
         integer, intent(out) :: i
         real(dp), intent(out) :: powers(N_MAX, 0:order)

         real(dp) :: cells

         cells = x/step
         i = max(0, min(n - 1, int(cells)))
         call monomials((cells - real(i, dp))*step, order, powers)
         i = i + 1
      end subroutine locate
   end subroutine locate_map_cell

   pure subroutine monomials(x, order, powers)
      real(dp), intent(in) :: x
      integer, intent(in) :: order
      real(dp), intent(out) :: powers(N_MAX, 0:order)

      integer :: k, d

      powers(1, 0) = 1.0_dp
      do k = 2, N_MAX
         powers(k, 0) = powers(k - 1, 0)*x
      end do
      do d = 1, order
         powers(1, d) = 0.0_dp
         do k = 2, N_MAX
            powers(k, d) = real(k - 1, dp)*powers(k - 1, d - 1)
         end do
      end do
   end subroutine monomials

   subroutine evaluate_cell(order, coef, powers_rho, powers_theta, powers_phi, jet)
      !> Value and derivatives up to total order `order` of one spline. jet(a, b, c) is
      !> d**(a + b + c)/(drho**a dtheta**b dphi**c).
      use new_vmec_stuff_mod, only: ns_s, ns_tp

      integer, intent(in) :: order
      real(dp), contiguous, intent(in) :: coef(:, :, :)
      real(dp), intent(in) :: powers_rho(N_MAX, 0:order)
      real(dp), intent(in) :: powers_theta(N_MAX, 0:order)
      real(dp), intent(in) :: powers_phi(N_MAX, 0:order)
      real(dp), intent(out) :: jet(0:order, 0:order, 0:order)

      if (order == 1 .and. ns_tp == 5 .and. ns_s == 5) then
         call contract_quintic(coef, powers_rho, powers_theta, powers_phi, jet)
      else
         call contract_cell(order, ns_tp + 1, ns_s + 1, coef, powers_rho, &
                            powers_theta, powers_phi, jet)
      end if
   end subroutine evaluate_cell

   pure subroutine contract_quintic(c, r, t, p, jet)
      !> contract_cell for first derivatives and the default spline order. The extents
      !> and the number of terms are fixed, which lets the compiler vectorize.
      real(dp), intent(in) :: c(36, 6), r(6, 0:1), t(6, 0:1), p(6, 0:1)
      real(dp), intent(out) :: jet(0:1, 0:1, 0:1)

      real(dp) :: plane(6, 6), slope(6, 6), line(6), line_r(6), line_t(6)
      integer :: k

      do concurrent(k=0:5)
         plane(:, k + 1) = c(6*k + 1:6*k + 6, 1) &
                           + c(6*k + 1:6*k + 6, 2)*r(2, 0) &
                           + c(6*k + 1:6*k + 6, 3)*r(3, 0) &
                           + c(6*k + 1:6*k + 6, 4)*r(4, 0) &
                           + c(6*k + 1:6*k + 6, 5)*r(5, 0) &
                           + c(6*k + 1:6*k + 6, 6)*r(6, 0)
         slope(:, k + 1) = c(6*k + 1:6*k + 6, 2) &
                           + c(6*k + 1:6*k + 6, 3)*r(3, 1) &
                           + c(6*k + 1:6*k + 6, 4)*r(4, 1) &
                           + c(6*k + 1:6*k + 6, 5)*r(5, 1) &
                           + c(6*k + 1:6*k + 6, 6)*r(6, 1)
      end do
      line = plane(:, 1) + plane(:, 2)*t(2, 0) + plane(:, 3)*t(3, 0) &
             + plane(:, 4)*t(4, 0) + plane(:, 5)*t(5, 0) + plane(:, 6)*t(6, 0)
      line_r = slope(:, 1) + slope(:, 2)*t(2, 0) + slope(:, 3)*t(3, 0) &
               + slope(:, 4)*t(4, 0) + slope(:, 5)*t(5, 0) + slope(:, 6)*t(6, 0)
      line_t = plane(:, 2) + plane(:, 3)*t(3, 1) + plane(:, 4)*t(4, 1) &
               + plane(:, 5)*t(5, 1) + plane(:, 6)*t(6, 1)
      jet(0, 0, 0) = sum(line*p(:, 0))
      jet(0, 0, 1) = sum(line*p(:, 1))
      jet(1, 0, 0) = sum(line_r*p(:, 0))
      jet(0, 1, 0) = sum(line_t*p(:, 0))
   end subroutine contract_quintic

   pure subroutine contract_cell(order, n, n_rho, coef, powers_rho, powers_theta, &
                                 powers_phi, jet)
      integer, intent(in) :: order, n, n_rho
      real(dp), intent(in) :: coef(n, n, n_rho)
      real(dp), intent(in) :: powers_rho(N_MAX, 0:order)
      real(dp), intent(in) :: powers_theta(N_MAX, 0:order)
      real(dp), intent(in) :: powers_phi(N_MAX, 0:order)
      real(dp), intent(out) :: jet(0:order, 0:order, 0:order)

      real(dp) :: plane(n, n), line(n)
      integer :: a, b, c, k

      do a = 0, order
         plane = coef(:, :, a + 1)*powers_rho(a + 1, a)
         do k = a + 2, n_rho
            plane = plane + coef(:, :, k)*powers_rho(k, a)
         end do
         do b = 0, order - a
            line = plane(:, b + 1)*powers_theta(b + 1, b)
            do k = b + 2, n
               line = line + plane(:, k)*powers_theta(k, b)
            end do
            do c = 0, order - a - b
               jet(a, b, c) = sum(line*powers_phi(1:n, c))
            end do
         end do
      end do
   end subroutine contract_cell

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine splint_vmec_data(s, theta, varphi, A_phi, A_theta, dA_phi_ds, dA_theta_ds, aiota, &
                               R, Z, alam, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, dl_ds, dl_dt, dl_dp)
      real(dp), intent(in) :: s, theta, varphi
      real(dp), intent(out) :: A_phi, A_theta, dA_phi_ds, dA_theta_ds, aiota
      real(dp), intent(out) :: R, Z, alam, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp
      real(dp), intent(out) :: dl_ds, dl_dt, dl_dp

      real(dp) :: rho_tor

      rho_tor = sqrt(s)
      call splint_vmec_data_rho(s, theta, varphi, A_phi, A_theta, dA_phi_ds, dA_theta_ds, aiota, &
                                R, Z, alam, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, dl_ds, dl_dt, dl_dp)

      if (rho_tor > 0.0d0) then
         dR_ds = 0.5d0*dR_ds/rho_tor
         dZ_ds = 0.5d0*dZ_ds/rho_tor
         dl_ds = 0.5d0*dl_ds/rho_tor
      else
         ! Magnetic axis (s=0): d/ds carries the 1/(2*sqrt(s)) coordinate
         ! singularity and is undefined here. R, Z and lambda above are the exact
         ! axis position; callers that evaluate the axis use only those values.
         dR_ds = 0.0d0
         dZ_ds = 0.0d0
         dl_ds = 0.0d0
      end if

   end subroutine splint_vmec_data

   subroutine splint_vmec_data_rho(s, theta, varphi, A_phi, A_theta, dA_phi_ds, dA_theta_ds, aiota, &
                                   R, Z, alam, dR_drho, dR_dt, dR_dp, dZ_drho, dZ_dt, dZ_dp, dl_drho, dl_dt, dl_dp)
      !> splint_vmec_data with derivatives of R, Z and lambda by rho = sqrt(s) instead of
      !> s, which are finite on the axis.
      use new_vmec_stuff_mod, only: sR, sZ, slam

      real(dp), intent(in) :: s, theta, varphi
      real(dp), intent(out) :: A_phi, A_theta, dA_phi_ds, dA_theta_ds, aiota
      real(dp), intent(out) :: R, Z, alam, dR_drho, dR_dt, dR_dp, dZ_drho, dZ_dt, dZ_dp
      real(dp), intent(out) :: dl_drho, dl_dt, dl_dp

      integer :: is, i_theta, i_phi
      real(dp), dimension(N_MAX, 0:1) :: powers_rho, powers_theta, powers_phi
      real(dp), dimension(0:1, 0:1, 0:1) :: jet_R, jet_Z, jet_l

      call evaluate_vector_potential(s, A_phi, A_theta, dA_phi_ds, dA_theta_ds)
      aiota = -dA_phi_ds/dA_theta_ds

      call locate_map_cell(s, theta, varphi, 1, is, i_theta, i_phi, powers_rho, &
                           powers_theta, powers_phi)
      call evaluate_cell(1, sR(:, :, :, is, i_theta, i_phi), powers_rho, &
                         powers_theta, powers_phi, jet_R)
      call evaluate_cell(1, sZ(:, :, :, is, i_theta, i_phi), powers_rho, &
                         powers_theta, powers_phi, jet_Z)
      call evaluate_cell(1, slam(:, :, :, is, i_theta, i_phi), powers_rho, &
                         powers_theta, powers_phi, jet_l)

      R = jet_R(0, 0, 0)
      dR_drho = jet_R(1, 0, 0)
      dR_dt = jet_R(0, 1, 0)
      dR_dp = jet_R(0, 0, 1)
      Z = jet_Z(0, 0, 0)
      dZ_drho = jet_Z(1, 0, 0)
      dZ_dt = jet_Z(0, 1, 0)
      dZ_dp = jet_Z(0, 0, 1)
      alam = jet_l(0, 0, 0)
      dl_drho = jet_l(1, 0, 0)
      dl_dt = jet_l(0, 1, 0)
      dl_dp = jet_l(0, 0, 1)

   end subroutine splint_vmec_data_rho

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine splint_vmec_data_d2(s, theta, varphi, A_phi, A_theta, &
                                  dA_phi_ds, dA_theta_ds, aiota, R, Z, alam, &
                                  dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, &
                                  dl_ds, dl_dt, dl_dp, d2R, d2Z, d2l)
      !> Like splint_vmec_data but also returns the second derivatives of the
      !> coordinate map (R, Z, lambda) with respect to (s, vartheta, varphi).
      !> d2R, d2Z, d2l hold (ss, st, sp, tt, tp, pp) in that order.
      !>
      !> The 3D splines are stored in rho_tor = sqrt(s); first and second
      !> s-derivatives apply the chain rule for that substitution.
      use new_vmec_stuff_mod, only: sR, sZ, slam

      real(dp), intent(in) :: s, theta, varphi
      real(dp), intent(out) :: A_phi, A_theta, dA_phi_ds, dA_theta_ds, aiota
      real(dp), intent(out) :: R, Z, alam, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp
      real(dp), intent(out) :: dl_ds, dl_dt, dl_dp
      real(dp), intent(out) :: d2R(6), d2Z(6), d2l(6)

      integer :: is, i_theta, i_phi
      real(dp), dimension(N_MAX, 0:2) :: powers_rho, powers_theta, powers_phi

      call evaluate_vector_potential(s, A_phi, A_theta, dA_phi_ds, dA_theta_ds)
      aiota = -dA_phi_ds/dA_theta_ds

      call locate_map_cell(s, theta, varphi, 2, is, i_theta, i_phi, powers_rho, &
                           powers_theta, powers_phi)
      call second_order(sR(:, :, :, is, i_theta, i_phi), R, dR_ds, dR_dt, dR_dp, d2R)
      call second_order(sZ(:, :, :, is, i_theta, i_phi), Z, dZ_ds, dZ_dt, dZ_dp, d2Z)
      call second_order(slam(:, :, :, is, i_theta, i_phi), alam, dl_ds, dl_dt, dl_dp, &
                        d2l)

   contains

      subroutine second_order(coef, f, f_s, f_t, f_p, d2f)
         real(dp), contiguous, intent(in) :: coef(:, :, :)
         real(dp), intent(out) :: f, f_s, f_t, f_p, d2f(6)

         real(dp) :: jet(0:2, 0:2, 0:2), drho, d2rho

         call evaluate_cell(2, coef, powers_rho, powers_theta, powers_phi, jet)

         ! rho = sqrt(s) and its derivatives by s
         drho = 0.5_dp/sqrt(s)
         d2rho = -2.0_dp*drho**3

         f = jet(0, 0, 0)
         f_s = jet(1, 0, 0)*drho
         f_t = jet(0, 1, 0)
         f_p = jet(0, 0, 1)
         d2f = [jet(2, 0, 0)*drho**2 + jet(1, 0, 0)*d2rho, jet(1, 1, 0)*drho, &
                jet(1, 0, 1)*drho, jet(0, 2, 0), jet(0, 1, 1), jet(0, 0, 2)]
      end subroutine second_order

   end subroutine splint_vmec_data_d2

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine splint_vmec_data_d3(s, theta, varphi, d3R, d3Z, d3l)
      !> Third derivatives of the coordinate map (R, Z, lambda) with respect to
      !> (s, vartheta, varphi). Packed order (10 components):
      !>   (sss, sst, ssp, stt, stp, spp, ttt, ttp, tpp, ppp).
      !> Needed for the analytic second derivative of the curvilinear metric
      !> (boozer_field_metric d2g_B pullback). Same rho_tor = sqrt(s) storage as
      !> splint_vmec_data_d2; the s-direction applies the rho->s chain rule to
      !> third order.
      use new_vmec_stuff_mod, only: sR, sZ, slam

      real(dp), intent(in) :: s, theta, varphi
      real(dp), intent(out) :: d3R(10), d3Z(10), d3l(10)

      integer :: is, i_theta, i_phi
      real(dp), dimension(N_MAX, 0:3) :: powers_rho, powers_theta, powers_phi

      call locate_map_cell(s, theta, varphi, 3, is, i_theta, i_phi, powers_rho, &
                           powers_theta, powers_phi)
      d3R = third_order(sR(:, :, :, is, i_theta, i_phi))
      d3Z = third_order(sZ(:, :, :, is, i_theta, i_phi))
      d3l = third_order(slam(:, :, :, is, i_theta, i_phi))

   contains

      function third_order(coef) result(d3f)
         real(dp), contiguous, intent(in) :: coef(:, :, :)
         real(dp) :: d3f(10)

         real(dp) :: jet(0:3, 0:3, 0:3), drho, d2rho, d3rho

         call evaluate_cell(3, coef, powers_rho, powers_theta, powers_phi, jet)

         ! rho = sqrt(s) and its derivatives by s
         drho = 0.5_dp/sqrt(s)
         d2rho = -2.0_dp*drho**3
         d3rho = 12.0_dp*drho**5

         d3f(1) = jet(3, 0, 0)*drho**3 + 3.0_dp*drho*d2rho*jet(2, 0, 0) &
                  + d3rho*jet(1, 0, 0)
         d3f(2) = jet(2, 1, 0)*drho**2 + d2rho*jet(1, 1, 0)
         d3f(3) = jet(2, 0, 1)*drho**2 + d2rho*jet(1, 0, 1)
         d3f(4) = jet(1, 2, 0)*drho
         d3f(5) = jet(1, 1, 1)*drho
         d3f(6) = jet(1, 0, 2)*drho
         d3f(7) = jet(0, 3, 0)
         d3f(8) = jet(0, 2, 1)
         d3f(9) = jet(0, 1, 2)
         d3f(10) = jet(0, 0, 3)
      end function third_order

   end subroutine splint_vmec_data_d3

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine vmec_field(s, theta, varphi, A_theta, A_phi, dA_theta_ds, dA_phi_ds, aiota, &
                         sqg, alam, dl_ds, dl_dt, dl_dp, Bctrvr_vartheta, Bctrvr_varphi, &
                         Bcovar_s, Bcovar_vartheta, Bcovar_varphi)
      !> Evaluates A and B components in symmetry flux coordinates (s, vartheta, varphi)
      !> at a given point in VMEC coordinates (s, theta, varphi). theta is VMEC poloidal angle,
      !> vartheta is symmetry flux poloidal angle (also called theta* in VMEC)

      real(dp), intent(in) :: s, theta, varphi
      real(dp), intent(out) :: A_theta, A_phi, dA_theta_ds, dA_phi_ds, aiota, &
                               sqg, alam, dl_ds, dl_dt, dl_dp, Bctrvr_vartheta, Bctrvr_varphi, &
                               Bcovar_s, Bcovar_vartheta, Bcovar_varphi
      real(dp) :: R, Z, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp

      call splint_vmec_data(s, theta, varphi, A_phi, A_theta, dA_phi_ds, dA_theta_ds, aiota, &
                            R, Z, alam, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, dl_ds, dl_dt, dl_dp)

      call compute_field_components(R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, &
                                    dA_theta_ds, dA_phi_ds, dl_ds, dl_dt, dl_dp, &
                                    sqg, Bctrvr_vartheta, Bctrvr_varphi, Bcovar_s, &
                                    Bcovar_vartheta, Bcovar_varphi)

   end subroutine vmec_field

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine compute_field_components(R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, &
                                       dA_theta_ds, dA_phi_ds, dl_ds, dl_dt, dl_dp, &
                                       sqg, Bctrvr_vartheta, Bctrvr_varphi, Bcovar_s, &
                                       Bcovar_vartheta, Bcovar_varphi)

      real(dp), intent(in) :: R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, &
                              dA_theta_ds, dA_phi_ds, dl_ds, dl_dt, dl_dp
      real(dp), intent(out) :: sqg, Bctrvr_vartheta, Bctrvr_varphi, Bcovar_vartheta, &
                               Bcovar_varphi, Bcovar_s

      real(dp) :: g(3, 3)

      call metric_tensor_symflux(R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, &
                                 dl_ds, dl_dt, dl_dp, g, sqg)

      Bctrvr_vartheta = -dA_phi_ds/sqg
      Bctrvr_varphi = dA_theta_ds/sqg

      Bcovar_s = g(1, 2)*Bctrvr_vartheta + g(1, 3)*Bctrvr_varphi
      Bcovar_vartheta = g(2, 2)*Bctrvr_vartheta + g(2, 3)*Bctrvr_varphi
      Bcovar_varphi = g(3, 2)*Bctrvr_vartheta + g(3, 3)*Bctrvr_varphi
   end subroutine compute_field_components

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine metric_tensor_symflux(R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, &
                                    dl_ds, dl_dt, dl_dp, g, sqg)
      !> Computes the metric tensor g and its square root sqg
      !> in symmetry flux coordinates (s, vartheta, varphi)
      !> at a given point in VMEC coordinates (s, theta, varphi).

      real(dp), intent(in) :: R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, &
                              dl_ds, dl_dt, dl_dp
      real(dp), intent(out) :: g(3, 3), sqg

      real(dp) :: gV(3, 3), cjac, cs, cp, sqgV

      call metric_tensor_vmec(R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, gV, sqgV)

      cjac = 1.d0/(1.d0 + dl_dt)
      sqg = sqgV*cjac

      ! g = C^T gV C with the columns (1, cs, 0), (0, cjac, 0), (0, cp, 1) of C.
      cs = -dl_ds*cjac
      cp = -dl_dp*cjac
      g(1, 1) = gV(1, 1) + cs*(2.d0*gV(1, 2) + cs*gV(2, 2))
      g(1, 2) = cjac*(gV(1, 2) + cs*gV(2, 2))
      g(1, 3) = gV(1, 3) + cp*gV(1, 2) + cs*(gV(2, 3) + cp*gV(2, 2))
      g(2, 2) = cjac**2*gV(2, 2)
      g(2, 3) = cjac*(gV(2, 3) + cp*gV(2, 2))
      g(3, 3) = gV(3, 3) + cp*(2.d0*gV(2, 3) + cp*gV(2, 2))
      g(2, 1) = g(1, 2)
      g(3, 1) = g(1, 3)
      g(3, 2) = g(2, 3)
   end subroutine metric_tensor_symflux

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine christoffel_symflux(R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, &
                                  dl_ds, dl_dt, dl_dp, d2R, d2Z, d2l, Gamma)
      !> Christoffel symbols of the second kind in symmetry flux coordinates
      !> (s, vartheta, varphi), Gamma(i,m,n) = Gamma^i_{mn}
      !>   = 0.5 g^{il} (d_m g_{ln} + d_n g_{lm} - d_l g_{mn}).
      !> The metric derivatives d_k g_{ij} are assembled algebraically from the
      !> first and second derivatives of R, Z and lambda, using the same
      !> g = C^T gV C construction as metric_tensor_symflux.

      real(dp), intent(in) :: R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp
      real(dp), intent(in) :: dl_ds, dl_dt, dl_dp, d2R(6), d2Z(6), d2l(6)
      real(dp), intent(out) :: Gamma(3, 3, 3)

      integer :: i, m, n, l, k
      real(dp) :: g(3, 3), ginv(3, 3), dg(3, 3, 3), det
      real(dp) :: cmat(3, 3), gV(3, 3), dcmat(3, 3, 3), dgV(3, 3, 3)
      real(dp) :: cjac, dcjac(3), tmp(3, 3)
      ! First derivatives of R and Z grouped as dR(k) = dR/dx_k.
      real(dp) :: dR(3), dZ(3)
      ! Second derivatives as 3x3 symmetric matrices, d2R(i,j)=d^2 R/dx_i dx_j.
      real(dp) :: hR(3, 3), hZ(3, 3), hl(3, 3)
      integer :: idx6(3, 3)

      idx6 = reshape([1, 2, 3, 2, 4, 5, 3, 5, 6], [3, 3])

      dR = [dR_ds, dR_dt, dR_dp]
      dZ = [dZ_ds, dZ_dt, dZ_dp]
      do i = 1, 3
         do k = 1, 3
            hR(i, k) = d2R(idx6(i, k))
            hZ(i, k) = d2Z(idx6(i, k))
            hl(i, k) = d2l(idx6(i, k))
         end do
      end do

      ! VMEC metric and its derivatives.
      gV(1, 1) = dR(1)**2 + dZ(1)**2
      gV(1, 2) = dR(1)*dR(2) + dZ(1)*dZ(2)
      gV(1, 3) = dR(1)*dR(3) + dZ(1)*dZ(3)
      gV(2, 2) = dR(2)**2 + dZ(2)**2
      gV(2, 3) = dR(2)*dR(3) + dZ(2)*dZ(3)
      gV(3, 3) = R**2 + dR(3)**2 + dZ(3)**2
      gV(2, 1) = gV(1, 2)
      gV(3, 1) = gV(1, 3)
      gV(3, 2) = gV(2, 3)

      do k = 1, 3
         dgV(1, 1, k) = 2.d0*(dR(1)*hR(1, k) + dZ(1)*hZ(1, k))
         dgV(1, 2, k) = hR(1, k)*dR(2) + dR(1)*hR(2, k) &
                        + hZ(1, k)*dZ(2) + dZ(1)*hZ(2, k)
         dgV(1, 3, k) = hR(1, k)*dR(3) + dR(1)*hR(3, k) &
                        + hZ(1, k)*dZ(3) + dZ(1)*hZ(3, k)
         dgV(2, 2, k) = 2.d0*(dR(2)*hR(2, k) + dZ(2)*hZ(2, k))
         dgV(2, 3, k) = hR(2, k)*dR(3) + dR(2)*hR(3, k) &
                        + hZ(2, k)*dZ(3) + dZ(2)*hZ(3, k)
         dgV(3, 3, k) = 2.d0*(dR(3)*hR(3, k) + dZ(3)*hZ(3, k))
         if (k == 1) dgV(3, 3, k) = dgV(3, 3, k) + 2.d0*R*dR(1)
         if (k == 2) dgV(3, 3, k) = dgV(3, 3, k) + 2.d0*R*dR(2)
         if (k == 3) dgV(3, 3, k) = dgV(3, 3, k) + 2.d0*R*dR(3)
         dgV(2, 1, k) = dgV(1, 2, k)
         dgV(3, 1, k) = dgV(1, 3, k)
         dgV(3, 2, k) = dgV(2, 3, k)
      end do

      ! Coordinate transform C from symflux to VMEC and its derivatives.
      cjac = 1.d0/(1.d0 + dl_dt)
      do k = 1, 3
         dcjac(k) = -cjac*cjac*hl(2, k)
      end do

      cmat = 0.d0
      cmat(1, 1) = 1.d0
      cmat(3, 3) = 1.d0
      cmat(2, 1) = -dl_ds*cjac
      cmat(2, 2) = cjac
      cmat(2, 3) = -dl_dp*cjac

      dcmat = 0.d0
      do k = 1, 3
         dcmat(2, 1, k) = -(hl(1, k)*cjac + dl_ds*dcjac(k))
         dcmat(2, 2, k) = dcjac(k)
         dcmat(2, 3, k) = -(hl(3, k)*cjac + dl_dp*dcjac(k))
      end do

      g = matmul(transpose(cmat), matmul(gV, cmat))

      ! d_k g = (d_k C)^T gV C + C^T (d_k gV) C + C^T gV (d_k C).
      do k = 1, 3
         tmp = matmul(transpose(dcmat(:, :, k)), matmul(gV, cmat)) &
               + matmul(transpose(cmat), matmul(dgV(:, :, k), cmat)) &
               + matmul(transpose(cmat), matmul(gV, dcmat(:, :, k)))
         dg(:, :, k) = tmp
      end do

      det = g(1, 1)*(g(2, 2)*g(3, 3) - g(2, 3)*g(3, 2)) &
            - g(1, 2)*(g(2, 1)*g(3, 3) - g(2, 3)*g(3, 1)) &
            + g(1, 3)*(g(2, 1)*g(3, 2) - g(2, 2)*g(3, 1))

      ginv(1, 1) = (g(2, 2)*g(3, 3) - g(2, 3)*g(3, 2))/det
      ginv(1, 2) = (g(1, 3)*g(3, 2) - g(1, 2)*g(3, 3))/det
      ginv(1, 3) = (g(1, 2)*g(2, 3) - g(1, 3)*g(2, 2))/det
      ginv(2, 1) = (g(2, 3)*g(3, 1) - g(2, 1)*g(3, 3))/det
      ginv(2, 2) = (g(1, 1)*g(3, 3) - g(1, 3)*g(3, 1))/det
      ginv(2, 3) = (g(1, 3)*g(2, 1) - g(1, 1)*g(2, 3))/det
      ginv(3, 1) = (g(2, 1)*g(3, 2) - g(2, 2)*g(3, 1))/det
      ginv(3, 2) = (g(1, 2)*g(3, 1) - g(1, 1)*g(3, 2))/det
      ginv(3, 3) = (g(1, 1)*g(2, 2) - g(1, 2)*g(2, 1))/det

      Gamma = 0.d0
      do i = 1, 3
         do m = 1, 3
            do n = 1, 3
               do l = 1, 3
                  Gamma(i, m, n) = Gamma(i, m, n) + 0.5d0*ginv(i, l)* &
                                   (dg(l, n, m) + dg(l, m, n) - dg(m, n, l))
               end do
            end do
         end do
      end do

   end subroutine christoffel_symflux

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine metric_tensor_vmec(R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, gV, sqgV)
      !> Computes the metric tensor g and its square root sqgV
      !> in VMEC coordinates (s, theta, varphi).

      real(dp), intent(in) :: R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp
      real(dp), intent(out) :: gV(3, 3), sqgV

      gV(1, 1) = dR_ds**2 + dZ_ds**2
      gV(1, 2) = dR_ds*dR_dt + dZ_ds*dZ_dt
      gV(1, 3) = dR_ds*dR_dp + dZ_ds*dZ_dp
      gV(2, 1) = gV(1, 2)
      gV(2, 2) = dR_dt**2 + dZ_dt**2
      gV(2, 3) = dR_dt*dR_dp + dZ_dt*dZ_dp
      gV(3, 1) = gV(1, 3)
      gV(3, 2) = gV(2, 3)
      gV(3, 3) = R**2 + dR_dp**2 + dZ_dp**2
      sqgV = R*(dR_dt*dZ_ds - dR_ds*dZ_dt)
   end subroutine metric_tensor_vmec

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine splint_iota(s, aiota, daiota_ds)

      use vector_potentail_mod, only: ns, hs, torflux, sA_phi
      use new_vmec_stuff_mod, only: ns_A

      integer :: is, k
      real(dp) :: s, ds, dA_phi_ds, dA_theta_ds, d2A_phi_ds2, aiota, daiota_ds

      dA_theta_ds = torflux

      ds = s/hs
      is = max(0, min(ns - 1, int(ds)))
      ds = (ds - dble(is))*hs
      is = is + 1

      dA_phi_ds = 0.d0

      do k = ns_A, 1, -1
         dA_phi_ds = sA_phi(k + 1, is)*dble(k) + ds*dA_phi_ds
      end do

      d2A_phi_ds2 = 0.d0

      do k = ns_A, 2, -1
         d2A_phi_ds2 = sA_phi(k + 1, is)*dble(k)*dble(k - 1) + ds*d2A_phi_ds2
      end do

      aiota = -dA_phi_ds/dA_theta_ds
      daiota_ds = -d2A_phi_ds2/dA_theta_ds

   end subroutine splint_iota

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine splint_lambda(s, theta, varphi, alam, dl_dt)
      !> Lambda and its derivative by theta.
      use new_vmec_stuff_mod, only: slam

      real(dp) :: s, theta, varphi, alam, dl_dt

      integer :: is, i_theta, i_phi
      real(dp), dimension(N_MAX, 0:1) :: powers_rho, powers_theta, powers_phi
      real(dp) :: jet(0:1, 0:1, 0:1)

      call locate_map_cell(s, theta, varphi, 1, is, i_theta, i_phi, powers_rho, &
                           powers_theta, powers_phi)
      call evaluate_cell(1, slam(:, :, :, is, i_theta, i_phi), powers_rho, &
                         powers_theta, powers_phi, jet)
      alam = jet(0, 0, 0)
      dl_dt = jet(0, 1, 0)
   end subroutine splint_lambda

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   ! Go from s to rho grid, with special treatment of the axis.

   ! Interpolate values from s to rho grid. It is assumed that the
   ! innermost points of the input grid are not valid/noisy and thus need
   ! special treatment.
   ! This is done by extrapolating from values outside of this region to
   ! the axis.
   ! Extrapolation is done linear (more robust).
   ! An intermediate rescaling with rho can be used (might be useful to
   ! enforce behaviour near the axis). This will be in effect for
   ! extrapolating to the axis and for the interpolation to the new grid.

   ! input:
   ! ------
   ! m: integer, exponent, values <= 0 are ignored. Intermediate scaling of
   !   values is done with rho**m.
   ! ns: integer, size of input array.
   ! nrho: integer, size of output array.
   ! nheal: integer,
   ! arr_in: real(dp) 1d array, with ns elements.

   ! output:
   ! -------
   ! arr_out: real(dp) 1d array, with nrho elements.

   ! sideeffects:
   ! ------------
   ! none
   subroutine s_to_rho_healaxis(m, ns, nrho, nheal, arr_in, arr_out)

      use new_vmec_stuff_mod, only: ns_s, old_axis_healing

      integer, intent(in) :: m, ns, nrho, nheal
      real(dp), dimension(ns), intent(in) :: arr_in
      real(dp), dimension(nrho), intent(out) :: arr_out

      integer :: irho, is, k, nhe
      real(dp) :: hs, hrho, s, ds, rho, a, b, c
      real(dp), dimension(:, :), allocatable :: splcoe

      hs = 1.d0/dble(ns - 1)
      hrho = 1.d0/dble(nrho - 1)

      nhe = max(1, nheal) + 1

      ! Rescale
      do is = nhe, ns
         if (m .gt. 0) then
            rho = sqrt(hs*dble(is - 1))
            arr_out(is) = arr_in(is)/rho**m
         else
            arr_out(is) = arr_in(is)
         end if
      end do

      if (old_axis_healing) then
         ! parabolic extrapolation:
         a = arr_out(nhe)
         b = 0.5d0*(4.d0*arr_out(nhe + 1) - 3.d0*arr_out(nhe) - arr_out(nhe + 2))
         c = 0.5d0*(arr_out(nhe) + arr_out(nhe + 2) - 2.d0*arr_out(nhe + 1))

         do is = 1, nhe - 1
            arr_out(is) = a + b*dble(is - nhe) + c*dble(is - nhe)**2
         end do

      else
         ! linear extrapolation ("less accurate" but more robust):
         a = arr_out(nhe)
         b = arr_out(nhe + 1) - arr_out(nhe)

         do is = 1, nhe - 1
            arr_out(is) = a + b*dble(is - nhe)
         end do

      end if

      allocate (splcoe(0:ns_s, ns))

      splcoe(0, :) = arr_out

      call spl_reg(ns_s, ns, hs, splcoe)

      do irho = 1, nrho
         rho = hrho*dble(irho - 1)
         s = rho**2

         ds = s/hs
         is = max(0, min(ns - 1, int(ds)))
         ds = (ds - dble(is))*hs
         is = is + 1

         arr_out(irho) = splcoe(ns_s, is)

         do k = ns_s - 1, 0, -1
            arr_out(irho) = splcoe(k, is) + ds*arr_out(irho)
         end do

         ! Undo rescaling
         if (m .gt. 0) arr_out(irho) = arr_out(irho)*rho**m
      end do

      deallocate (splcoe)

   end subroutine s_to_rho_healaxis

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine s_to_rho_polyfit(m, ns, nrho, i_anchor, ndeg, arr_in, arr_out, anchor)
      !> Resamples one Fourier amplitude from the uniform s grid to the uniform
      !> rho = sqrt(s) grid, enforcing analytic axis regularity without the noise
      !> amplification of the pure power-law continuation. The rescaled amplitude
      !> g(s) = c(s)/rho**|m| is even-analytic in rho, hence smooth in s. Surfaces
      !> inside i_anchor are unreliable; g there is replaced by a least-squares
      !> polynomial in s (a Zernike radial polynomial once rho**|m| is restored)
      !> fitted to a window of reliable surfaces just outside i_anchor. g is then
      !> splined over the full grid and rho**|m| restored: c(rho) = rho**|m|*P(s),
      !> exact rho**|m| at the axis, smooth across the match, reproducing the
      !> reliable surfaces.
      use new_vmec_stuff_mod, only: ns_s

      integer, intent(in) :: m, ns, nrho, i_anchor, ndeg
      real(dp), dimension(ns), intent(in) :: arr_in
      real(dp), dimension(nrho), intent(out) :: arr_out
      !> anchor: exact s=0 value of the m=0 amplitude (the magnetic axis,
      !> raxis_cc/zaxis_cs). When present and m=0, the inward extrapolation is
      !> pinned to it so the healed interior meets the exact axis with no kink.
      real(dp), intent(in), optional :: anchor

      integer, parameter :: m_clamp = 50
      integer :: irho, is, k, mc, nwin, d, j
      real(dp) :: hs, hrho, s, ds, rho, u, s_c, s_scale, s_anchor, delta
      real(dp), dimension(:), allocatable :: g, swin, gwin, coef
      real(dp), dimension(:, :), allocatable :: splcoe

      hs = 1.d0/dble(ns - 1)
      hrho = 1.d0/dble(nrho - 1)
      mc = min(m, m_clamp)

      allocate (g(ns))
      if (mc > 0) then
         do is = i_anchor, ns
            rho = sqrt(hs*dble(is - 1))
            g(is) = arr_in(is)/rho**mc
         end do
      else
         g(i_anchor:ns) = arr_in(i_anchor:ns)
      end if

      ! Least-squares polynomial in s through a window of reliable surfaces,
      ! used to extrapolate g smoothly inward to the axis.
      d = max(0, min(ndeg, ns - i_anchor))
      nwin = min(ns - i_anchor + 1, 2*(d + 1) + 2)
      allocate (swin(nwin), gwin(nwin), coef(0:d))
      do j = 1, nwin
         swin(j) = hs*dble(i_anchor - 1 + j - 1)
         gwin(j) = g(i_anchor + j - 1)
      end do
      call polyfit_s(swin, gwin, nwin, d, coef, s_c, s_scale)
      do is = 1, i_anchor - 1
         s = hs*dble(is - 1)
         u = (s - s_c)/s_scale
         g(is) = coef(d)
         do k = d - 1, 0, -1
            g(is) = coef(k) + u*g(is)
         end do
      end do

      ! Pin the m=0 axis amplitude to the exact magnetic axis value, blended
      ! smoothly (vanishes at the reliable-window edge i_anchor) so the healed
      ! interior reaches the exact axis at s=0 with no kink.
      if (mc == 0 .and. present(anchor) .and. i_anchor > 1) then
         s_anchor = hs*dble(i_anchor - 1)
         delta = anchor - g(1)
         do is = 1, i_anchor - 1
            s = hs*dble(is - 1)
            g(is) = g(is) + delta*(1.0_dp - s/s_anchor)**2
         end do
      end if

      allocate (splcoe(0:ns_s, ns))
      splcoe(0, :) = g
      call spl_reg(ns_s, ns, hs, splcoe)
      do irho = 1, nrho
         rho = hrho*dble(irho - 1)
         s = rho**2
         ds = s/hs
         is = max(0, min(ns - 1, int(ds)))
         ds = (ds - dble(is))*hs
         is = is + 1
         arr_out(irho) = splcoe(ns_s, is)
         do k = ns_s - 1, 0, -1
            arr_out(irho) = splcoe(k, is) + ds*arr_out(irho)
         end do
         if (mc > 0) arr_out(irho) = arr_out(irho)*rho**mc
      end do

      deallocate (g, swin, gwin, coef, splcoe)
   end subroutine s_to_rho_polyfit

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine polyfit_s(s, g, n, d, coef, s_c, s_scale)
      !> Least-squares fit g(j) ~ sum_k coef(k)*u**k with u=(s-s_c)/s_scale,
      !> degree d, via the normal equations. Centering and scaling keep the
      !> Vandermonde well conditioned for the small near-axis s window.
      integer, intent(in) :: n, d
      real(dp), intent(in) :: s(n), g(n)
      real(dp), intent(out) :: coef(0:d), s_c, s_scale

      integer :: i, k, l
      real(dp) :: u
      real(dp), allocatable :: mat(:, :), rhs(:), upow(:)

      s_c = sum(s)/dble(n)
      s_scale = 0.5d0*(maxval(s) - minval(s))
      if (s_scale <= 0.d0) s_scale = 1.d0

      allocate (mat(0:d, 0:d), rhs(0:d), upow(0:2*d))
      mat = 0.d0
      rhs = 0.d0
      do i = 1, n
         u = (s(i) - s_c)/s_scale
         upow(0) = 1.d0
         do k = 1, 2*d
            upow(k) = upow(k - 1)*u
         end do
         do k = 0, d
            do l = 0, d
               mat(k, l) = mat(k, l) + upow(k + l)
            end do
            rhs(k) = rhs(k) + upow(k)*g(i)
         end do
      end do
      call solve_small(mat, rhs, coef, d + 1)
      deallocate (mat, rhs, upow)
   end subroutine polyfit_s

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine solve_small(a, b, x, n)
      !> Dense solve a x = b (n small) by Gaussian elimination with partial
      !> pivoting. a and b are consumed.
      integer, intent(in) :: n
      real(dp), intent(inout) :: a(n, n), b(n)
      real(dp), intent(out) :: x(n)

      integer :: i, j, k, ip
      real(dp) :: piv, factor, tmp

      do k = 1, n - 1
         ip = k
         piv = abs(a(k, k))
         do i = k + 1, n
            if (abs(a(i, k)) > piv) then
               piv = abs(a(i, k))
               ip = i
            end if
         end do
         if (ip /= k) then
            do j = k, n
               tmp = a(k, j); a(k, j) = a(ip, j); a(ip, j) = tmp
            end do
            tmp = b(k); b(k) = b(ip); b(ip) = tmp
         end if
         do i = k + 1, n
            factor = a(i, k)/a(k, k)
            do j = k, n
               a(i, j) = a(i, j) - factor*a(k, j)
            end do
            b(i) = b(i) - factor*b(k)
         end do
      end do
      do i = n, 1, -1
         x(i) = b(i)
         do j = i + 1, n
            x(i) = x(i) - a(i, j)*x(j)
         end do
         x(i) = x(i)/a(i, i)
      end do
   end subroutine solve_small

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   function axis_anchor_index(ns) result(i_anchor)
      !> Innermost reliable full-grid surface: the first surface at or
      !> outside s_axis_heal. VMEC full-grid harmonics inside this
      !> startup layer can violate the rho**|m| analyticity condition, so
      !> they are discarded and replaced by the selected continuation.
      use new_vmec_stuff_mod, only: s_axis_heal, rho_axis_heal, ns_s, &
                                    rho_axis_heal_warning_printed

      integer, intent(in) :: ns
      integer :: i_anchor
      real(dp) :: s_heal

      if (rho_axis_heal > 0.0d0) then
         s_heal = rho_axis_heal**2
         if (.not. rho_axis_heal_warning_printed) then
            print *, 'WARNING: rho_axis_heal is deprecated; use s_axis_heal = ', s_heal
            print *, '         This setting will become an error in the next SIMPLE release.'
            rho_axis_heal_warning_printed = .True.
         end if
      else
         s_heal = s_axis_heal
      end if

      i_anchor = 1 + nint(s_heal*dble(ns - 1))
      i_anchor = max(2, min(i_anchor, ns - ns_s - 1))
   end function axis_anchor_index

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine smooth_axis_amplitude(m, s_first, hs, c, axis_value, g, n_fit)
      !> g(s) = c/rho**|m| of one Fourier amplitude c on the uniform surfaces
      !> s_first, s_first + hs, ... For a regular field g is smooth in s.
      !> Near the axis g is a least-squares polynomial with weight rho**|m|, so the
      !> misfit counts in c and not in g, where the division amplifies VMEC's errors.
      !> It passes into the data with smooth_axis_blend. Surfaces beyond n_fit keep their data. The fit is linear in c.
      !> On the axis c enters only for m = 0 with axis_value.
      use new_vmec_stuff_mod, only: s_axis_heal

      integer, intent(in) :: m
      real(dp), intent(in) :: s_first, hs, c(:)
      logical, intent(in) :: axis_value
      real(dp), intent(out) :: g(:)
      integer, intent(out) :: n_fit

      integer, parameter :: max_degree = 6
      real(dp), parameter :: s_coarse = 0.25_dp
      integer :: is, k, degree
      real(dp) :: s_outer, a, b, norm, norm_old, coef, x
      real(dp), dimension(size(c)) :: s, u, w, fit, p, p_old, p_new

      s = [(s_first + hs*real(is - 1, dp), is=1, size(c))]
      ! A coarse grid gets up to 11 surfaces within s_coarse, at least 5, and a
      ! polynomial with fewer coefficients than surfaces.
      n_fit = max(1 + nint((8.0_dp*s_axis_heal - s_first)/hs), &
                  min(11, 1 + int((s_coarse - s_first)/hs)), 5)
      n_fit = min(size(c), n_fit)
      degree = min(max_degree, (n_fit + 1)/2)
      s_outer = s(n_fit)

      u = s/s_outer
      w = u**m
      if (s_first > 0.0_dp) then
         g = c/sqrt(s)**m
      else
         g(1) = 0.0_dp
         if (m == 0) g(1) = c(1)
         if (m > 0 .or. .not. axis_value) w(1) = 0.0_dp
         g(2:) = c(2:)/sqrt(s(2:))**m
      end if
      w(n_fit + 1:) = 0.0_dp

      ! Polynomials orthogonal on the weighted surfaces (Stieltjes recurrence).
      fit = 0.0_dp
      p_old = 0.0_dp
      p = 1.0_dp
      norm_old = 1.0_dp
      do k = 0, degree
         norm = sum(w*p**2)
         coef = sum(w*p*g)/norm
         fit = fit + coef*p
         a = sum(w*u*p**2)/norm
         b = merge(norm/norm_old, 0.0_dp, k > 0)
         p_new = (u - a)*p - b*p_old
         p_old = p
         p = p_new
         norm_old = norm
      end do

      do is = 1, n_fit
         x = smooth_axis_blend(s(is), s_outer)
         g(is) = (1.0_dp - x)*fit(is) + x*g(is)
      end do
   end subroutine smooth_axis_amplitude

   pure real(dp) function smooth_axis_blend(s, s_outer) result(weight)
      !> Weight of the data against the fit: 0 below s_outer/4, 1 above s_outer, with
      !> four continuous derivatives.
      real(dp), intent(in) :: s, s_outer
      real(dp) :: x

      x = min(1.0_dp, max(0.0_dp, (s - 0.25_dp*s_outer)/(0.75_dp*s_outer)))
      weight = x**5*(126.0_dp + x*(-420.0_dp + x*(540.0_dp + x*(-315.0_dp + x*70.0_dp))))
   end function smooth_axis_blend

   subroutine smooth_axis_surfaces(m, s_first, hs, c, axis_value)
      !> Replaces the amplitude c on the surfaces of the fit by its smooth values.
      integer, intent(in) :: m
      real(dp), intent(in) :: s_first, hs
      real(dp), intent(inout) :: c(:)
      logical, intent(in) :: axis_value

      integer :: mc, is, n_fit
      real(dp) :: g(size(c))

      mc = min(m, m_smooth_max)
      call smooth_axis_amplitude(mc, s_first, hs, c, axis_value, g, n_fit)
      do is = 1, n_fit
         c(is) = g(is)
         if (mc > 0) c(is) = g(is)*sqrt(s_first + hs*real(is - 1, dp))**mc
      end do
   end subroutine smooth_axis_surfaces

   subroutine s_to_rho_smooth(m, ns, nrho, arr_in, arr_out, axis_value)
      !> Resamples one Fourier amplitude from the uniform s grid to the uniform
      !> rho = sqrt(s) grid through the smooth g(s) of smooth_axis_amplitude.
      use new_vmec_stuff_mod, only: ns_s

      integer, intent(in) :: m, ns, nrho
      real(dp), dimension(ns), intent(in) :: arr_in
      real(dp), dimension(nrho), intent(out) :: arr_out
      logical, intent(in) :: axis_value

      integer :: is, k, mc, irho, n_fit
      real(dp) :: hs, rho, s, ds
      real(dp), allocatable :: splcoe(:, :)

      hs = 1.0_dp/real(ns - 1, dp)
      mc = min(m, m_smooth_max)
      allocate (splcoe(0:ns_s, ns))
      call smooth_axis_amplitude(mc, 0.0_dp, hs, arr_in, axis_value, splcoe(0, :), n_fit)
      call spl_reg(ns_s, ns, hs, splcoe)
      do irho = 1, nrho
         rho = real(irho - 1, dp)/real(nrho - 1, dp)
         s = rho**2
         is = max(0, min(ns - 1, int(s/hs)))
         ds = s - hs*real(is, dp)
         arr_out(irho) = splcoe(ns_s, is + 1)
         do k = ns_s - 1, 0, -1
            arr_out(irho) = splcoe(k, is + 1) + ds*arr_out(irho)
         end do
         if (mc > 0) arr_out(irho) = arr_out(irho)*rho**mc
      end do
   end subroutine s_to_rho_smooth

   subroutine s_to_rho_power_law(m, ns, nrho, i_anchor, arr_in, arr_out)
      !> Resamples one Fourier amplitude from the uniform s grid to the
      !> uniform rho = sqrt(s) grid, enforcing analytic regularity at the
      !> axis. Surfaces below i_anchor are discarded: the amplitude is
      !> continued to the axis as c(rho) = c_anchor*(rho/rho_anchor)**|m|
      !> (m clamped at 50), anchored at the innermost reliable surface.
      !> Outside the anchor the spline acts on c/rho**|m|, an even analytic
      !> function of rho, built only from the reliable surfaces. This is the
      !> booz_xform_to_boozer_chartmap continuation applied at the VMEC
      !> harmonic level, so both the Boozer and canonical transforms inherit
      !> a clean near-axis field from one place.
      use new_vmec_stuff_mod, only: ns_s

      integer, intent(in) :: m, ns, nrho, i_anchor
      real(dp), dimension(ns), intent(in) :: arr_in
      real(dp), dimension(nrho), intent(out) :: arr_out

      integer, parameter :: m_clamp = 50

      integer :: irho, is, k, mc, nsub
      real(dp) :: hs, hrho, s, s_anchor, ds, rho, rho_anchor
      real(dp), dimension(:, :), allocatable :: splcoe

      hs = 1.d0/dble(ns - 1)
      hrho = 1.d0/dble(nrho - 1)
      mc = min(m, m_clamp)
      s_anchor = hs*dble(i_anchor - 1)
      rho_anchor = sqrt(s_anchor)
      nsub = ns - i_anchor + 1

      allocate (splcoe(0:ns_s, nsub))

      if (mc > 0) then
         do is = i_anchor, ns
            rho = sqrt(hs*dble(is - 1))
            splcoe(0, is - i_anchor + 1) = arr_in(is)/rho**mc
         end do
      else
         splcoe(0, :) = arr_in(i_anchor:ns)
      end if

      call spl_reg(ns_s, nsub, hs, splcoe)

      do irho = 1, nrho
         rho = hrho*dble(irho - 1)
         if (rho < rho_anchor) then
            arr_out(irho) = splcoe(0, 1)*rho**mc
         else
            s = rho**2
            ds = (s - s_anchor)/hs
            is = max(0, min(nsub - 1, int(ds)))
            ds = (ds - dble(is))*hs
            is = is + 1
            arr_out(irho) = splcoe(ns_s, is)
            do k = ns_s - 1, 0, -1
               arr_out(irho) = splcoe(k, is) + ds*arr_out(irho)
            end do
            if (mc > 0) arr_out(irho) = arr_out(irho)*rho**mc
         end if
      end do

      deallocate (splcoe)
   end subroutine s_to_rho_power_law

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine determine_nheal_for_axis(m, ns, arr_in, nheal)
      !> Determines the number of first radial points, nheal, where data is
      !> replaced by extrapolation.
      !>
      !> Takes cosine harmonic amplitude of arr_in and checks the difference
      !> between the data value at point i and the value obtained by 3-rd
      !> order Lagrange polynomial extrapolation from the points i+1,i+2,i+3
      !> and i+4. If relative value exceeds given tolerance (parameter set
      !> to 30%) this point is regarded as "bad" so that amplitude values
      !> for all points with indices smaller than i are replaced by linear
      !> extrapolation from points i and i+1. Note that harmonic function at
      !> 60 points per period is extrapolated with relative error about
      !> 1e-4, therefore 30% is quite a large tolerance which is exceeded if
      !> there is noise in the data. Even with this high tolerance, some
      !> harmonics have to be extrapolated almost from the very edge. Those,
      !> however, have amplitudes about 8 orders of magnitude smaller than
      !> main harmonics and, therefore, play no role.
      !>
      !> input:
      !> ------
      !> m:
      !> ns:
      !> arr_in: real(dp) array (ns entries), data from which to
      !>   determine the number of points to extrapolate at the axis.
      !>
      !> output:
      !> -------
      !> nheal: integer, number of points to extrapolate at the axis.

      ! Lagrange polynomial stencil size for checking the data by extraplation:
      integer, parameter :: nplag = 4
      ! tolerance for Lagrange polynomial extrapolation by one point (to check if data is noisy):
      real(dp), parameter :: tol = 3.d-1
      real(dp), parameter :: tiny = 1.d-200
      ! 3-rd order Lagrange polynomial extrapolation coefficients from points (1,2,3,4) to point 0:
      real(dp), parameter, dimension(nplag) :: weight = (/4.d0, -6.d0, 4.d0, -1.d0/)

      integer, intent(in) :: m, ns
      integer, intent(out) :: nheal
      real(dp), dimension(ns), intent(in) :: arr_in

      integer :: is, ncheck

      real(dp) :: hs, rho, rho_nonzero, errmax

      real(dp), dimension(:), allocatable :: arr

      ! We check points which are away by more than 3 stencils from the edge:
      ncheck = ns - 3*nplag

      hs = 1.d0/dble(ns - 1)
      allocate (arr(ns))

      do is = 2, ns
         if (m > 0) then
            rho = sqrt(hs*dble(is - 1))
            rho_nonzero = max(rho**m, tiny)
            arr(is) = arr_in(is)/rho_nonzero
         else
            arr(is) = arr_in(is)
         end if
      end do

      nheal = 1
      do is = ncheck, 2, -1
         nheal = is
         errmax = maxval(abs(arr(is:is + nplag)))*tol
         if (abs(arr(is) - sum(arr(is + 1:is + nplag)*weight)) > errmax) then
            exit
         end if
      end do

      deallocate (arr)

   end subroutine determine_nheal_for_axis

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

   subroutine volume_and_B00(volume, B00)

      use new_vmec_stuff_mod, only: n_theta, n_phi, h_theta, h_phi, nper

      integer :: i_theta, i_phi
      real(dp) :: volume, B00
      real(dp) :: B3, B2, bmod2
      real(dp) :: s, theta, varphi, A_phi, A_theta, dA_phi_ds, dA_theta_ds, aiota, &
                  R, Z, alam, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, dl_ds, dl_dt, dl_dp, &
                  sqg, Bctrvr_vartheta, Bctrvr_varphi, &
                  Bcovar_s, Bcovar_vartheta, Bcovar_varphi

      s = 0.9999999999d0
      volume = 0.d0

      do i_theta = 0, n_theta - 2
         theta = h_theta*dble(i_theta)
         do i_phi = 0, n_phi - 2
            varphi = h_phi*dble(i_phi)

            call splint_vmec_data(s, theta, varphi, A_phi, A_theta, dA_phi_ds, dA_theta_ds, aiota, &
                                  R, Z, alam, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, dl_ds, dl_dt, dl_dp)

            volume = volume + R**2*dZ_dt
         end do
      end do

      volume = 0.5d0*abs(volume)*h_theta*h_phi*dble(nper)

      s = 1d-8
      theta = 0.d0
      B2 = 0.d0
      B3 = 0.d0
      do i_phi = 0, n_phi - 2
         varphi = h_phi*dble(i_phi)

         call vmec_field(s, theta, varphi, A_theta, A_phi, dA_theta_ds, dA_phi_ds, aiota, &
                         sqg, alam, dl_ds, dl_dt, dl_dp, Bctrvr_vartheta, Bctrvr_varphi, &
                         Bcovar_s, Bcovar_vartheta, Bcovar_varphi)

         bmod2 = Bctrvr_vartheta*Bcovar_vartheta + Bctrvr_varphi*Bcovar_varphi
         B2 = B2 + bmod2/Bctrvr_varphi
         B3 = B3 + bmod2*sqrt(bmod2)/Bctrvr_varphi
      end do

      B00 = B3/B2

   end subroutine volume_and_B00
end module spline_vmec_sub
