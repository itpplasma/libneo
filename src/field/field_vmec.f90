module field_vmec
    !> VMEC equilibrium field evaluation.
    !> Uses libneo VMEC splines directly (no additional splining needed).

    use, intrinsic :: iso_fortran_env, only: dp => real64
    use field_base, only: magnetic_field_t
    use libneo_coordinates, only: coordinate_system_t, vmec_coordinate_system_t, &
                                  make_vmec_coordinate_system

    implicit none

    type, extends(magnetic_field_t) :: vmec_field_t
    contains
        procedure :: evaluate => vmec_evaluate
        procedure :: evaluate_rho => vmec_evaluate_rho
        procedure :: evaluate_cart => vmec_evaluate_cart
    end type vmec_field_t

contains

    subroutine vmec_evaluate(self, x, Acov, hcov, Bmod, sqgBctr)
        !> Evaluate magnetic field from VMEC equilibrium.
        !> x = (s, theta, phi) where s = normalized toroidal flux.
        !> Returns covariant components in (s, theta, phi) coordinates.
        use spline_vmec_sub, only: splint_vmec_data, compute_field_components

        class(vmec_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: Acov(3), hcov(3), Bmod
        real(dp), intent(out), optional :: sqgBctr(3)

        real(dp) :: Acov_vartheta, Acov_varphi
        real(dp) :: dA_theta_ds, dA_phi_ds, Bctr_vartheta, Bctr_varphi
        real(dp) :: aiota, sqg, alam, dl_ds, dl_dt, dl_dp
        real(dp) :: Bcov_s, Bcov_vartheta, Bcov_varphi
        real(dp) :: s
        real(dp) :: R, Z, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp

        s = x(1)

        call splint_vmec_data(s, x(2), x(3), Acov_varphi, Acov_vartheta, &
                              dA_phi_ds, dA_theta_ds, aiota, R, Z, alam, &
                              dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, &
                              dl_ds, dl_dt, dl_dp)

        call compute_field_components(R, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, &
                                      dA_theta_ds, dA_phi_ds, dl_ds, dl_dt, dl_dp, &
                                      sqg, Bctr_vartheta, Bctr_varphi, Bcov_s, &
                                      Bcov_vartheta, Bcov_varphi)

        Acov(1) = Acov_vartheta * dl_ds
        Acov(2) = Acov_vartheta * (1d0 + dl_dt)
        Acov(3) = Acov_varphi + Acov_vartheta * dl_dp

        Bmod = sqrt(Bctr_vartheta * Bcov_vartheta + Bctr_varphi * Bcov_varphi)

        hcov(1) = (Bcov_s + Bcov_vartheta * dl_ds) / Bmod
        hcov(2) = Bcov_vartheta * (1d0 + dl_dt) / Bmod
        hcov(3) = (Bcov_varphi + Bcov_vartheta * dl_dp) / Bmod

        if (present(sqgBctr)) then
            error stop "sqgBctr not implemented in vmec_field_t"
        end if
    end subroutine vmec_evaluate

    !> evaluate at x = (rho = sqrt(s), theta, phi) with covariant components there, which
    !> are finite on the axis.
    subroutine vmec_evaluate_rho(self, x, Acov, hcov, Bmod)
        class(vmec_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: Acov(3), hcov(3), Bmod

        if (x(1) == 0.0_dp) then
            call evaluate_axis(x(2), x(3), Acov, hcov, Bmod)
        else
            call self%evaluate([x(1)**2, x(2), x(3)], Acov, hcov, Bmod)
            Acov(1) = Acov(1)*2.0_dp*x(1)
            hcov(1) = hcov(1)*2.0_dp*x(1)
        end if
    end subroutine vmec_evaluate_rho

    !> evaluate_rho with Cartesian components of A and h.
    subroutine vmec_evaluate_cart(self, x, A_cart, h_cart, Bmod)
        class(vmec_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: A_cart(3), h_cart(3), Bmod

        real(dp), parameter :: HALF_PI = acos(0.0_dp)
        type(vmec_coordinate_system_t) :: coords
        real(dp) :: position(3), e(3, 3), e_side(3, 3), dual(3, 3)
        real(dp) :: Acov(3), hcov(3), A_side(3), h_side(3)

        call coords%cart_and_rho_basis(x, position, e)
        call self%evaluate_rho(x, Acov, hcov, Bmod)
        if (x(1) == 0.0_dp) then
            ! e_theta vanishes. The radial line a quarter turn further replaces it.
            associate (x_side => [x(1), x(2) + HALF_PI, x(3)])
                call coords%cart_and_rho_basis(x_side, position, e_side)
                call self%evaluate_rho(x_side, A_side, h_side, Bmod)
            end associate
            e(:, 2) = e_side(:, 1)
            Acov(2) = A_side(1)
            hcov(2) = h_side(1)
        end if
        dual(:, 1) = cross(e(:, 2), e(:, 3))
        dual(:, 2) = cross(e(:, 3), e(:, 1))
        dual(:, 3) = cross(e(:, 1), e(:, 2))
        dual = dual/dot_product(e(:, 1), dual(:, 1))
        A_cart = matmul(dual, Acov)
        h_cart = matmul(dual, hcov)
    end subroutine vmec_evaluate_cart

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)

        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    !> The limit of the covariant components in (rho, theta, phi) on the axis. There
    !> e_theta = 0, so that B = B^phi e_phi, and sqrt(g)/rho does not depend on theta. It is
    !> R (b_R a_Z - a_R b_Z) with the derivatives a and b of the position by rho at
    !> theta = 0 and pi/2.
    subroutine evaluate_axis(theta, phi, Acov, hcov, Bmod)
        use spline_vmec_sub, only: splint_vmec_data_rho

        real(dp), intent(in) :: theta, phi
        real(dp), intent(out) :: Acov(3), hcov(3), Bmod

        real(dp), parameter :: HALF_PI = acos(0.0_dp)
        real(dp) :: angle(3), e_rho(2, 3), e_phi(3), Bctr_phi, A_theta, dA_theta_ds
        real(dp) :: dA_phi_ds, aiota, R, Z, alam, dR_dt, dZ_dt, dl_drho, dl_dt, dl_dp
        integer :: i

        angle = [0.0_dp, HALF_PI, theta]
        do i = 1, 3
            call splint_vmec_data_rho(0.0_dp, angle(i), phi, Acov(3), A_theta, dA_phi_ds, &
                                      dA_theta_ds, aiota, R, Z, alam, e_rho(1, i), dR_dt, &
                                      e_phi(1), e_rho(2, i), dZ_dt, e_phi(3), dl_drho, &
                                      dl_dt, dl_dp)
        end do
        e_phi(2) = R
        Acov(1:2) = 0.0_dp

        ! ds = 2 rho drho.
        Bctr_phi = 2.0_dp*dA_theta_ds/ &
                   (R*(e_rho(1, 2)*e_rho(2, 1) - e_rho(1, 1)*e_rho(2, 2)))
        Bmod = abs(Bctr_phi)*norm2(e_phi)
        hcov = [dot_product(e_rho(:, 3), e_phi([1, 3])), 0.0_dp, &
                dot_product(e_phi, e_phi)]*Bctr_phi/Bmod
    end subroutine evaluate_axis

    subroutine create_vmec_field(field)
        !> Create VMEC field with VMEC coordinate system.
        type(vmec_field_t), intent(out) :: field

        call make_vmec_coordinate_system(field%coords)
    end subroutine create_vmec_field

end module field_vmec
