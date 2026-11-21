module potential_closure_mod
  ! Role: dynamical modes and verification only; the zero-frequency stability boundary is located by the neutral solver (neutral_constraint_mod).
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry, circular_velocity, &
    trace_reversed_stress
  use qnm_metric_rows_mod, only: PAIR_FIRST, PAIR_SECOND
  implicit none
  private
  public :: potential_point, prepare_potential_point, evaluate_potential_closure, rigid_admission

  ! IL92 potential closure (V = delta p/H) for a rigidly rotating cold barotrope (A_a = 0), time
  ! factor lambda (d_t -> lambda) and azimuthal number m, s = -i u^t (lambda+i m Omega).
  type potential_point
    type(stationary_point) :: geometry
    complex(wp) :: lambda = (0._wp, 0._wp), s = (0._wp, 0._wp), determinant = (0._wp, 0._wp)
    complex(wp) :: inverse(4,4) = (0._wp, 0._wp)
    real(wp) :: Omega = 0._wp, enthalpy = 0._wp, kappa2 = 0._wp, margin = 0._wp
    real(wp) :: velocity_gradient(4,4) = 0._wp, pressure_gradient(4) = 0._wp
    real(wp) :: vorticity(4) = 0._wp, rotation_vector(4) = 0._wp
    integer :: m_mode = 0
  end type potential_point

  complex(wp), parameter :: ii = (0._wp, 1._wp)

contains

  ! Background point, rest-space inverse Q^ab (IL24) and admission. velocity_gradient(a,b) =
  ! grad_b u_a; vorticity IL22 and rotation_vector IL23 with epsilon^{t r theta phi} = +1/sqrt(-g).
  ! poles, projectors and pole_count (pass all three) give the exact partial fractions of the coded inverse,
  ! Q = sum_k projectors(:,:,k)/(s-poles(k)), independent of lambda and returned also when lambda is refused:
  ! with N(s) = s^2 q-2 v r^T-i s X (the numerator below) and det = s(s^2-c), c = 2 r.v, the poles are 0, +-sqrt(c)
  ! and the residues N(0)/(-c), N(+-sqrt(c))/(2c); one pole (q at s = 0) when v = r = 0. pole_count = 0: no such form.
  subroutine prepare_potential_point(r, mu, potentials, Omega, m_mode, lambda, e, p, cs2, point, status, poles, &
      projectors, pole_count)
    real(wp), intent(in) :: r, mu, potentials(4,6), Omega, e, p, cs2
    integer, intent(in) :: m_mode
    complex(wp), intent(in) :: lambda
    type(potential_point), intent(out) :: point
    integer, intent(out) :: status
    real(wp), intent(out), optional :: poles(3)
    complex(wp), intent(out), optional :: projectors(4,4,3)
    integer, intent(out), optional :: pole_count
    real(wp) :: norm_u, partial_u(4,4), root, varpi, unit_phi(4), unit_phi_low(4), rest_epsilon(4,4)
    real(wp) :: vorticity_low(4), rotation_low(4), restricted(4,4), rotation_dot, nan, sign, pole, linear_term
    integer :: a, b, c, d

    nan = ieee_value(1._wp, ieee_quiet_nan)
    point%inverse = cmplx(nan, nan, wp)
    point%determinant = cmplx(nan, nan, wp)
    if (present(pole_count)) then
      pole_count = 0; poles = nan; projectors = cmplx(nan, nan, wp)
    end if
    status = NEUTRAL_BAD_INPUT
    if (.not. all(ieee_is_finite(potentials))) return
    if (.not. all(ieee_is_finite([r, mu, Omega, e, p, cs2, real(lambda,wp), aimag(lambda)]))) return
    if (r <= 0._wp .or. abs(mu) >= 1._wp .or. p < 0._wp) return
    if (e+p <= 0._wp .or. cs2 <= 0._wp) return
    call prepare_point_geometry(r, mu, potentials, point%geometry)
    associate(geo => point%geometry)
      geo%e = e; geo%p = p; geo%cs2 = cs2; geo%fluid = .true.
      geo%density_response = (e+p)/cs2
      geo%m_mode = m_mode
      call circular_velocity(geo%g, geo%dg, Omega, norm_u, geo%u, geo%uc, geo%grad_log_ut)
      if (norm_u <= 0._wp) return
      point%Omega = Omega; point%m_mode = m_mode; point%lambda = lambda
      point%enthalpy = e+p
      point%s = -ii*geo%u(1)*(lambda+ii*real(m_mode,wp)*Omega)
      ! Rigid rotation: d_b u_a = (d_b g_ac) u^c + u_a d_b log u^t; IL3 gives grad p = H grad log u^t.
      do b = 1, 4
        partial_u(:,b) = matmul(geo%dg(:,:,b), geo%u)+geo%uc*geo%grad_log_ut(b)
        point%velocity_gradient(:,b) = partial_u(:,b)-matmul(geo%uc, geo%connection(:,b,:))
      end do
      point%pressure_gradient = point%enthalpy*geo%grad_log_ut
      root = sqrt(-(geo%g(1,1)*geo%g(4,4)-geo%g(1,4)**2)*geo%g(2,2)*geo%g(3,3))
      point%vorticity = 0._wp; point%rotation_vector = 0._wp; rest_epsilon = 0._wp
      varpi = sqrt(geo%g(1,4)**2-geo%g(1,1)*geo%g(4,4))
      restricted = geo%gi
      do a = 1, 4
        restricted(:,a) = restricted(:,a)+geo%u*geo%u(a)
      end do
      unit_phi = matmul(restricted, geo%g(:,4))/(varpi*geo%u(1))
      unit_phi_low = matmul(geo%g, unit_phi)
      do a = 1, 4
        do b = 1, 4
          do c = 1, 4
            do d = 1, 4
              sign = permutation_sign(a, b, c, d)/root
              if (sign == 0._wp) cycle
              point%vorticity(a) = point%vorticity(a)+sign*geo%uc(b)*partial_u(d,c)
              point%rotation_vector(a) = point%rotation_vector(a)+0.5_wp*geo%u(1)*sign*geo%uc(b)* &
                (geo%dg(d,1,c)+Omega*geo%dg(d,4,c))
              rest_epsilon(a,b) = rest_epsilon(a,b)+sign*unit_phi_low(c)*geo%uc(d)
            end do
          end do
        end do
      end do
      vorticity_low = matmul(geo%g, point%vorticity)
      rotation_low = matmul(geo%g, point%rotation_vector)
      point%kappa2 = dot_product(point%vorticity, vorticity_low)
      rotation_dot = dot_product(point%rotation_vector, vorticity_low)
      if (present(pole_count)) then
        if (all(point%vorticity == 0._wp) .and. all(point%rotation_vector == 0._wp)) then
          pole_count = 1
          poles = 0._wp; projectors = 0._wp
          projectors(:,:,1) = restricted
        else if (rotation_dot > 0._wp) then
          pole_count = 3
          pole = sqrt(2._wp*rotation_dot)
          poles = [0._wp, pole, -pole]
          do a = 1, 4
            do b = 1, 4
              linear_term = unit_phi(a)*sum(rest_epsilon(b,:)*vorticity_low)- &
                2._wp*unit_phi(b)*sum(rest_epsilon(a,:)*rotation_low)
              projectors(a,b,1) = point%vorticity(a)*point%rotation_vector(b)/rotation_dot
              projectors(a,b,2) = 0.5_wp*(restricted(a,b)-projectors(a,b,1)-ii*linear_term/pole)
              projectors(a,b,3) = 0.5_wp*(restricted(a,b)-projectors(a,b,1)+ii*linear_term/pole)
            end do
          end do
        end if
      end if
      call rigid_admission(point%s, point%kappa2, status, point%margin)
      if (status /= NEUTRAL_OK) return
      associate(s => point%s)
        point%determinant = s**3-2._wp*s*rotation_dot
        do a = 1, 4
          do b = 1, 4
            point%inverse(a,b) = (s*s*restricted(a,b)-2._wp*point%vorticity(a)*point%rotation_vector(b)- &
              ii*s*unit_phi(a)*sum(rest_epsilon(b,:)*vorticity_low)+ &
              2._wp*ii*s*unit_phi(b)*sum(rest_epsilon(a,:)*rotation_low))/point%determinant
          end do
        end do
      end associate
    end associate
    status = NEUTRAL_BAD_INPUT
    if (.not. all(ieee_is_finite(real(point%inverse,wp))) .or. .not. all(ieee_is_finite(aimag(point%inverse)))) then
      point%inverse = cmplx(nan, nan, wp)
      return
    end if
    status = NEUTRAL_OK
  end subroutine prepare_potential_point

  ! Pointwise closure of metric jets (values from jets(1,:), gradient from evaluate_qnm_metric_rows)
  ! and V jets (value, d_r, d_theta): force F_a (IL10), delta u^a (IL27), delta rho and delta p
  ! (IL28-29), the trace-reversed stress delta(T_ab-g_ab T/2), the R30 flux H Q^ab W_b and its
  ! zeroth-order terms source(1) = s H^2/K V+s H q^ab h_ab/2, source(2) = -(grad_a p) Q^ab W_b.
  subroutine evaluate_potential_closure(point, jets, metric_gradient, potential_jets, force, velocity, &
      density, pressure, stress, flux, source, status)
    type(potential_point), intent(in) :: point
    complex(wp), intent(in) :: jets(6,10), metric_gradient(4,4,4), potential_jets(3)
    complex(wp), intent(out) :: force(4), velocity(4), density, pressure, stress(4,4), flux(4), source(2)
    integer, intent(out) :: status
    complex(wp) :: h(4,4), huu, transport(4), shear(4), bracket(4), gradient(4), w(4), stress_imaginary(4,4)
    complex(wp), parameter :: zero4(4) = (0._wp, 0._wp), zero44(4,4) = (0._wp, 0._wp)
    real(wp) :: nan, velocity_up(4,4)
    integer :: a, b, c, k

    nan = ieee_value(1._wp, ieee_quiet_nan)
    force = cmplx(nan, nan, wp); velocity = force; flux = force; source = force(1:2)
    density = force(1); pressure = force(1); stress = cmplx(nan, nan, wp)
    status = NEUTRAL_BAD_INPUT
    if (.not. all(ieee_is_finite(real(point%inverse,wp))) .or. .not. all(ieee_is_finite(aimag(point%inverse)))) return
    if (.not. all(ieee_is_finite(real(jets,wp))) .or. .not. all(ieee_is_finite(aimag(jets)))) return
    if (.not. all(ieee_is_finite(real(metric_gradient,wp))) .or. &
      .not. all(ieee_is_finite(aimag(metric_gradient)))) return
    if (.not. all(ieee_is_finite(real(potential_jets,wp))) .or. .not. all(ieee_is_finite(aimag(potential_jets)))) return
    associate(geo => point%geometry, Q => point%inverse)
      do k = 1, 10
        h(PAIR_FIRST(k),PAIR_SECOND(k)) = jets(1,k); h(PAIR_SECOND(k),PAIR_FIRST(k)) = jets(1,k)
      end do
      huu = dot_product(geo%u, matmul(h, geo%u))
      ! grad_c u^d = g^de grad_c u_e, stored (d,c).
      velocity_up = matmul(geo%gi, point%velocity_gradient)
      do b = 1, 4
        transport(b) = 0._wp; shear(b) = 0._wp
        do c = 1, 4
          transport(b) = transport(b)+geo%u(c)*(sum(metric_gradient(b,:,c)*geo%u)+sum(h(b,:)*velocity_up(:,c)))
          shear(b) = shear(b)+geo%u(c)*sum(metric_gradient(c,:,b)*geo%u)
        end do
      end do
      bracket = -transport+0.5_wp*shear
      ! F_a = q_a^b bracket_b - h_uu a_a, with a_a = -d_a log u^t.
      force = bracket+geo%uc*sum(geo%u*bracket)+huu*geo%grad_log_ut
      gradient = [point%lambda*potential_jets(1), potential_jets(2), potential_jets(3), &
        ii*real(point%m_mode,wp)*potential_jets(1)]
      w = gradient-force
      velocity = ii*matmul(Q, w)+0.5_wp*geo%u*huu
      pressure = point%enthalpy*potential_jets(1)
      density = geo%density_response*potential_jets(1)
      call trace_reversed_stress(geo, real(density,wp), real(pressure,wp), velocity, h, stress)
      call trace_reversed_stress(geo, aimag(density), aimag(pressure), zero4, zero44, stress_imaginary)
      stress = stress+ii*stress_imaginary
      flux = point%enthalpy*matmul(Q, w)
      source(1) = point%s*density+0.5_wp*point%s*point%enthalpy*sum((geo%gi+spread(geo%u,2,4)*spread(geo%u,1,4))*h)
      source(2) = -sum(point%pressure_gradient*matmul(Q, w))
    end associate
    if (.not. all(ieee_is_finite(real(stress,wp))) .or. .not. all(ieee_is_finite(aimag(stress)))) then
      stress = cmplx(nan, nan, wp)
      return
    end if
    status = NEUTRAL_OK
  end subroutine evaluate_potential_closure

  ! Rigid cold admission (records/qnm/fullgr_design.md:33-35,69): refuses s^2 in the real segment
  ! [0,kappa^2]; margin = dist(s^2,[0,kappa^2])/|s(s^2-kappa^2)|.
  subroutine rigid_admission(s, kappa2, status, margin)
    complex(wp), intent(in) :: s
    real(wp), intent(in) :: kappa2
    integer, intent(out) :: status
    real(wp), intent(out), optional :: margin
    complex(wp) :: s2
    real(wp) :: distance

    if (present(margin)) margin = ieee_value(1._wp, ieee_quiet_nan)
    status = NEUTRAL_BAD_INPUT
    if (.not. all(ieee_is_finite([real(s,wp), aimag(s), kappa2])) .or. kappa2 < 0._wp) return
    status = NEUTRAL_DEGENERATE
    if (aimag(s) == 0._wp .and. real(s,wp)**2 <= kappa2) return
    s2 = s*s
    if (real(s2,wp) < 0._wp) then
      distance = abs(s2)
    else if (real(s2,wp) > kappa2) then
      distance = abs(s2-kappa2)
    else
      distance = abs(aimag(s2))
    end if
    if (present(margin)) margin = distance/abs(s*(s2-kappa2))
    status = NEUTRAL_OK
  end subroutine rigid_admission

  real(wp) function permutation_sign(a, b, c, d)
    integer, intent(in) :: a, b, c, d
    integer :: p(4), i, j

    p = [a, b, c, d]
    permutation_sign = 1._wp
    do i = 1, 3
      do j = i+1, 4
        if (p(i) == p(j)) then
          permutation_sign = 0._wp
          return
        end if
        if (p(i) > p(j)) permutation_sign = -permutation_sign
      end do
    end do
  end function permutation_sign
end module potential_closure_mod
