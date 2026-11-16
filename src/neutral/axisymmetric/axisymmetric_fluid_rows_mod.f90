module axisymmetric_fluid_rows_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE
  use stationary_metric_mod, only: stationary_point, circular_velocity
  implicit none
  private
  public :: evaluate_axisymmetric_fluid_rows, potential_variation_metric, local_maps, prepare_local_maps, &
    background_of

  type local_maps
    real(wp) :: displacement(3,4) = 0._wp, metric(3,4) = 0._wp, fluid(3,3) = 0._wp, inverse(3,3) = 0._wp
    real(wp) :: inverse_fixed(2,2) = 0._wp, energy_metric(4) = 0._wp, energy_fluid(3) = 0._wp
    real(wp) :: n = 0._wp, h = 0._wp, ut = 0._wp, uphi = 0._wp, cs2 = 0._wp, energy = 0._wp, j = 0._wp
    real(wp) :: kappa_tilde = 0._wp, ell(2) = 0._wp, e = 0._wp, p = 0._wp
    logical :: active = .false.
  end type local_maps

contains

  ! Axisymmetric fluid rows with time dependence exp(s t), s=-i omega, from first jets.
  ! background(:,c): n, specific enthalpy, Omega; fluid(:,c): xi^r, xi^theta, v^r, v^theta,
  ! delta Omega, delta n, delta h; c=1,2,3 holds the value, d_r and d_theta.
  ! Rows: v^A-s xi^A (2), [delta beta+d_A(beta xi^A)]/(u^t sqrt(-g)) (1), delta j+xi^A d_A j (1),
  ! s delta q_A+d_A delta E+j d_A delta Omega+delta j d_A Omega (2), n delta h-h c_s^2 delta n (1).
  ! delta_energy returns the potential delta E of rows 5:6; delta_velocity returns delta u^a.
  subroutine evaluate_axisymmetric_fluid_rows(point, background, cs2, s, h, dh, fluid, rows, status, delta_energy, &
      delta_velocity)
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: background(3,3), cs2
    complex(wp), intent(in) :: s, h(4,4), dh(4,4,4), fluid(7,3)
    complex(wp), intent(out) :: rows(7)
    integer, intent(out) :: status
    complex(wp), intent(out), optional :: delta_energy, delta_velocity(4)
    real(wp) :: n, enthalpy, Omega, norm_u, u(4), uc(4), grad_log_ut(4), du(4,2), duc(4,2)
    real(wp) :: j, energy, grad_j(2), grad_energy(2), grad_rotation(2), grad_log_rootg(2), rotation
    complex(wp) :: huu, trace_h, flow, grad_flow(2), delta_u(4), delta_uc(4), delta_j, delta_E
    complex(wp) :: grad_delta_E(2)
    real(wp) :: nan
    integer :: a, c

    nan = ieee_value(1._wp, ieee_quiet_nan)
    rows = cmplx(nan, nan, wp)
    if (present(delta_velocity)) delta_velocity = rows(1:4)
    status = NEUTRAL_BAD_INPUT
    if (.not. all(ieee_is_finite(point%g)) .or. .not. all(ieee_is_finite(point%dg))) return
    if (.not. all(ieee_is_finite(point%gi)) .or. .not. all(ieee_is_finite(point%connection))) return
    if (.not. all(ieee_is_finite(background)) .or. .not. ieee_is_finite(cs2)) return
    if (.not. all(ieee_is_finite([real(s,wp), aimag(s)]))) return
    if (.not. all(ieee_is_finite(real(h,wp))) .or. .not. all(ieee_is_finite(aimag(h)))) return
    if (.not. all(ieee_is_finite(real(dh,wp))) .or. .not. all(ieee_is_finite(aimag(dh)))) return
    if (.not. all(ieee_is_finite(real(fluid,wp))) .or. .not. all(ieee_is_finite(aimag(fluid)))) return
    n = background(1,1); enthalpy = background(2,1); Omega = background(3,1)
    if (n < 0._wp .or. enthalpy <= 0._wp .or. cs2 < 0._wp) return
    call circular_velocity(point%g, point%dg, Omega, norm_u, u, uc, grad_log_ut)
    if (norm_u <= 0._wp) return
    rotation = u(1)*uc(4)
    do c = 2, 3
      grad_log_ut(c) = grad_log_ut(c)+rotation*background(3,c)
      du(:,c-1) = u*grad_log_ut(c)
      du(4,c-1) = du(4,c-1)+u(1)*background(3,c)
      duc(:,c-1) = matmul(point%dg(:,:,c), u)+matmul(point%g, du(:,c-1))
      grad_log_rootg(c-1) = 0._wp
      do a = 1, 4
        grad_log_rootg(c-1) = grad_log_rootg(c-1)+point%connection(a,a,c)
      end do
    end do
    j = enthalpy*uc(4)
    energy = enthalpy/u(1)
    grad_j = background(2,2:3)*uc(4)+enthalpy*duc(4,:)
    grad_energy = (background(2,2:3)-enthalpy*grad_log_ut(2:3))/u(1)
    grad_rotation = du(1,:)*uc(4)+u(1)*duc(4,:)
    huu = sum(u*matmul(h, u))
    trace_h = sum(point%gi*h)
    flow = 0.5_wp*huu+rotation*fluid(5,1)
    do c = 2, 3
      grad_flow(c-1) = 0.5_wp*sum(u*matmul(dh(:,:,c), u))+sum(du(:,c-1)*matmul(h, u))+ &
        grad_rotation(c-1)*fluid(5,1)+rotation*fluid(5,c)
    end do
    delta_u = [u(1)*flow, u(1)*fluid(3,1), u(1)*fluid(4,1), Omega*u(1)*flow+u(1)*fluid(5,1)]
    delta_uc = matmul(point%g, delta_u)+matmul(h, u)
    delta_j = fluid(7,1)*uc(4)+enthalpy*delta_uc(4)
    delta_E = fluid(7,1)/u(1)-energy*flow
    grad_delta_E = (fluid(7,2:3)-fluid(7,1)*grad_log_ut(2:3))/u(1)-grad_energy*flow-energy*grad_flow
    rows(1:2) = fluid(3:4,1)-s*fluid(1:2,1)
    ! Divided by u^t sqrt(-g), never by n: finite as n -> 0 at the surface.
    rows(3) = fluid(6,1)+n*(flow+0.5_wp*trace_h)+n*(fluid(1,2)+fluid(2,3))+ &
      sum(fluid(1:2,1)*(background(1,2:3)+n*(grad_log_ut(2:3)+grad_log_rootg)))
    rows(4) = delta_j+sum(fluid(1:2,1)*grad_j)
    rows(5:6) = s*(fluid(7,1)*uc(2:3)+enthalpy*delta_uc(2:3))+grad_delta_E+j*fluid(5,2:3)+ &
      delta_j*background(3,2:3)
    rows(7) = n*fluid(7,1)-enthalpy*cs2*fluid(6,1)
    if (present(delta_energy)) delta_energy = delta_E
    if (present(delta_velocity)) delta_velocity = delta_u
    status = NEUTRAL_OK
  end subroutine evaluate_axisymmetric_fluid_rows

  ! Metric perturbation of the circular line element from the variations of its four
  ! potentials (gamma, rho, tau, omega); delta_potentials(:,c) holds the value, d_r and d_theta.
  ! ddh returns the meridional second jets ddh(:,:,c,d), c,d = r,theta (others zero), from
  ! second(:,1:3) = d_rr, d_rtheta, d_thetatheta of the potential variations (zero if absent).
  pure subroutine potential_variation_metric(point, delta_potentials, h, dh, second, ddh)
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: delta_potentials(4,3)
    complex(wp), intent(out) :: h(4,4), dh(4,4,4)
    real(wp), intent(in), optional :: second(4,3)
    complex(wp), intent(out), optional :: ddh(4,4,4,4)
    real(wp) :: basis(4,4,4), dbasis(4,4,4,2), variation(4,3), drag_block, ddrag_block(2)
    real(wp) :: ddbasis(4,4,4,2,2), second_variation(4,3), dddrag_block(2,2)
    integer :: k, c, d, j

    ! Factor variations multiplying A, B, C and the dragging derivative of the B block.
    variation(1,:) = delta_potentials(1,:)+delta_potentials(2,:)
    variation(2,:) = delta_potentials(1,:)-delta_potentials(2,:)
    variation(3,:) = 2._wp*delta_potentials(3,:)
    variation(4,:) = delta_potentials(4,:)
    drag_block = point%g(1,4)**2/point%g(4,4)
    ddrag_block = (2._wp*point%g(1,4)*point%dg(1,4,2:3)-drag_block*point%dg(4,4,2:3))/point%g(4,4)
    basis = 0._wp; dbasis = 0._wp
    basis(1,1,1) = point%g(1,1)-drag_block
    dbasis(1,1,1,:) = point%dg(1,1,2:3)-ddrag_block
    basis(1,1,2) = drag_block; dbasis(1,1,2,:) = ddrag_block
    basis(1,4,2) = point%g(1,4); dbasis(1,4,2,:) = point%dg(1,4,2:3)
    basis(4,4,2) = point%g(4,4); dbasis(4,4,2,:) = point%dg(4,4,2:3)
    basis(2,2,3) = point%g(2,2); dbasis(2,2,3,:) = point%dg(2,2,2:3)
    basis(3,3,3) = point%g(3,3); dbasis(3,3,3,:) = point%dg(3,3,2:3)
    basis(1,1,4) = -2._wp*point%g(1,4); dbasis(1,1,4,:) = -2._wp*point%dg(1,4,2:3)
    basis(1,4,4) = -point%g(4,4); dbasis(1,4,4,:) = -point%dg(4,4,2:3)
    basis(4,1,:) = basis(1,4,:); dbasis(4,1,:,:) = dbasis(1,4,:,:)
    h = 0._wp; dh = 0._wp
    do k = 1, 4
      h = h+basis(:,:,k)*variation(k,1)
      do c = 2, 3
        dh(:,:,c) = dh(:,:,c)+dbasis(:,:,k,c-1)*variation(k,1)+basis(:,:,k)*variation(k,c)
      end do
    end do
    if (.not. present(ddh)) return
    second_variation = 0._wp
    if (present(second)) then
      second_variation(1,:) = second(1,:)+second(2,:)
      second_variation(2,:) = second(1,:)-second(2,:)
      second_variation(3,:) = 2._wp*second(3,:)
      second_variation(4,:) = second(4,:)
    end if
    ! From drag_block g44 = g14**2 differentiated twice.
    do c = 1, 2
      do d = 1, 2
        dddrag_block(c,d) = (2._wp*point%dg(1,4,c+1)*point%dg(1,4,d+1)+2._wp*point%g(1,4)*point%ddg(1,4,c+1,d+1)- &
          ddrag_block(c)*point%dg(4,4,d+1)-ddrag_block(d)*point%dg(4,4,c+1)- &
          drag_block*point%ddg(4,4,c+1,d+1))/point%g(4,4)
      end do
    end do
    ddbasis = 0._wp
    ddbasis(1,1,1,:,:) = point%ddg(1,1,2:3,2:3)-dddrag_block
    ddbasis(1,1,2,:,:) = dddrag_block
    ddbasis(1,4,2,:,:) = point%ddg(1,4,2:3,2:3)
    ddbasis(4,4,2,:,:) = point%ddg(4,4,2:3,2:3)
    ddbasis(2,2,3,:,:) = point%ddg(2,2,2:3,2:3)
    ddbasis(3,3,3,:,:) = point%ddg(3,3,2:3,2:3)
    ddbasis(1,1,4,:,:) = -2._wp*point%ddg(1,4,2:3,2:3)
    ddbasis(1,4,4,:,:) = -point%ddg(4,4,2:3,2:3)
    ddbasis(4,1,:,:,:) = ddbasis(1,4,:,:,:)
    ddh = 0._wp
    do k = 1, 4
      do c = 2, 3
        do d = 2, 3
          j = c+d-3
          ddh(:,:,c,d) = ddh(:,:,c,d)+ddbasis(:,:,k,c-1,d-1)*variation(k,1)+dbasis(:,:,k,c-1)*variation(k,d)+ &
            dbasis(:,:,k,d-1)*variation(k,c)+basis(:,:,k)*second_variation(k,j)
        end do
      end do
    end do
  end subroutine potential_variation_metric

  function background_of(maps) result(background)
    use para_mod, only: Omega_e
    type(local_maps), intent(in) :: maps
    real(wp) :: background(3,3)
    background = 0._wp
    background(1,:) = [maps%n, maps%n/maps%cs2*maps%ell(1), maps%n/maps%cs2*maps%ell(2)]
    background(2,:) = [maps%h, maps%h*maps%ell(1), maps%h*maps%ell(2)]
    background(3,1) = Omega_e
  end function background_of

  ! Linear maps of rows 3, 4, 7 (and delta E) at one point of the uniform background with stored or
  ! first-integral log enthalpy log_h: grad H = grad ln u^t, grad n = (n/cs2) grad H. Columns:
  ! displacement jets (xi^r, xi^theta, d_r xi^r, d_theta xi^theta), potential values (gamma, rho,
  ! tau, omega), fluid (delta n, delta h, delta Omega). maps%e, maps%p hold the background e, p.
  ! adiabatic_index replaces dp/de in row 7 by Gamma1 p/(e+p), grad n unchanged (wrong variant only).
  subroutine prepare_local_maps(point, log_h, maps, status, adiabatic_index)
    use para_mod, only: Omega_e, enthalpy_min, MB, KSCALE, C
    use eos_mod, only: pe_at_h, p_at_e_dual, n0_at_e
    use ad_mod, only: dual, dual_var
    use lapack_interfaces_mod, only: dgesv
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: log_h
    type(local_maps), intent(out) :: maps
    integer, intent(out) :: status
    real(wp), intent(in), optional :: adiabatic_index
    type(dual) :: pressure_dual
    real(wp) :: pres, ep, norm_u, u(4), uc(4), grad_log_ut(4), dpot(4,3), scaled(3,3), rhs(3,3), row_w(3), col_w(3)
    real(wp) :: row_cs2
    complex(wp) :: rows(7), fluid(7,3), hm(4,4), dhm(4,4,4), zero_h(4,4), zero_dh(4,4,4), energy
    integer :: k, pivots(3), info

    status = NEUTRAL_BAD_INPUT
    call pe_at_h(max(log_h, enthalpy_min), pres, ep)
    pressure_dual = p_at_e_dual(dual_var(ep))
    maps%cs2 = pressure_dual%der
    maps%n = n0_at_e(ep)*MB*KSCALE*C**2
    maps%h = exp(max(log_h, enthalpy_min))
    maps%e = ep; maps%p = pres
    if (.not. all(ieee_is_finite([maps%cs2, maps%n, maps%h]))) return
    if (maps%cs2 <= 0._wp .or. maps%n <= 0._wp) return
    row_cs2 = maps%cs2
    if (present(adiabatic_index)) then
      if (.not. ieee_is_finite(adiabatic_index) .or. adiabatic_index <= 1._wp) return
      row_cs2 = adiabatic_index*pres/(ep+pres)
    end if
    call circular_velocity(point%g, point%dg, Omega_e, norm_u, u, uc, grad_log_ut)
    if (norm_u <= 0._wp) return
    maps%ut = u(1); maps%uphi = uc(4); maps%ell = grad_log_ut(2:3)
    maps%energy = maps%h/u(1); maps%j = maps%h*uc(4)
    maps%kappa_tilde = maps%h*u(1)*(point%g(4,4)+uc(4)**2*(1._wp-maps%cs2))
    zero_h = 0._wp; zero_dh = 0._wp
    do k = 1, 4
      fluid = 0._wp
      select case (k)
      case (1); fluid(1,1) = 1._wp
      case (2); fluid(2,1) = 1._wp
      case (3); fluid(1,2) = 1._wp
      case (4); fluid(2,3) = 1._wp
      end select
      call evaluate_axisymmetric_fluid_rows(point, background_of(maps), row_cs2, (0._wp, 0._wp), zero_h, zero_dh, &
        fluid, rows, status)
      if (status /= NEUTRAL_OK) return
      maps%displacement(:,k) = real(rows([3,4,7]), wp)
      dpot = 0._wp; dpot(k,1) = 1._wp
      call potential_variation_metric(point, dpot, hm, dhm)
      fluid = 0._wp
      call evaluate_axisymmetric_fluid_rows(point, background_of(maps), row_cs2, (0._wp, 0._wp), hm, dhm, &
        fluid, rows, status, energy)
      if (status /= NEUTRAL_OK) return
      maps%metric(:,k) = real(rows([3,4,7]), wp)
      maps%energy_metric(k) = real(energy, wp)
    end do
    do k = 1, 3
      fluid = 0._wp
      select case (k)
      case (1); fluid(6,1) = 1._wp
      case (2); fluid(7,1) = 1._wp
      case (3); fluid(5,1) = 1._wp
      end select
      call evaluate_axisymmetric_fluid_rows(point, background_of(maps), row_cs2, (0._wp, 0._wp), zero_h, zero_dh, &
        fluid, rows, status, energy)
      if (status /= NEUTRAL_OK) return
      maps%fluid(:,k) = real(rows([3,4,7]), wp)
      maps%energy_fluid(k) = real(energy, wp)
    end do
    ! Inverse with delta n = n a, delta h = h f and rows 3, 7 divided by n, n h: O(1) entries.
    status = NEUTRAL_LINEAR_FAILURE
    col_w = [maps%n, maps%h, 1._wp]
    row_w = [1._wp/maps%n, 1._wp, 1._wp/(maps%n*maps%h)]
    do k = 1, 3
      scaled(:,k) = row_w*maps%fluid(:,k)*col_w(k)
    end do
    rhs = 0._wp
    do k = 1, 3
      rhs(k,k) = 1._wp
    end do
    call dgesv(3, 3, scaled, 3, pivots, rhs, 3, info)
    if (info /= 0) return
    do k = 1, 3
      maps%inverse(k,:) = col_w(k)*rhs(k,:)*row_w
    end do
    scaled(1:2,1:2) = reshape([row_w(1)*maps%fluid(1,1)*col_w(1), row_w(3)*maps%fluid(3,1)*col_w(1), &
      row_w(1)*maps%fluid(1,2)*col_w(2), row_w(3)*maps%fluid(3,2)*col_w(2)], [2,2])
    rhs(1:2,1:2) = reshape([1._wp, 0._wp, 0._wp, 1._wp], [2,2])
    call dgesv(2, 2, scaled(1:2,1:2), 2, pivots, rhs(1:2,1:2), 2, info)
    if (info /= 0) return
    do k = 1, 2
      maps%inverse_fixed(k,:) = col_w(k)*rhs(k,1:2)*[row_w(1), row_w(3)]
    end do
    if (.not. all(ieee_is_finite(maps%inverse)) .or. .not. all(ieee_is_finite(maps%inverse_fixed))) return
    maps%active = .true.
    status = NEUTRAL_OK
  end subroutine prepare_local_maps
end module axisymmetric_fluid_rows_mod
