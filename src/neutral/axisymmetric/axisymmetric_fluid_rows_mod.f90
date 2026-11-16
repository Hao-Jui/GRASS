module axisymmetric_fluid_rows_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use stationary_metric_mod, only: stationary_point, circular_velocity
  implicit none
  private
  public :: evaluate_axisymmetric_fluid_rows, potential_variation_metric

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
end module axisymmetric_fluid_rows_mod
