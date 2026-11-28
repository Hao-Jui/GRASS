module stationary_metric_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use toolkit_mod, only: max_or_nan
  use lapack_interfaces_mod, only: dgetrf, dgetrs
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE
  implicit none
  private
  public :: stationary_point, prepare_stationary_point, prepare_point_geometry, circular_velocity, &
    stationary_response, trace_reversed_stress, linearized_ricci

  type stationary_point
    real(wp) :: g(4,4), gi(4,4), dg(4,4,4), ddg(4,4,4,4)
    real(wp) :: dgi(4,4,4), connection(4,4,4)
    real(wp) :: u(4), uc(4), grad_log_ut(4), e, p, cs2, sigma_ut
    real(wp) :: density_response = 0._wp
    real(wp) :: mu
    real(wp) :: euler_lu(4,4)
    real(wp) :: h_basis_tt, dh_basis_tt(4), ddh_basis_tt(4,4)
    real(wp) :: euler_matrix(4,4), euler_dmatrix(4,4,2), euler_scale(4), euler_rcond
    integer :: euler_piv(4)
    integer :: m_mode = 0
    logical :: static_tide = .false.
    logical :: fluid = .false.
  end type stationary_point

contains

  subroutine prepare_stationary_point(r, mu, potentials, Omega, m_mode, e, p, cs2, point, status, &
      static_tide, surface, density_response)
    real(wp), intent(in) :: r, mu, potentials(4,6), Omega, e, p, cs2
    integer, intent(in) :: m_mode
    type(stationary_point), intent(out) :: point
    integer, intent(out) :: status
    logical, intent(in), optional :: static_tide, surface
    real(wp), intent(in), optional :: density_response
    real(wp) :: log_grad(4), du_cov(4,4), rt, rp, qt, qp
    real(wp) :: norm_u, scale, dlog_grad(4,4), dR(4), inverse(4,4), scaled_matrix(4,4)
    integer :: a, b, c, info

    status = NEUTRAL_BAD_INPUT
    if (.not. all(ieee_is_finite(potentials))) return
    if (.not. all(ieee_is_finite([r, mu, Omega, e, p, cs2]))) return
    point%static_tide = .false.
    if (present(static_tide)) point%static_tide = static_tide
    if (r <= 0._wp .or. abs(mu) >= 1._wp .or. m_mode < 2 .or. m_mode > 5) return
    if (point%static_tide) then
      if (Omega /= 0._wp .or. m_mode /= 2 .or. any(potentials(4,:) /= 0._wp)) return
    else
      if (Omega <= 0._wp) return
    end if
    if (e < 0._wp .or. p < 0._wp .or. cs2 < 0._wp) return
    call prepare_point_geometry(r, mu, potentials, point)
    point%e = e; point%p = p; point%cs2 = cs2
    point%u = 0._wp; point%uc = 0._wp; point%grad_log_ut = 0._wp; point%sigma_ut = 0._wp
    point%fluid = e+p > 0._wp
    if (present(surface)) point%fluid = point%fluid .or. surface
    if (e+p > 0._wp .and. cs2 <= 0._wp) return
    if (e+p > 0._wp) point%density_response = (e+p)/cs2
    if (present(density_response)) point%density_response = density_response
    if (.not. ieee_is_finite(point%density_response) .or. point%density_response < 0._wp) return
    if (point%fluid) then
      call circular_velocity(point%g, point%dg, Omega, norm_u, point%u, point%uc, log_grad)
      if (norm_u <= 0._wp) return
      if (point%static_tide) then
        point%m_mode = m_mode
        status = NEUTRAL_OK
        return
      end if
      point%grad_log_ut = log_grad
      do c = 1, 4
        du_cov(:,c) = matmul(point%dg(:,:,c), point%u)+2._wp*point%uc*log_grad(c)
      end do
      rt = du_cov(1,2); rp = du_cov(4,2); qt = du_cov(1,3); qp = du_cov(4,3)
      point%sigma_ut = real(m_mode,wp)*Omega*point%u(1)
      point%euler_lu = point%sigma_ut*point%g
      point%euler_lu(1,2) = rt; point%euler_lu(2,1) = rt
      point%euler_lu(1,3) = qt; point%euler_lu(3,1) = qt
      point%euler_lu(4,2) = rp; point%euler_lu(2,4) = rp
      point%euler_lu(4,3) = qp; point%euler_lu(3,4) = qp
      point%euler_matrix = point%euler_lu
      do c = 2, 3
        dlog_grad(:,c) = 0.5_wp*(point%ddg(1,1,:,c)+2._wp*Omega*point%ddg(1,4,:,c)+ &
          Omega**2*point%ddg(4,4,:,c))/norm_u+2._wp*log_grad*log_grad(c)
        point%euler_dmatrix(:,:,c-1) = point%sigma_ut*(point%dg(:,:,c)+point%g*log_grad(c))
        do b = 2, 3
          dR = matmul(point%ddg(:,:,b,c), point%u)+matmul(point%dg(:,:,b), point%u)*log_grad(c)+ &
            2._wp*(matmul(point%dg(:,:,c), point%u)+point%uc*log_grad(c))*log_grad(b)+ &
            2._wp*point%uc*dlog_grad(b,c)
          point%euler_dmatrix(1,b,c-1) = dR(1); point%euler_dmatrix(b,1,c-1) = dR(1)
          point%euler_dmatrix(4,b,c-1) = dR(4); point%euler_dmatrix(b,4,c-1) = dR(4)
        end do
      end do
      point%euler_scale = sqrt(abs([point%g(1,1), point%g(2,2), point%g(3,3), point%g(4,4)]))
      if (any(point%euler_scale <= tiny(1._wp))) return
      do a = 1, 4
        point%euler_lu(a,:) = point%euler_lu(a,:)/(point%euler_scale(a)*point%euler_scale)
      end do
      scaled_matrix = point%euler_lu
      scale = max_or_nan([abs(scaled_matrix)])
      if (.not. ieee_is_finite(scale) .or. scale <= tiny(1._wp)) return
      call dgetrf(4, 4, point%euler_lu, 4, point%euler_piv, info)
      status = NEUTRAL_LINEAR_FAILURE
      if (info /= 0) return
      inverse = 0._wp
      do a = 1, 4
        inverse(a,a) = 1._wp
      end do
      call dgetrs('N', 4, 4, point%euler_lu, 4, point%euler_piv, inverse, 4, info)
      if (info /= 0) return
      point%euler_rcond = 1._wp/(maxval(sum(abs(scaled_matrix), dim=1))*maxval(sum(abs(inverse), dim=1)))
      if (point%euler_rcond < 64._wp*epsilon(1._wp)) return
    end if
    point%m_mode = m_mode
    status = NEUTRAL_OK
  end subroutine prepare_stationary_point

  pure subroutine circular_velocity(g, dg, Omega, norm_u, u, uc, grad_log_ut)
    real(wp), intent(in) :: g(4,4), dg(4,4,4), Omega
    real(wp), intent(out) :: norm_u, u(4), uc(4), grad_log_ut(4)

    norm_u = -(g(1,1)+2._wp*Omega*g(1,4)+Omega**2*g(4,4))
    u = 0._wp; uc = 0._wp; grad_log_ut = 0._wp
    if (norm_u <= 0._wp) return
    u = [1._wp, 0._wp, 0._wp, Omega]/sqrt(norm_u)
    uc = matmul(g, u)
    grad_log_ut = 0.5_wp*(dg(1,1,:)+2._wp*Omega*dg(1,4,:)+Omega**2*dg(4,4,:))/norm_u
  end subroutine circular_velocity

  subroutine prepare_point_geometry(r, mu, potentials, point)
    real(wp), intent(in) :: r, mu, potentials(4,6)
    type(stationary_point), intent(inout) :: point
    real(wp) :: v(3), dv(3,4), ddv(3,4,4), f(3), df(3,4), ddf(3,4,4)
    real(wp) :: w, dw(4), ddw(4,4), q(4,6), sn
    integer :: a, b, c, d, k

    sn = sqrt(1._wp-mu**2)
    point%mu = mu
    q = potentials
    v = [q(1,1)+q(2,1), q(1,1)-q(2,1)+2._wp*log(r)+2._wp*log(sn), 2._wp*q(3,1)]
    dv = 0._wp; ddv = 0._wp
    do k = 2, 3
      dv(:,k) = [q(1,k)+q(2,k), q(1,k)-q(2,k), 2._wp*q(3,k)]
    end do
    ddv(:,2,2) = [q(1,4)+q(2,4), q(1,4)-q(2,4), 2._wp*q(3,4)]
    ddv(:,2,3) = [q(1,5)+q(2,5), q(1,5)-q(2,5), 2._wp*q(3,5)]
    ddv(:,3,2) = ddv(:,2,3)
    ddv(:,3,3) = [q(1,6)+q(2,6), q(1,6)-q(2,6), 2._wp*q(3,6)]
    dv(2,2) = dv(2,2)+2._wp/r
    dv(2,3) = dv(2,3)+2._wp*mu/sn
    ddv(2,2,2) = ddv(2,2,2)-2._wp/r**2
    ddv(2,3,3) = ddv(2,3,3)-2._wp/sn**2
    f = exp(v)
    do k = 1, 3
      df(k,:) = f(k)*dv(k,:)
      ddf(k,:,:) = f(k)*(ddv(k,:,:)+spread(dv(k,:), 2, 4)*spread(dv(k,:), 1, 4))
    end do
    w = q(4,1)
    dw = [0._wp, q(4,2), q(4,3), 0._wp]
    ddw = 0._wp
    ddw(2,2) = q(4,4); ddw(2,3) = q(4,5); ddw(3,2) = q(4,5); ddw(3,3) = q(4,6)
    point%g = 0._wp; point%dg = 0._wp; point%ddg = 0._wp; point%gi = 0._wp
    point%g(1,1) = -f(1)+w*w*f(2)
    point%dg(1,1,:) = -df(1,:)+w*w*df(2,:)+2._wp*w*f(2)*dw
    point%ddg(1,1,:,:) = -ddf(1,:,:)+w*w*ddf(2,:,:)+2._wp*w*f(2)*ddw + &
      2._wp*f(2)*spread(dw, 2, 4)*spread(dw, 1, 4)+ &
      2._wp*w*(spread(df(2,:), 2, 4)*spread(dw, 1, 4)+spread(dw, 2, 4)*spread(df(2,:), 1, 4))
    point%g(1,4) = -w*f(2)
    point%dg(1,4,:) = -w*df(2,:)-f(2)*dw
    point%ddg(1,4,:,:) = -w*ddf(2,:,:)-f(2)*ddw - &
      spread(df(2,:), 2, 4)*spread(dw, 1, 4)-spread(dw, 2, 4)*spread(df(2,:), 1, 4)
    point%g(4,1) = point%g(1,4)
    point%dg(4,1,:) = point%dg(1,4,:)
    point%ddg(4,1,:,:) = point%ddg(1,4,:,:)
    point%g(2,2) = f(3); point%dg(2,2,:) = df(3,:); point%ddg(2,2,:,:) = ddf(3,:,:)
    point%g(3,3) = r*r*f(3); point%dg(3,3,:) = r*r*df(3,:)
    point%dg(3,3,2) = point%dg(3,3,2)+2._wp*r*f(3)
    point%ddg(3,3,:,:) = r*r*ddf(3,:,:)
    point%ddg(3,3,2,:) = point%ddg(3,3,2,:)+2._wp*r*df(3,:)
    point%ddg(3,3,:,2) = point%ddg(3,3,:,2)+2._wp*r*df(3,:)
    point%ddg(3,3,2,2) = point%ddg(3,3,2,2)+2._wp*f(3)
    point%g(4,4) = f(2); point%dg(4,4,:) = df(2,:); point%ddg(4,4,:,:) = ddf(2,:,:)
    ! SF gauge73 and reduction88: k=p=w=-h, y=0.
    point%h_basis_tt = -2._wp*(f(1)+w*w*f(2))
    point%dh_basis_tt = -2._wp*(df(1,:)+w*w*df(2,:)+2._wp*w*f(2)*dw)
    point%ddh_basis_tt = -2._wp*(ddf(1,:,:)+w*w*ddf(2,:,:)+2._wp*w*f(2)*ddw+ &
      2._wp*f(2)*spread(dw, 2, 4)*spread(dw, 1, 4)+ &
      2._wp*w*(spread(df(2,:), 2, 4)*spread(dw, 1, 4)+spread(dw, 2, 4)*spread(df(2,:), 1, 4)))
    point%gi(1,1) = -1._wp/f(1); point%gi(1,4) = -w/f(1); point%gi(4,1) = point%gi(1,4)
    point%gi(4,4) = 1._wp/f(2)-w*w/f(1)
    point%gi(2,2) = 1._wp/f(3); point%gi(3,3) = 1._wp/(r*r*f(3))
    do c = 1, 4
      point%dgi(:,:,c) = -matmul(point%gi, matmul(point%dg(:,:,c), point%gi))
    end do
    point%connection = 0._wp
    do a = 1, 4
      do b = 1, 4
        do c = 1, 4
          do d = 1, 4
            point%connection(a,b,c) = point%connection(a,b,c)+0.5_wp*point%gi(a,d)* &
              (point%dg(d,c,b)+point%dg(d,b,c)-point%dg(b,c,d))
          end do
        end do
      end do
    end do
  end subroutine prepare_point_geometry

  subroutine stationary_response(point, m_mode, delta_U, h_field, L_field, equations, velocity, h_uu, &
      trace_h, status, delta_U_second, velocity_gradient, euler_residual, K_field, full_fields, matter_stress)
    type(stationary_point), intent(in) :: point
    integer, intent(in) :: m_mode
    real(wp), intent(in) :: delta_U(3), L_field(6)
    real(wp), target, intent(in) :: h_field(6)
    complex(wp), intent(out), optional :: equations(4,4)
    complex(wp), intent(out) :: velocity(4)
    real(wp), intent(out) :: h_uu, trace_h
    integer, intent(out) :: status
    real(wp), intent(in), optional :: delta_U_second(3)
    complex(wp), intent(out), optional :: velocity_gradient(4,2)
    real(wp), intent(out), optional :: euler_residual
    real(wp), target, intent(in), optional :: K_field(6)
    real(wp), target, intent(in), optional :: full_fields(6,6)
    complex(wp), intent(out), optional :: matter_stress(4,4)
    real(wp), pointer :: selected_field(:)
    complex(wp) :: h(4,4), dh(4,4,4), ddh(4,4,4,4), ricci(4,4), stress(4,4)
    real(wp) :: basis, dbasis(4), ddbasis(4,4), sigma, f, dp, de, rhs(4,1), original_rhs(4), &
      grad_rhs(4,2), grad_huu(2), grad_f(2), duc(4), u_second(2,2), du_real(4), scale
    real(wp) :: sn, cot, reciprocal, reciprocal_gradient(4), reciprocal_second(4,4), saved_basis
    real(wp) :: saved_gradient(4), saved_second(4,4)
    complex(wp) :: field_phase, saved_h, saved_dh(4), saved_ddh(4,4)
    integer :: a, b, c, d, info, metric_field, field_count
    logical :: first_derivatives
    complex(wp), parameter :: ii = (0._wp,1._wp)

    status = NEUTRAL_BAD_INPUT
    if (point%m_mode /= m_mode .or. m_mode < 2 .or. m_mode > 5) return
    if (.not. all(ieee_is_finite(delta_U)) .or. .not. all(ieee_is_finite(h_field))) return
    if (.not. all(ieee_is_finite(L_field))) return
    if (present(K_field)) then
      if (.not. point%static_tide .or. .not. all(ieee_is_finite(K_field))) return
    end if
    if (present(full_fields)) then
      if (present(K_field) .or. .not. all(ieee_is_finite(full_fields))) return
      if (point%static_tide .and. any(full_fields(:,4:6) /= 0._wp)) return
    end if
    if (point%static_tide) then
      if (any(delta_U /= 0._wp) .or. any(L_field /= 0._wp) .or. present(velocity_gradient)) return
    end if
    if (present(velocity_gradient)) then
      if (.not. present(delta_U_second)) return
      if (.not. all(ieee_is_finite(delta_U_second))) return
      velocity_gradient = 0._wp
    end if
    if (present(euler_residual)) euler_residual = 0._wp
    first_derivatives = present(equations) .or. present(velocity_gradient)
    ! Gauge73 + Eq88; the printed Eq91 has incompatible t-phi signs.
    field_count = 1
    if (present(full_fields)) then
      field_count = 6
      h = 0._wp; dh = 0._wp; ddh = 0._wp
      sn = sqrt(1._wp-point%mu**2)
      cot = point%mu/sn
    end if
    do metric_field = 1, field_count
      do a = 1, 4
        do b = 1, 4
        ! Aliasing keeps the neutral product rule's base rounding.
        selected_field => h_field
        basis = -2._wp*point%g(a,b)
        dbasis = -2._wp*point%dg(a,b,:)
        ddbasis = -2._wp*point%ddg(a,b,:,:)
        if (a == 1 .and. b == 1) then
          basis = point%h_basis_tt
          dbasis = point%dh_basis_tt
          ddbasis = point%ddh_basis_tt
        end if
        if (present(K_field)) then
          if (a == b .and. a >= 3) then
            selected_field => K_field
            basis = point%g(a,b)
            dbasis = point%dg(a,b,:)
            ddbasis = point%ddg(a,b,:,:)
          end if
        end if
        if (present(full_fields)) then
          selected_field => full_fields(:,metric_field)
          saved_h = h(a,b); saved_dh = dh(a,b,:); saved_ddh = ddh(a,b,:,:)
          basis = 0._wp; dbasis = 0._wp; ddbasis = 0._wp
          field_phase = 1._wp
          select case (metric_field)
          case (1)
            if (a == 1 .and. b == 1) then
              basis = point%g(1,1)+0.5_wp*point%h_basis_tt
              dbasis = point%dg(1,1,:)+0.5_wp*point%dh_basis_tt
              ddbasis = point%ddg(1,1,:,:)+0.5_wp*point%ddh_basis_tt
            end if
          case (2)
            if (a == 1 .and. b == 1) then
              basis = point%g(1,1)-0.5_wp*point%h_basis_tt
              dbasis = point%dg(1,1,:)-0.5_wp*point%dh_basis_tt
              ddbasis = point%ddg(1,1,:,:)-0.5_wp*point%ddh_basis_tt
            else if ((a == b .and. a >= 3) .or. a+b == 5) then
              basis = 2._wp*point%g(a,b)
              dbasis = 2._wp*point%dg(a,b,:)
              ddbasis = 2._wp*point%ddg(a,b,:,:)
            end if
          case (3)
            if (a == 2 .and. b == 2) then
              basis = 2._wp*point%g(2,2)
              dbasis = 2._wp*point%dg(2,2,:)
              ddbasis = 2._wp*point%ddg(2,2,:,:)
            end if
          case (4)
            field_phase = ii
            if (min(a,b) == 1 .and. max(a,b) == 2) basis = 1._wp
          case (5)
            field_phase = ii
            if (min(a,b) == 1 .and. max(a,b) == 3) then
              basis = 1._wp/sn
              dbasis(3) = -cot/sn
              ddbasis(3,3) = (1._wp+2._wp*cot*cot)/sn
            end if
          case (6)
            field_phase = ii
            if (min(a,b) == 1 .and. max(a,b) == 2) then
              basis = -point%g(1,4)
              dbasis = -point%dg(1,4,:)
              ddbasis = -point%ddg(1,4,:,:)
            else if (min(a,b) == 2 .and. max(a,b) == 4) then
              basis = -point%g(4,4)
              dbasis = -point%dg(4,4,:)
              ddbasis = -point%ddg(4,4,:,:)
            end if
            reciprocal = 1._wp/sn**2
            reciprocal_gradient = 0._wp; reciprocal_second = 0._wp
            reciprocal_gradient(3) = -2._wp*cot*reciprocal
            reciprocal_second(3,3) = (2._wp+6._wp*cot*cot)*reciprocal
            saved_basis = basis; saved_gradient = dbasis; saved_second = ddbasis
            basis = reciprocal*saved_basis
            dbasis = reciprocal*saved_gradient+reciprocal_gradient*saved_basis
            ddbasis = reciprocal*saved_second+reciprocal_second*saved_basis+ &
              spread(reciprocal_gradient,2,4)*spread(saved_gradient,1,4)+ &
              spread(saved_gradient,2,4)*spread(reciprocal_gradient,1,4)
          end select
        end if
        associate(h_field => selected_field)
          h(a,b) = basis*h_field(1)
          if (first_derivatives) then
            dh(a,b,:) = dbasis*h_field(1)
            dh(a,b,2:3) = dh(a,b,2:3)+basis*h_field(2:3)
          end if
          if (present(equations)) then
            ddh(a,b,:,:) = ddbasis*h_field(1)
            do c = 2, 3
              ddh(a,b,c,:) = ddh(a,b,c,:)+dbasis*h_field(c)
              ddh(a,b,:,c) = ddh(a,b,:,c)+dbasis*h_field(c)
            end do
            ddh(a,b,2,2) = ddh(a,b,2,2)+basis*h_field(4)
            ddh(a,b,2,3) = ddh(a,b,2,3)+basis*h_field(5)
            ddh(a,b,3,2) = ddh(a,b,2,3)
            ddh(a,b,3,3) = ddh(a,b,3,3)+basis*h_field(6)
          end if
        end associate
        if (present(full_fields)) then
          h(a,b) = saved_h+field_phase*h(a,b)
          if (first_derivatives) dh(a,b,:) = saved_dh+field_phase*dh(a,b,:)
          if (present(equations)) ddh(a,b,:,:) = saved_ddh+field_phase*ddh(a,b,:,:)
        end if
        end do
      end do
    end do
    if (.not. present(full_fields)) then
    h(1,2) = ii*L_field(1); h(2,1) = h(1,2)
    if (first_derivatives) then
      dh(1,2,:) = 0._wp; dh(1,2,2:3) = ii*L_field(2:3); dh(2,1,:) = dh(1,2,:)
    end if
    if (present(equations)) then
      ddh(1,2,:,:) = 0._wp
      ddh(1,2,2,2) = ii*L_field(4); ddh(1,2,2,3) = ii*L_field(5)
      ddh(1,2,3,2) = ii*L_field(5); ddh(1,2,3,3) = ii*L_field(6)
      ddh(2,1,:,:) = ddh(1,2,:,:)
    end if
    end if
    if (present(equations)) then
      dh(:,:,4) = ii*real(m_mode,wp)*h
      ddh(:,:,:,4) = ii*real(m_mode,wp)*dh
      ddh(:,:,4,:) = ddh(:,:,:,4)
      ddh(:,:,4,4) = -real(m_mode*m_mode,wp)*h
    end if
    h_uu = real(dot_product(point%u, matmul(h, point%u)),wp)
    trace_h = real(sum(point%gi*h),wp)
    velocity = 0._wp; stress = 0._wp
    if (point%fluid) then
      if (point%static_tide) then
        f = 0.5_wp*h_uu
        ! Spatial velocity vanishes; the temporal change enforces u.u=-1.
        velocity(1) = f*point%u(1)
      else
        sigma = point%sigma_ut
        f = delta_U(1)+0.5_wp*h_uu
        rhs(:,1) = [-sigma*(real(h(1,1),wp)*point%u(1)+real(h(1,4),wp)*point%u(4)+f*point%uc(1)), &
          delta_U(2)-sigma*L_field(1)*point%u(1), delta_U(3), &
          -real(m_mode,wp)*delta_U(1)-sigma*(real(h(4,1),wp)*point%u(1)+ &
          real(h(4,4),wp)*point%u(4)+f*point%uc(4))]
        if (present(full_fields)) then
          rhs(2,1) = delta_U(2)-sigma*aimag(sum(h(2,:)*point%u))
          rhs(3,1) = delta_U(3)-sigma*aimag(sum(h(3,:)*point%u))
        end if
        original_rhs = rhs(:,1)
        rhs(:,1) = rhs(:,1)/point%euler_scale
        call dgetrs('N', 4, 1, point%euler_lu, 4, point%euler_piv, rhs, 4, info)
        status = NEUTRAL_LINEAR_FAILURE
        if (info /= 0 .or. .not. all(ieee_is_finite(rhs))) return
        rhs(:,1) = rhs(:,1)/point%euler_scale
        du_real = rhs(:,1)
        if (present(euler_residual)) then
          scale = norm2(original_rhs/point%euler_scale)
          euler_residual = norm2((matmul(point%euler_matrix, du_real)-original_rhs)/point%euler_scale)/ &
            max(scale, tiny(1._wp))
        end if
        if (present(velocity_gradient)) then
          u_second = reshape([delta_U_second(1), delta_U_second(2), delta_U_second(2), delta_U_second(3)], [2,2])
          do c = 2, 3
            grad_huu(c-1) = real(dot_product(point%u, matmul(dh(:,:,c), point%u)),wp)+ &
              2._wp*point%grad_log_ut(c)*h_uu
            grad_f(c-1) = delta_U(c)+0.5_wp*grad_huu(c-1)
            duc = matmul(point%dg(:,:,c), point%u)+point%uc*point%grad_log_ut(c)
            do a = 1, 4, 3
              grad_rhs(a,c-1) = -sigma*point%grad_log_ut(c)*(real(sum(h(a,:)*point%u),wp)+f*point%uc(a))- &
                sigma*(real(sum(dh(a,:,c)*point%u),wp)+real(sum(h(a,:)*point%u),wp)*point%grad_log_ut(c)+ &
                grad_f(c-1)*point%uc(a)+f*duc(a))
            end do
            grad_rhs(2,c-1) = u_second(1,c-1)-sigma*point%u(1)*(L_field(c)+ &
              2._wp*L_field(1)*point%grad_log_ut(c))
            grad_rhs(3,c-1) = u_second(2,c-1)
            if (present(full_fields)) then
              do a = 2, 3
                grad_rhs(a,c-1) = u_second(a-1,c-1)-sigma*(aimag(sum(dh(a,:,c)*point%u))+ &
                  2._wp*point%grad_log_ut(c)*aimag(sum(h(a,:)*point%u)))
              end do
            end if
            grad_rhs(4,c-1) = grad_rhs(4,c-1)-m_mode*delta_U(c)
            grad_rhs(:,c-1) = (grad_rhs(:,c-1)-matmul(point%euler_dmatrix(:,:,c-1), du_real))/point%euler_scale
          end do
          call dgetrs('N', 4, 2, point%euler_lu, 4, point%euler_piv, grad_rhs, 4, info)
          if (info /= 0 .or. .not. all(ieee_is_finite(grad_rhs))) return
          do c = 1, 2
            velocity_gradient(:,c) = cmplx(grad_rhs(:,c)/point%euler_scale, 0._wp, wp)
            velocity_gradient(2:3,c) = ii*velocity_gradient(2:3,c)
          end do
        end if
        velocity = cmplx(rhs(:,1), 0._wp, wp)
        velocity(2:3) = ii*velocity(2:3)
      end if
      if (present(equations) .or. present(matter_stress)) then
        dp = (point%e+point%p)*f
        de = point%density_response*f
        call trace_reversed_stress(point, de, dp, velocity, h, stress)
      end if
    end if
    if ((present(equations) .or. present(matter_stress)) .and. .not. point%fluid .and. point%density_response > 0._wp) then
      ! Density stress per unit response without a fluid state (density response 1 at a surface product point).
      if (point%static_tide) then
        de = point%density_response*(0.5_wp*h_uu)
      else
        de = point%density_response*(delta_U(1)+0.5_wp*h_uu)
      end if
      call trace_reversed_stress(point, de, 0._wp, velocity, h, stress)
    end if
    if (present(equations)) then
      call linearized_ricci(point, h, dh, ddh, ricci)
      equations = ricci-8._wp*acos(-1._wp)*stress
    end if
    if (present(matter_stress)) matter_stress = stress
    status = NEUTRAL_OK
  end subroutine stationary_response

  subroutine trace_reversed_stress(point, de, dp, velocity, h, stress)
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: de, dp
    complex(wp), intent(in) :: velocity(4), h(4,4)
    complex(wp), intent(out) :: stress(4,4)
    complex(wp) :: du_cov(4)
    integer :: a, b

    du_cov = matmul(point%g, velocity)+matmul(h, point%u)
    do a = 1, 4
      do b = 1, 4
        stress(a,b) = (de+dp)*point%uc(a)*point%uc(b)+ &
          (point%e+point%p)*(du_cov(a)*point%uc(b)+point%uc(a)*du_cov(b))+ &
          0.5_wp*(de-dp)*point%g(a,b)+0.5_wp*(point%e-point%p)*h(a,b)
      end do
    end do
  end subroutine trace_reversed_stress

  ! With connection_only, only connection_change is computed and ddh is unused.
  ! With background_only and zero h, dh, ddh, ricci is the background Ricci tensor: the inverse metric replaces
  ! its change, so the connection terms become Gamma and dGamma and the two quadratic products coincide.
  pure subroutine linearized_ricci(point, h, dh, ddh, ricci, connection_change, connection_change_gradient, &
      connection_only, background_only)
    type(stationary_point), intent(in) :: point
    complex(wp), intent(in) :: h(4,4), dh(4,4,4), ddh(4,4,4,4)
    complex(wp), intent(out) :: ricci(4,4)
    complex(wp), intent(out), optional :: connection_change(4,4,4), connection_change_gradient(4,4,4,4)
    logical, intent(in), optional :: connection_only, background_only
    complex(wp) :: change_gi(4,4), dchange_gi(4,4,4), change_connection(4,4,4)
    complex(wp) :: dchange_connection(4,4,4,4), v, dv
    real(wp) :: vg, dvg
    integer :: a, b, c, d, k, derivative_count
    logical :: background

    derivative_count = 4
    if (present(connection_only)) then
      if (connection_only) derivative_count = 0
    end if
    background = .false.
    if (present(background_only)) background = background_only
    if (background) then
      change_gi = point%gi
      dchange_gi = point%dgi
    else
      change_gi = -matmul(point%gi, matmul(h, point%gi))
      do k = 1, derivative_count
        dchange_gi(:,:,k) = -matmul(point%dgi(:,:,k), matmul(h, point%gi))- &
          matmul(point%gi, matmul(dh(:,:,k), point%gi))-matmul(point%gi, matmul(h, point%dgi(:,:,k)))
      end do
    end if
    change_connection = 0._wp
    if (derivative_count > 0) dchange_connection = 0._wp
    do b = 1, 4
      do c = 1, 4
        do d = 1, 4
          v = dh(d,c,b)+dh(d,b,c)-dh(b,c,d)
          vg = point%dg(d,c,b)+point%dg(d,b,c)-point%dg(b,c,d)
          change_connection(:,b,c) = change_connection(:,b,c)+ &
            0.5_wp*(point%gi(:,d)*v+change_gi(:,d)*vg)
          do k = 1, derivative_count
            dv = ddh(d,c,b,k)+ddh(d,b,c,k)-ddh(b,c,d,k)
            dvg = point%ddg(d,c,b,k)+point%ddg(d,b,c,k)-point%ddg(b,c,d,k)
            dchange_connection(:,b,c,k) = dchange_connection(:,b,c,k)+ &
              0.5_wp*(point%dgi(:,d,k)*v+point%gi(:,d)*dv+dchange_gi(:,d,k)*vg+change_gi(:,d)*dvg)
          end do
        end do
      end do
    end do
    if (present(connection_change)) connection_change = change_connection
    if (derivative_count == 0) return
    if (background) change_connection = 0.5_wp*change_connection
    ricci = 0._wp
    do a = 1, 4
      do b = 1, 4
        do c = 1, 4
          ricci(a,b) = ricci(a,b)+dchange_connection(c,a,b,c)-dchange_connection(c,a,c,b)
          do d = 1, 4
            ricci(a,b) = ricci(a,b)+change_connection(c,c,d)*point%connection(d,a,b)+ &
              point%connection(c,c,d)*change_connection(d,a,b)- &
              change_connection(c,b,d)*point%connection(d,a,c)-point%connection(c,b,d)*change_connection(d,a,c)
          end do
        end do
      end do
    end do
    ! Partial derivative of dGamma^a_bc (last index), for the Lorenz terms.
    if (present(connection_change_gradient)) connection_change_gradient = dchange_connection
  end subroutine linearized_ricci
end module stationary_metric_mod
