program test_qnm_pointwise
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_nan
  use precision_mod, only: wp
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry, prepare_stationary_point, &
    linearized_ricci
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows, pure_gauge_metric, PAIR_FIRST, PAIR_SECOND
  use potential_closure_mod, only: potential_point, prepare_potential_point, evaluate_potential_closure, &
    rigid_admission
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE
  use test_utils, only: assert_true, max_or_nan, test_summary
  implicit none
  complex(wp), parameter :: ii = (0._wp, 1._wp)
  integer, parameter :: modes(3) = [0, 2, 3]
  real(wp), parameter :: conformal_bar = 2.e-11_wp, reference_bar = 1.e-12_wp, identity_bar = 1.e-13_wp
  real(wp), parameter :: floor = 1.e-14_wp, wrong_bar = 1.e-3_wp
  ! Reflection theta -> pi-theta: each theta index of a component changes its sign.
  real(wp), parameter :: reflect(4) = [1._wp, 1._wp, -1._wp, 1._wp]

  call check_conformal_identity()
  call check_reference()
  call check_inverse()
  call check_admission()
  call check_parity()
  call check_refusals()
  call check_projectors()
  call test_summary('qnm_pointwise')

contains

  ! Conformal h = 2 f g, f = F(r,theta) exp(lambda t+i m phi): dR = -2 Hess f-g Box f, C = -2 grad f,
  ! grad_(a C_b) = -2 Hess f, grad_c h_ab = 2 g_ab d_c f, on any background (test code; the real
  ! lambda = 0 case is test_stationary_metric's check_conformal_identity).
  subroutine check_conformal_identity()
    type(stationary_point) :: point
    real(wp) :: r, mu, sn, q(4,6), f(6), gap(4), worst
    complex(wp) :: lambda, grad(4), hess(4,4), covariant(4,4), expected(4,4), jets(6,10)
    complex(wp) :: rows(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4), metric_gradient(4,4,4)
    complex(wp) :: h(4,4), dh(4,4,4), ddh(4,4,4,4), direct(4,4)
    integer :: background, im, m, a, b, c, d, k, status

    r = 1.3_wp; mu = 0.37_wp; sn = sqrt(1._wp-mu**2); lambda = (0.13_wp, 0.41_wp)
    f(1) = exp(0.7_wp*r+0.4_wp*mu)
    f(2:6) = [0.7_wp, -0.4_wp*sn, 0.49_wp, -0.28_wp*sn, 0.16_wp*sn**2-0.4_wp*mu]*f(1)
    do background = 1, 2
      q = 0._wp
      if (background == 2) call sample_potentials(r, acos(mu), q)
      call prepare_point_geometry(r, mu, q, point)
      do im = 1, 3
        m = modes(im)
        grad = [lambda*f(1), cmplx(f(2), 0._wp, wp), cmplx(f(3), 0._wp, wp), ii*m*f(1)]
        hess(2,2) = f(4); hess(2,3) = f(5); hess(3,2) = f(5); hess(3,3) = f(6)
        hess(:,1) = lambda*grad; hess(1,:) = hess(:,1)
        hess(2:4,4) = ii*m*grad(2:4); hess(4,2:4) = hess(2:4,4)
        do a = 1, 4
          do b = 1, 4
            covariant(a,b) = hess(a,b)-sum(point%connection(:,a,b)*grad)
          end do
        end do
        expected = -2._wp*covariant-point%g*sum(point%gi*covariant)
        do k = 1, 10
          a = PAIR_FIRST(k); b = PAIR_SECOND(k)
          jets(:,k) = 2._wp*[f(1)*point%g(a,b), f(2)*point%g(a,b)+f(1)*point%dg(a,b,2), &
            f(3)*point%g(a,b)+f(1)*point%dg(a,b,3), &
            f(4)*point%g(a,b)+2._wp*f(2)*point%dg(a,b,2)+f(1)*point%ddg(a,b,2,2), &
            f(5)*point%g(a,b)+f(2)*point%dg(a,b,3)+f(3)*point%dg(a,b,2)+f(1)*point%ddg(a,b,2,3), &
            f(6)*point%g(a,b)+2._wp*f(3)*point%dg(a,b,3)+f(1)*point%ddg(a,b,3,3)]
        end do
        call evaluate_qnm_metric_rows(point, lambda, m, jets, rows, ricci, lorenz, lorenz_gradient, &
          metric_gradient, status)
        call assert_true('conformal rows accepted', status == NEUTRAL_OK)
        gap(1) = max_or_nan([abs(ricci-expected)])
        gap(2) = max_or_nan([abs(lorenz+2._wp*grad)])
        gap(3) = max_or_nan([abs(lorenz_gradient+2._wp*covariant)])
        gap(4) = 0._wp
        do c = 1, 4
          gap(4) = max_or_nan([gap(4), abs(metric_gradient(:,:,c)-2._wp*grad(c)*point%g)])
        end do
        gap = gap/f(1)
        write(*,'(A,I0,A,I0,A,4ES10.3)') '  K1 background ', background, ' m ', m, &
          ' dR, C, grad C, grad h gaps/f ', gap
        call assert_true('K1 conformal dR, C, grad C, grad h', max_or_nan(gap) <= conformal_bar)
        call assert_true('rows are dR-grad C', all(rows == ricci-lorenz_gradient))
        ! Wrong variant at the linearized_ricci level: drop the t-phi mixed second jet.
        h = 2._wp*f(1)*point%g
        do c = 1, 4
          dh(:,:,c) = 2._wp*(grad(c)*point%g+f(1)*point%dg(:,:,c))
          do d = 1, 4
            ddh(:,:,c,d) = 2._wp*(hess(c,d)*point%g+grad(c)*point%dg(:,:,d)+grad(d)*point%dg(:,:,c)+ &
              f(1)*point%ddg(:,:,c,d))
          end do
        end do
        call linearized_ricci(point, h, dh, ddh, direct)
        call assert_true('K1 harness jets reproduce the identity', &
          max_or_nan([abs(direct-expected)])/f(1) <= conformal_bar)
        if (m /= 0) then
          ddh(:,:,1,4) = 0._wp; ddh(:,:,4,1) = 0._wp
          call linearized_ricci(point, h, dh, ddh, direct)
          worst = max_or_nan([abs(direct-expected)])/f(1)
          write(*,'(A,ES10.3)') '    dropped t-phi jet gap/f ', worst
          call assert_true('dropped t-phi mixed jet fails K1', worst > conformal_bar)
        end if
      end do
    end do
  end subroutine check_conformal_identity

  ! K2: Wolfram reference values (wolfram/egal_fullgr_pointwise.wl) per entry, relative 1e-12,
  ! absolute below 1e-14; wrong variants lambda -> -lambda and Q^ab <-> Q^ba in the flux.
  subroutine check_reference()
    character(len=32768) :: line
    type(stationary_point) :: point
    type(potential_point) :: fluid_point
    real(wp) :: r, mu, q(4,6), Omega, mode, lambda_parts(2), matter(3), h_parts(2,6,10), z_parts(2,6,4)
    real(wp) :: v_parts(2,3), ricci_ref(2,10), lorenz_ref(2,4), lorenz_gradient_ref(2,10)
    real(wp) :: metric_gradient_ref(2,10,4), gauge_ref(2,4), inverse_ref(2,4,4), force_ref(2,4)
    real(wp) :: velocity_ref(2,4), flux_ref(2,4), source_ref(2,2), density_ref(2), pressure_ref(2)
    real(wp) :: stress_ref(2,10), kappa_ref, s_ref(2), metric_gap, closure_gap, gauge_gap, wrong, swapped
    complex(wp) :: lambda, jets(6,10), gauge_jets(3,10), full(6,10), rows(4,4), ricci(4,4), lorenz(4)
    complex(wp) :: lorenz_gradient(4,4), metric_gradient(4,4,4), force(4), velocity(4), density, pressure
    complex(wp) :: stress(4,4), flux(4), source(2), w(4), potential(3)
    integer :: unit, ios, status, cases, m

    open(newunit=unit, file='tests/reference/qnm_pointwise.ref', status='old', action='read', iostat=ios)
    call assert_true('K2 Wolfram reference opened', ios == 0)
    if (ios /= 0) return
    cases = 0
    do
      read(unit,'(A)',iostat=ios) line
      if (ios /= 0) exit
      if (line(1:1) == '#' .or. len_trim(line) == 0) cycle
      read(line,*,iostat=ios) r, mu, q, Omega, mode, lambda_parts, matter, h_parts, z_parts, v_parts, &
        ricci_ref, lorenz_ref, lorenz_gradient_ref, metric_gradient_ref, gauge_ref, inverse_ref, force_ref, &
        velocity_ref, flux_ref, source_ref, density_ref, pressure_ref, stress_ref, kappa_ref, s_ref
      call assert_true('K2 case parsed', ios == 0)
      if (ios /= 0) cycle
      cases = cases+1
      m = nint(mode)
      lambda = cmplx(lambda_parts(1), lambda_parts(2), wp)
      jets = cmplx(h_parts(1,:,:), h_parts(2,:,:), wp)
      potential = cmplx(v_parts(1,:), v_parts(2,:), wp)
      call prepare_point_geometry(r, mu, q, point)
      call evaluate_qnm_metric_rows(point, lambda, m, jets, rows, ricci, lorenz, lorenz_gradient, &
        metric_gradient, status)
      call assert_true('K2 metric rows accepted', status == NEUTRAL_OK)
      metric_gap = max_or_nan([entry_gap(pairs(ricci), ricci_ref), entry_gap(lorenz, lorenz_ref), &
        entry_gap(pairs(lorenz_gradient), lorenz_gradient_ref), &
        entry_gap(gradient_pairs(metric_gradient), reshape(metric_gradient_ref, [2,40]))])
      call pure_gauge_metric(point, lambda, m, cmplx(z_parts(1,:,:), z_parts(2,:,:), wp), gauge_jets, status)
      call assert_true('K2 pure gauge accepted', status == NEUTRAL_OK)
      full = 0._wp; full(1:3,:) = gauge_jets
      call evaluate_qnm_metric_rows(point, lambda, m, full, rows, ricci, w, lorenz_gradient, metric_gradient, status)
      gauge_gap = entry_gap(w, gauge_ref)
      call prepare_potential_point(r, mu, q, Omega, m, lambda, matter(1), matter(2), matter(3), fluid_point, status)
      call assert_true('K2 potential point accepted', status == NEUTRAL_OK)
      call evaluate_qnm_metric_rows(point, lambda, m, jets, rows, ricci, lorenz, lorenz_gradient, &
        metric_gradient, status)
      call evaluate_potential_closure(fluid_point, jets, metric_gradient, potential, force, velocity, density, &
        pressure, stress, flux, source, status)
      call assert_true('K2 closure accepted', status == NEUTRAL_OK)
      closure_gap = max_or_nan([entry_gap(reshape(fluid_point%inverse, [16]), reshape(inverse_ref, [2,16])), &
        entry_gap(force, force_ref), entry_gap(velocity, velocity_ref), entry_gap(flux, flux_ref), &
        entry_gap(source, source_ref), entry_gap([density], reshape(density_ref, [2,1])), &
        entry_gap([pressure], reshape(pressure_ref, [2,1])), entry_gap(pairs(stress), stress_ref), &
        entry_gap([cmplx(fluid_point%kappa2, 0._wp, wp)], reshape([kappa_ref, 0._wp], [2,1])), &
        entry_gap([fluid_point%s], reshape(s_ref, [2,1]))])
      write(*,'(A,I0,A,I0,A,3ES10.3)') '  K2 case ', cases, ' m ', m, ' metric, gauge, closure gaps ', &
        metric_gap, gauge_gap, closure_gap
      call assert_true('K2 metric rows match Wolfram', metric_gap <= reference_bar)
      call assert_true('K2 pure-gauge Lorenz term matches Wolfram L1 z', gauge_gap <= reference_bar)
      call assert_true('K2 closure matches Wolfram', closure_gap <= reference_bar)
      ! Wrong variants.
      call evaluate_qnm_metric_rows(point, -lambda, m, jets, rows, ricci, lorenz, lorenz_gradient, &
        metric_gradient, status)
      wrong = max_or_nan([entry_gap(pairs(ricci), ricci_ref), entry_gap(lorenz, lorenz_ref), &
        entry_gap(pairs(lorenz_gradient), lorenz_gradient_ref), &
        entry_gap(gradient_pairs(metric_gradient), reshape(metric_gradient_ref, [2,40]))])
      w = [lambda*potential(1), potential(2), potential(3), ii*m*potential(1)]-force
      swapped = entry_gap(fluid_point%enthalpy*matmul(transpose(fluid_point%inverse), w), flux_ref)
      write(*,'(A,2ES10.3)') '    wrong variants: -lambda, Q^ba flux ', wrong, swapped
      call assert_true('lambda -> -lambda misses K2', wrong > wrong_bar)
      call assert_true('Q^ab <-> Q^ba misses the K2 flux', swapped > wrong_bar)
    end do
    close(unit)
    call assert_true('K2 reference covers 3 points x m in {0,2,3}', cases == 9)
  end subroutine check_reference

  ! Gate 4: Q.M = q (IL24 x IL20) at complex s, Q = q/s at Omega = 0 without dragging, and Q against
  ! the existing stationary Euler matrix at real s = m Omega u^t (reported, not barred).
  subroutine check_inverse()
    type(potential_point) :: point
    type(stationary_point) :: euler
    real(wp) :: q(4,6), r, mu, gap, scale, phase_gap, raw_gap
    complex(wp) :: lambdas(2), euler_operator(4,4), mixed(4,4), upper(4,4), D(4)
    integer :: a, b, im, il, m, status

    r = 1.3_wp; mu = 0.37_wp
    call sample_potentials(r, acos(mu), q)
    lambdas = [(0.13_wp, 0.41_wp), (-0.21_wp, 1.7_wp)]
    do im = 1, 3
      m = modes(im)
      do il = 1, 2
        call prepare_potential_point(r, mu, q, 0.21_wp, m, lambdas(il), 0.02_wp, 0.001_wp, 0.1_wp, point, status)
        call assert_true('gate 4 point accepted', status == NEUTRAL_OK)
        call il20_matrix(point, euler_operator, mixed)
        gap = max_or_nan([abs(matmul(point%inverse, euler_operator)-mixed)])/maxval(abs(mixed))
        write(*,'(A,I0,A,I0,A,ES10.3)') '  gate 4 Q.M-q m ', m, ' lambda ', il, ' gap ', gap
        call assert_true('Q.M = q on u-perp', gap <= identity_bar)
      end do
    end do
    q(4,:) = 0._wp
    call prepare_potential_point(r, mu, q, 0._wp, 2, lambdas(1), 0.02_wp, 0.001_wp, 0.1_wp, point, status)
    call assert_true('static point accepted', status == NEUTRAL_OK)
    do a = 1, 4
      upper(:,a) = point%geometry%gi(:,a)+point%geometry%u*point%geometry%u(a)
    end do
    gap = max_or_nan([abs(point%inverse-upper/point%s)])*abs(point%s)/maxval(abs(upper))
    write(*,'(A,ES10.3,A,ES10.3)') '  gate 4 Omega=0 Q-q/s gap ', gap, ' kappa^2 ', point%kappa2
    call assert_true('Omega = 0 gives Q = q/s', gap <= identity_bar)
    call sample_potentials(r, acos(mu), q)
    D = [(1._wp, 0._wp), ii, ii, (1._wp, 0._wp)]
    do m = 2, 5
      call prepare_stationary_point(r, mu, q, 0.08_wp, m, 0.02_wp, 0.001_wp, 0.1_wp, euler, status)
      call assert_true('stationary Euler point accepted', status == NEUTRAL_OK)
      call prepare_potential_point(r, mu, q, 0.08_wp, m, (0._wp, 0._wp), 0.02_wp, 0.001_wp, 0.1_wp, point, status)
      call assert_true('real-s potential point accepted', status == NEUTRAL_OK)
      call il20_matrix(point, euler_operator, mixed)
      do a = 1, 4
        do b = 1, 4
          euler_operator(a,b) = D(a)*euler%euler_matrix(a,b)/D(b)
        end do
      end do
      scale = maxval(abs(mixed))
      phase_gap = max_or_nan([abs(matmul(point%inverse, euler_operator)-mixed)])/scale
      raw_gap = max_or_nan([abs(matmul(point%inverse, cmplx(euler%euler_matrix, 0._wp, wp))-mixed)])/scale
      write(*,'(A,I0,A,2ES10.3,A,2ES10.3)') '  gate 4 Euler m ', m, ' s, sigma u^t ', real(point%s,wp), &
        euler%sigma_ut, ' gap with D M D^-1, without ', phase_gap, raw_gap
      call assert_true('closed-form Q inverts the phased Euler matrix', phase_gap <= identity_bar)
      call assert_true('unphased Euler matrix is not inverted', raw_gap > 1.e-3_wp)
    end do
  end subroutine check_inverse

  ! IL20 for rigid cold flow, M_ab = s q_ab-2i(grad_b u_a+u_b a_a), and q^a_b.
  subroutine il20_matrix(point, M, mixed)
    type(potential_point), intent(in) :: point
    complex(wp), intent(out) :: M(4,4), mixed(4,4)
    integer :: a, b

    associate(geo => point%geometry)
      do a = 1, 4
        do b = 1, 4
          M(a,b) = point%s*(geo%g(a,b)+geo%uc(a)*geo%uc(b))- &
            2._wp*ii*(point%velocity_gradient(a,b)-geo%uc(b)*geo%grad_log_ut(a))
          mixed(a,b) = geo%u(a)*geo%uc(b)
        end do
        mixed(a,a) = mixed(a,a)+1._wp
      end do
    end associate
  end subroutine il20_matrix

  ! Gate 5: admission refusals and passes; kappa^2 from IL22 against the closed form of
  ! records/qnm/fullgr_admission.md:144-147.
  subroutine check_admission()
    type(potential_point) :: point
    real(wp) :: q(4,6), r, mu, sn, Omega, A, B, C, delta, v2, gamma, J(2), closed, nan
    complex(wp) :: refused(5), passed(4)
    integer :: k, status

    refused = [(0._wp, 0._wp), (0.5_wp, 0._wp), (-0.5_wp, 0._wp), (0.3_wp, 0._wp), (-0.2_wp, 0._wp)]
    passed = [(0.3_wp, 1.e-3_wp), (0.6_wp, 0._wp), (-0.7_wp, 0._wp), (0._wp, 0.4_wp)]
    do k = 1, 5
      call rigid_admission(refused(k), 0.25_wp, status)
      call assert_true('s^2 in [0,kappa^2] refused', status == NEUTRAL_DEGENERATE)
    end do
    do k = 1, 4
      call rigid_admission(passed(k), 0.25_wp, status)
      call assert_true('nonreal s or |s| > kappa admitted', status == NEUTRAL_OK)
    end do
    call rigid_admission((0._wp, 0._wp), 0._wp, status)
    call assert_true('kappa = 0 refuses s = 0', status == NEUTRAL_DEGENERATE)
    call rigid_admission((0.1_wp, 0._wp), 0._wp, status)
    call assert_true('kappa = 0 admits real s /= 0', status == NEUTRAL_OK)
    call rigid_admission((0._wp, 0.1_wp), 0._wp, status)
    call assert_true('kappa = 0 admits imaginary s', status == NEUTRAL_OK)
    nan = ieee_value(1._wp, ieee_quiet_nan)
    call rigid_admission(cmplx(nan, 0._wp, wp), 0.25_wp, status)
    call assert_true('non-finite s refused as bad input', status == NEUTRAL_BAD_INPUT)
    call rigid_admission((0.6_wp, 0._wp), -0.25_wp, status)
    call assert_true('negative kappa^2 refused as bad input', status == NEUTRAL_BAD_INPUT)
    r = 1.3_wp; mu = 0.37_wp; sn = sqrt(1._wp-mu**2); Omega = 0.21_wp
    call sample_potentials(r, acos(mu), q)
    call prepare_potential_point(r, mu, q, Omega, 2, (0.13_wp, 0.41_wp), 0.02_wp, 0.001_wp, 0.1_wp, point, status)
    A = exp(q(1,1)+q(2,1)); B = exp(q(1,1)-q(2,1))*(r*sn)**2; C = exp(2._wp*q(3,1))
    delta = Omega-q(4,1); v2 = B*delta**2/A; gamma = 1._wp/sqrt(A*(1._wp-v2))
    J = delta*([2._wp/r, 2._wp*mu/sn]-2._wp*q(2,2:3))-(1._wp+v2)*q(4,2:3)
    closed = gamma**4*A*B/C*(J(1)**2+J(2)**2/r**2)
    write(*,'(A,2ES24.16)') '  gate 5 kappa^2 IL22, closed form ', point%kappa2, closed
    call assert_true('kappa^2 from two formulas', abs(point%kappa2-closed) <= identity_bar*closed)
    call assert_true('u^t from two formulas', abs(point%geometry%u(1)-gamma) <= identity_bar*gamma)
    ! Real s = kappa/2 inside the window: lambda = i omega with u^t(omega+m Omega) = kappa/2.
    call prepare_potential_point(r, mu, q, Omega, 2, cmplx(0._wp, sqrt(closed)/(2._wp*gamma)-2._wp*Omega, wp), &
      0.02_wp, 0.001_wp, 0.1_wp, point, status)
    write(*,'(A,2ES12.4)') '  gate 5 window point s ', point%s
    call assert_true('window point refused by admission', status == NEUTRAL_DEGENERATE)
    call assert_true('refused point has no finite Q', all(ieee_is_nan(real(point%inverse,wp))))
  end subroutine check_admission

  ! Gate 8: partial fractions of the coded Q (poles and projectors of prepare_potential_point) reproduce Q at
  ! admitted complex and real s, sum to q, and are orthogonal projectors (P_j g P_k = delta_jk P_k) to rounding,
  ! since r = v/2 holds to rounding only; Omega = 0 without dragging has the one pole q at s = 0.
  subroutine check_projectors()
    type(potential_point) :: point
    real(wp) :: q(4,6), r, mu, Omega, poles(3), kappa, scale, gap(4), real_s(2)
    complex(wp) :: projectors(4,4,3), lambdas(4), model(4,4), upper(4,4)
    integer :: background, il, j, k, a, poles_found, status

    r = 1.3_wp; mu = 0.37_wp
    do background = 1, 2
      call sample_potentials(r, acos(mu), q)
      Omega = 0.21_wp
      if (background == 2) then
        q(4,:) = 0._wp; Omega = 0._wp
      end if
      call prepare_potential_point(r, mu, q, Omega, 2, (0.13_wp, 0.41_wp), 0.02_wp, 0.001_wp, 0.1_wp, point, status, &
        poles, projectors, poles_found)
      call assert_true('projector point accepted', status == NEUTRAL_OK)
      call assert_true('pole count (3 rotating, 1 static)', poles_found == merge(3, 1, background == 1))
      kappa = sqrt(point%kappa2)
      real_s = [1.5_wp, -2._wp]*max(kappa, 0.1_wp)
      lambdas(1:2) = [(0.13_wp, 0.41_wp), (-0.21_wp, 1.7_wp)]
      lambdas(3:4) = ii*(real_s/point%geometry%u(1)-2._wp*Omega)
      gap(1) = 0._wp
      do il = 1, 4
        call prepare_potential_point(r, mu, q, Omega, 2, lambdas(il), 0.02_wp, 0.001_wp, 0.1_wp, point, status, &
          poles, projectors, poles_found)
        call assert_true('projector lambda admitted', status == NEUTRAL_OK)
        model = 0._wp
        do k = 1, poles_found
          model = model+projectors(:,:,k)/(point%s-poles(k))
        end do
        gap(1) = max_or_nan([gap(1), abs(model-point%inverse)/maxval(abs(point%inverse))])
      end do
      do a = 1, 4
        upper(:,a) = point%geometry%gi(:,a)+point%geometry%u*point%geometry%u(a)
      end do
      gap(2) = max_or_nan([abs(sum(projectors(:,:,1:poles_found), dim=3)-upper)])/maxval(abs(upper))
      scale = maxval(abs(projectors(:,:,1:poles_found)))
      gap(3) = 0._wp
      do j = 1, poles_found
        do k = 1, poles_found
          model = matmul(projectors(:,:,j), matmul(point%geometry%g, projectors(:,:,k)))
          if (j == k) model = model-projectors(:,:,k)
          gap(3) = max_or_nan([gap(3), abs(model)/scale])
        end do
      end do
      gap(4) = 0._wp
      if (poles_found == 3) gap(4) = abs(poles(2)**2-point%kappa2)/point%kappa2
      write(*,'(A,I0,A,I0,A,4ES10.2)') '  gate 8 background ', background, ' poles ', poles_found, &
        ' gaps Q, sum, P g P, sigma^2-kappa^2 ', gap
      call assert_true('sum_k P_k/(s-sigma_k) = Q', gap(1) <= identity_bar)
      call assert_true('sum_k P_k = q', gap(2) <= identity_bar)
      call assert_true('P_j g P_k = delta_jk P_k', gap(3) <= identity_bar)
      call assert_true('poles at the admission kappa to rounding', gap(4) <= identity_bar)
    end do
    call sample_potentials(r, acos(mu), q)
    call prepare_potential_point(r, mu, q, 0.21_wp, 2, cmplx(0._wp, -0.42_wp, wp), 0.02_wp, 0.001_wp, 0.1_wp, point, &
      status, poles, projectors, poles_found)
    call assert_true('corotation refused with projectors returned', status == NEUTRAL_DEGENERATE .and. poles_found == 3)
  end subroutine check_projectors

  ! Gate 6 (G-PAR): reflection theta -> pi-theta of the point and of every jet. Predicted, sector
  ! epsilon = -1: a tensor component changes by epsilon reflect(a)reflect(b)..., Q^ab and kappa^2,
  ! s by reflect(a)reflect(b) and 1 (background), V, delta rho, delta p and the R30 terms by epsilon.
  subroutine check_parity()
    real(wp), parameter :: epsilon = -1._wp
    type(stationary_point) :: point, mirror_point
    type(potential_point) :: fluid, mirror_fluid
    real(wp) :: r, mu, q(4,6), mq(4,6), worst(3), factor
    complex(wp) :: lambda, jets(6,10), mjets(6,10), z(6,4), mz(6,4), v(3), mv(3), gauge(3,10), full(6,10)
    complex(wp) :: rows(4,4), ricci(4,4), lorenz(4), lgrad(4,4), mgrad(4,4,4), gauge_lorenz(4)
    complex(wp) :: m_rows(4,4), m_ricci(4,4), m_lorenz(4), m_lgrad(4,4), m_mgrad(4,4,4), m_gauge_lorenz(4)
    complex(wp) :: force(4), velocity(4), density, pressure, stress(4,4), flux(4), source(2)
    complex(wp) :: m_force(4), m_velocity(4), m_density, m_pressure, m_stress(4,4), m_flux(4), m_source(2)
    complex(wp) :: predicted(4,4,4)
    integer :: im, m, a, b, c, j, k, status

    r = 1.1_wp; mu = 0.43_wp; lambda = (0.17_wp, -0.62_wp)
    call sample_potentials(r, acos(mu), q)
    mq = q; mq(:,3) = -q(:,3); mq(:,5) = -q(:,5)
    do k = 1, 10
      do j = 1, 6
        jets(j,k) = 0.5_wp*cmplx(sin(1.3_wp*j+0.7_wp*k), cos(0.9_wp*j-0.4_wp*k), wp)
      end do
      factor = epsilon*reflect(PAIR_FIRST(k))*reflect(PAIR_SECOND(k))
      mjets(:,k) = factor*jets(:,k)*[1._wp, 1._wp, -1._wp, 1._wp, -1._wp, 1._wp]
    end do
    do c = 1, 4
      do j = 1, 6
        z(j,c) = 0.3_wp*cmplx(cos(0.8_wp*j+1.1_wp*c), sin(0.5_wp*j-0.9_wp*c), wp)
      end do
      mz(:,c) = epsilon*reflect(c)*z(:,c)*[1._wp, 1._wp, -1._wp, 1._wp, -1._wp, 1._wp]
    end do
    v = [(0.4_wp, -0.2_wp), (0.1_wp, 0.3_wp), (-0.25_wp, 0.15_wp)]
    mv = epsilon*v*[1._wp, 1._wp, -1._wp]
    call prepare_point_geometry(r, mu, q, point)
    call prepare_point_geometry(r, -mu, mq, mirror_point)
    do im = 1, 3
      m = modes(im)
      call evaluate_qnm_metric_rows(point, lambda, m, jets, rows, ricci, lorenz, lgrad, mgrad, status)
      call evaluate_qnm_metric_rows(mirror_point, lambda, m, mjets, m_rows, m_ricci, m_lorenz, m_lgrad, &
        m_mgrad, status)
      do c = 1, 4
        do b = 1, 4
          do a = 1, 4
            predicted(a,b,c) = epsilon*reflect(a)*reflect(b)*reflect(c)*mgrad(a,b,c)
          end do
        end do
      end do
      worst(1) = max_or_nan([abs(m_ricci-epsilon*tensor_reflection(ricci))/maxval(abs(ricci)), &
        abs(m_rows-epsilon*tensor_reflection(rows))/maxval(abs(rows)), &
        abs(m_lorenz-epsilon*reflect*lorenz)/maxval(abs(lorenz)), &
        abs(m_lgrad-epsilon*tensor_reflection(lgrad))/maxval(abs(lgrad)), &
        abs(m_mgrad-predicted)/maxval(abs(mgrad))])
      call pure_gauge_metric(point, lambda, m, z, gauge, status)
      full = 0._wp; full(1:3,:) = gauge
      call evaluate_qnm_metric_rows(point, lambda, m, full, rows, ricci, gauge_lorenz, lgrad, mgrad, status)
      call pure_gauge_metric(mirror_point, lambda, m, mz, gauge, status)
      full = 0._wp; full(1:3,:) = gauge
      call evaluate_qnm_metric_rows(mirror_point, lambda, m, full, m_rows, m_ricci, m_gauge_lorenz, m_lgrad, &
        m_mgrad, status)
      worst(2) = max_or_nan([abs(m_gauge_lorenz-epsilon*reflect*gauge_lorenz)])/maxval(abs(gauge_lorenz))
      call prepare_potential_point(r, mu, q, 0.21_wp, m, lambda, 0.02_wp, 0.001_wp, 0.1_wp, fluid, status)
      call prepare_potential_point(r, -mu, mq, 0.21_wp, m, lambda, 0.02_wp, 0.001_wp, 0.1_wp, mirror_fluid, status)
      call evaluate_qnm_metric_rows(point, lambda, m, jets, rows, ricci, lorenz, lgrad, mgrad, status)
      call evaluate_qnm_metric_rows(mirror_point, lambda, m, mjets, m_rows, m_ricci, m_lorenz, m_lgrad, &
        m_mgrad, status)
      call evaluate_potential_closure(fluid, jets, mgrad, v, force, velocity, density, pressure, stress, &
        flux, source, status)
      call evaluate_potential_closure(mirror_fluid, mjets, m_mgrad, mv, m_force, m_velocity, m_density, &
        m_pressure, m_stress, m_flux, m_source, status)
      call assert_true('mirrored closure accepted', status == NEUTRAL_OK)
      worst(3) = max_or_nan([abs(mirror_fluid%inverse-tensor_reflection(fluid%inverse))/maxval(abs(fluid%inverse)), &
        abs(mirror_fluid%kappa2-fluid%kappa2)/fluid%kappa2, abs(mirror_fluid%s-fluid%s)/abs(fluid%s), &
        abs(m_force-epsilon*reflect*force)/maxval(abs(force)), &
        abs(m_velocity-epsilon*reflect*velocity)/maxval(abs(velocity)), &
        abs(m_flux-epsilon*reflect*flux)/maxval(abs(flux)), &
        abs(m_source-epsilon*source)/maxval(abs(source)), &
        abs(m_density-epsilon*density)/abs(density), abs(m_pressure-epsilon*pressure)/abs(pressure), &
        abs(m_stress-epsilon*tensor_reflection(stress))/maxval(abs(stress))])
      write(*,'(A,I0,A,3ES10.3)') '  G-PAR m ', m, ' metric rows, pure gauge, closure gaps ', worst
      call assert_true('G-PAR predicted reflection parity', max_or_nan(worst) <= identity_bar)
    end do
  end subroutine check_parity

  ! Gate 8: non-finite input, H <= 0, K <= 0 and admission failure give a non-OK status and NaN output.
  subroutine check_refusals()
    type(stationary_point) :: point
    type(potential_point) :: fluid
    real(wp) :: q(4,6), nan, inf
    complex(wp) :: jets(6,10), z(6,4), gauge(3,10), v(3)
    complex(wp) :: rows(4,4), ricci(4,4), lorenz(4), lgrad(4,4), mgrad(4,4,4)
    complex(wp) :: force(4), velocity(4), density, pressure, stress(4,4), flux(4), source(2)
    integer :: status

    nan = ieee_value(1._wp, ieee_quiet_nan); inf = ieee_value(1._wp, ieee_positive_inf)
    call sample_potentials(1.3_wp, acos(0.37_wp), q)
    call prepare_point_geometry(1.3_wp, 0.37_wp, q, point)
    jets = (0.1_wp, 0.2_wp); jets(4,7) = cmplx(nan, 0._wp, wp)
    call evaluate_qnm_metric_rows(point, (0.1_wp, 0.3_wp), 2, jets, rows, ricci, lorenz, lgrad, mgrad, status)
    call assert_true('NaN metric jet refused with NaN rows', status == NEUTRAL_BAD_INPUT .and. &
      all(ieee_is_nan(real(rows,wp))) .and. all(ieee_is_nan(real(mgrad,wp))) .and. all(ieee_is_nan(aimag(lorenz))))
    jets(4,7) = (0.1_wp, 0.2_wp)
    call evaluate_qnm_metric_rows(point, cmplx(inf, 0._wp, wp), 2, jets, rows, ricci, lorenz, lgrad, mgrad, status)
    call assert_true('infinite lambda refused', status == NEUTRAL_BAD_INPUT .and. all(ieee_is_nan(real(ricci,wp))))
    z = (0.1_wp, -0.1_wp); z(2,3) = cmplx(0._wp, nan, wp)
    call pure_gauge_metric(point, (0.1_wp, 0.3_wp), 2, z, gauge, status)
    call assert_true('NaN gauge vector refused with NaN jets', status == NEUTRAL_BAD_INPUT .and. &
      all(ieee_is_nan(real(gauge,wp))))
    call prepare_potential_point(1.3_wp, 0.37_wp, q, 0.21_wp, 2, (0.1_wp, 0.3_wp), 0.02_wp, -0.02_wp, 0.1_wp, &
      fluid, status)
    call assert_true('H = 0 refused', status == NEUTRAL_BAD_INPUT .and. all(ieee_is_nan(real(fluid%inverse,wp))))
    call prepare_potential_point(1.3_wp, 0.37_wp, q, 0.21_wp, 2, (0.1_wp, 0.3_wp), 0.02_wp, 0.001_wp, 0._wp, &
      fluid, status)
    call assert_true('K = 0 refused', status == NEUTRAL_BAD_INPUT .and. all(ieee_is_nan(aimag(fluid%inverse))))
    call prepare_potential_point(1.3_wp, 0.37_wp, q, 0.21_wp, 2, (0.1_wp, 0.3_wp), 0.02_wp, 0.001_wp, -0.1_wp, &
      fluid, status)
    call assert_true('K < 0 refused', status == NEUTRAL_BAD_INPUT)
    v = (0.2_wp, 0.1_wp)
    call evaluate_potential_closure(fluid, jets, mgrad, v, force, velocity, density, pressure, stress, flux, &
      source, status)
    call assert_true('closure on a refused point gives NaN', status == NEUTRAL_BAD_INPUT .and. &
      all(ieee_is_nan(real(stress,wp))) .and. all(ieee_is_nan(real(flux,wp))) .and. ieee_is_nan(real(density,wp)))
    q(2,4) = nan
    call prepare_potential_point(1.3_wp, 0.37_wp, q, 0.21_wp, 2, (0.1_wp, 0.3_wp), 0.02_wp, 0.001_wp, 0.1_wp, &
      fluid, status)
    call assert_true('NaN background refused', status == NEUTRAL_BAD_INPUT)
    call sample_potentials(1.3_wp, acos(0.37_wp), q)
    call prepare_potential_point(1.3_wp, 0.37_wp, q, 0.21_wp, 2, (0.1_wp, 0.3_wp), 0.02_wp, 0.001_wp, 0.1_wp, &
      fluid, status)
    call evaluate_qnm_metric_rows(point, (0.1_wp, 0.3_wp), 2, jets, rows, ricci, lorenz, lgrad, mgrad, status)
    v(2) = cmplx(nan, 0._wp, wp)
    call evaluate_potential_closure(fluid, jets, mgrad, v, force, velocity, density, pressure, stress, flux, &
      source, status)
    call assert_true('NaN potential refused with NaN closure', status == NEUTRAL_BAD_INPUT .and. &
      all(ieee_is_nan(real(velocity,wp))) .and. all(ieee_is_nan(aimag(source))))
  end subroutine check_refusals

  ! Rotating, nonconstant background potentials (pattern test_stationary_metric.f90:227-234).
  subroutine sample_potentials(rr, theta, q)
    real(wp), intent(in) :: rr, theta
    real(wp), intent(out) :: q(4,6)
    real(wp), parameter :: aa(4) = [0.02_wp, -0.01_wp, 0.01_wp, 0.002_wp]
    real(wp), parameter :: bb(4) = [0.005_wp, 0.003_wp, 0.004_wp, 0.0008_wp]
    real(wp) :: x, sn

    x = cos(theta); sn = sin(theta)
    q(:,1) = rr**2*(aa+bb*x*x); q(4,1) = q(4,1)+0.01_wp
    q(:,2) = 2._wp*rr*(aa+bb*x*x); q(:,3) = -2._wp*bb*rr**2*x*sn
    q(:,4) = 2._wp*(aa+bb*x*x); q(:,5) = -4._wp*bb*rr*x*sn
    q(:,6) = 2._wp*bb*rr**2*(1._wp-2._wp*x*x)
  end subroutine sample_potentials

  function tensor_reflection(t) result(reflected)
    complex(wp), intent(in) :: t(4,4)
    complex(wp) :: reflected(4,4)
    integer :: a

    do a = 1, 4
      reflected(:,a) = reflect*t(:,a)*reflect(a)
    end do
  end function tensor_reflection

  function pairs(t) result(packed)
    complex(wp), intent(in) :: t(4,4)
    complex(wp) :: packed(10)
    integer :: k

    do k = 1, 10
      packed(k) = t(PAIR_FIRST(k), PAIR_SECOND(k))
    end do
  end function pairs

  function gradient_pairs(t) result(packed)
    complex(wp), intent(in) :: t(4,4,4)
    complex(wp) :: packed(40)
    integer :: c

    do c = 1, 4
      packed(10*(c-1)+1:10*c) = pairs(t(:,:,c))
    end do
  end function gradient_pairs

  ! Largest per-entry gap: relative to the reference, absolute where |reference| < 1e-14.
  real(wp) function entry_gap(actual, parts)
    complex(wp), intent(in) :: actual(:)
    real(wp), intent(in) :: parts(:,:)
    complex(wp) :: reference
    integer :: k

    entry_gap = 0._wp
    do k = 1, size(actual)
      reference = cmplx(parts(1,k), parts(2,k), wp)
      if (abs(reference) < floor) then
        entry_gap = max_or_nan([entry_gap, abs(actual(k)-reference)])
      else
        entry_gap = max_or_nan([entry_gap, abs(actual(k)-reference)/abs(reference)])
      end if
    end do
  end function entry_gap
end program test_qnm_pointwise
