module qnm_mode_mod
  ! Shared eigen-driver of the QNM closures: projected pencil eigenvalue, Muller root, gauge diagnostics.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE, NEUTRAL_BRANCH_LOST, &
    NEUTRAL_DEGENERATE
  use lapack_interfaces_mod, only: zggev
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry
  use perturbation_grid_mod, only: angular_derivative_matrices, field_jets
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows
  use qnm_tensor_grid_mod, only: qnm_grid, qnm_node_block, qnm_unknown_index, outgoing_factor
  implicit none
  private
  public :: smallest_qnm_eigenvalue, muller_qnm_step, muller_qnm_root, helicity_field_jets, &
    metric_jets_from_units, classify_qnm_root

  complex(wp), parameter :: ii = (0._wp, 1._wp)

contains

  ! Eigenvalue of smallest modulus of the pencil S c = mu G c (zggev), its right eigenvector scaled so that
  ! its largest component is 1, and isolation = |mu_2|/|mu_1| (huge for one finite eigenvalue).
  subroutine smallest_qnm_eigenvalue(S, G, value, vector, isolation, status)
    complex(wp), intent(in) :: S(:,:)
    real(wp), intent(in) :: G(:,:)
    complex(wp), intent(out) :: value, vector(:)
    real(wp), intent(out) :: isolation
    integer, intent(out) :: status
    complex(wp), allocatable :: a(:,:), b(:,:), alpha(:), beta(:), vr(:,:), work(:)
    real(wp), allocatable :: rwork(:), modulus(:)
    complex(wp) :: unused(1,1)
    real(wp) :: nan
    integer :: n, i, best, info

    nan = ieee_value(1._wp, ieee_quiet_nan)
    value = cmplx(nan, nan, wp); vector = value; isolation = nan
    status = NEUTRAL_BAD_INPUT
    n = size(S,1)
    if (n == 0 .or. size(S,2) /= n .or. any(shape(G) /= [n, n]) .or. size(vector) /= n) return
    if (.not. all(ieee_is_finite(real(S, wp))) .or. .not. all(ieee_is_finite(aimag(S)))) return
    if (.not. all(ieee_is_finite(G))) return
    allocate(a(n,n), b(n,n), alpha(n), beta(n), vr(n,n), work(8*n), rwork(8*n), modulus(n))
    a = S; b = cmplx(G, 0._wp, wp)
    call zggev('N', 'V', n, a, n, b, n, alpha, beta, unused, 1, vr, n, work, size(work), rwork, info)
    status = NEUTRAL_LINEAR_FAILURE
    if (info /= 0) return
    modulus = huge(1._wp)
    do i = 1, n
      if (abs(beta(i)) <= tiny(1._wp)) cycle
      modulus(i) = abs(alpha(i)/beta(i))
    end do
    status = NEUTRAL_DEGENERATE
    best = minloc(modulus, dim=1)
    if (modulus(best) == huge(1._wp) .or. .not. all(ieee_is_finite(real(vr(:,best), wp)))) return
    value = alpha(best)/beta(best)
    vector = vr(:,best)/vr(maxloc(abs(vr(:,best)), dim=1),best)
    isolation = huge(1._wp)
    if (n > 1 .and. modulus(best) > 0._wp) isolation = minval(modulus, mask=[(i /= best, i = 1, n)])/modulus(best)
    status = NEUTRAL_OK
  end subroutine smallest_qnm_eigenvalue

  ! One Muller step: zero of the quadratic through (x(k), f(k)) nearest x(3).
  pure subroutine muller_qnm_step(x, f, next, status)
    complex(wp), intent(in) :: x(3), f(3)
    complex(wp), intent(out) :: next
    integer, intent(out) :: status
    complex(wp) :: h1, h2, d1, d2, a, b, root, denominator

    next = x(3)
    status = NEUTRAL_DEGENERATE
    h1 = x(2)-x(1); h2 = x(3)-x(2)
    if (h1 == 0._wp .or. h2 == 0._wp .or. h1+h2 == 0._wp) return
    d1 = (f(2)-f(1))/h1; d2 = (f(3)-f(2))/h2
    a = (d2-d1)/(h1+h2)
    b = a*h2+d2
    root = sqrt(b*b-4._wp*f(3)*a)
    denominator = b+root
    if (abs(b-root) > abs(denominator)) denominator = b-root
    if (denominator == 0._wp) return
    next = x(3)-2._wp*f(3)/denominator
    if (.not. ieee_is_finite(real(next, wp)) .or. .not. ieee_is_finite(aimag(next))) return
    status = NEUTRAL_OK
  end subroutine muller_qnm_step

  ! Complex Muller iteration on evaluate(omega) from three starting points, until |d omega|/|omega| <= tolerance
  ! (NEUTRAL_BRANCH_LOST after max_iterations). With stagnation, it also stops once the step, below 1e-9,
  ! fails to decrease twice in a row (the rounding floor). last_step is the final relative step and spread the
  ! largest relative distance among the last three iterates.
  subroutine muller_qnm_root(evaluate, start, tolerance, max_iterations, root, value, iterations, status, &
      last_step, spread, stagnation)
    interface
      subroutine evaluate(omega, value, status)
        import :: wp
        complex(wp), intent(in) :: omega
        complex(wp), intent(out) :: value
        integer, intent(out) :: status
      end subroutine evaluate
    end interface
    complex(wp), intent(in) :: start(3)
    real(wp), intent(in) :: tolerance
    integer, intent(in) :: max_iterations
    complex(wp), intent(out) :: root, value
    integer, intent(out) :: iterations, status
    real(wp), intent(out), optional :: last_step, spread
    logical, intent(in), optional :: stagnation
    complex(wp) :: x(3), f(3), next
    real(wp) :: step, previous, nan
    integer :: k, rises
    logical :: stop_at_floor

    nan = ieee_value(1._wp, ieee_quiet_nan)
    root = cmplx(nan, nan, wp); value = root; iterations = 0
    if (present(last_step)) last_step = nan
    if (present(spread)) spread = nan
    stop_at_floor = .false.
    if (present(stagnation)) stop_at_floor = stagnation
    status = NEUTRAL_BAD_INPUT
    if (.not. all(ieee_is_finite(real(start, wp))) .or. .not. all(ieee_is_finite(aimag(start)))) return
    if (.not. ieee_is_finite(tolerance) .or. tolerance <= 0._wp .or. max_iterations < 1) return
    x = start
    do k = 1, 3
      call evaluate(x(k), f(k), status)
      if (status /= NEUTRAL_OK) return
    end do
    previous = huge(1._wp); rises = 0
    do iterations = 1, max_iterations
      call muller_qnm_step(x, f, next, status)
      if (status /= NEUTRAL_OK) return
      step = abs(next-x(3))/abs(next)
      x = [x(2), x(3), next]; f(1:2) = f(2:3)
      call evaluate(next, f(3), status)
      if (status /= NEUTRAL_OK) return
      if (step < 1.e-9_wp .and. step >= previous) then
        rises = rises+1
      else
        rises = 0
      end if
      previous = min(previous, step)
      if (step <= tolerance .or. f(3) == 0._wp .or. (stop_at_floor .and. rises >= 2)) then
        root = x(3); value = f(3)
        if (present(last_step)) last_step = step
        if (present(spread)) spread = max(abs(x(3)-x(2)), abs(x(3)-x(1)), abs(x(2)-x(1)))/abs(x(3))
        status = NEUTRAL_OK
        return
      end if
    end do
    iterations = max_iterations
    status = NEUTRAL_BRANCH_LOST
  end subroutine muller_qnm_root

  ! Jets (value, d_r, d_theta, d_rr, d_rtheta, d_thetatheta) of the ten helicity coefficients u_k on the grid
  ! from a solution vector in the layout of qnm_unknown_index (dropped centre values are zero).
  subroutine helicity_field_jets(grid, powers, solution, jets)
    type(qnm_grid), intent(inout) :: grid
    integer, intent(in) :: powers(2,10)
    complex(wp), intent(in) :: solution(:)
    complex(wp), allocatable, intent(out) :: jets(:,:,:,:)
    real(wp), allocatable :: Dt(:,:), Dtt(:,:), Dt0(:,:), Dtt0(:,:), field(:,:), re_jets(:,:,:), im_jets(:,:,:)
    complex(wp), allocatable :: values(:,:)
    integer :: n_s, n_mu, k, i, j, index

    n_s = grid%n_s; n_mu = grid%n_mu
    allocate(jets(6,n_s,n_mu,10), Dt(n_mu,n_mu), Dtt(n_mu,n_mu), Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu), &
      field(n_s,n_mu), values(n_s,n_mu))
    do k = 1, 10
      call angular_derivative_matrices(grid, powers(1,k), powers(2,k), Dt0, Dtt0, Dt, Dtt)
      values = 0._wp
      do j = 1, n_mu
        do i = 1, n_s
          index = qnm_unknown_index(n_mu, powers, k, i, j)
          if (index > 0) values(i,j) = solution(index)
        end do
      end do
      field = real(values, wp)
      call field_jets(field, grid%Dr, grid%Drr, Dt, Dtt, re_jets)
      field = aimag(values)
      call field_jets(field, grid%Dr, grid%Drr, Dt, Dtt, im_jets)
      jets(:,:,:,k) = cmplx(re_jets, im_jets, wp)
    end do
  end subroutine helicity_field_jets

  ! Metric jets (jets of C over chi) at a point from the jets of the ten u_k and the unit jets of qnm_node_block.
  pure function metric_jets_from_units(unit_jets, u_jets) result(jets)
    complex(wp), intent(in) :: unit_jets(6,10,10,6), u_jets(6,10)
    complex(wp) :: jets(6,10)
    integer :: k, t

    jets = 0._wp
    do k = 1, 10
      do t = 1, 6
        jets = jets+u_jets(t,k)*unit_jets(:,:,k,t)
      end do
    end do
  end function metric_jets_from_units

  ! Gauge diagnostics of a converged root, necessary only (fullgr_solver_plan_2.md P5 steps 1 and 3):
  ! lorenz_ratio = max ||C|| / max ||grad h|| over nodes 2..n_s-1 (g-scaled components, chi restored);
  ! tt_ratio = max ||TT part of the spatial amplitude|| / max ||amplitude|| at the outer node, the amplitude
  ! being u(SMAX) in the orthonormal cylindrical frame and TT transverse to the radial direction.
  subroutine classify_qnm_root(grid, powers, lambda, m_mode, mass, solution, lorenz_ratio, tt_ratio, status, &
      incoming_phase)
    type(qnm_grid), intent(inout) :: grid
    integer, intent(in) :: powers(2,10), m_mode
    complex(wp), intent(in) :: lambda, solution(:)
    real(wp), intent(in) :: mass
    real(wp), intent(out) :: lorenz_ratio, tt_ratio
    integer, intent(out) :: status
    logical, intent(in), optional :: incoming_phase
    type(stationary_point) :: point
    complex(wp), allocatable :: u_jets(:,:,:,:)
    complex(wp) :: unit_jets(6,10,10,6), block(10,10,6), jets(6,10), rows(4,4), ricci(4,4), lorenz(4)
    complex(wp) :: lorenz_gradient(4,4), metric_gradient(4,4,4), chi, amplitude(4,4), spatial(3,3), tt(3,3)
    complex(wp) :: phase_lambda
    real(wp) :: scale(4), c_max, g_max, a_max, tt_max, projector(3,3), normal(3), sn
    integer :: i, j, k, a, b, c

    lorenz_ratio = huge(1._wp); tt_ratio = huge(1._wp)
    status = NEUTRAL_BAD_INPUT
    if (size(solution) /= qnm_unknown_index(grid%n_mu, powers, 10, grid%n_s, grid%n_mu)) return
    phase_lambda = lambda
    if (present(incoming_phase)) then
      if (incoming_phase) phase_lambda = -lambda
    end if
    call helicity_field_jets(grid, powers, solution, u_jets)
    c_max = 0._wp; g_max = 0._wp
    do i = 2, grid%n_s-1
      chi = outgoing_factor(grid%s(i), grid%r_e, mass, phase_lambda)
      do j = 1, grid%n_mu
        call prepare_point_geometry(grid%r(i), grid%mu(j), grid%potentials(:,:,i,j), point)
        call qnm_node_block(point, grid%s(i), grid%r_e, mass, lambda, m_mode, block, status, &
          unit_jets=unit_jets, incoming_phase=incoming_phase)
        if (status /= NEUTRAL_OK) return
        jets = metric_jets_from_units(unit_jets, u_jets(:,i,j,:))
        call evaluate_qnm_metric_rows(point, lambda, m_mode, jets, rows, ricci, lorenz, lorenz_gradient, &
          metric_gradient, status)
        if (status /= NEUTRAL_OK) return
        scale = sqrt(abs([point%g(1,1), point%g(2,2), point%g(3,3), point%g(4,4)]))
        c_max = max(c_max, abs(chi)*norm2(abs(lorenz/scale)))
        do c = 1, 4
          do b = 1, 4
            do a = 1, 4
              g_max = max(g_max, abs(chi*metric_gradient(a,b,c))/(scale(a)*scale(b)*scale(c)))
            end do
          end do
        end do
      end do
    end do
    status = NEUTRAL_DEGENERATE
    if (g_max <= tiny(1._wp)) return
    lorenz_ratio = c_max/g_max
    a_max = 0._wp; tt_max = 0._wp
    do j = 1, grid%n_mu
      jets(1,:) = 0._wp
      do k = 1, 10
        jets(1,k) = u_jets(1,grid%n_s,j,k)
      end do
      ! Orthonormal (t, rho, phi, z) components of the helicity basis (qnm_tensor_grid_mod frame).
      amplitude = 0._wp
      amplitude(1,1) = jets(1,1); amplitude(1,4) = jets(1,2); amplitude(4,4) = jets(1,3)
      amplitude(2,2) = 2._wp*jets(1,4)+jets(1,9)+jets(1,10)
      amplitude(3,3) = 2._wp*jets(1,4)-jets(1,9)-jets(1,10)
      amplitude(1,2) = jets(1,5)+jets(1,6); amplitude(1,3) = ii*(jets(1,5)-jets(1,6))
      amplitude(4,2) = jets(1,7)+jets(1,8); amplitude(4,3) = ii*(jets(1,7)-jets(1,8))
      amplitude(2,3) = ii*(jets(1,9)-jets(1,10))
      amplitude(2,1) = amplitude(1,2); amplitude(3,1) = amplitude(1,3); amplitude(4,1) = amplitude(1,4)
      amplitude(2,4) = amplitude(4,2); amplitude(3,4) = amplitude(4,3); amplitude(3,2) = amplitude(2,3)
      sn = sqrt(1._wp-grid%mu(j)**2)
      normal = [sn, 0._wp, grid%mu(j)]
      projector = 0._wp
      do a = 1, 3
        projector(a,a) = 1._wp
        projector(a,:) = projector(a,:)-normal(a)*normal
      end do
      spatial = matmul(projector, matmul(amplitude(2:4,2:4), projector))
      tt = spatial
      do a = 1, 3
        tt(a,:) = tt(a,:)-0.5_wp*projector(a,:)*(spatial(1,1)+spatial(2,2)+spatial(3,3))
      end do
      a_max = max(a_max, sqrt(sum(abs(amplitude)**2)))
      tt_max = max(tt_max, sqrt(sum(abs(tt)**2)))
    end do
    if (a_max <= tiny(1._wp)) return
    tt_ratio = tt_max/a_max
    status = NEUTRAL_OK
  end subroutine classify_qnm_root
end module qnm_mode_mod
