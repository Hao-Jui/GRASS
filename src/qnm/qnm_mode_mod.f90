module qnm_mode_mod
  ! Shared eigen-driver of the QNM closures: projected pencil eigenvalue, Muller root, gauge diagnostics.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE, NEUTRAL_BRANCH_LOST, &
    NEUTRAL_DEGENERATE
  use lapack_interfaces_mod, only: dgesvd, zggev, zgesvd, zgeev, zgetrf, zgetrs
  use cheb_mod, only: cheb_coeffs_dct1
  use spectral_hub_mod, only: chebyshev_lobatto_points
  use toolkit_mod, only: max_or_nan
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry
  use perturbation_grid_mod, only: angular_derivative_matrices, field_jets
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows
  use qnm_tensor_grid_mod, only: qnm_grid, qnm_node_block, qnm_unknown_index, outgoing_factor
  implicit none
  private
  public :: smallest_qnm_eigenvalue, muller_qnm_step, muller_qnm_root, newton_qnm_root, helicity_field_jets, &
    metric_jets_from_units, classify_qnm_root, sampled_qnm_roots, sampled_qnm_report, polynomial_matrix_value, &
    barycentric_spectrum
  public :: survey_qnm_band, qnm_survey_settings, qnm_survey_result, qnm_survey_floor_attempt, select_qnm_trial_set
  public :: survey_result_modes
  public :: sign_changes, qnm_gram_condition, survey_trial_request
  public :: qnm_root_certificate, qnm_taylor_attempt

  complex(wp), parameter :: ii = (0._wp, 1._wp)
  integer, parameter :: n_reported_floors = 4, max_certification_calls = 3, max_hermite_passes = 4
  real(wp), parameter :: certification_distance = 1.e-6_wp, pole_fraction = 1.e-3_wp
  integer, parameter, public :: taylor_accepted = 0, taylor_frequency_limit = 1, taylor_pole_limit = 2, &
    taylor_pencil_refused = 3

  type qnm_survey_settings
    integer :: spherical_trials(2,2) = reshape([8, 0, 5, 0], [2, 2])
    integer :: rotating_trials(2,3) = reshape([5, 2, 5, 3, 7, 2], [2, 3])
    real(wp) :: gram_cutoff = 1.e15_wp
    integer :: stencil_radius = 2
    real(wp) :: stencil_shift = 1.e-9_wp, tolerance_min = 1.e-10_wp, floor_factor = 4._wp
    integer :: windows = 8, degrees(2) = [6, 12], bisections = 1
    integer :: certification_calls = max_certification_calls
    real(wp) :: held_out_limit = 0.02_wp, match_fraction = 0.02_wp, locality_fraction = 1.e-3_wp
    real(wp) :: window_ellipse = 1.1_wp, duplicate_tolerance = 1.e-8_wp, cache_ulps = 8._wp
    real(wp) :: tail_limit = 1.e-4_wp
    logical :: rational_search = .true.
    integer :: rational_max_level = 2
    real(wp) :: rational_tolerances(2) = [1.e-7_wp, 1.e-9_wp], rational_held_out = 1.e-5_wp
    integer :: hermite_samples = 9
  end type qnm_survey_settings

  type qnm_survey_floor_attempt
    complex(wp) :: omega = (0._wp, 0._wp)
    real(wp) :: value = 0._wp
    integer :: ray = 0  ! 0 for the real band, +1 and -1 for the imaginary rays.
    logical :: measured = .false.
  end type qnm_survey_floor_attempt

  type qnm_root_certificate
    complex(wp) :: omega = (0._wp, 0._wp)
    real(wp) :: margin = huge(1._wp), rcond = -1._wp
    integer :: status = NEUTRAL_BAD_INPUT, factorizations = 0
    logical :: taylor = .false.
  end type qnm_root_certificate

  type qnm_taylor_attempt
    complex(wp) :: omega, step
    real(wp) :: pole_distance = huge(1._wp)
    integer :: outcome = taylor_pencil_refused
  end type qnm_taylor_attempt

  ! Incomplete endpoints are frequencies in the complex plane. Node rows are pole then equator.
  type qnm_survey_result
    integer :: status = NEUTRAL_BAD_INPUT, selected_set(2) = -1
    integer :: floor_evaluations = 0, survey_evaluations = 0
    integer :: floor_factorizations = 0, survey_factorizations = 0
    integer :: sample_evaluations = 0, certification_evaluations = 0, taylor_extra_solves = 0
    type(qnm_root_certificate), allocatable :: certificates(:)
    type(qnm_taylor_attempt), allocatable :: taylor_attempts(:)
    ! First four measured real-band floors and last measured floor on each of the +i, -i rays.
    real(wp) :: gram_condition = huge(1._wp), floors(n_reported_floors) = 0._wp, ray_floors(2) = 0._wp
    type(qnm_survey_floor_attempt), allocatable :: floor_attempts(:)
    complex(wp), allocatable :: roots(:), incomplete_windows(:,:)
    complex(wp), allocatable :: truncation_shifts(:)
    real(wp), allocatable :: estimates(:), tolerances(:)
    integer, allocatable :: node_counts(:,:)
    ! Rational search stage: samples, passes, final support size and residual, last level per window, and the
    ! windows surveyed by the landed window rule instead.
    integer :: rational_samples = 0, rational_passes = 0, rational_degree = 0
    real(wp) :: rational_gap = huge(1._wp)
    real(wp) :: loewner_condition = -1._wp, loewner_held_out = -1._wp
    real(wp), allocatable :: hermite_scan_wall(:)
    integer :: hermite_polish_refusals = 0, hermite_certification_refusals = 0, hermite_near_poles = 0
    integer :: hermite_samples = 0
    logical :: hermite_refused = .false.
    real(wp) :: hermite_training_gap = -1._wp
    integer, allocatable :: rational_levels(:), fallback_windows(:)
    complex(wp), allocatable :: vectors(:,:)  ! (:,n): the eigenvector of roots(n)
  end type qnm_survey_result

  abstract interface
    ! With trial_count, populate one floor slot (slot 1 starts the survey). Without it,
    ! select the slot and release the floor workspace; slot zero releases it without selection.
    subroutine survey_prepare(state, orders, gram, gram_condition, status, trial_slot, trial_count)
      import :: wp
      class(*), intent(inout), target :: state
      integer, intent(in) :: orders(2)
      real(wp), allocatable, intent(out) :: gram(:,:)
      real(wp), intent(out) :: gram_condition
      integer, intent(out) :: status
      integer, intent(in), optional :: trial_slot, trial_count
    end subroutine survey_prepare

    ! A positive slot requests a floor trial. An absent or zero slot uses the selected trial.
    subroutine survey_evaluate(state, omega, value, pencil, status, skip_rcond, trial_slot, factorizations, margin, rcond)
      import :: wp
      class(*), intent(inout) :: state
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      complex(wp), allocatable, intent(out) :: pencil(:,:)
      integer, intent(out) :: status
      logical, intent(in), optional :: skip_rcond
      integer, intent(in), optional :: trial_slot
      integer, intent(out), optional :: factorizations
      real(wp), intent(out), optional :: margin, rcond
    end subroutine survey_evaluate

    ! Full and exact pencils use the survey's frequency convention. Derivatives are with respect to lambda = i omega.
    ! With no full-pencil request, evaluate only the exact part at zero metric LUs. Leave exact outputs unallocated
    ! when the pencil has no exact part. An allocated exact part must supply both of its requested derivatives.
    subroutine survey_split(state, omega, status, factorizations, pencil, pencil_dlambda, pencil_dlambda2, &
        exact, exact_dlambda, exact_dlambda2, skip_rcond, pole_distance, margin, rcond)
      import :: wp
      class(*), intent(inout) :: state
      complex(wp), intent(in) :: omega
      integer, intent(out) :: status, factorizations
      complex(wp), allocatable, intent(out), optional :: pencil(:,:), pencil_dlambda(:,:), pencil_dlambda2(:,:)
      complex(wp), allocatable, intent(out), optional :: exact(:,:), exact_dlambda(:,:), exact_dlambda2(:,:)
      logical, intent(in), optional :: skip_rcond
      real(wp), intent(out), optional :: pole_distance, margin, rcond
    end subroutine survey_split

    subroutine survey_nodes(state, vector, nodes)
      import :: wp
      class(*), intent(in) :: state
      complex(wp), intent(in) :: vector(:)
      integer, intent(out) :: nodes(2)
    end subroutine survey_nodes

    subroutine survey_band_lower(state, lower, status)
      import :: wp
      class(*), intent(inout) :: state
      real(wp), intent(out) :: lower
      integer, intent(out) :: status
    end subroutine survey_band_lower
  end interface

  type qnm_survey_sample
    complex(wp) :: omega, value
    complex(wp) :: exact_step = (0._wp, 0._wp)
    complex(wp), allocatable :: pencil(:,:)
    complex(wp), allocatable :: derivatives(:,:,:), exact_jet(:,:,:)
    type(qnm_root_certificate) :: certificate
    logical :: condition_checked, training
  end type qnm_survey_sample

  type qnm_survey_context
    type(qnm_survey_settings) :: settings
    class(*), pointer :: closure => null()
    procedure(survey_evaluate), nopass, pointer :: evaluate => null()
    procedure(survey_split), nopass, pointer :: split => null()
    procedure(survey_split), nopass, pointer :: certify_split => null()
    logical :: quadratic_exact = .false.
    logical :: keep_training_pencils = .false.
    complex(wp) :: direction = (1._wp, 0._wp)
    type(qnm_survey_floor_attempt), allocatable :: floor_attempts(:)
    integer :: floor_evaluations = 0, floor_factorizations = 0
    integer :: cached = 0, evaluations = 0, factorizations = 0
    integer :: certification_evaluations = 0, taylor_extra_solves = 0
    type(qnm_taylor_attempt), allocatable :: taylor_attempts(:)
    type(qnm_survey_sample), allocatable :: cache(:)
  end type qnm_survey_context

  type hermite_model
    complex(wp), allocatable :: values(:,:,:), derivatives(:,:,:,:), nodes(:), weights(:)
  end type hermite_model

  ! Diagnostics of sampled_qnm_roots: true evaluations (samples and certification), samples, degree of the final
  ! model, held-out error (rules 1, 2: the half-degree model at the samples it did not use, largest Frobenius norm
  ! over the largest sample norm; rule 3: largest change of the Taylor coefficients between N/2 and N samples over
  ! the largest coefficient), Laurent ratio and its bar (rule 3), the model of the scaled pencil diag(G)^-1/2 S
  ! diag(G)^-1/2 in the variable t = (omega-centre)/half (Chebyshev or monomial basis), the model roots of the
  ! previous nested degree (polished, not certified), whether the stopping rule of rules 2, 3 was met before the
  ! largest degree, and, per returned root, acceptance at the rounding floor. Rule 4 (rational): degree is the
  ! support size of the final fit, held_out its largest relative residual off the support, model(:,:,1:degree) its
  ! support pencils at the nodes support(:) with barycentric weights(:); passes, last level per window and the
  ! windows left to the landed window rule.
  type sampled_qnm_report
    integer :: evaluations = 0, samples = 0, degree = 0, passes = 0
    real(wp) :: held_out = huge(1._wp), laurent_ratio = huge(1._wp), laurent_bar = huge(1._wp)
    real(wp) :: loewner_condition = -1._wp, loewner_held_out = -1._wp
    real(wp), allocatable :: hermite_scan_wall(:)
    integer :: hermite_polish_refusals = 0, hermite_certification_refusals = 0, hermite_near_poles = 0
    logical :: chebyshev = .true., converged = .false., rational = .false.
    complex(wp) :: centre = (0._wp, 0._wp), half = (0._wp, 0._wp)
    real(wp), allocatable :: scale(:)
    real(wp), allocatable :: tolerances(:)
    type(qnm_root_certificate), allocatable :: certificates(:)
    complex(wp), allocatable :: model(:,:,:), coarse_roots(:), support(:), weights(:)
    logical, allocatable :: at_floor(:), incomplete(:)
    integer, allocatable :: levels(:), fallback(:)
  end type sampled_qnm_report

contains

  ! Sign changes along a profile scaled to unit maximum.
  pure integer function sign_changes(values) result(changes)
    real(wp), intent(in) :: values(:)
    real(wp) :: last
    integer :: i

    changes = 0; last = 0._wp
    do i = 1, size(values)
      if (abs(values(i)) <= 1.e-12_wp) cycle
      if (last*values(i) < 0._wp) changes = changes+1
      last = values(i)
    end do
  end function sign_changes

  subroutine qnm_gram_condition(gram, condition, status)
    real(wp), intent(in) :: gram(:,:)
    real(wp), intent(out) :: condition
    integer, intent(out) :: status
    real(wp), allocatable :: copy(:,:), sigma(:), work(:)
    real(wp) :: unused_u(1,1), unused_vt(1,1)
    integer :: n, k, info

    condition = huge(1._wp)
    status = NEUTRAL_BAD_INPUT
    n = size(gram,1)
    if (n == 0 .or. size(gram,2) /= n .or. .not. all(ieee_is_finite(gram))) return
    copy = gram
    allocate(sigma(n), work(1))
    call dgesvd('N', 'N', n, n, copy, n, sigma, unused_u, 1, unused_vt, 1, work, -1, info)
    if (info /= 0) return
    k = int(work(1)); deallocate(work); allocate(work(k))
    call dgesvd('N', 'N', n, n, copy, n, sigma, unused_u, 1, unused_vt, 1, work, size(work), info)
    if (info /= 0 .or. sigma(n) <= 0._wp) return
    condition = sigma(1)/sigma(n)
    status = NEUTRAL_OK
  end subroutine qnm_gram_condition

  ! Decode the shared callback slot protocol. Each closure owns its trial storage.
  pure subroutine survey_trial_request(trial_slot, slot, trial_count, reset, valid)
    integer, intent(in), optional :: trial_slot, trial_count
    integer, intent(out) :: slot
    logical, intent(out), optional :: reset, valid

    slot = 0
    if (present(trial_slot)) slot = trial_slot
    if (present(reset)) reset = .not. present(trial_slot)
    if (present(valid)) valid = .true.
    if (.not. present(trial_count)) return
    if (present(reset)) reset = slot == 1
    if (present(valid)) valid = slot >= 1 .and. slot <= trial_count
  end subroutine survey_trial_request

  ! Eigenvalue of smallest modulus of the pencil S c = mu G c (zggev), its right eigenvector scaled so that
  ! its largest component is 1, and isolation = |mu_2|/|mu_1| (huge for one finite eigenvalue).
  ! Optionally return the left eigenvector or the slope with respect to omega, given dS/dlambda.
  subroutine smallest_qnm_eigenvalue(S, G, value, vector, isolation, status, left_vector, pencil_dlambda, value_domega)
    complex(wp), intent(in) :: S(:,:)
    real(wp), intent(in) :: G(:,:)
    complex(wp), intent(out) :: value, vector(:)
    real(wp), intent(out) :: isolation
    integer, intent(out) :: status
    complex(wp), intent(out), optional :: left_vector(:)
    complex(wp), intent(in), optional :: pencil_dlambda(:,:)
    complex(wp), intent(out), optional :: value_domega
    complex(wp), allocatable :: a(:,:), b(:,:), alpha(:), beta(:), vl(:,:), vr(:,:), work(:)
    real(wp), allocatable :: rwork(:), modulus(:)
    complex(wp) :: unused(1,1), denominator, slope
    real(wp) :: nan
    integer :: n, i, best, info

    nan = ieee_value(1._wp, ieee_quiet_nan)
    value = cmplx(nan, nan, wp); vector = value; isolation = nan
    if (present(left_vector)) left_vector = value
    if (present(value_domega)) value_domega = value
    status = NEUTRAL_BAD_INPUT
    n = size(S,1)
    if (n == 0 .or. size(S,2) /= n .or. any(shape(G) /= [n, n]) .or. size(vector) /= n) return
    if (present(left_vector)) then
      if (size(left_vector) /= n) return
    end if
    if (present(value_domega)) then
      if (.not. present(pencil_dlambda)) return
      if (any(shape(pencil_dlambda) /= [n, n])) return
    end if
    if (.not. all(ieee_is_finite(real(S, wp))) .or. .not. all(ieee_is_finite(aimag(S)))) return
    if (.not. all(ieee_is_finite(G))) return
    allocate(a(n,n), b(n,n), alpha(n), beta(n), vr(n,n), work(8*n), rwork(8*n), modulus(n))
    a = S; b = cmplx(G, 0._wp, wp)
    if (present(left_vector) .or. present(value_domega)) then
      allocate(vl(n,n))
      call zggev('V', 'V', n, a, n, b, n, alpha, beta, vl, n, vr, n, work, size(work), rwork, info)
    else
      call zggev('N', 'V', n, a, n, b, n, alpha, beta, unused, 1, vr, n, work, size(work), rwork, info)
    end if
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
    if (allocated(vl)) then
      if (count(modulus == modulus(best)) > 1) return
      if (.not. all(ieee_is_finite(real(vl(:,best), wp))) .or. .not. all(ieee_is_finite(aimag(vl(:,best))))) return
      if (present(left_vector)) left_vector = vl(:,best)
    end if
    value = alpha(best)/beta(best)
    vector = vr(:,best)/vr(maxloc(abs(vr(:,best)), dim=1),best)
    if (present(value_domega)) then
      denominator = dot_product(vl(:,best), matmul(G, vector))
      if (.not. all(ieee_is_finite([real(denominator, wp), aimag(denominator)]))) return
      if (denominator == 0._wp) return
      slope = (0._wp, 1._wp)*dot_product(vl(:,best), matmul(pencil_dlambda, vector))/denominator
      if (.not. all(ieee_is_finite([real(slope, wp), aimag(slope)]))) return
      value_domega = slope
    end if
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
      call update_step_history(step, previous, rises)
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

  ! One evaluation per Newton step. Return the updated root, leaving its evaluation to the caller.
  subroutine newton_qnm_root(evaluate, start, tolerance, max_iterations, root, iterations, status, &
      last_step, spread, stagnation)
    interface
      subroutine evaluate(omega, value, slope, status)
        import :: wp
        complex(wp), intent(in) :: omega
        complex(wp), intent(out) :: value, slope
        integer, intent(out) :: status
      end subroutine evaluate
    end interface
    complex(wp), intent(in) :: start
    real(wp), intent(in) :: tolerance
    integer, intent(in) :: max_iterations
    complex(wp), intent(out) :: root
    integer, intent(out) :: iterations, status
    real(wp), intent(out), optional :: last_step, spread
    logical, intent(in), optional :: stagnation
    complex(wp) :: x(3), value, slope, next
    real(wp) :: step, previous, nan
    integer :: rises
    logical :: stop_at_floor

    nan = ieee_value(1._wp, ieee_quiet_nan)
    root = cmplx(nan, nan, wp); iterations = 0
    if (present(last_step)) last_step = nan
    if (present(spread)) spread = nan
    stop_at_floor = .false.
    if (present(stagnation)) stop_at_floor = stagnation
    status = NEUTRAL_BAD_INPUT
    if (.not. ieee_is_finite(real(start, wp)) .or. .not. ieee_is_finite(aimag(start))) return
    if (.not. ieee_is_finite(tolerance) .or. tolerance <= 0._wp .or. max_iterations < 1) return
    x = start
    previous = huge(1._wp); rises = 0
    do iterations = 1, max_iterations
      call evaluate(x(3), value, slope, status)
      if (status /= NEUTRAL_OK) return
      status = NEUTRAL_DEGENERATE
      if (.not. ieee_is_finite(real(slope, wp)) .or. .not. ieee_is_finite(aimag(slope))) return
      if (slope == 0._wp) return
      next = x(3)-value/slope
      if (.not. ieee_is_finite(real(next, wp)) .or. .not. ieee_is_finite(aimag(next))) return
      if (next == 0._wp) return
      step = abs(next-x(3))/abs(next)
      x = [x(2), x(3), next]
      call update_step_history(step, previous, rises)
      if (step <= tolerance .or. (stop_at_floor .and. rises >= 2)) then
        root = next
        if (present(last_step)) last_step = step
        if (present(spread)) spread = max(abs(x(3)-x(2)), abs(x(3)-x(1)), abs(x(2)-x(1)))/abs(x(3))
        status = NEUTRAL_OK
        return
      end if
    end do
    iterations = max_iterations
    status = NEUTRAL_BRANCH_LOST
  end subroutine newton_qnm_root

  pure subroutine update_step_history(step, previous, rises)
    real(wp), intent(in) :: step
    real(wp), intent(inout) :: previous
    integer, intent(inout) :: rises

    if (step < 1.e-9_wp .and. step >= previous) then
      rises = rises+1
    else
      rises = 0
    end if
    previous = min(previous, step)
  end subroutine update_step_history

  ! Roots of det S(omega) = 0 from a matrix model of the projected pencil (S(omega), G), G = gram constant, sampled
  ! through sample (the closure's evaluation with its pencil output); every returned root is certified by true
  ! evaluations. Exactly one rule:
  !   seed (rule 1): Chebyshev model of degree 4 on the radial segment seed (1 +- 1e-2), re-centred once on the model
  !     root nearest the seed when that root has |Re t| or |Im t| > 1; one root (NEUTRAL_BRANCH_LOST if none);
  !   window = [a, b], 0 < a < b (rule 2): Chebyshev model on the real segment, degree 12 doubled by nesting at most
  !     twice until the model roots inside the Bernstein ellipse rho = 1.1 keep their number and move < 1e-8;
  !   radius = R (rule 3): Taylor model of S about lambda = 0 from N = 16 samples on |lambda| = R (direct DFT: the
  !     only FFT binding, cheb_mod's, is the real DCT-I), doubled by nesting at most twice until the coefficients agree
  !     to 1e-10; refused (NEUTRAL_DEGENERATE) at any N where the Laurent part max |c_-m| exceeds
  !     max(2 |c_N/2|, 1e-13 max |c_k|), a pole of S inside the disk; model roots with |lambda| < 0.9 R;
  !   band = [a, b] with survey (rule 4): set-valued AAA rational model on the band survey's windows, the windows
  !     that fail its checks listed in report%fallback (rational_band).
  ! degree replaces 4, 12 or N/2; below 2 it is refused. Model roots: polynomial_pencil of the model of the scaled
  ! pencil (G^-1 S is never formed), zggev, then muller_qnm_root on the smallest eigenvalue of the model pencil.
  ! Certification: a true evaluation gives mu and the estimate |mu/mu'|/|omega| (mu' by central difference on the
  ! model), accepted at tolerance (default 1e-10), otherwise omega takes the Newton step, at most three true
  ! evaluations; with stagnation an estimate below 1e-9 that fails to decrease twice is accepted at the rounding floor
  ! and flagged (the rule of muller_qnm_root); a step leaving 1e-3 |half| of the model root rejects it. A converged
  ! root takes the accepted correction when enabled; its vector belongs to the evaluated pencil. A refused sample refuses the
  ! call with its status; a refused certification rejects the candidate. The band survey can retry after a local floor
  ! measurement when the certification budget is exhausted.
  subroutine sampled_qnm_roots(sample, gram, roots, estimates, status, seed, window, radius, tolerance, &
      stagnation, degree, vectors, report, survey, band, sample_jet, correct_model_step, evaluated_root)
    interface
      subroutine sample(omega, value, pencil, status)
        import :: wp
        complex(wp), intent(in) :: omega
        complex(wp), intent(out) :: value
        complex(wp), allocatable, intent(out) :: pencil(:,:)
        integer, intent(out) :: status
      end subroutine sample
      subroutine sample_jet(omega, value, pencil, status, pencil_dlambda)
        import :: wp
        complex(wp), intent(in) :: omega
        complex(wp), intent(out) :: value
        complex(wp), allocatable, intent(out) :: pencil(:,:)
        integer, intent(out) :: status
        complex(wp), allocatable, intent(out), optional :: pencil_dlambda(:,:)
      end subroutine sample_jet
    end interface
    optional :: sample, sample_jet
    real(wp), intent(in) :: gram(:,:)
    complex(wp), allocatable, intent(out) :: roots(:)
    real(wp), allocatable, intent(out) :: estimates(:)
    integer, intent(out) :: status
    complex(wp), intent(in), optional :: seed
    real(wp), intent(in), optional :: window(2), radius, tolerance
    logical, intent(in), optional :: stagnation, correct_model_step
    integer, intent(in), optional :: degree
    complex(wp), allocatable, intent(out), optional :: vectors(:,:)
    type(sampled_qnm_report), intent(out), optional :: report
    type(qnm_survey_context), intent(inout), optional :: survey
    real(wp), intent(in), optional :: band(2)
    complex(wp), intent(out), optional :: evaluated_root
    real(wp), parameter :: ELLIPSE = 1.1_wp, DISK = 0.9_wp, MOVE = 1.e-8_wp, AGREE = 1.e-10_wp
    type(sampled_qnm_report) :: info
    type(qnm_root_certificate) :: certificate
    type(hermite_model), target :: primary_hermite
    type(hermite_model), pointer :: active_hermite
    complex(wp), allocatable :: samples(:,:,:), candidates(:), previous(:), vector_list(:,:), hermite_training_nodes(:)
    complex(wp), allocatable :: root_steps(:)
    real(wp), allocatable :: scaled_gram(:,:), window_limits(:,:)
    logical, allocatable :: floor_list(:)
    complex(wp) :: root, t, vector(size(gram,1)), accepted_step
    real(wp) :: stop_tolerance, estimate, cert_tolerance, locality, ellipse_radius, duplicate_tolerance
    real(wp) :: model_norms(0:6), largest_model_norm, window_half
    integer :: nt, d, level, i, j, refusal, cert_calls
    logical :: floor_rule, at_floor, accepted, matched, has_exact, collect_hermite, train_hermite, model_correction

    nt = size(gram,1)
    nullify(active_hermite)
    has_exact = .false.
    collect_hermite = .false.
    train_hermite = .false.
    allocate(roots(0), estimates(0), vector_list(nt,0), floor_list(0), root_steps(0))
    status = NEUTRAL_BAD_INPUT
    if (count([present(sample), present(survey), present(sample_jet)]) /= 1) return
    stop_tolerance = 1.e-10_wp
    if (present(tolerance)) stop_tolerance = tolerance
    floor_rule = .false.
    if (present(stagnation)) floor_rule = stagnation
    model_correction = .false.
    if (present(correct_model_step)) model_correction = correct_model_step
    locality = 1.e-3_wp; ellipse_radius = ELLIPSE; duplicate_tolerance = MOVE; cert_calls = 3; window_half = 0._wp
    if (present(band) .and. .not. present(survey)) return
    if (present(survey)) then
      if (.not. (present(window) .or. present(band))) return
      stop_tolerance = survey%settings%tolerance_min
      locality = survey%settings%locality_fraction
      ellipse_radius = survey%settings%window_ellipse
      duplicate_tolerance = survey%settings%duplicate_tolerance
      cert_calls = survey%settings%certification_calls
      floor_rule = .false.
      allocate(info%tolerances(0), info%certificates(0))
    end if
    if (count([present(seed), present(window), present(radius), present(band)]) /= 1) return
    if (nt == 0 .or. size(gram,2) /= nt .or. .not. all(ieee_is_finite(gram))) return
    if (any([(gram(i,i), i = 1, nt)] <= 0._wp)) return
    if (.not. ieee_is_finite(stop_tolerance) .or. stop_tolerance <= 0._wp) return
    allocate(info%scale(nt), scaled_gram(nt,nt))
    info%scale = [(1._wp/sqrt(gram(i,i)), i = 1, nt)]
    do j = 1, nt
      scaled_gram(:,j) = info%scale*gram(:,j)*info%scale(j)
    end do
    if (present(seed)) then
      d = 4
      if (present(degree)) d = degree
      if (d < 2 .or. .not. ieee_is_finite(real(seed, wp)) .or. .not. ieee_is_finite(aimag(seed))) return
      if (seed == (0._wp, 0._wp)) return
      info%centre = seed; info%half = 1.e-2_wp*seed
      do level = 0, 1
        call segment_samples(d, .false.)
        if (status /= NEUTRAL_OK) exit
        call segment_model(d)
        call model_roots(1)
        if (status /= NEUTRAL_OK) exit
        status = NEUTRAL_BRANCH_LOST
        if (size(candidates) == 0) exit
        root = candidates(minloc(abs(candidates-merge(seed, info%centre, level == 0)), dim=1))
        t = (root-info%centre)/info%half
        if (level == 1 .or. (abs(real(t, wp)) <= 1._wp .and. abs(aimag(t)) <= 1._wp)) exit
        info%centre = root; info%half = 1.e-2_wp*root
      end do
      if (status == NEUTRAL_BRANCH_LOST .and. allocated(candidates)) then
        if (size(candidates) > 0) then
          call polish(root, accepted)
          call certify(root, estimate, at_floor, accepted, refusal)
          if (accepted) then
            call keep()
            status = NEUTRAL_OK
          else if (refusal /= NEUTRAL_OK) then
            status = refusal
          end if
        end if
      end if
    else if (present(window)) then
      d = 12
      if (present(degree)) d = degree
      if (present(survey)) d = survey%settings%degrees(1)
      if (d < 2 .or. .not. all(ieee_is_finite(window))) return
      if (window(1) <= 0._wp .or. window(2) <= window(1)) return
      info%centre = 0.5_wp*(window(1)+window(2)); info%half = 0.5_wp*(window(2)-window(1))
      if (present(survey)) then
        info%centre = info%centre*survey%direction
        info%half = info%half*survey%direction
      end if
      do level = 0, 2
        if (level > 0) then
          previous = candidates
          d = 2*d
        end if
        call segment_samples(d, level > 0)
        if (status /= NEUTRAL_OK) exit
        call segment_model(d)
        call model_roots(2)
        if (status /= NEUTRAL_OK) exit
        call polish_all()
        if (present(survey) .and. level == 0 .and. d == 6) then
          do i = 0, d
            model_norms(i) = sqrt(sum(abs(info%model(:,:,i))**2))
          end do
          largest_model_norm = maxval(model_norms)
          if (all(ieee_is_finite(model_norms)) .and. largest_model_norm > 0._wp) then
            if (sqrt(sum((model_norms(d-1:d)/largest_model_norm)**2)) <= survey%settings%tail_limit) then
              info%converged = .true.
              exit
            end if
          end if
        end if
        if (level > 0) then
          matched = size(candidates) == size(previous)
          if (present(survey)) then
            matched = matched .and. info%held_out <= survey%settings%held_out_limit
            if (matched) matched = roots_match(candidates, previous, survey%settings%match_fraction*abs(info%half))
            info%converged = matched
            if (matched .or. d >= survey%settings%degrees(2)) exit
            cycle
          end if
          do i = 1, size(candidates)
            if (matched) matched = any(abs(previous-candidates(i)) <= MOVE*abs(candidates(i)))
          end do
          info%converged = matched
          if (matched) exit
        end if
      end do
      if (allocated(previous)) info%coarse_roots = previous
      if (status == NEUTRAL_OK) call certify_all()
    else if (present(band)) then
      d = survey%settings%degrees(1)
      if (.not. all(ieee_is_finite(band)) .or. mod(d, 6) /= 0) return
      if (band(1) <= 0._wp .or. band(2) <= band(1) .or. survey%settings%degrees(2) /= 2*d) return
      info%rational = .true.
      info%centre = 0.5_wp*(band(1)+band(2)); info%half = 0.5_wp*(band(2)-band(1))
      info%centre = info%centre*survey%direction
      info%half = info%half*survey%direction
      call rational_band()
    else
      d = 8
      if (present(degree)) d = degree
      if (d < 2 .or. .not. ieee_is_finite(radius)) return
      if (radius <= 0._wp) return
      info%chebyshev = .false.; info%centre = (0._wp, 0._wp); info%half = -ii*radius
      d = 2*d
      do level = 0, 2
        if (level > 0) d = 2*d
        call circle_samples(d, level > 0)
        if (status /= NEUTRAL_OK) exit
        call circle_model(d, level > 0)
        if (status /= NEUTRAL_OK) exit
        info%converged = level > 0 .and. info%held_out <= AGREE
        if (info%converged) exit
      end do
      if (status == NEUTRAL_OK) call model_roots(3)
      if (status == NEUTRAL_OK) then
        call polish_all()
        call certify_all()
      end if
    end if
    ! Refit passes reuse the evaluated points as cache keys. Apply the steps only to the returned roots.
    if (present(evaluated_root) .and. size(roots) == 1) evaluated_root = roots(1)
    where (root_steps /= (0._wp, 0._wp)) roots = roots-root_steps
    if (present(vectors)) vectors = vector_list
    info%at_floor = floor_list
    if (present(report)) report = info

  contains

    ! Turn a sampling slot into a closure call, reusing successful evaluations within this survey direction.
    subroutine sample_survey_pencil(omega, value, pencil, sample_status, skip_rcond, exact_step, sample_slot, request_second)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      complex(wp), allocatable, intent(out) :: pencil(:,:)
      integer, intent(out) :: sample_status
      logical, intent(in) :: skip_rcond
      complex(wp), intent(out), optional :: exact_step
      integer, intent(out), optional :: sample_slot
      logical, intent(in), optional :: request_second
      complex(wp), allocatable :: first(:,:), second(:,:), exact(:,:), exact_first(:,:), exact_second(:,:)
      type(qnm_survey_sample), allocatable :: grown(:)
      type(qnm_root_certificate) :: evaluation
      complex(wp) :: sample_vector(nt), approximation(nt,nt), scaled(nt,nt), slope, eigenvalue
      real(wp) :: isolation, scale, difference
      integer :: k, factorizations, model_status
      logical :: valid_exact, with_slope, with_second

      if (present(exact_step)) exact_step = (0._wp, 0._wp)
      if (present(sample_slot)) sample_slot = 0
      if (.not. present(survey)) then
        if (present(sample_jet)) then
          if (present(exact_step)) then
            call sample_jet(omega, value, pencil, sample_status, first)
            if (sample_status == NEUTRAL_OK .and. allocated(first)) then
              call smallest_qnm_eigenvalue(pencil, gram, eigenvalue, sample_vector, isolation, model_status, &
                pencil_dlambda=first, value_domega=slope)
              if (model_status == NEUTRAL_OK .and. slope /= 0._wp) exact_step = eigenvalue/slope
            end if
          else
            call sample_jet(omega, value, pencil, sample_status)
          end if
        else
          call sample(omega, value, pencil, sample_status)
        end if
        return
      end if
      with_slope = present(exact_step) .and. associated(survey%certify_split)
      with_second = .false.
      if (present(request_second)) with_second = with_slope .and. request_second
      do k = 1, survey%cached
        if (skip_rcond) then
          if (abs(survey%cache(k)%omega-omega) > survey%settings%cache_ulps*epsilon(1._wp)*max(1._wp, abs(omega))) cycle
        else
          if (.not. survey%cache(k)%condition_checked .or. survey%cache(k)%omega /= omega) cycle
        end if
        if (train_hermite .and. .not. survey%cache(k)%training) cycle
        value = survey%cache(k)%value
        pencil = survey%cache(k)%pencil
        if (present(exact_step)) exact_step = survey%cache(k)%exact_step
        if (present(sample_slot)) sample_slot = k
        sample_status = NEUTRAL_OK
        return
      end do
      survey%evaluations = survey%evaluations+1
      if (.not. skip_rcond) survey%certification_evaluations = survey%certification_evaluations+1
      if (collect_hermite .or. with_slope) then
        if (train_hermite) then
          call survey%split(survey%closure, omega, sample_status, factorizations, pencil, first, second, exact, &
            exact_first, exact_second, skip_rcond=skip_rcond, margin=evaluation%margin, rcond=evaluation%rcond)
        else if (with_second) then
          call survey%certify_split(survey%closure, omega, sample_status, factorizations, pencil=pencil, &
            pencil_dlambda=first, pencil_dlambda2=second, skip_rcond=skip_rcond, &
            margin=evaluation%margin, rcond=evaluation%rcond)
          if (allocated(second)) survey%taylor_extra_solves = survey%taylor_extra_solves+1
        else if (with_slope) then
          call survey%certify_split(survey%closure, omega, sample_status, factorizations, pencil=pencil, &
            pencil_dlambda=first, skip_rcond=skip_rcond, margin=evaluation%margin, rcond=evaluation%rcond)
        else
          call survey%split(survey%closure, omega, sample_status, factorizations, pencil=pencil, skip_rcond=skip_rcond, &
            margin=evaluation%margin, rcond=evaluation%rcond)
        end if
        if (sample_status == NEUTRAL_OK) then
          sample_status = NEUTRAL_BAD_INPUT
          valid_exact = .true.
          if (allocated(exact)) valid_exact = valid_pencil(exact) .and. valid_pencil(exact_first) .and. valid_pencil(exact_second)
          if (train_hermite) valid_exact = valid_exact .and. valid_pencil(first) .and. valid_pencil(second)
          if (valid_exact .and. valid_pencil(pencil)) then
            call smallest_qnm_eigenvalue(pencil, gram, value, sample_vector, isolation, sample_status)
          end if
        end if
      else
        call survey%evaluate(survey%closure, omega, value, pencil, sample_status, skip_rcond, &
          factorizations=factorizations, margin=evaluation%margin, rcond=evaluation%rcond)
      end if
      survey%factorizations = survey%factorizations+factorizations
      if (sample_status /= NEUTRAL_OK) return
      if (.not. valid_pencil(pencil) .or. .not. all(ieee_is_finite([real(value,wp), aimag(value)]))) then
        sample_status = NEUTRAL_BAD_INPUT
        return
      end if
      if (with_slope .and. allocated(first)) then
        call smallest_qnm_eigenvalue(pencil, gram, eigenvalue, sample_vector, isolation, model_status, &
          pencil_dlambda=first, value_domega=slope)
        if (model_status == NEUTRAL_OK .and. slope /= 0._wp) exact_step = eigenvalue/slope
      end if
      if (survey%cached == size(survey%cache)) then
        allocate(grown(2*size(survey%cache)))
        grown(:survey%cached) = survey%cache
        call move_alloc(grown, survey%cache)
      end if
      survey%cached = survey%cached+1
      if (present(sample_slot)) sample_slot = survey%cached
      evaluation%omega = omega
      evaluation%status = sample_status
      evaluation%factorizations = factorizations
      associate(entry => survey%cache(survey%cached))
        entry%omega = omega; entry%value = value; entry%pencil = pencil
        entry%condition_checked = .not. skip_rcond
        entry%certificate = evaluation
        entry%training = train_hermite
        entry%exact_step = (0._wp, 0._wp)
        if (present(exact_step)) entry%exact_step = exact_step
        if (allocated(entry%derivatives)) deallocate(entry%derivatives)
        if (allocated(entry%exact_jet)) deallocate(entry%exact_jet)
        if (valid_pencil(first)) then
          if (valid_pencil(second)) then
            entry%derivatives = reshape([first, second], [nt,nt,2])
          else
            entry%derivatives = reshape(first, [nt,nt,1])
          end if
        end if
        if (allocated(exact)) entry%exact_jet = reshape([exact, exact_first, exact_second], [nt,nt,3])
      end associate
      if (associated(active_hermite) .and. .not. skip_rcond) then
        if (all(abs((omega-info%centre)/info%half-hermite_training_nodes) >= 1.e-12_wp)) then
          call evaluate_hermite_pencil(omega, approximation, model_status)
          if (model_status == NEUTRAL_OK) then
            do k = 1, nt
              scaled(:,k) = info%scale*pencil(:,k)*info%scale(k)
            end do
            scale = sqrt(sum(abs(scaled)**2))
            difference = sqrt(sum(abs(approximation-scaled)**2))
            if (scale > tiny(1._wp) .and. ieee_is_finite(difference)) &
              info%loewner_held_out = max(info%loewner_held_out, difference/scale)
          end if
        end if
      end if
    end subroutine sample_survey_pencil

    ! One true sample, diagonally scaled; info counts it.
    subroutine take_sample(omega, scaled)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: scaled(:,:)
      complex(wp), allocatable :: pencil(:,:)
      complex(wp) :: value
      integer :: q

      info%evaluations = info%evaluations+1; info%samples = info%samples+1
      call sample_survey_pencil(omega, value, pencil, status, skip_rcond=.true.)
      if (status /= NEUTRAL_OK) return
      status = NEUTRAL_BAD_INPUT
      if (.not. valid_pencil(pencil)) return
      do q = 1, nt
        scaled(:,q) = info%scale*pencil(:,q)*info%scale(q)
      end do
      status = NEUTRAL_OK
    end subroutine take_sample

    logical function valid_pencil(pencil)
      complex(wp), allocatable, intent(in) :: pencil(:,:)

      valid_pencil = allocated(pencil)
      if (.not. valid_pencil) return
      valid_pencil = all(shape(pencil) == [nt, nt])
      if (valid_pencil) valid_pencil = all(ieee_is_finite(real(pencil, wp))) .and. all(ieee_is_finite(aimag(pencil)))
    end function valid_pencil

    ! Samples at the Chebyshev-Lobatto nodes t_j = cos(pi j/n), j = 0..n (DCT order); nested reuses the even nodes
    ! and records the held-out error of the previous model at the new ones.
    subroutine segment_samples(n, nested)
      integer, intent(in) :: n
      logical, intent(in) :: nested
      complex(wp), allocatable :: old(:,:,:)
      real(wp) :: x(n+1), largest, error
      integer :: k

      if (nested) call move_alloc(samples, old)
      if (allocated(samples)) deallocate(samples)
      allocate(samples(nt,nt,0:n))
      call chebyshev_lobatto_points(n+1, x)
      do k = 0, n
        if (nested .and. mod(k, 2) == 0) then
          samples(:,:,k) = old(:,:,k/2)
          cycle
        end if
        call take_sample(info%centre+info%half*(2._wp*x(n+1-k)-1._wp), samples(:,:,k))
        if (status /= NEUTRAL_OK) return
      end do
      if (nested) then
        largest = 0._wp; error = 0._wp
        do k = 0, n
          largest = max(largest, sqrt(sum(abs(samples(:,:,k))**2)))
          if (mod(k, 2) == 1) error = max(error, sqrt(sum(abs(polynomial_matrix_value(info%model, &
            cmplx(2._wp*x(n+1-k)-1._wp, 0._wp, wp), .true.)-samples(:,:,k))**2)))
        end do
        info%held_out = error/largest
      end if
      status = NEUTRAL_OK
    end subroutine segment_samples

    ! Entrywise Chebyshev coefficients (cheb_coeffs_dct1 on real and imaginary parts) of the segment samples.
    subroutine segment_model(n)
      integer, intent(in) :: n
      real(wp) :: re_part(0:n), im_part(0:n)
      integer :: p, q

      if (allocated(info%model)) deallocate(info%model)
      allocate(info%model(nt,nt,0:n))
      do q = 1, nt
        do p = 1, nt
          call cheb_coeffs_dct1(n, real(samples(p,q,:), wp), re_part)
          call cheb_coeffs_dct1(n, aimag(samples(p,q,:)), im_part)
          info%model(p,q,:) = cmplx(re_part, im_part, wp)
        end do
      end do
      info%degree = n
    end subroutine segment_model

    ! Samples at t_j = exp(2 pi i j/n), j = 0..n-1; nested reuses the even nodes.
    subroutine circle_samples(n, nested)
      integer, intent(in) :: n
      logical, intent(in) :: nested
      complex(wp), allocatable :: old(:,:,:)
      integer :: k

      if (nested) call move_alloc(samples, old)
      if (allocated(samples)) deallocate(samples)
      allocate(samples(nt,nt,0:n-1))
      do k = 0, n-1
        if (nested .and. mod(k, 2) == 0) then
          samples(:,:,k) = old(:,:,k/2)
          cycle
        end if
        call take_sample(info%centre+info%half*exp(2._wp*acos(-1._wp)*ii*real(k, wp)/real(n, wp)), samples(:,:,k))
        if (status /= NEUTRAL_OK) return
      end do
      status = NEUTRAL_OK
    end subroutine circle_samples

    ! Discrete Fourier coefficients c_k of the circle samples (Taylor coefficients in t = lambda/R for k < n/2, the
    ! Laurent part at k > n/2), the Laurent test, the truncation degree (last coefficient above 1e-13 of the
    ! largest, at least 2) and the agreement with the previous model.
    subroutine circle_model(n, nested)
      integer, intent(in) :: n
      logical, intent(in) :: nested
      complex(wp) :: coefficients(nt,nt,0:n-1)
      real(wp) :: norms(0:n-1), top, change
      integer :: k, m

      coefficients = (0._wp, 0._wp)
      do k = 0, n-1
        do m = 0, n-1
          coefficients(:,:,k) = coefficients(:,:,k)+samples(:,:,m)* &
            exp(-2._wp*acos(-1._wp)*ii*real(mod(m*k, n), wp)/real(n, wp))
        end do
        coefficients(:,:,k) = coefficients(:,:,k)/real(n, wp)
        norms(k) = sqrt(sum(abs(coefficients(:,:,k))**2))
      end do
      top = maxval(norms(0:n/2-1))
      info%laurent_ratio = maxval(norms(n/2+1:n-1))/top
      info%laurent_bar = max(2._wp*norms(n/2)/top, 1.e-13_wp)
      status = NEUTRAL_DEGENERATE
      if (.not. (info%laurent_ratio <= info%laurent_bar)) return
      if (nested) then
        change = 0._wp
        do k = 0, n/4-1
          if (k <= ubound(info%model, 3)) then
            change = max(change, sqrt(sum(abs(coefficients(:,:,k)-info%model(:,:,k))**2)))
          else
            change = max(change, norms(k))
          end if
        end do
        info%held_out = change/top
      end if
      m = n/2-1
      do while (m > 2 .and. norms(m) <= 1.e-13_wp*top)
        m = m-1
      end do
      info%degree = max(m, 2)
      if (allocated(info%model)) deallocate(info%model)
      allocate(info%model(nt,nt,0:info%degree))
      info%model = coefficients(:,:,0:info%degree)
      status = NEUTRAL_OK
    end subroutine circle_model

    ! Eigenvalues t of the linearised model (zggev), kept by rule: all finite (1), inside the Bernstein ellipse (2),
    ! |t| < DISK (3); candidates holds omega = centre + half t. Rule 4: zeros of the barycentric model (second shift
    ! after a failed reduction) inside the Bernstein ellipse of any survey window.
    subroutine model_roots(rule, confluent, exact_polynomial)
      integer, intent(in) :: rule
      type(hermite_model), intent(in), optional :: confluent
      complex(wp), intent(in), optional :: exact_polynomial(:,:,0:)
      complex(wp), allocatable :: a(:,:), b(:,:), alpha(:), beta(:), work(:), zeros(:)
      real(wp), allocatable :: rwork(:)
      complex(wp) :: unused(1,1), value
      real(wp) :: elapsed, retry_elapsed
      integer :: m, k, lapack_info

      if (rule == 4) then
        if (present(confluent)) then
          call barycentric_spectrum(confluent%values, confluent%nodes, confluent%weights, (0.11_wp, 0.23_wp), &
            zeros, lapack_info, confluent%derivatives, exact_polynomial, elapsed)
          if (lapack_info /= 0) then
            call barycentric_spectrum(confluent%values, confluent%nodes, confluent%weights, (-0.27_wp, -0.19_wp), &
              zeros, lapack_info, confluent%derivatives, exact_polynomial, retry_elapsed)
            elapsed = elapsed+retry_elapsed
          end if
          if (.not. allocated(info%hermite_scan_wall)) allocate(info%hermite_scan_wall(0))
          info%hermite_scan_wall = [info%hermite_scan_wall, elapsed]
        else
          call barycentric_spectrum(info%model, info%support, info%weights, (0.11_wp, 0.23_wp), zeros, lapack_info)
          if (lapack_info /= 0) call barycentric_spectrum(info%model, info%support, info%weights, (-0.27_wp, -0.19_wp), &
            zeros, lapack_info)
        end if
        status = NEUTRAL_LINEAR_FAILURE
        if (lapack_info /= 0) return
        if (allocated(candidates)) deallocate(candidates)
        allocate(candidates(0))
        do k = 1, size(zeros)
          value = info%centre+info%half*zeros(k)
          if (.not. ieee_is_finite(real(value, wp)) .or. .not. ieee_is_finite(aimag(value))) cycle
          if (all(abs(value-window_limits(1,:))+abs(value-window_limits(2,:)) > &
            0.5_wp*(window_limits(2,:)-window_limits(1,:))*(ellipse_radius+1._wp/ellipse_radius))) cycle
          candidates = [candidates, value]
        end do
        status = NEUTRAL_OK
        return
      end if
      m = nt*info%degree
      allocate(a(m,m), b(m,m), alpha(m), beta(m), work(8*m), rwork(8*m))
      call polynomial_pencil(info%model, info%chebyshev, a, b)
      call zggev('N', 'N', m, a, m, b, m, alpha, beta, unused, 1, unused, 1, work, size(work), rwork, lapack_info)
      status = NEUTRAL_LINEAR_FAILURE
      if (lapack_info /= 0) return
      if (allocated(candidates)) deallocate(candidates)
      allocate(candidates(0))
      do k = 1, m
        if (abs(beta(k)) <= tiny(1._wp)) cycle
        value = alpha(k)/beta(k)
        if (.not. ieee_is_finite(real(value, wp)) .or. .not. ieee_is_finite(aimag(value))) cycle
        if (rule == 2 .and. abs(value-1._wp)+abs(value+1._wp) > ellipse_radius+1._wp/ellipse_radius) cycle
        if (rule == 3 .and. abs(value) >= DISK) cycle
        candidates = [candidates, info%centre+info%half*value]
      end do
      status = NEUTRAL_OK
    end subroutine model_roots

    ! Smallest eigenvalue of the model pencil at omega.
    subroutine model_mu(omega, value, status)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      integer, intent(out) :: status
      complex(wp) :: model_vector(nt)
      real(wp) :: isolation

      call smallest_qnm_eigenvalue(polynomial_matrix_value(info%model, (omega-info%centre)/info%half, &
        info%chebyshev), scaled_gram, value, model_vector, isolation, status)
    end subroutine model_mu

    ! model_mu of the rational model (rule 4). Kept apart so that model_mu compiles as before: with both models in
    ! one body, -O3 vectorises the inlined Clenshaw recurrence differently and rules 1-3 move in the last bits.
    subroutine rational_mu(omega, value, status)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      integer, intent(out) :: status
      complex(wp) :: model_vector(nt), pencil(nt,nt)
      real(wp) :: isolation

      if (associated(active_hermite)) then
        call evaluate_hermite_pencil(omega, pencil, status)
        if (status == NEUTRAL_OK) call smallest_qnm_eigenvalue(pencil, scaled_gram, value, model_vector, isolation, status)
      else
        call smallest_qnm_eigenvalue(barycentric_matrix_value(info%model, info%support, info%weights, &
          (omega-info%centre)/info%half), scaled_gram, value, model_vector, isolation, status)
      end if
    end subroutine rational_mu

    subroutine evaluate_hermite_pencil(omega, pencil, status)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: pencil(:,:)
      integer, intent(out) :: status
      complex(wp), allocatable :: exact(:,:)
      integer :: j, factorizations

      pencil = hermite_matrix_value(active_hermite%values, active_hermite%nodes, active_hermite%weights, &
        (omega-info%centre)/info%half, active_hermite%derivatives)
      status = NEUTRAL_BAD_INPUT
      if (.not. all(ieee_is_finite(real(pencil,wp))) .or. .not. all(ieee_is_finite(aimag(pencil)))) return
      if (has_exact) then
        call survey%split(survey%closure, omega, status, factorizations, exact=exact)
        survey%factorizations = survey%factorizations+factorizations
        if (status /= NEUTRAL_OK) return
        status = NEUTRAL_BAD_INPUT
        if (factorizations /= 0 .or. .not. valid_pencil(exact)) return
        do j = 1, nt
          pencil(:,j) = pencil(:,j)+info%scale*exact(:,j)*info%scale(j)
        end do
      end if
      status = NEUTRAL_OK
    end subroutine evaluate_hermite_pencil

    ! Muller on the model; ok when it converges within 1e-3 |half| (rule 4: of the window half-width) of the start.
    subroutine polish(omega, ok)
      complex(wp), intent(inout) :: omega
      logical, intent(out) :: ok
      complex(wp) :: polished, value
      integer :: iterations, polish_status

      if (info%rational) then
        call muller_qnm_root(rational_mu, [omega, omega+1.e-6_wp*info%half, omega-1.e-6_wp*info%half], 1.e-13_wp, &
          20, polished, value, iterations, polish_status, stagnation=.true.)
      else
        call muller_qnm_root(model_mu, [omega, omega+1.e-6_wp*info%half, omega-1.e-6_wp*info%half], 1.e-13_wp, 20, &
          polished, value, iterations, polish_status, stagnation=.true.)
      end if
      ok = polish_status == NEUTRAL_OK
      if (ok) ok = abs(polished-omega) <= locality*merge(window_half, abs(info%half), info%rational)
      if (ok) omega = polished
    end subroutine polish

    ! Polish every candidate; drop failures and duplicates.
    subroutine polish_all(failures)
      integer, intent(inout), optional :: failures
      complex(wp), allocatable :: kept(:)
      logical :: ok
      integer :: k

      allocate(kept(0))
      do k = 1, size(candidates)
        call polish(candidates(k), ok)
        if (.not. ok) then
          if (present(failures)) failures = failures+1
          cycle
        end if
        if (any(abs(kept-candidates(k)) <= duplicate_tolerance*abs(candidates(k)))) cycle
        kept = [kept, candidates(k)]
      end do
      call move_alloc(kept, candidates)
    end subroutine polish_all

    subroutine certify_all()
      integer :: k

      do k = 1, size(candidates)
        root = candidates(k)
        call certify(root, estimate, at_floor, accepted, refusal)
        if (accepted) call keep()
      end do
      if (present(survey)) info%converged = info%converged .and. size(roots) == size(candidates)
      status = NEUTRAL_OK
    end subroutine certify_all

    ! A survey retries once at its local floor after exhausting the first certification budget.
    subroutine certify(omega, estimate, at_floor, accepted, refusal)
      complex(wp), intent(inout) :: omega
      real(wp), intent(out) :: estimate
      logical, intent(out) :: at_floor, accepted
      integer, intent(out) :: refusal
      complex(wp), allocatable :: pencil(:,:)
      complex(wp) :: mu, plus, minus, step, start, next, exact_step, candidate, dl, slope, corrected
      complex(wp) :: jet(nt,nt,0:2)
      real(wp) :: least, isolation, floor(1), trial_estimate
      integer :: k, rises, st, attempt, probe, slot, factorizations
      logical :: tried_taylor
      type(qnm_survey_floor_attempt) :: measurement
      type(qnm_taylor_attempt) :: prediction
      procedure(survey_split), pointer :: split

      accepted = .false.; at_floor = .false.; refusal = NEUTRAL_OK; estimate = huge(1._wp); start = omega
      accepted_step = (0._wp, 0._wp)
      least = huge(1._wp); rises = 0
      cert_tolerance = stop_tolerance
      do attempt = 1, 2
        do k = 1, cert_calls
          info%evaluations = info%evaluations+1
          call sample_survey_pencil(omega, mu, pencil, refusal, skip_rcond=.false., exact_step=exact_step, &
            sample_slot=slot, request_second=k < cert_calls .and. attempt == 1)
          if (refusal /= NEUTRAL_OK) return
          refusal = NEUTRAL_BAD_INPUT
          if (.not. valid_pencil(pencil)) return
          refusal = NEUTRAL_OK
          if (slot > 0) certificate = survey%cache(slot)%certificate
          candidate = omega
          tried_taylor = .false.
          do probe = 1, 2
            if (probe == 2) then
              candidate = next
              dl = ii*(candidate-omega)
              pencil = polynomial_matrix_value(jet, dl, .false.)
              call smallest_qnm_eigenvalue(pencil, gram, mu, vector, isolation, st, &
                pencil_dlambda=jet(:,:,1)+2._wp*dl*jet(:,:,2), value_domega=slope)
              if (st /= NEUTRAL_OK .or. slope == 0._wp) exit
            end if
            if (info%rational) then
              call rational_mu(candidate+1.e-6_wp*info%half, plus, st)
              if (st == NEUTRAL_OK) call rational_mu(candidate-1.e-6_wp*info%half, minus, st)
            else
              call model_mu(candidate+1.e-6_wp*info%half, plus, st)
              if (st == NEUTRAL_OK) call model_mu(candidate-1.e-6_wp*info%half, minus, st)
            end if
            if (st /= NEUTRAL_OK .or. plus == minus .or. candidate == (0._wp, 0._wp)) then
              if (probe == 1) return
              exit
            end if
            step = mu*2.e-6_wp*info%half/(plus-minus)
            trial_estimate = abs(step)/abs(candidate)
            if (probe == 1) then
              estimate = trial_estimate
              call update_step_history(estimate, least, rises)
            end if
            if (trial_estimate <= cert_tolerance .or. mu == (0._wp, 0._wp) .or. (floor_rule .and. rises >= 2)) then
              if (probe == 2) then
                exact_step = mu/slope
                if (.not. (abs(exact_step) <= stop_tolerance*abs(candidate))) exit
                corrected = candidate-exact_step
                if (.not. (abs(corrected-omega) <= certification_distance*abs(corrected))) exit
                if (abs(corrected-omega) > pole_fraction*prediction%pole_distance) exit
                if (abs(corrected-start) > locality*merge(window_half, abs(info%half), info%rational)) exit
                estimate = trial_estimate
                accepted = .true.
                accepted_step = omega-corrected
                certificate%taylor = .true.
                prediction%outcome = taylor_accepted
                survey%taylor_attempts = [survey%taylor_attempts, prediction]
              else
                at_floor = estimate > stop_tolerance .and. mu /= (0._wp, 0._wp)
                call smallest_qnm_eigenvalue(pencil, gram, mu, vector, isolation, st)
                accepted = st == NEUTRAL_OK
                if (accepted .and. .not. at_floor) then
                  if (model_correction) exact_step = step
                  corrected = omega-exact_step
                  if (abs(exact_step) <= stop_tolerance*abs(omega) .and. &
                      abs(corrected-omega) <= certification_distance*abs(corrected)) accepted_step = exact_step
                end if
              end if
              return
            end if
            if (probe == 2) exit
            next = omega-step
            ! A step leaving the model root neighbourhood refuses the candidate.
            if (abs(next-start) > locality*merge(window_half, abs(info%half), info%rational)) return
            if (slot == 0 .or. k == cert_calls .or. attempt /= 1) exit
            associate(entry => survey%cache(slot))
              if (.not. allocated(entry%derivatives)) exit
              if (size(entry%derivatives,3) /= 2) exit
              jet(:,:,0) = entry%pencil
              jet(:,:,1) = entry%derivatives(:,:,1)
              jet(:,:,2) = 0.5_wp*entry%derivatives(:,:,2)
            end associate
            tried_taylor = .true.
            prediction = qnm_taylor_attempt(omega, step)
            if (.not. (abs(step) <= certification_distance*abs(omega))) then
              prediction%outcome = taylor_frequency_limit
              exit
            end if
            split => survey%certify_split
            if (associated(survey%split)) split => survey%split
            if (.not. associated(split)) exit
            call split(survey%closure, omega, st, factorizations, pole_distance=prediction%pole_distance)
            if (st /= NEUTRAL_OK .or. factorizations /= 0 .or. &
                .not. (abs(step) <= pole_fraction*prediction%pole_distance)) then
              prediction%outcome = taylor_pole_limit
              exit
            end if
          end do
          if (tried_taylor) survey%taylor_attempts = [survey%taylor_attempts, prediction]
          if (k < cert_calls .or. .not. present(survey)) omega = next
        end do
        if (.not. present(survey) .or. attempt == 2) return
        if (.not. ieee_is_finite(estimate)) return
        call measure_survey_floor(survey, omega, floor)
        measurement%omega = omega
        measurement%ray = int(aimag(survey%direction))
        measurement%measured = ieee_is_finite(floor(1)) .and. floor(1) >= 0._wp
        measurement%value = merge(floor(1), 0._wp, measurement%measured)
        survey%floor_attempts = [survey%floor_attempts, measurement]
        if (.not. measurement%measured) return
        cert_tolerance = max(stop_tolerance, survey%settings%floor_factor*measurement%value)
        if (.not. ieee_is_finite(cert_tolerance)) return
        ! Recheck the last evaluated frequency at the new tolerance using its exact cache entry.
      end do
    end subroutine certify

    ! Append root (a duplicate of a returned root within 1e-8 is dropped).
    subroutine keep()
      complex(wp), allocatable :: grown(:,:)

      if (any(abs(roots-root) <= duplicate_tolerance*abs(root))) return
      roots = [roots, root]; estimates = [estimates, estimate]; floor_list = [floor_list, at_floor]
      root_steps = [root_steps, accepted_step]
      if (present(survey)) then
        info%tolerances = [info%tolerances, cert_tolerance]
        info%certificates = [info%certificates, certificate]
      end if
      allocate(grown(nt,size(roots)))
      grown(:,:size(roots)-1) = vector_list
      grown(:,size(roots)) = vector
      call move_alloc(grown, vector_list)
    end subroutine keep

    ! Equal counts, and every root of each set within radius of a root of the other.
    pure logical function roots_match(first, second, radius)
      complex(wp), intent(in) :: first(:), second(:)
      real(wp), intent(in) :: radius
      integer :: k

      roots_match = size(first) == size(second)
      do k = 1, size(first)
        if (.not. roots_match) exit
        roots_match = any(abs(second-first(k)) <= radius) .and. any(abs(first-second(k)) <= radius)
      end do
    end function roots_match

    subroutine hermite_band()
      complex(wp), allocatable :: proposals(:), guard(:), previous(:), deferred(:), pencil(:,:), certified(:), seeds(:)
      real(wp), allocatable :: nodes(:)
      logical, allocatable :: used(:), paired(:), changed(:), unresolved(:)
      integer, allocatable :: added(:)
      real(wp) :: match_radius
      complex(wp) :: omega, value
      integer :: k, j, windows, sample_status, window, pass, fit, node_count
      integer, allocatable :: proposal_windows(:)
      logical :: training_refused

      windows = size(window_limits,2)
      allocate(changed(windows), unresolved(windows), added(windows), previous(0), deferred(0), seeds(windows))
      added = 0
      collect_hermite = .true.
      train_hermite = .true.
      node_count = survey%settings%hermite_samples
      do fit = 1, 2
        allocate(nodes(node_count))
        call chebyshev_lobatto_points(node_count, nodes)
        ! The coarse nodes occupy the odd slots of the refined grid and their jets are already cached.
        do k = fit, node_count, fit
          omega = info%centre+info%half*(1._wp-2._wp*nodes(k))
          info%samples = info%samples+1
          call sample_survey_pencil(omega, value, pencil, status, skip_rcond=.true.)
          if (status /= NEUTRAL_OK) return
        end do
        deallocate(nodes)
        info%passes = 1
        call solve_hermite_models(proposals, guard, training_refused)
        if (.not. training_refused .or. fit == 2) exit
        node_count = 2*node_count-1
      end do
      if (training_refused) survey%keep_training_pencils = .true.
      if (status /= NEUTRAL_OK) return

      match_radius = survey%settings%match_fraction*window_half
      do pass = 1, max_hermite_passes
        info%passes = pass
        if (pass > 1) then
          call solve_hermite_models(proposals, guard)
          if (status /= NEUTRAL_OK) return
        end if
        ! A refit cannot retire an outstanding candidate before a full-order check accepts it.
        call match_hermite_roots(proposals, deferred, locality*window_half, paired)
        proposals = [proposals, pack(deferred, .not. paired)]
        deallocate(deferred)
        allocate(deferred(0))
        do window = 1, windows
          call match_hermite_roots(pack(previous, window_index(previous,band(1),band(2),windows) == window), &
            pack(proposals, window_index(proposals,band(1),band(2),windows) == window), locality*window_half, paired)
          changed(window) = .not. all(paired) .or. &
            count(window_index(previous,band(1),band(2),windows) == window) /= size(paired)
        end do
        ! A stable set with a matching guard only needs certificates. A discrepancy can still
        ! supply new training through the window samples below.
        if (survey%quadratic_exact .and. pass > 1 .and. .not. any(changed)) then
          call match_hermite_roots(proposals, guard, match_radius, paired)
          train_hermite = .not. all(paired)
        end if
        if (pass == max_hermite_passes) train_hermite = .false.
        certified = roots
        used = spread(.false., 1, size(certified))
        unresolved = .false.
        seeds = cmplx(sum(window_limits,dim=1)*0.5_wp, 0._wp, wp)
        proposal_windows = window_index(proposals, band(1), band(2), windows)
        do k = 1, size(proposals)
          root = proposals(k)
          window = proposal_windows(k)
          ! Refine with certificates spread across the band before spending on a dense cluster.
          if (pass == 1) then
            if (k /= minloc(abs(proposals-seeds(window)), dim=1, mask=proposal_windows == window)) then
              deferred = [deferred, root]
              cycle
            end if
          end if
          j = minloc(abs(certified-root), dim=1, mask=.not. used)
          if (j > 0) then
            if (abs(certified(j)-root) <= locality*window_half) then
              root = certified(j)
              used(j) = .true.
            end if
          end if
          call certify(root, estimate, at_floor, accepted, refusal)
          if (accepted) then
            call keep()
          else
            info%hermite_certification_refusals = info%hermite_certification_refusals+1
            unresolved(window) = .true.
            deferred = [deferred, proposals(k)]
          end if
        end do

        if (pass == 1) then
          call match_hermite_roots(proposals, guard, match_radius, paired)
        else
          call match_hermite_roots(roots, guard, match_radius, paired)
        end if
        do k = 1, size(guard)
          if (paired(k)) cycle
          window = window_index(guard(k), band(1), band(2), windows)
          unresolved(window) = .true.
          seeds(window) = guard(k)
        end do
        if (pass > 1 .and. .not. any(unresolved .or. changed)) exit
        if (pass == max_hermite_passes) then
          unresolved = unresolved .or. changed
          exit
        end if

        train_hermite = .true.
        do window = 1, windows
          if (.not. unresolved(window) .or. added(window) >= 2) cycle
          omega = seeds(window)
          if (any(abs(survey%cache(:survey%cached)%omega-omega) <= 1.e-12_wp*abs(info%half))) &
            omega = cmplx(window_limits(1,window)+(0.25_wp+0.5_wp*added(window))*2._wp*window_half, 0._wp, wp)
          added(window) = added(window)+1
          info%samples = info%samples+1
          call sample_survey_pencil(omega, value, pencil, sample_status, skip_rcond=.true.)
        end do
        previous = proposals
      end do
      info%incomplete = unresolved
      info%levels = added
      allocate(info%fallback(0))
      status = NEUTRAL_OK
    end subroutine hermite_band

    ! Greedy one-to-one matching in distance order. A close second root cannot reuse the first root's match.
    subroutine match_hermite_roots(reference, proposed, radius, paired)
      complex(wp), intent(in) :: reference(:), proposed(:)
      real(wp), intent(in) :: radius
      logical, allocatable, intent(out) :: paired(:)
      real(wp) :: distance(size(reference),size(proposed))
      integer :: j, closest(2)

      allocate(paired(size(proposed)))
      paired = .false.
      if (size(reference) == 0 .or. size(proposed) == 0) return
      do j = 1, size(proposed)
        distance(:,j) = abs(reference-proposed(j))
      end do
      do j = 1, min(size(reference),size(proposed))
        closest = minloc(distance)
        if (distance(closest(1),closest(2)) > radius) exit
        paired(closest(2)) = .true.
        distance(closest(1),:) = huge(1._wp)
        distance(:,closest(2)) = huge(1._wp)
      end do
    end subroutine match_hermite_roots

    subroutine solve_hermite_models(proposals, guard_roots, training_refused)
      complex(wp), allocatable, intent(out) :: proposals(:), guard_roots(:)
      logical, intent(out), optional :: training_refused
      type(hermite_model), target :: guard, full_model
      complex(wp), allocatable :: matrices(:,:,:), derivatives(:,:,:,:), full(:,:,:), full_jets(:,:,:,:)
      complex(wp), allocatable :: exact_polynomial(:,:,:), nodes(:)
      complex(wp) :: jet(nt,nt,3), exact(nt,nt,3), coordinate, dlambda_dt
      real(wp) :: gap, guard_condition
      integer :: k, j, count, cached, multiplicity

      if (present(training_refused)) training_refused = .false.
      cached = survey%cached
      has_exact = allocated(survey%cache(1)%exact_jet)
      allocate(nodes(cached), matrices(nt,nt,cached), derivatives(nt,nt,cached,2))
      if (has_exact .and. .not. survey%quadratic_exact) allocate(full(nt,nt,cached), full_jets(nt,nt,cached,2))
      dlambda_dt = ii*info%half
      count = 0
      do k = 1, cached
        associate(entry => survey%cache(k))
          if (.not. entry%training) cycle
          coordinate = (entry%omega-info%centre)/info%half
          if (any(abs(nodes(:count)-coordinate) <= 1.e-12_wp)) cycle
          status = NEUTRAL_BAD_INPUT
          if (allocated(entry%exact_jet) .neqv. has_exact) return
          count = count+1
          nodes(count) = coordinate
          jet(:,:,1) = entry%pencil
          jet(:,:,2:) = entry%derivatives
          exact = 0._wp
          if (has_exact) exact = entry%exact_jet
          do j = 1, nt
            if (allocated(full)) then
              full(:,j,count) = info%scale*jet(:,j,1)*info%scale(j)
              full_jets(:,j,count,1) = dlambda_dt*(info%scale*jet(:,j,2)*info%scale(j))
              full_jets(:,j,count,2) = dlambda_dt**2*(info%scale*jet(:,j,3)*info%scale(j))
            end if
            matrices(:,j,count) = info%scale*(jet(:,j,1)-exact(:,j,1))*info%scale(j)
            derivatives(:,j,count,1) = dlambda_dt*(info%scale*(jet(:,j,2)-exact(:,j,2))*info%scale(j))
            derivatives(:,j,count,2) = dlambda_dt**2*(info%scale*(jet(:,j,3)-exact(:,j,3))*info%scale(j))
          end do
          if (count == 1 .and. has_exact .and. survey%quadratic_exact) then
            allocate(exact_polynomial(nt,nt,0:2))
            do j = 1, nt
              exact_polynomial(:,j,2) = (0.5_wp*dlambda_dt**2)*(info%scale*exact(:,j,3)*info%scale(j))
              exact_polynomial(:,j,1) = dlambda_dt*(info%scale*exact(:,j,2)*info%scale(j))- &
                2._wp*coordinate*exact_polynomial(:,j,2)
              exact_polynomial(:,j,0) = info%scale*exact(:,j,1)*info%scale(j)- &
                coordinate*(exact_polynomial(:,j,1)+coordinate*exact_polynomial(:,j,2))
            end do
          end if
        end associate
      end do
      hermite_training_nodes = nodes(:count)

      do multiplicity = 3, 2, -1
        if (multiplicity == 3) then
          active_hermite => primary_hermite
        else
          active_hermite => guard
        end if
        call fit_hermite(nodes(:count), matrices(:,:,:count), derivatives(:,:,:count,:multiplicity-1), &
          active_hermite, gap, guard_condition)
        if (status /= NEUTRAL_OK) return
        if (multiplicity == 3) then
          info%loewner_condition = guard_condition
          info%held_out = gap
          info%degree = size(primary_hermite%nodes)
          if (gap > survey%settings%rational_held_out) then
            if (present(training_refused)) training_refused = .true.
            status = NEUTRAL_BRANCH_LOST
            return
          end if
        end if
        if (allocated(full)) then
          call fit_hermite(nodes(:count), full(:,:,:count), full_jets(:,:,:count,:multiplicity-1), &
            full_model, gap, guard_condition)
          if (status /= NEUTRAL_OK) return
          call enumerate_hermite_model(full_model, guard_roots)
        else if (allocated(exact_polynomial)) then
          call enumerate_hermite_model(active_hermite, guard_roots, exact_polynomial)
        else
          call enumerate_hermite_model(active_hermite, guard_roots)
        end if
        if (status /= NEUTRAL_OK) return
        if (multiplicity == 3) call move_alloc(guard_roots, proposals)
      end do
      active_hermite => primary_hermite
    end subroutine solve_hermite_models


    subroutine fit_hermite(nodes, matrices, derivatives, model, gap, condition)
      complex(wp), intent(in) :: nodes(:)
      complex(wp), intent(in) :: matrices(:,:,:), derivatives(:,:,:,:)
      type(hermite_model), intent(out) :: model
      real(wp), intent(out) :: gap, condition
      real(wp), allocatable :: residuals(:)
      integer, allocatable :: support(:)

      call aaa_fit(real(nodes,wp), matrices, 1.e-13_wp, min(size(nodes)-1,16), support, model%weights, residuals, &
        status, derivatives, condition, nodes, balance_rows=size(nodes) > survey%settings%hermite_samples)
      if (status /= NEUTRAL_OK) return
      gap = maxval(residuals)
      model%nodes = nodes(support)
      model%values = matrices(:,:,support)
      model%derivatives = derivatives(:,:,support,:)
    end subroutine fit_hermite

    subroutine enumerate_hermite_model(model, proposals, exact_polynomial)
      type(hermite_model), intent(in) :: model
      complex(wp), allocatable, intent(out) :: proposals(:)
      complex(wp), intent(in), optional :: exact_polynomial(:,:,0:)
      real(wp) :: distance
      integer :: k, pole_status, factorizations

      if (present(exact_polynomial)) then
        call model_roots(4, model, exact_polynomial)
      else
        call model_roots(4, model)
      end if
      if (status /= NEUTRAL_OK) return
      if (has_exact .and. .not. survey%quadratic_exact) then
        do k = 1, size(candidates)
          call survey%split(survey%closure, candidates(k), pole_status, factorizations, pole_distance=distance)
          if (pole_status == NEUTRAL_OK .and. distance <= 2._wp*window_half) &
            info%hermite_near_poles = info%hermite_near_poles+1
        end do
      end if
      call polish_all(info%hermite_polish_refusals)
      call move_alloc(candidates, proposals)
    end subroutine enumerate_hermite_model

    ! Rule 4 (records/qnm/qnm_rational_design.md). Window k of the band survey contributes its degree-d Lobatto nodes
    ! (expression and cache of segment_samples) by level: 0 has j = 0, d/2, d; 1 adds d/3, 2d/3; 2 has all. Each pass
    ! splits the samples, sorted by frequency, into interleaved halves fitted by aaa_fit to rational_tolerances(1).
    ! Window k is flagged when the held-out error of one half at the other's samples in k, or the halves'
    ! disagreement at k's unsampled next-level nodes (degrees(2) nodes at level 2; surrogate values, no evaluation),
    ! exceeds rational_held_out, or their polished roots in k do not match. Without a flag, the fit of all samples to
    ! rational_tolerances(2) flags the windows holding a sample off its tolerance or roots unmatched by either half.
    ! A flagged window rises one level, or at rational_max_level falls back to the landed window rule. Every pass
    ! that does not stop flags a window, so windows (max level - start + 1) + 1 passes bound the loop. Certification
    ! per window; a rejected candidate drops the window's roots and sends it to fallback. A refused sample, a failed
    ! factorisation or the pass bound refuses the call, and the band survey then falls back on every window.
    subroutine rational_band()
      complex(wp), allocatable :: omega_x(:), samples_x(:,:,:), values_a(:,:,:), values_b(:,:,:), nodes_a(:), &
        nodes_b(:), weights_a(:), weights_b(:), roots_a(:), roots_b(:), roots_f(:), centres(:), halves(:)
      complex(wp) :: node
      real(wp), allocatable :: t_x(:), residuals(:), x_coarse(:), x_fine(:), held_out(:), disagreement(:)
      real(wp) :: match_radius, error, scale, near
      integer, allocatable :: order(:), support(:), window_level(:)
      logical, allocatable :: fallback(:), flagged(:), remaining(:)
      integer :: windows, max_level, start, pass, n_x, k, j, i, fit_status, first_kept
      logical :: accepted_fit

      windows = survey%settings%windows
      max_level = survey%settings%rational_max_level
      start = min(1, max_level)
      allocate(window_limits(2,windows), centres(windows), halves(windows), window_level(windows), fallback(windows), &
        flagged(windows), held_out(windows), disagreement(windows), x_coarse(d+1), x_fine(2*d+1), &
        omega_x(windows*d+1), t_x(windows*d+1), samples_x(nt,nt,windows*d+1))
      do k = 1, windows
        window_limits(1,k) = band(1)+(band(2)-band(1))*real(k-1,wp)/windows
        window_limits(2,k) = band(1)+(band(2)-band(1))*real(k,wp)/windows
        centres(k) = 0.5_wp*(window_limits(1,k)+window_limits(2,k))
        halves(k) = 0.5_wp*(window_limits(2,k)-window_limits(1,k))
        centres(k) = centres(k)*survey%direction
        halves(k) = halves(k)*survey%direction
      end do
      window_half = 0.5_wp*(band(2)-band(1))/windows
      if (associated(survey%split)) then
        call hermite_band()
        collect_hermite = .false.
        train_hermite = .false.
        nullify(active_hermite)
        return
      else
        match_radius = survey%settings%match_fraction*window_half
        call chebyshev_lobatto_points(d+1, x_coarse)
        call chebyshev_lobatto_points(2*d+1, x_fine)
        window_level = start; fallback = .false.; n_x = 0; accepted_fit = .false.
        status = NEUTRAL_OK
        do pass = 1, windows*(max_level-start+1)+1
          info%passes = pass
          do k = 1, windows
            do j = 0, d
              if (window_level(k) < 2 .and. mod(j, d/2) /= 0 .and. (window_level(k) == 0 .or. mod(j, d/3) /= 0)) cycle
              node = centres(k)+halves(k)*(2._wp*x_coarse(d+1-j)-1._wp)
              near = survey%settings%cache_ulps*epsilon(1._wp)*max(1._wp, abs(node))
              if (any(abs(omega_x(:n_x)-node) <= near)) cycle
              n_x = n_x+1
              omega_x(n_x) = node
              t_x(n_x) = real((node-info%centre)/info%half, wp)
              call take_sample(node, samples_x(:,:,n_x))
              if (status /= NEUTRAL_OK) return
            end do
          end do
          if (allocated(order)) deallocate(order, remaining)
          allocate(order(n_x), remaining(n_x))
          remaining = .true.
          do i = 1, n_x
            order(i) = minloc(real(omega_x(:n_x), wp), dim=1, mask=remaining)
            remaining(order(i)) = .false.
          end do
          scale = 0._wp
          do i = 1, n_x
            scale = max(scale, sqrt(sum(abs(samples_x(:,:,i))**2)))
          end do
          flagged = .false.
          call aaa_fit(t_x(order(1:n_x:2)), samples_x(:,:,order(1:n_x:2)), survey%settings%rational_tolerances(1), &
            (n_x+1)/2-1, support, weights_a, residuals, fit_status)
          if (fit_status == NEUTRAL_OK) then
            values_a = samples_x(:,:,order(2*support-1)); nodes_a = cmplx(t_x(order(2*support-1)), 0._wp, wp)
            call aaa_fit(t_x(order(2:n_x:2)), samples_x(:,:,order(2:n_x:2)), survey%settings%rational_tolerances(1), &
              n_x/2-1, support, weights_b, residuals, fit_status)
          end if
          if (fit_status == NEUTRAL_LINEAR_FAILURE) then
            status = fit_status
            return
          end if
          if (fit_status /= NEUTRAL_OK) then
            flagged = .not. fallback
          else
            values_b = samples_x(:,:,order(2*support)); nodes_b = cmplx(t_x(order(2*support)), 0._wp, wp)
            held_out = 0._wp
            do i = 1, n_x
              j = order(i)
              if (mod(i, 2) == 1) then
                error = sqrt(sum(abs(barycentric_matrix_value(values_b, nodes_b, weights_b, cmplx(t_x(j), 0._wp, wp))- &
                  samples_x(:,:,j))**2))/scale
              else
                error = sqrt(sum(abs(barycentric_matrix_value(values_a, nodes_a, weights_a, cmplx(t_x(j), 0._wp, wp))- &
                  samples_x(:,:,j))**2))/scale
              end if
              near = survey%settings%cache_ulps*epsilon(1._wp)*max(1._wp, abs(omega_x(j)))
              do k = 1, windows
                if (real(omega_x(j), wp) >= window_limits(1,k)-near .and. real(omega_x(j), wp) <= window_limits(2,k)+near) &
                  held_out(k) = max_or_nan([held_out(k), error])
              end do
            end do
            disagreement = 0._wp
            do k = 1, windows
              do j = 1, 2*d-1
                if (window_level(k) >= 2) then
                  if (mod(j, 2) == 0) cycle
                  node = centres(k)+halves(k)*(2._wp*x_fine(2*d+1-j)-1._wp)
                else
                  if (j > d .or. mod(j, d/2) == 0 .or. ((mod(j, d/3) == 0) .eqv. (window_level(k) == 1))) cycle
                  node = centres(k)+halves(k)*(2._wp*x_coarse(d+1-j)-1._wp)
                end if
                disagreement(k) = max_or_nan([disagreement(k), sqrt(sum(abs(barycentric_matrix_value(values_a, nodes_a, &
                  weights_a, (node-info%centre)/info%half)-barycentric_matrix_value(values_b, nodes_b, weights_b, &
                  (node-info%centre)/info%half))**2))/scale])
              end do
            end do
            info%model = values_a; info%support = nodes_a; info%weights = weights_a
            call model_roots(4)
            if (status /= NEUTRAL_OK) return
            call polish_all()
            roots_a = candidates
            info%model = values_b; info%support = nodes_b; info%weights = weights_b
            call model_roots(4)
            if (status /= NEUTRAL_OK) return
            call polish_all()
            roots_b = candidates
            do k = 1, windows
              flagged(k) = .not. (max_or_nan([held_out(k), disagreement(k)]) <= survey%settings%rational_held_out) .or. .not. &
                roots_match(pack(roots_a, window_index(roots_a, band(1), band(2), windows) == k), &
                pack(roots_b, window_index(roots_b, band(1), band(2), windows) == k), match_radius)
            end do
            flagged = flagged .and. .not. fallback
            if (.not. any(flagged)) then
              call aaa_fit(t_x(order), samples_x(:,:,order), survey%settings%rational_tolerances(2), n_x-2, support, &
                info%weights, residuals, fit_status)
              if (fit_status == NEUTRAL_LINEAR_FAILURE) then
                status = fit_status
                return
              end if
              if (fit_status /= NEUTRAL_OK) then
                flagged = .not. fallback
              else
                info%model = samples_x(:,:,order(support)); info%support = cmplx(t_x(order(support)), 0._wp, wp)
                info%degree = size(support); info%held_out = maxval(residuals)
                call model_roots(4)
                if (status /= NEUTRAL_OK) return
                call polish_all()
                roots_f = candidates
                do i = 1, n_x
                  if (residuals(i) <= survey%settings%rational_tolerances(2)) cycle
                  j = order(i)
                  near = survey%settings%cache_ulps*epsilon(1._wp)*max(1._wp, abs(omega_x(j)))
                  where (real(omega_x(j), wp) >= window_limits(1,:)-near .and. &
                    real(omega_x(j), wp) <= window_limits(2,:)+near) flagged = .true.
                end do
                do k = 1, windows
                  flagged(k) = flagged(k) .or. .not. &
                    roots_match(pack(roots_f, window_index(roots_f, band(1), band(2), windows) == k), &
                    pack(roots_a, window_index(roots_a, band(1), band(2), windows) == k), match_radius) .or. .not. &
                    roots_match(pack(roots_f, window_index(roots_f, band(1), band(2), windows) == k), &
                    pack(roots_b, window_index(roots_b, band(1), band(2), windows) == k), match_radius)
                end do
                flagged = flagged .and. .not. fallback
                accepted_fit = .not. any(flagged)
                if (accepted_fit) exit
              end if
            end if
          end if
          where (flagged .and. window_level < max_level)
            window_level = window_level+1
          elsewhere (flagged)
            fallback = .true.
          end where
          if (all(fallback)) exit
        end do
      end if
      info%levels = window_level
      if (.not. (accepted_fit .or. all(fallback))) then
        status = NEUTRAL_BRANCH_LOST
        return
      end if
      do k = 1, windows
        if (fallback(k) .or. .not. accepted_fit) cycle
        first_kept = size(roots)+1
        do i = 1, size(roots_f)
          if (window_index(roots_f(i), band(1), band(2), windows) /= k) cycle
          root = roots_f(i)
          call certify(root, estimate, at_floor, accepted, refusal)
          if (.not. accepted) then
            fallback(k) = .true.
            roots = roots(:first_kept-1); estimates = estimates(:first_kept-1); floor_list = floor_list(:first_kept-1)
            root_steps = root_steps(:first_kept-1)
            info%certificates = info%certificates(:first_kept-1)
            info%tolerances = info%tolerances(:first_kept-1); vector_list = vector_list(:,:first_kept-1)
            exit
          end if
          call keep()
        end do
      end do
      info%fallback = pack([(k, k = 1, windows)], fallback)
    end subroutine rational_band
  end subroutine sampled_qnm_roots

  ! Order admitted roots by the caller's real frequency and optional tie-break key.
  subroutine survey_result_modes(result, frequency, admitted, mode_omega, mode_nodes, tie_break)
    type(qnm_survey_result), intent(in) :: result
    real(wp), intent(in) :: frequency(:)
    logical, intent(in) :: admitted(:)
    complex(wp), allocatable, intent(out) :: mode_omega(:)
    integer, allocatable, intent(out) :: mode_nodes(:,:)
    real(wp), intent(in), optional :: tie_break(:)
    logical, allocatable :: remaining(:)
    integer :: n, root, n_modes

    remaining = admitted
    n_modes = count(remaining)
    allocate(mode_omega(n_modes), mode_nodes(2,n_modes))
    do n = 1, n_modes
      root = minloc(frequency, dim=1, mask=remaining)
      if (present(tie_break)) root = minloc(tie_break, dim=1, mask=remaining .and. frequency == frequency(root))
      mode_omega(n) = cmplx(frequency(root), aimag(result%roots(root)), wp)
      mode_nodes(:,n) = result%node_counts(:,root)
      remaining(root) = .false.
    end do
  end subroutine survey_result_modes

  ! First admissible closure trial set (selected = 0 if none): prepare succeeds with a finite, square Gram matrix
  ! whose condition is finite and within gram_cutoff. Each candidate k is prepared in floor slot k.
  subroutine select_qnm_trial_set(state, prepare, trial_sets, gram_cutoff, selected, gram, condition)
    class(*), target, intent(inout) :: state
    procedure(survey_prepare) :: prepare
    integer, intent(in) :: trial_sets(:,:)
    real(wp), intent(in) :: gram_cutoff
    integer, intent(out) :: selected
    real(wp), allocatable, intent(out) :: gram(:,:)
    real(wp), intent(out) :: condition
    integer :: k, candidates, trial_status

    selected = 0
    candidates = size(trial_sets,2)
    do k = 1, candidates
      call prepare(state, trial_sets(:,k), gram, condition, trial_status, trial_slot=k, trial_count=candidates)
      if (trial_status /= NEUTRAL_OK) cycle
      if (.not. ieee_is_finite(condition)) cycle
      if (condition > gram_cutoff .or. .not. allocated(gram)) cycle
      if (size(gram,1) == 0 .or. size(gram,1) /= size(gram,2) .or. .not. all(ieee_is_finite(gram))) cycle
      selected = k
      exit
    end do
  end subroutine select_qnm_trial_set

  ! Select the first admissible closure trial set, then survey the real band and optional ±i rays.
  ! The ray limits are positive magnitudes. A failed leaf contributes its endpoints and any certified roots.
  ! With rays_if_no_nodeless, the rays are skipped when the real band yields a certified 0/0 root.
  ! With rational_search, the rational stage (sampled_qnm_roots rule 4) searches the real band first; each window it
  ! returns to fallback, or every window when it is refused, is surveyed by the window rule, its samples cached.
  ! prepare installs a trial set in state. evaluate returns its unscaled eigenvalue and pencil on success.
  ! Counts record actual closure calls, including failed calls and excluding cache hits.
  subroutine survey_qnm_band(state, prepare, evaluate, count_nodes, rotating, settings, band, result, ray_limits, &
      rays_if_no_nodeless, resolve_lower, split, quadratic_exact, use_split, exact_certification, correct_model_step, &
      truncation_set, truncation_columns)
    class(*), target, intent(inout) :: state
    procedure(survey_prepare) :: prepare
    procedure(survey_evaluate) :: evaluate
    procedure(survey_nodes) :: count_nodes
    logical, intent(in) :: rotating
    type(qnm_survey_settings), intent(in) :: settings
    real(wp), intent(in) :: band(2)
    type(qnm_survey_result), intent(out) :: result
    real(wp), intent(in), optional :: ray_limits(2)
    logical, intent(in), optional :: rays_if_no_nodeless
    procedure(survey_band_lower), optional :: resolve_lower
    procedure(survey_split), optional :: split
    logical, intent(in), optional :: quadratic_exact, use_split, exact_certification, correct_model_step
    integer, intent(in), optional :: truncation_set(2), truncation_columns(:)
    type(qnm_survey_context) :: context
    type(sampled_qnm_report) :: band_report
    integer, allocatable :: trial_sets(:,:)
    real(wp), allocatable :: gram(:,:), band_estimates(:)
    complex(wp), allocatable :: band_roots(:), band_vectors(:,:)
    logical, allocatable :: remaining(:)
    real(wp) :: condition, lo, hi, active_band(2)
    integer :: k, j, trial_status, first_root, selected, ray, band_status
    logical :: search_rays, fit_hermite, estimate_truncation

    allocate(result%roots(0), result%estimates(0), result%tolerances(0), result%node_counts(2,0), &
      result%incomplete_windows(2,0), result%floor_attempts(0), result%rational_levels(0), result%fallback_windows(0))
    allocate(result%vectors(0,0), result%certificates(0), result%taylor_attempts(0))
    allocate(result%truncation_shifts(0))
    active_band = band
    if (present(resolve_lower)) then
      if (.not. ieee_is_finite(band(2)) .or. band(2) <= 0._wp) return
    else
      if (.not. all(ieee_is_finite(band))) return
      if (band(1) <= 0._wp .or. band(2) <= band(1)) return
    end if
    if (present(ray_limits)) then
      if (.not. all(ieee_is_finite(ray_limits))) return
      if (ray_limits(1) <= 0._wp .or. ray_limits(2) <= ray_limits(1)) return
    end if
    if (.not. all(ieee_is_finite([settings%gram_cutoff, settings%stencil_shift, &
        settings%tolerance_min, settings%floor_factor, settings%held_out_limit, settings%match_fraction, &
        settings%locality_fraction, settings%window_ellipse, settings%duplicate_tolerance, settings%cache_ulps, &
        settings%tail_limit, settings%rational_tolerances, settings%rational_held_out]))) return
    if (any(settings%rational_tolerances <= 0._wp) .or. settings%rational_held_out <= 0._wp .or. &
        settings%rational_max_level < 0 .or. settings%rational_max_level > 2) return
    if (settings%rational_search .and. mod(settings%degrees(1),6) /= 0) return
    fit_hermite = present(split)
    if (present(use_split)) fit_hermite = fit_hermite .and. use_split
    if (fit_hermite) then
      if (settings%hermite_samples < 3) return
    end if
    if (settings%gram_cutoff <= 0._wp .or. settings%stencil_shift <= 0._wp .or. settings%tolerance_min <= 0._wp .or. &
        settings%floor_factor < 0._wp .or. settings%held_out_limit < 0._wp .or. settings%match_fraction < 0._wp .or. &
        settings%locality_fraction <= 0._wp .or. settings%window_ellipse <= 1._wp .or. &
        settings%duplicate_tolerance < 0._wp .or. settings%cache_ulps < 0._wp .or. settings%tail_limit < 0._wp) return
    if (settings%windows < 1 .or. settings%stencil_radius < 1 .or. settings%bisections < 0 .or. &
        settings%degrees(1) < 2 .or. settings%degrees(2)/2 /= settings%degrees(1) .or. &
        mod(settings%degrees(2),2) /= 0 .or. settings%certification_calls < 1 .or. &
        settings%certification_calls > max_certification_calls) return

    if (rotating) then
      trial_sets = settings%rotating_trials
    else
      trial_sets = settings%spherical_trials
    end if
    context%closure => state
    context%evaluate => evaluate
    if (fit_hermite) context%split => split
    if (present(exact_certification) .and. present(split)) then
      if (exact_certification) context%certify_split => split
    end if
    if (present(quadratic_exact)) context%quadratic_exact = quadratic_exact
    context%settings = settings
    result%status = NEUTRAL_DEGENERATE
    call select_qnm_trial_set(state, prepare, trial_sets, settings%gram_cutoff, selected, gram, condition)
    if (selected > 0) then
      result%selected_set = trial_sets(:,selected)
      result%gram_condition = condition
    end if
    if (selected == 0) then
      call prepare(state, result%selected_set, gram, condition, trial_status, trial_slot=0)
      return
    end if

    call prepare(state, result%selected_set, gram, condition, result%status, trial_slot=selected)
    if (result%status /= NEUTRAL_OK) return
    estimate_truncation = .false.
    if (present(truncation_set) .and. present(truncation_columns)) then
      estimate_truncation = all(result%selected_set == truncation_set) .and. size(truncation_columns) > 0 .and. &
        all(truncation_columns >= 1 .and. truncation_columns <= size(gram,1))
    end if
    if (present(resolve_lower)) then
      call resolve_lower(state, active_band(1), result%status)
      if (result%status /= NEUTRAL_OK) return
      if (.not. ieee_is_finite(active_band(1)) .or. active_band(1) <= 0._wp .or. active_band(2) <= active_band(1)) then
        result%status = NEUTRAL_BAD_INPUT
        return
      end if
    end if
    allocate(context%cache(settings%degrees(2)+1), context%floor_attempts(0), context%taylor_attempts(0))
    first_root = 1
    if (settings%rational_search) then
      call sampled_qnm_roots(gram=gram, roots=band_roots, estimates=band_estimates, status=band_status, &
        vectors=band_vectors, report=band_report, survey=context, band=active_band, correct_model_step=correct_model_step)
      if (associated(context%split)) then
        result%hermite_samples = band_report%samples
        result%hermite_training_gap = band_report%held_out
        result%loewner_condition = band_report%loewner_condition
        result%loewner_held_out = band_report%loewner_held_out
        call move_alloc(band_report%hermite_scan_wall, result%hermite_scan_wall)
        result%hermite_polish_refusals = band_report%hermite_polish_refusals
        result%hermite_certification_refusals = band_report%hermite_certification_refusals
        result%hermite_near_poles = band_report%hermite_near_poles
        if (band_status /= NEUTRAL_OK) then
          result%hermite_refused = .true.
          nullify(context%split)
          if (.not. context%keep_training_pencils) context%cached = 0
          call sampled_qnm_roots(gram=gram, roots=band_roots, estimates=band_estimates, status=band_status, &
            vectors=band_vectors, report=band_report, survey=context, band=active_band, correct_model_step=correct_model_step)
        end if
      end if
      result%rational_samples = band_report%samples
      if (result%hermite_refused) result%rational_samples = result%rational_samples+result%hermite_samples
      result%rational_passes = band_report%passes
      result%rational_degree = band_report%degree
      result%rational_gap = band_report%held_out
      if (allocated(band_report%levels)) result%rational_levels = band_report%levels
      result%fallback_windows = [(k, k = 1, settings%windows)]
      if (band_status == NEUTRAL_OK) result%fallback_windows = band_report%fallback
    end if
    do k = 1, settings%windows
      lo = active_band(1)+(active_band(2)-active_band(1))*real(k-1,wp)/settings%windows
      hi = active_band(1)+(active_band(2)-active_band(1))*real(k,wp)/settings%windows
      if (.not. settings%rational_search .or. any(result%fallback_windows == k)) then
        call survey_window([lo, hi], 0)
        cycle
      end if
      remaining = window_index(band_roots, active_band(1), active_band(2), settings%windows) == k
      do while (any(remaining))
        j = minloc(real(band_roots,wp), dim=1, mask=remaining)
        remaining(j) = .false.
        call append_roots(band_roots(j:j), band_estimates(j:j), band_report%tolerances(j:j), band_vectors(:,j:j), &
          band_report%certificates(j:j))
      end do
      if (allocated(band_report%incomplete)) then
        if (band_report%incomplete(k)) call mark_incomplete([lo, hi])
      end if
    end do
    search_rays = present(ray_limits)
    if (present(rays_if_no_nodeless)) then
      if (rays_if_no_nodeless) search_rays = search_rays .and. .not. any(all(result%node_counts == 0, dim=1) .and. &
        real(result%roots,wp) >= active_band(1) .and. real(result%roots,wp) < active_band(2))
    end if
    if (search_rays) then
      do k = 1, size(result%ray_floors)
        context%direction = merge(ii, -ii, k == 1)
        context%cached = 0
        first_root = size(result%roots)+1
        call survey_window(ray_limits, 0)
      end do
    end if
    result%floor_evaluations = context%floor_evaluations
    result%floor_factorizations = context%floor_factorizations
    call move_alloc(context%floor_attempts, result%floor_attempts)
    j = 0
    do k = 1, size(result%floor_attempts)
      associate(measurement => result%floor_attempts(k))
        if (.not. measurement%measured) cycle
        if (measurement%ray == 0) then
          j = j+1
          if (j <= size(result%floors)) result%floors(j) = measurement%value
        else
          ray = merge(1, 2, measurement%ray > 0)
          result%ray_floors(ray) = measurement%value
        end if
      end associate
    end do
    result%survey_evaluations = context%evaluations
    result%survey_factorizations = context%factorizations
    result%certification_evaluations = context%certification_evaluations
    result%sample_evaluations = context%evaluations-context%certification_evaluations
    result%taylor_extra_solves = context%taylor_extra_solves
    call move_alloc(context%taylor_attempts, result%taylor_attempts)
    if (size(result%incomplete_windows,2) > 0) result%status = NEUTRAL_BRANCH_LOST

  contains

    recursive subroutine survey_window(limits, depth)
      real(wp), intent(in) :: limits(2)
      integer, intent(in) :: depth
      type(sampled_qnm_report) :: segment
      complex(wp), allocatable :: roots(:), vectors(:,:)
      real(wp), allocatable :: estimates(:)
      real(wp) :: midpoint
      integer :: status

      call sampled_qnm_roots(gram=gram, roots=roots, estimates=estimates, status=status, window=limits, &
        vectors=vectors, report=segment, survey=context, correct_model_step=correct_model_step)
      if (status /= NEUTRAL_OK .or. .not. segment%converged) then
        midpoint = 0.5_wp*(limits(1)+limits(2))
        if (depth < settings%bisections .and. midpoint > limits(1) .and. midpoint < limits(2)) then
          call survey_window([limits(1), midpoint], depth+1)
          call survey_window([midpoint, limits(2)], depth+1)
          return
        end if
        call mark_incomplete(limits)
      end if
      if (size(roots) > 0) call append_roots(roots, estimates, segment%tolerances, vectors, segment%certificates)
    end subroutine survey_window

    subroutine mark_incomplete(limits)
      real(wp), intent(in) :: limits(2)

      result%incomplete_windows = reshape([result%incomplete_windows, context%direction*limits], &
        [2, size(result%incomplete_windows,2)+1])
    end subroutine mark_incomplete

    ! Append certified roots and their node counts, dropping duplicates of a root of this direction.
    subroutine append_roots(roots, estimates, tolerances, vectors, certificates)
      complex(wp), intent(in) :: roots(:), vectors(:,:)
      real(wp), intent(in) :: estimates(:), tolerances(:)
      type(qnm_root_certificate), intent(in) :: certificates(:)
      complex(wp), allocatable :: smaller(:,:), derivative(:,:), smaller_vector(:)
      complex(wp) :: dl, value, slope, shift
      real(wp) :: isolation, nan
      integer :: root, nodes(2), slot, status

      do root = 1, size(roots)
        if (any(abs(result%roots(first_root:)-roots(root)) <= settings%duplicate_tolerance*abs(roots(root)))) cycle
        call count_nodes(state, vectors(:,root), nodes)
        result%roots = [result%roots, roots(root)]
        result%estimates = [result%estimates, estimates(root)]
        result%tolerances = [result%tolerances, tolerances(root)]
        result%certificates = [result%certificates, certificates(root)]
        result%node_counts = reshape([result%node_counts, nodes], [2, size(result%roots)])
        result%vectors = reshape([result%vectors, vectors(:,root)], [size(vectors,1), size(result%roots)])
        if (.not. estimate_truncation) cycle
        nan = ieee_value(1._wp, ieee_quiet_nan)
        shift = cmplx(nan, nan, wp)
        do slot = 1, context%cached
          associate(entry => context%cache(slot), cols => truncation_columns)
            if (.not. entry%condition_checked .or. entry%omega /= certificates(root)%omega) cycle
            if (.not. allocated(entry%derivatives)) cycle
            dl = ii*(roots(root)-entry%omega)
            smaller = entry%pencil(cols,cols)+dl*entry%derivatives(cols,cols,1)
            derivative = entry%derivatives(cols,cols,1)
            if (size(entry%derivatives,3) == 2) then
              smaller = smaller+(0.5_wp*dl**2)*entry%derivatives(cols,cols,2)
              derivative = derivative+dl*entry%derivatives(cols,cols,2)
            end if
            if (.not. allocated(smaller_vector)) allocate(smaller_vector(size(cols)))
            call smallest_qnm_eigenvalue(smaller, gram(cols,cols), value, smaller_vector, isolation, status, &
              pencil_dlambda=derivative, value_domega=slope)
            if (status == NEUTRAL_OK .and. slope /= (0._wp, 0._wp)) shift = -value/slope
          end associate
          exit
        end do
        result%truncation_shifts = [result%truncation_shifts, shift]
      end do
    end subroutine append_roots
  end subroutine survey_qnm_band

  ! The A1 stencil uses the scatter of the true (unscaled) smallest eigenvalue about its affine fit.
  subroutine measure_survey_floor(context, omega, floor, admitted)
    type(qnm_survey_context), intent(inout) :: context
    complex(wp), intent(in) :: omega
    real(wp), intent(out) :: floor(:)
    logical, intent(in), optional :: admitted(:)
    complex(wp), allocatable :: pencil(:,:), stencil_values(:,:)
    real(wp), allocatable :: offsets(:)
    complex(wp) :: delta, x, slope
    real(wp) :: norm
    integer :: k, radius, status, trial, slot, n_factorizations
    logical :: active(size(floor))

    floor = -1._wp
    radius = context%settings%stencil_radius
    delta = context%settings%stencil_shift*omega
    if (abs(delta) <= tiny(1._wp)) return
    active = .true.
    if (present(admitted)) active = admitted
    allocate(stencil_values(-radius:radius,size(floor)), offsets(-radius:radius))
    do k = -radius, radius
      x = omega+k*delta
      if (.not. all(ieee_is_finite([real(x,wp), aimag(x)]))) return
      offsets(k) = real((x-omega)/delta,wp)
      do trial = 1, size(floor)
        if (.not. active(trial)) cycle
        slot = 0
        if (present(admitted)) slot = trial
        context%floor_evaluations = context%floor_evaluations+1
        call context%evaluate(context%closure, x, stencil_values(k,trial), pencil, status, skip_rcond=.true., &
          trial_slot=slot, factorizations=n_factorizations)
        context%floor_factorizations = context%floor_factorizations+n_factorizations
        active(trial) = status == NEUTRAL_OK
        if (active(trial)) active(trial) = all(ieee_is_finite([real(stencil_values(k,trial),wp), &
          aimag(stencil_values(k,trial))]))
      end do
      if (.not. any(active)) return
    end do
    offsets = offsets-sum(offsets)/size(offsets)
    norm = sum(offsets**2)
    if (norm <= tiny(1._wp)) return
    do trial = 1, size(floor)
      if (.not. active(trial)) cycle
      associate(values => stencil_values(:,trial))
        slope = sum(offsets*values)/norm/delta
        floor(trial) = maxval(abs(values-sum(values)/size(values)-offsets*sum(offsets*values)/norm))/ &
          max(abs(slope*omega), tiny(1._wp))
      end associate
    end do
  end subroutine measure_survey_floor

  ! Value at t of the matrix polynomial sum_k coefficients(:,:,k) p_k(t), p_k = T_k (chebyshev) or t^k, by the
  ! three-term recurrence of the basis (Clenshaw; Horner for the monomials).
  pure function polynomial_matrix_value(coefficients, t, chebyshev) result(value)
    complex(wp), intent(in) :: coefficients(:,:,0:), t
    logical, intent(in) :: chebyshev
    complex(wp) :: value(size(coefficients,1),size(coefficients,2))
    complex(wp) :: next(size(coefficients,1),size(coefficients,2)), after(size(coefficients,1),size(coefficients,2))
    real(wp) :: a, b
    integer :: k

    a = merge(2._wp, 1._wp, chebyshev); b = merge(1._wp, 0._wp, chebyshev)
    next = (0._wp, 0._wp); after = (0._wp, 0._wp)
    do k = ubound(coefficients,3), 1, -1
      value = coefficients(:,:,k)+a*t*next-b*after
      after = next; next = value
    end do
    value = coefficients(:,:,0)+t*next-b*after
  end function polynomial_matrix_value

  ! Linearisation A - t B (order n d, d >= 2) of sum_k coefficients(:,:,k) p_k(t) on [p_0 x; ...; p_(d-1) x]: the
  ! companion pencil for monomials (t p_k = p_(k+1)), the colleague pencil for Chebyshev polynomials (t p_0 = p_1,
  ! t p_k = (p_(k+1)+p_(k-1))/2); the last block row from the polynomial (p_d = t p_(d-1), resp. 2 t p_(d-1)-p_(d-2)).
  pure subroutine polynomial_pencil(coefficients, chebyshev, a, b)
    complex(wp), intent(in) :: coefficients(:,:,0:)
    logical, intent(in) :: chebyshev
    complex(wp), intent(out) :: a(:,:), b(:,:)
    real(wp) :: weight
    integer :: n, d, k, i, last

    n = size(coefficients,1); d = ubound(coefficients,3); last = (d-1)*n
    weight = merge(0.5_wp, 1._wp, chebyshev)
    a = (0._wp, 0._wp); b = (0._wp, 0._wp)
    do i = 1, last
      b(i,i) = 1._wp
      a(i,i+n) = merge(1._wp, weight, i <= n)
      if (i > n) a(i,i-n) = 1._wp-weight
    end do
    do k = 0, d-1
      a(last+1:,k*n+1:(k+1)*n) = -coefficients(:,:,k)
    end do
    if (chebyshev) a(last+1:,last-n+1:last) = a(last+1:,last-n+1:last)+coefficients(:,:,d)
    b(last+1:,last+1:) = merge(2._wp, 1._wp, chebyshev)*coefficients(:,:,d)
  end subroutine polynomial_pencil

  ! Value of the simple-pole barycentric form. A confluent fit can add its derivative terms to the numerator.
  pure function barycentric_matrix_value(values, nodes, weights, t, correction) result(value)
    complex(wp), intent(in) :: values(:,:,:), nodes(:), weights(:), t
    complex(wp), intent(in), optional :: correction(:,:)
    complex(wp) :: value(size(values,1),size(values,2))
    complex(wp) :: kernel, denominator
    integer :: j

    value = (0._wp, 0._wp); denominator = (0._wp, 0._wp)
    if (present(correction)) value = correction
    do j = 1, size(nodes)
      if (t == nodes(j)) then
        value = values(:,:,j)
        return
      end if
      kernel = weights(j)/(t-nodes(j))
      value = value+kernel*values(:,:,j)
      denominator = denominator+kernel
    end do
    value = value/denominator
  end function barycentric_matrix_value

  ! At the evaluation point, absorb the repeated poles into the weights of the value terms.
  pure function hermite_matrix_value(values, nodes, weights, t, derivatives) result(value)
    complex(wp), intent(in) :: values(:,:,:), nodes(:), weights(:), t, derivatives(:,:,:,:)
    complex(wp) :: value(size(values,1),size(values,2)), correction(size(values,1),size(values,2))
    complex(wp) :: effective_weights(size(nodes)), inverse, first_kernel, second_kernel
    integer :: j, m

    correction = (0._wp, 0._wp)
    m = size(nodes)
    do j = 1, m
      if (abs(t-nodes(j)) < 1.e-12_wp) then
        value = values(:,:,j)
        return
      end if
      inverse = 1._wp/(t-nodes(j))
      first_kernel = weights(m+j)
      if (size(derivatives,4) == 2) then
        second_kernel = inverse*weights(2*m+j)
        first_kernel = first_kernel+second_kernel
        correction = correction+0.5_wp*second_kernel*derivatives(:,:,j,2)
      end if
      effective_weights(j) = weights(j)+inverse*first_kernel
      correction = correction+(inverse*first_kernel)*derivatives(:,:,j,1)
    end do
    value = barycentric_matrix_value(values, nodes, effective_weights, t, correction)
  end function hermite_matrix_value

  ! Finite zeros t of det N(t), N(t) = sum_j weights(j) values(:,:,j)/(t-nodes(j)), by the shift-invert reduction of
  ! order n(m-1): with d_j = 1/(nodes(j)-shift), K_j = weights(j) d_j values(:,:,j) and C = sum_j K_j = -N(shift),
  ! the matrix of blocks d_i delta_ij I - (d_i-d_m) C^-1 K_j (zgetrf, zgetrs) has the eigenvalues theta = 1/(t-shift)
  ! (zgeev); |theta| <= 128 eps (t at infinity) is dropped. status: 0, a LAPACK info, or -1 for a non-finite reduction.
  subroutine barycentric_spectrum(values, nodes, weights, shift, t, status, derivatives, exact_polynomial, qz_seconds)
    complex(wp), intent(in) :: values(:,:,:), nodes(:), weights(:), shift
    complex(wp), allocatable, intent(out) :: t(:)
    integer, intent(out) :: status
    complex(wp), intent(in), optional :: derivatives(:,:,:,:), exact_polynomial(:,:,0:)
    real(wp), intent(out), optional :: qz_seconds
    complex(wp), allocatable :: kernels(:,:), reduced(:,:), theta(:), work(:)
    complex(wp) :: common(size(values,1),size(values,1)), delta(size(nodes)), unused(1,1), query(1)
    real(wp), allocatable :: rwork(:)
    integer :: n, m, order, i, j, pivots(size(values,1))

    n = size(values,1); m = size(nodes); order = n*(m-1)
    allocate(t(0))
    status = 0
    if (present(qz_seconds)) qz_seconds = 0._wp
    if (present(derivatives)) then
      call confluent_spectrum()
      return
    end if
    if (order <= 0) return
    delta = 1._wp/(nodes-shift)
    allocate(kernels(n,n*m))
    common = (0._wp, 0._wp)
    do j = 1, m
      kernels(:,(j-1)*n+1:j*n) = weights(j)*delta(j)*values(:,:,j)
      common = common+kernels(:,(j-1)*n+1:j*n)
    end do
    call zgetrf(n, n, common, n, pivots, status)
    if (status /= 0) return
    call zgetrs('N', n, order, common, n, pivots, kernels, n, status)
    if (status /= 0) return
    status = -1
    if (.not. all(ieee_is_finite(real(kernels(:,:order), wp))) .or. .not. all(ieee_is_finite(aimag(kernels(:,:order))))) &
      return
    allocate(reduced(order,order), theta(order), rwork(2*order))
    do i = 1, m-1
      reduced((i-1)*n+1:i*n,:) = -(delta(i)-delta(m))*kernels(:,:order)
      do j = (i-1)*n+1, i*n
        reduced(j,j) = reduced(j,j)+delta(i)
      end do
    end do
    call zgeev('N', 'N', order, reduced, order, theta, unused, 1, unused, 1, query, -1, rwork, status)
    if (status /= 0) return
    allocate(work(max(2*order, int(real(query(1), wp)))))
    call zgeev('N', 'N', order, reduced, order, theta, unused, 1, unused, 1, work, size(work), rwork, status)
    if (status /= 0) return
    do i = 1, order
      if (abs(theta(i)) > 128._wp*epsilon(1._wp)) t = [t, shift+1._wp/theta(i)]
    end do

  contains

    ! Schur complement of the support chains in A-tB is the numerator N(t)+q(t)D(t).
    ! D is optional and quadratic in the normalized frequency t. Dividing it by the support
    ! denominators adds its Taylor jets to the residues and leaves an affine polynomial.
    subroutine confluent_spectrum()
      complex(wp), allocatable :: a(:,:), b(:,:), alpha(:), beta(:), shifted(:,:), mass(:,:)
      complex(wp) :: jet(n,n,0:2), x, kernel, denominator, inverse_root
      real(wp) :: scale, kernel_norm
      integer :: multiplicity, j, k, ell, row, col, dim, trailing
      integer, allocatable :: shift_pivots(:)
      integer(selected_int_kind(18)) :: started, finished, rate
      real(wp), parameter :: pole_tolerance = 128._wp*epsilon(1._wp)

      status = -1
      multiplicity = size(derivatives,4)+1
      if (n == 0 .or. m == 0 .or. size(values,2) /= n .or. size(values,3) /= m) return
      if (multiplicity < 2 .or. multiplicity > 3 .or. size(weights) /= multiplicity*m) return
      if (any(shape(derivatives(:,:,:,1)) /= shape(values))) return
      if (any([(any(nodes(j) == nodes(:j-1)), j=2,m)])) return
      if (present(exact_polynomial)) then
        if (any(shape(exact_polynomial) /= [n,n,3])) return
      end if
      trailing = n*m*multiplicity
      dim = trailing+n
      allocate(a(dim,dim), b(dim,dim), alpha(dim), beta(dim), rwork(8*dim))
      a = 0._wp; b = 0._wp
      do j = 1, m
        jet(:,:,0) = values(:,:,j)
        jet(:,:,1) = derivatives(:,:,j,1)
        jet(:,:,2) = 0._wp
        if (multiplicity == 3) jet(:,:,2) = 0.5_wp*derivatives(:,:,j,2)
        if (present(exact_polynomial)) then
          x = nodes(j)
          jet(:,:,0) = jet(:,:,0)+exact_polynomial(:,:,0)+x*(exact_polynomial(:,:,1)+x*exact_polynomial(:,:,2))
          jet(:,:,1) = jet(:,:,1)+exact_polynomial(:,:,1)+2._wp*x*exact_polynomial(:,:,2)
          jet(:,:,2) = jet(:,:,2)+exact_polynomial(:,:,2)
          a(trailing+1:,trailing+1:) = a(trailing+1:,trailing+1:)+ &
            weights(j)*(exact_polynomial(:,:,1)+x*exact_polynomial(:,:,2))+weights(m+j)*exact_polynomial(:,:,2)
          b(trailing+1:,trailing+1:) = b(trailing+1:,trailing+1:)-weights(j)*exact_polynomial(:,:,2)
        end if
        do k = 1, multiplicity
          col = n*((j-1)*multiplicity+multiplicity-k)
          do row = col+1, col+n
            a(row,row) = nodes(j)
            b(row,row) = 1._wp
            if (k == 1) then
              a(row,trailing+row-col) = 1._wp
            else
              a(row,row+n) = 1._wp
            end if
          end do
          do ell = 0, multiplicity-k
            a(trailing+1:,col+1:col+n) = a(trailing+1:,col+1:col+n)+weights((k+ell-1)*m+j)*jet(:,:,ell)
          end do
        end do
      end do
      if (.not. all(ieee_is_finite(real(a,wp))) .or. .not. all(ieee_is_finite(aimag(a)))) return
      if (.not. all(ieee_is_finite(real(b,wp))) .or. .not. all(ieee_is_finite(aimag(b)))) return
      scale = max(maxval(abs(a(trailing+1:,:))), maxval(abs(b(trailing+1:,:))))
      if (scale <= tiny(1._wp)) return
      a(trailing+1:,:) = a(trailing+1:,:)/scale
      b(trailing+1:,:) = b(trailing+1:,:)/scale
      ! Invert the spectral coordinate so the infinite eigenvalues are at zero.
      a = a-shift*b
      if (present(qz_seconds)) call system_clock(started, rate)
      shifted = a
      mass = b
      ! At a regular shift the ordinary eigenproblem has the same inverse spectrum.
      allocate(shift_pivots(dim))
      call zgetrf(dim, dim, shifted, dim, shift_pivots, status)
      if (status == 0) call zgetrs('N', dim, dim, shifted, dim, shift_pivots, mass, dim, status)
      if (status == 0) then
        if (.not. all(ieee_is_finite(real(mass,wp))) .or. .not. all(ieee_is_finite(aimag(mass)))) status = -1
      end if
      if (status == 0) call zgeev('N', 'N', dim, mass, dim, alpha, unused, 1, unused, 1, query, -1, rwork, status)
      if (status == 0) then
        allocate(work(max(2*dim, int(real(query(1),wp)))))
        call zgeev('N', 'N', dim, mass, dim, alpha, unused, 1, unused, 1, work, size(work), rwork, status)
        deallocate(work)
        beta = 1._wp
      end if
      if (status /= 0) then
        ! A singular shift or an unsuccessful ordinary solve can still admit the generalized solve.
        call zggev('N', 'N', dim, b, dim, a, dim, alpha, beta, unused, 1, unused, 1, query, -1, rwork, status)
        if (status == 0) then
          allocate(work(max(4*dim, int(real(query(1),wp)))))
          call zggev('N', 'N', dim, b, dim, a, dim, alpha, beta, unused, 1, unused, 1, work, size(work), rwork, status)
        end if
      end if
      if (present(qz_seconds)) then
        call system_clock(finished)
        if (rate > 0) qz_seconds = real(finished-started,wp)/real(rate,wp)
      end if
      if (status /= 0) return
      do row = 1, dim
        if (abs(beta(row)) <= tiny(1._wp)) cycle
        inverse_root = alpha(row)/beta(row)
        if (abs(inverse_root) <= pole_tolerance) cycle
        x = shift+1._wp/inverse_root
        if (.not. ieee_is_finite(real(x,wp)) .or. .not. ieee_is_finite(aimag(x))) cycle
        ! Preserve support limits for polishing. Away from the support, discard zeros of the scalar denominator.
        if (all(abs(x-nodes) >= 1.e-12_wp)) then
          denominator = 0._wp; kernel_norm = 0._wp
          do j = 1, m
            do k = 1, multiplicity
              kernel = weights((k-1)*m+j)/(x-nodes(j))**k
              denominator = denominator+kernel
              kernel_norm = kernel_norm+abs(kernel)
            end do
          end do
          if (abs(denominator) <= pole_tolerance*kernel_norm) cycle
        end if
        t = [t,x]
      end do
    end subroutine confluent_spectrum
  end subroutine barycentric_spectrum

  ! Set-valued AAA on samples(:,:,i) at real nodes t(i), one weight vector for every entry: the samples, divided by
  ! their largest Frobenius norm, are compressed to min(n^2, N) rows (zgesvd; unitary across entries). From their mean,
  ! the sample of largest residual joins the support while a residual exceeds tolerance and the support has fewer
  ! than cap nodes (at most N-1); the weights are the smallest right singular vector of the Loewner matrix (zgesvd).
  ! With jets, seed both endpoints and retain the support with the smallest training residual. The SVD acts on
  ! column-equilibrated rows for the value and each derivative, which need the full entries of all jets.
  ! residuals: relative residual per sample, zero on the support. status: NEUTRAL_DEGENERATE when cap < 1 or the
  ! samples vanish, NEUTRAL_LINEAR_FAILURE on a zgesvd failure.
  subroutine aaa_fit(t, samples, tolerance, cap, support, weights, residuals, status, derivatives, condition, &
      complex_nodes, balance_rows)
    real(wp), intent(in) :: t(:), tolerance
    complex(wp), intent(in) :: samples(:,:,:)
    integer, intent(in) :: cap
    integer, allocatable, intent(out) :: support(:)
    complex(wp), allocatable, intent(out) :: weights(:)
    real(wp), allocatable, intent(out) :: residuals(:)
    integer, intent(out) :: status
    complex(wp), intent(in), optional :: derivatives(:,:,:,:)
    real(wp), intent(out), optional :: condition
    complex(wp), intent(in), optional :: complex_nodes(:)
    logical, intent(in), optional :: balance_rows
    complex(wp), allocatable :: data(:,:), compressed(:,:), approximation(:,:), loewner(:,:), vt(:,:), work(:)
    complex(wp), allocatable :: support_values(:,:,:), support_nodes(:)
    complex(wp), allocatable :: nodes(:)
    complex(wp), allocatable :: jets(:,:,:,:), best_weights(:)
    complex(wp) :: unused(1,1), query(1)
    real(wp), allocatable :: sigma(:), rwork(:), best_residuals(:)
    integer, allocatable :: best_support(:)
    real(wp) :: largest, current_condition, best_condition, best_gap, gap
    integer :: n, entries, rank, m, i, j, best, row, info, multiplicity, limit
    logical :: on_support(size(t)), confluent

    n = size(t); entries = size(samples,1)*size(samples,2); rank = min(entries, n)
    allocate(support(0), weights(0), residuals(n))
    residuals = huge(1._wp)
    status = NEUTRAL_DEGENERATE
    if (cap < 1 .or. n < 2) return
    confluent = present(derivatives)
    if (present(condition)) condition = -1._wp
    limit = min(cap, n-1)
    data = reshape(samples, [entries, n])
    largest = 0._wp
    do i = 1, n
      largest = max(largest, sqrt(sum(abs(data(:,i))**2)))
    end do
    if (.not. (largest > 0._wp .and. ieee_is_finite(largest))) return
    status = NEUTRAL_LINEAR_FAILURE
    if (confluent) then
      nodes = cmplx(t, 0._wp, wp)
      if (present(complex_nodes)) nodes = complex_nodes
      multiplicity = 1+size(derivatives,4)
      if (limit < 2 .or. multiplicity < 2 .or. multiplicity > 3) return
      if (any([(any(nodes(i) == nodes(:i-1)), i=2,n)])) return
      if (.not. all(ieee_is_finite(real(derivatives,wp))) .or. .not. all(ieee_is_finite(aimag(derivatives)))) return
      rank = entries
      call move_alloc(data, compressed)
      jets = reshape(derivatives, [rank, 1, n, multiplicity-1])
      best_gap = huge(1._wp)
    else
      data = data/largest
      allocate(sigma(rank), vt(rank,n), rwork(5*rank))
      call zgesvd('N', 'S', entries, n, data, entries, sigma, unused, 1, vt, rank, query, -1, rwork, info)
      if (info /= 0) return
      allocate(work(max(1, int(real(query(1), wp)))))
      call zgesvd('N', 'S', entries, n, data, entries, sigma, unused, 1, vt, rank, work, size(work), rwork, info)
      if (info /= 0) return
      allocate(compressed(rank,n))
      do i = 1, n
        compressed(:,i) = sigma*vt(:,i)
      end do
      deallocate(sigma, vt, rwork, work)
    end if
    approximation = spread(sum(compressed, dim=2)/n, 2, n)
    on_support = .false.
    do
      residuals = 0._wp
      do i = 1, n
        if (.not. on_support(i)) residuals(i) = sqrt(sum(abs(compressed(:,i)-approximation(:,i))**2))
      end do
      m = size(support)
      if (confluent .and. m > 0) then
        residuals = residuals/largest
        gap = maxval(residuals)
        if (.not. all(ieee_is_finite(residuals))) exit
        if (gap < best_gap) then
          best_gap = gap; best_condition = current_condition
          best_support = support; best_weights = weights; best_residuals = residuals
        end if
      end if
      ! The barycentric value can be 0/0 at a sample. That is no admissible fit, not a fit without that sample.
      if (.not. confluent .and. .not. all(ieee_is_finite(residuals))) then
        status = NEUTRAL_DEGENERATE
        return
      end if
      if (m > 0 .and. (maxval(residuals) <= tolerance .or. m >= limit)) exit
      if (confluent .and. m == 0) then
        support = [maxloc(t, dim=1), minloc(t, dim=1)]
        if (support(1) == support(2)) support = [1,n]
        on_support(support) = .true.
      else
        best = maxloc(residuals, dim=1)
        support = [support, best]; on_support(best) = .true.
      end if
      m = size(support)
      if (confluent) then
        allocate(loewner(multiplicity*(n-m)*rank,multiplicity*m))
        call confluent_loewner_rows(nodes, compressed, jets, support, on_support, loewner, balance_rows)
        call loewner_weights(loewner, weights, info, current_condition)
      else
        allocate(loewner((n-m)*rank,m))
        row = 0
        do i = 1, n
          if (on_support(i)) cycle
          do j = 1, m
            loewner(row+1:row+rank,j) = (compressed(:,i)-compressed(:,support(j)))/(t(i)-t(support(j)))
          end do
          row = row+rank
        end do
        call loewner_weights(loewner, weights, info)
      end if
      deallocate(loewner)
      if (info /= 0) then
        if (confluent .and. allocated(best_support)) exit
        return
      end if
      support_values = reshape(compressed(:,support), [rank, 1, m])
      support_nodes = cmplx(t(support), 0._wp, wp)
      if (confluent) support_nodes = nodes(support)
      do i = 1, n
        if (on_support(i)) cycle
        if (confluent) then
          approximation(:,i:i) = hermite_matrix_value(support_values, support_nodes, weights, &
            nodes(i), jets(:,:,support,:))
        else
          approximation(:,i:i) = barycentric_matrix_value(support_values, support_nodes, weights, cmplx(t(i), 0._wp, wp))
        end if
      end do
    end do
    if (confluent) then
      if (.not. allocated(best_support)) return
      call move_alloc(best_support, support)
      call move_alloc(best_weights, weights)
      call move_alloc(best_residuals, residuals)
      if (present(condition)) condition = best_condition
    end if
    status = NEUTRAL_OK
  end subroutine aaa_fit

  ! The columns are those of N - F(t) D and its first two derivatives at each nonsupport node.
  subroutine confluent_loewner_rows(t, values, jets, support, on_support, loewner, balance_rows)
    complex(wp), intent(in) :: t(:), values(:,:), jets(:,:,:,:)
    integer, intent(in) :: support(:)
    logical, intent(in) :: on_support(:)
    complex(wp), intent(out) :: loewner(:,:)
    logical, intent(in), optional :: balance_rows
    complex(wp) :: gap(size(values,1)), at_first(size(values,1)), support_first(size(values,1))
    complex(wp) :: at_second(size(values,1)), support_second(size(values,1))
    complex(wp) :: inv, inv2, inv3, inv4, inv5
    real(wp) :: separation
    integer :: i, j, k, r, m, row, n, multiplicity

    m = size(support); n = size(values,1); multiplicity = 1+size(jets,4)
    row = 0
    do i = 1, size(t)
      if (on_support(i)) cycle
      at_first = jets(:,1,i,1)
      if (multiplicity == 3) at_second = jets(:,1,i,2)
      do j = 1, m
        k = support(j)
        inv = 1._wp/(t(i)-t(k))
        inv2 = inv*inv; inv3 = inv*inv2
        gap = values(:,k)-values(:,i)
        support_first = jets(:,1,k,1)
        loewner(row+1:row+n,j) = gap*inv
        loewner(row+n+1:row+2*n,j) = -gap*inv2-at_first*inv
        loewner(row+1:row+n,m+j) = gap*inv2+support_first*inv
        loewner(row+n+1:row+2*n,m+j) = -2._wp*gap*inv3-(support_first+at_first)*inv2
        if (multiplicity == 2) cycle
        inv4 = inv2*inv2; inv5 = inv2*inv3
        support_second = jets(:,1,k,2)
        loewner(row+2*n+1:row+3*n,j) = 2._wp*gap*inv3+2._wp*at_first*inv2-at_second*inv
        loewner(row+2*n+1:row+3*n,m+j) = &
          6._wp*gap*inv4+2._wp*(support_first+2._wp*at_first)*inv3-at_second*inv2
        loewner(row+1:row+n,2*m+j) = gap*inv3+support_first*inv2+0.5_wp*support_second*inv
        loewner(row+n+1:row+2*n,2*m+j) = &
          -3._wp*gap*inv4-(2._wp*support_first+at_first)*inv3-0.5_wp*support_second*inv2
        loewner(row+2*n+1:row+3*n,2*m+j) = &
          12._wp*gap*inv5+6._wp*(support_first+at_first)*inv4+(support_second-at_second)*inv3
      end do
      if (present(balance_rows)) then
        if (balance_rows) then
          ! Remove the inverse-distance powers of the closest chain from each jet equation.
          ! This keeps nearly coincident Newton iterates from dominating the least-squares fit.
          separation = min(1._wp,minval(abs(t(i)-t(support))))
          do r = 0, multiplicity-1
            loewner(row+r*n+1:row+(r+1)*n,:) = separation**(multiplicity+r)*loewner(row+r*n+1:row+(r+1)*n,:)
          end do
        end if
      end if
      row = row+multiplicity*n
    end do
  end subroutine confluent_loewner_rows

  subroutine loewner_weights(loewner, weights, info, condition)
    complex(wp), intent(inout) :: loewner(:,:)
    complex(wp), allocatable, intent(out) :: weights(:)
    integer, intent(out) :: info
    real(wp), intent(out), optional :: condition
    complex(wp), allocatable :: vt(:,:), work(:)
    complex(wp) :: unused(1,1), query(1)
    real(wp), allocatable :: sigma(:), rwork(:)
    real(wp) :: scales(size(loewner,2))
    integer :: row, m, j

    row = size(loewner,1); m = size(loewner,2)
    if (present(condition)) then
      condition = huge(1._wp)
      info = -1
      do j = 1, m
        scales(j) = sqrt(sum(abs(loewner(:,j))**2))
        if (.not. ieee_is_finite(scales(j))) return
        if (scales(j) == 0._wp) scales(j) = 1._wp
        loewner(:,j) = loewner(:,j)/scales(j)
      end do
    end if
    allocate(sigma(min(row,m)), vt(m,m), rwork(5*min(row,m)))
    call zgesvd('N', 'A', row, m, loewner, row, sigma, unused, 1, vt, m, query, -1, rwork, info)
    if (info /= 0) return
    allocate(work(max(1, int(real(query(1), wp)))))
    call zgesvd('N', 'A', row, m, loewner, row, sigma, unused, 1, vt, m, work, size(work), rwork, info)
    if (info /= 0) return
    weights = conjg(vt(m,:))
    if (present(condition)) then
      weights = weights/scales
      if (row >= m) then
        if (sigma(m) > tiny(1._wp)) condition = sigma(1)/sigma(m)
      end if
    end if
  end subroutine loewner_weights

  ! Survey window (1 to windows on [lower, upper]) whose interval holds Re omega; the outer windows take the overhang.
  elemental integer function window_index(omega, lower, upper, windows)
    complex(wp), intent(in) :: omega
    real(wp), intent(in) :: lower, upper
    integer, intent(in) :: windows

    window_index = min(max(floor((real(omega, wp)-lower)/(upper-lower)*windows)+1, 1), windows)
  end function window_index

  ! Jets (value, d_r, d_theta, d_rr, d_rtheta, d_thetatheta) of the ten helicity coefficients u_k on the grid
  ! from a solution vector in the layout of qnm_unknown_index (dropped centre values are zero). radial_reach is
  ! passed to field_jets.
  subroutine helicity_field_jets(grid, powers, solution, jets, first_order_only, radial_reach)
    type(qnm_grid), intent(inout) :: grid
    integer, intent(in) :: powers(2,10)
    complex(wp), intent(in) :: solution(:)
    complex(wp), allocatable, intent(out) :: jets(:,:,:,:)
    logical, intent(in), optional :: first_order_only
    integer, intent(in), optional :: radial_reach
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
      call field_jets(field, grid%Dr, grid%Drr, Dt, Dtt, re_jets, first_order_only, radial_reach)
      field = aimag(values)
      call field_jets(field, grid%Dr, grid%Drr, Dt, Dtt, im_jets, first_order_only, radial_reach)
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
        c_max = max_or_nan([c_max, abs(chi)*norm2(abs(lorenz/scale))])
        do c = 1, 4
          do b = 1, 4
            do a = 1, 4
              g_max = max_or_nan([g_max, abs(chi*metric_gradient(a,b,c))/(scale(a)*scale(b)*scale(c))])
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
