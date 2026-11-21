module qnm_mode_mod
  ! Shared eigen-driver of the QNM closures: projected pencil eigenvalue, Muller root, gauge diagnostics.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE, NEUTRAL_BRANCH_LOST, &
    NEUTRAL_DEGENERATE
  use lapack_interfaces_mod, only: zggev
  use cheb_mod, only: cheb_coeffs_dct1
  use spectral_hub_mod, only: chebyshev_lobatto_points
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry
  use perturbation_grid_mod, only: angular_derivative_matrices, field_jets
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows
  use qnm_tensor_grid_mod, only: qnm_grid, qnm_node_block, qnm_unknown_index, outgoing_factor
  implicit none
  private
  public :: smallest_qnm_eigenvalue, muller_qnm_step, muller_qnm_root, helicity_field_jets, &
    metric_jets_from_units, classify_qnm_root, sampled_qnm_roots, sampled_qnm_report, polynomial_matrix_value
  public :: survey_qnm_band, qnm_survey_settings, qnm_survey_result

  complex(wp), parameter :: ii = (0._wp, 1._wp)
  integer, parameter :: n_floor_frequencies = 4, max_certification_calls = 3

  type qnm_survey_settings
    integer :: spherical_trials(2,2) = reshape([8, 0, 5, 0], [2, 2])
    integer :: rotating_trials(2,3) = reshape([7, 2, 5, 3, 5, 2], [2, 3])
    real(wp) :: gram_cutoff = 1.e15_wp
    real(wp) :: floor_frequencies(n_floor_frequencies) = [0.6_wp, 3._wp, 7.1_wp, 10.5_wp]
    integer :: stencil_radius = 2
    real(wp) :: stencil_shift = 1.e-9_wp, tolerance_min = 1.e-10_wp, floor_factor = 4._wp
    integer :: windows = 8, degrees(2) = [6, 12], bisections = 1
    integer :: certification_calls = max_certification_calls
    real(wp) :: held_out_limit = 0.02_wp, match_fraction = 0.02_wp, locality_fraction = 1.e-3_wp
    real(wp) :: window_ellipse = 1.1_wp, duplicate_tolerance = 1.e-8_wp, cache_ulps = 8._wp
    real(wp) :: tail_limit = 1.e-4_wp
  end type qnm_survey_settings

  ! Incomplete endpoints are frequencies in the complex plane. Node rows are pole then equator.
  type qnm_survey_result
    integer :: status = NEUTRAL_BAD_INPUT, selected_set(2) = -1
    integer :: floor_evaluations = 0, survey_evaluations = 0
    integer :: floor_factorizations = 0, survey_factorizations = 0
    real(wp) :: gram_condition = huge(1._wp), floors(n_floor_frequencies) = 0._wp, ray_floors(2) = 0._wp
    complex(wp), allocatable :: roots(:), incomplete_windows(:,:)
    real(wp), allocatable :: estimates(:), tolerances(:)
    integer, allocatable :: node_counts(:,:)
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
    subroutine survey_evaluate(state, omega, value, pencil, status, skip_rcond, trial_slot, factorizations)
      import :: wp
      class(*), intent(inout) :: state
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      complex(wp), allocatable, intent(out) :: pencil(:,:)
      integer, intent(out) :: status
      logical, intent(in), optional :: skip_rcond
      integer, intent(in), optional :: trial_slot
      integer, intent(out), optional :: factorizations
    end subroutine survey_evaluate

    subroutine survey_nodes(state, vector, nodes)
      import :: wp
      class(*), intent(in) :: state
      complex(wp), intent(in) :: vector(:)
      integer, intent(out) :: nodes(2)
    end subroutine survey_nodes
  end interface

  type qnm_survey_sample
    complex(wp) :: omega, value
    complex(wp), allocatable :: pencil(:,:)
    logical :: condition_checked
  end type qnm_survey_sample

  type qnm_survey_context
    type(qnm_survey_settings) :: settings
    class(*), pointer :: closure => null()
    procedure(survey_evaluate), nopass, pointer :: evaluate => null()
    complex(wp) :: direction = (1._wp, 0._wp)
    real(wp) :: floors(n_floor_frequencies), ray_floor = 0._wp
    integer :: cached = 0, evaluations = 0, factorizations = 0
    type(qnm_survey_sample), allocatable :: cache(:)
  end type qnm_survey_context

  ! Diagnostics of sampled_qnm_roots: true evaluations (samples and certification), samples, degree of the final
  ! model, held-out error (rules 1, 2: the half-degree model at the samples it did not use, largest Frobenius norm
  ! over the largest sample norm; rule 3: largest change of the Taylor coefficients between N/2 and N samples over
  ! the largest coefficient), Laurent ratio and its bar (rule 3), the model of the scaled pencil diag(G)^-1/2 S
  ! diag(G)^-1/2 in the variable t = (omega-centre)/half (Chebyshev or monomial basis), the model roots of the
  ! previous nested degree (polished, not certified), whether the stopping rule of rules 2, 3 was met before the
  ! largest degree, and, per returned root, acceptance at the rounding floor.
  type sampled_qnm_report
    integer :: evaluations = 0, samples = 0, degree = 0
    real(wp) :: held_out = huge(1._wp), laurent_ratio = huge(1._wp), laurent_bar = huge(1._wp)
    logical :: chebyshev = .true., converged = .false.
    complex(wp) :: centre = (0._wp, 0._wp), half = (0._wp, 0._wp)
    real(wp), allocatable :: scale(:)
    real(wp), allocatable :: tolerances(:)
    complex(wp), allocatable :: model(:,:,:), coarse_roots(:)
    logical, allocatable :: at_floor(:)
  end type sampled_qnm_report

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
  !     max(2 |c_N/2|, 1e-13 max |c_k|), a pole of S inside the disk; model roots with |lambda| < 0.9 R.
  ! degree replaces 4, 12 or N/2; below 2 it is refused. Model roots: polynomial_pencil of the model of the scaled
  ! pencil (G^-1 S is never formed), zggev, then muller_qnm_root on the smallest eigenvalue of the model pencil.
  ! Certification: a true evaluation gives mu and the estimate |mu/mu'|/|omega| (mu' by central difference on the
  ! model), accepted at tolerance (default 1e-10), otherwise omega takes the Newton step, at most three true
  ! evaluations; with stagnation an estimate below 1e-9 that fails to decrease twice is accepted at the rounding floor
  ! and flagged (the rule of muller_qnm_root); a step leaving 1e-3 |half| of the model root rejects it. The last true
  ! evaluation of a returned root is at that root; vectors are its true eigenvectors. A refused sample refuses the
  ! call with its status; a refused certification rejects the candidate.
  subroutine sampled_qnm_roots(sample, gram, roots, estimates, status, seed, window, radius, tolerance, &
      stagnation, degree, vectors, report, survey)
    interface
      subroutine sample(omega, value, pencil, status)
        import :: wp
        complex(wp), intent(in) :: omega
        complex(wp), intent(out) :: value
        complex(wp), allocatable, intent(out) :: pencil(:,:)
        integer, intent(out) :: status
      end subroutine sample
    end interface
    optional :: sample
    real(wp), intent(in) :: gram(:,:)
    complex(wp), allocatable, intent(out) :: roots(:)
    real(wp), allocatable, intent(out) :: estimates(:)
    integer, intent(out) :: status
    complex(wp), intent(in), optional :: seed
    real(wp), intent(in), optional :: window(2), radius, tolerance
    logical, intent(in), optional :: stagnation
    integer, intent(in), optional :: degree
    complex(wp), allocatable, intent(out), optional :: vectors(:,:)
    type(sampled_qnm_report), intent(out), optional :: report
    type(qnm_survey_context), intent(inout), optional :: survey
    real(wp), parameter :: ELLIPSE = 1.1_wp, DISK = 0.9_wp, MOVE = 1.e-8_wp, AGREE = 1.e-10_wp
    type(sampled_qnm_report) :: info
    complex(wp), allocatable :: samples(:,:,:), candidates(:), previous(:), vector_list(:,:)
    real(wp), allocatable :: scaled_gram(:,:)
    logical, allocatable :: floor_list(:)
    complex(wp) :: root, t, vector(size(gram,1))
    real(wp) :: stop_tolerance, estimate, cert_tolerance, locality, ellipse_radius, duplicate_tolerance
    real(wp) :: model_norms(0:6), largest_model_norm
    integer :: nt, d, level, i, j, refusal, cert_calls
    logical :: floor_rule, at_floor, accepted, matched

    nt = size(gram,1)
    allocate(roots(0), estimates(0), vector_list(nt,0), floor_list(0))
    status = NEUTRAL_BAD_INPUT
    if (present(sample) .eqv. present(survey)) return
    stop_tolerance = 1.e-10_wp
    if (present(tolerance)) stop_tolerance = tolerance
    floor_rule = .false.
    if (present(stagnation)) floor_rule = stagnation
    locality = 1.e-3_wp; ellipse_radius = ELLIPSE; duplicate_tolerance = MOVE; cert_calls = 3
    if (present(survey)) then
      if (.not. present(window)) return
      stop_tolerance = survey%settings%tolerance_min
      locality = survey%settings%locality_fraction
      ellipse_radius = survey%settings%window_ellipse
      duplicate_tolerance = survey%settings%duplicate_tolerance
      cert_calls = survey%settings%certification_calls
      floor_rule = .false.
      allocate(info%tolerances(0))
    end if
    if (count([present(seed), present(window), present(radius)]) /= 1) return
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
            do i = 1, size(candidates)
              if (.not. matched) exit
              matched = any(abs(previous-candidates(i)) <= survey%settings%match_fraction*abs(info%half)) .and. &
                any(abs(candidates-previous(i)) <= survey%settings%match_fraction*abs(info%half))
            end do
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
    if (present(vectors)) vectors = vector_list
    info%at_floor = floor_list
    if (present(report)) report = info

  contains

    ! Turn a sampling slot into a closure call, reusing successful evaluations within this survey direction.
    subroutine sample_survey_pencil(omega, value, pencil, sample_status, skip_rcond)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      complex(wp), allocatable, intent(out) :: pencil(:,:)
      integer, intent(out) :: sample_status
      logical, intent(in) :: skip_rcond
      type(qnm_survey_sample), allocatable :: grown(:)
      integer :: k, factorizations

      if (.not. present(survey)) then
        call sample(omega, value, pencil, sample_status)
        return
      end if
      do k = 1, survey%cached
        if (.not. skip_rcond .and. .not. survey%cache(k)%condition_checked) cycle
        if (abs(survey%cache(k)%omega-omega) > survey%settings%cache_ulps*epsilon(1._wp)*max(1._wp, abs(omega))) cycle
        value = survey%cache(k)%value
        pencil = survey%cache(k)%pencil
        sample_status = NEUTRAL_OK
        return
      end do
      survey%evaluations = survey%evaluations+1
      call survey%evaluate(survey%closure, omega, value, pencil, sample_status, skip_rcond, factorizations=factorizations)
      survey%factorizations = survey%factorizations+factorizations
      if (sample_status /= NEUTRAL_OK) return
      if (.not. valid_pencil(pencil) .or. .not. all(ieee_is_finite([real(value,wp), aimag(value)]))) then
        sample_status = NEUTRAL_BAD_INPUT
        return
      end if
      if (survey%cached == size(survey%cache)) then
        allocate(grown(2*size(survey%cache)))
        grown(:survey%cached) = survey%cache
        call move_alloc(grown, survey%cache)
      end if
      survey%cached = survey%cached+1
      associate(entry => survey%cache(survey%cached))
        entry%omega = omega; entry%value = value; entry%pencil = pencil
        entry%condition_checked = .not. skip_rcond
      end associate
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
    ! |t| < DISK (3); candidates holds omega = centre + half t.
    subroutine model_roots(rule)
      integer, intent(in) :: rule
      complex(wp), allocatable :: a(:,:), b(:,:), alpha(:), beta(:), work(:)
      real(wp), allocatable :: rwork(:)
      complex(wp) :: unused(1,1), value
      integer :: m, k, lapack_info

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

    ! Muller on the model; ok when it converges within 1e-3 |half| of the start.
    subroutine polish(omega, ok)
      complex(wp), intent(inout) :: omega
      logical, intent(out) :: ok
      complex(wp) :: polished, value
      integer :: iterations, polish_status

      call muller_qnm_root(model_mu, [omega, omega+1.e-6_wp*info%half, omega-1.e-6_wp*info%half], 1.e-13_wp, 20, &
        polished, value, iterations, polish_status, stagnation=.true.)
      ok = polish_status == NEUTRAL_OK
      if (ok) ok = abs(polished-omega) <= locality*abs(info%half)
      if (ok) omega = polished
    end subroutine polish

    ! Polish every candidate; drop failures and duplicates.
    subroutine polish_all()
      complex(wp), allocatable :: kept(:)
      logical :: ok
      integer :: k

      allocate(kept(0))
      do k = 1, size(candidates)
        call polish(candidates(k), ok)
        if (.not. ok) cycle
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

    ! At most three true evaluations from omega (the certification rule above); vector is the true eigenvector.
    subroutine certify(omega, estimate, at_floor, accepted, refusal)
      complex(wp), intent(inout) :: omega
      real(wp), intent(out) :: estimate
      logical, intent(out) :: at_floor, accepted
      integer, intent(out) :: refusal
      complex(wp), allocatable :: pencil(:,:)
      complex(wp) :: mu, plus, minus, step, start
      real(wp) :: least, isolation, w, f, floor, left, right
      integer :: k, rises, st, anchor

      accepted = .false.; at_floor = .false.; refusal = NEUTRAL_OK; estimate = huge(1._wp); start = omega
      least = huge(1._wp); rises = 0
      cert_tolerance = stop_tolerance
      if (present(survey)) then
        floor = survey%ray_floor
        if (aimag(survey%direction) == 0._wp) then
          associate(frequency => survey%settings%floor_frequencies)
            w = min(frequency(n_floor_frequencies), max(frequency(1), real(start,wp)))
            anchor = min(n_floor_frequencies-1, count(frequency <= w))
            f = (w-frequency(anchor))/(frequency(anchor+1)-frequency(anchor))
          end associate
          left = max(survey%floors(anchor), tiny(1._wp))
          right = max(survey%floors(anchor+1), tiny(1._wp))
          floor = exp((1._wp-f)*log(left)+f*log(right))
        end if
        cert_tolerance = max(stop_tolerance, survey%settings%floor_factor*floor)
      end if
      do k = 1, cert_calls
        info%evaluations = info%evaluations+1
        call sample_survey_pencil(omega, mu, pencil, refusal, skip_rcond=.false.)
        if (refusal /= NEUTRAL_OK) return
        refusal = NEUTRAL_BAD_INPUT
        if (.not. valid_pencil(pencil)) return
        refusal = NEUTRAL_OK
        call model_mu(omega+1.e-6_wp*info%half, plus, st)
        if (st /= NEUTRAL_OK) return
        call model_mu(omega-1.e-6_wp*info%half, minus, st)
        if (st /= NEUTRAL_OK .or. plus == minus) return
        step = mu*2.e-6_wp*info%half/(plus-minus)
        estimate = abs(step)/abs(omega)
        if (estimate < 1.e-9_wp .and. estimate >= least) then
          rises = rises+1
        else
          rises = 0
        end if
        least = min(least, estimate)
        if (estimate <= cert_tolerance .or. mu == (0._wp, 0._wp) .or. (floor_rule .and. rises >= 2)) then
          at_floor = estimate > stop_tolerance .and. mu /= (0._wp, 0._wp)
          call smallest_qnm_eigenvalue(pencil, gram, mu, vector, isolation, st)
          accepted = st == NEUTRAL_OK
          return
        end if
        omega = omega-step
        ! A Newton step leaving the neighbourhood of the model root rejects it (not a root the model resolves).
        if (abs(omega-start) > locality*abs(info%half)) return
      end do
    end subroutine certify

    ! Append root (a duplicate of a returned root within 1e-8 is dropped).
    subroutine keep()
      complex(wp), allocatable :: grown(:,:)

      if (any(abs(roots-root) <= duplicate_tolerance*abs(root))) return
      roots = [roots, root]; estimates = [estimates, estimate]; floor_list = [floor_list, at_floor]
      if (present(survey)) info%tolerances = [info%tolerances, cert_tolerance]
      allocate(grown(nt,size(roots)))
      grown(:,:size(roots)-1) = vector_list
      grown(:,size(roots)) = vector
      call move_alloc(grown, vector_list)
    end subroutine keep
  end subroutine sampled_qnm_roots

  ! Select a closure trial set by its measured floor, then survey the real band and optional ±i rays.
  ! The ray limits are positive magnitudes. A failed leaf contributes its endpoints and any certified roots.
  ! With rays_if_no_nodeless, the rays are skipped when the real band yields a certified 0/0 root.
  ! prepare installs a trial set in state. evaluate returns its unscaled eigenvalue and pencil on success.
  ! Counts record actual closure calls, including failed calls and excluding cache hits.
  subroutine survey_qnm_band(state, prepare, evaluate, count_nodes, rotating, settings, band, result, ray_limits, &
      rays_if_no_nodeless)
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
    type(qnm_survey_context) :: context
    integer, allocatable :: trial_sets(:,:)
    real(wp), allocatable :: gram(:,:)
    real(wp), allocatable :: conditions(:), floors(:,:)
    logical, allocatable :: admitted(:)
    real(wp) :: condition, floor(n_floor_frequencies), median, best, lo, hi
    integer :: k, j, trial_status, first_root, selected, candidates
    logical :: middle(n_floor_frequencies), search_rays

    allocate(result%roots(0), result%estimates(0), result%tolerances(0), result%node_counts(2,0), &
      result%incomplete_windows(2,0))
    if (.not. all(ieee_is_finite(band))) return
    if (band(1) <= 0._wp .or. band(2) <= band(1)) return
    if (present(ray_limits)) then
      if (.not. all(ieee_is_finite(ray_limits))) return
      if (ray_limits(1) <= 0._wp .or. ray_limits(2) <= ray_limits(1)) return
    end if
    if (.not. all(ieee_is_finite([settings%gram_cutoff, settings%floor_frequencies, settings%stencil_shift, &
        settings%tolerance_min, settings%floor_factor, settings%held_out_limit, settings%match_fraction, &
        settings%locality_fraction, settings%window_ellipse, settings%duplicate_tolerance, settings%cache_ulps, &
        settings%tail_limit]))) return
    if (settings%gram_cutoff <= 0._wp .or. settings%stencil_shift <= 0._wp .or. settings%tolerance_min <= 0._wp .or. &
        settings%floor_factor < 0._wp .or. settings%held_out_limit < 0._wp .or. settings%match_fraction < 0._wp .or. &
        settings%locality_fraction <= 0._wp .or. settings%window_ellipse <= 1._wp .or. &
        settings%duplicate_tolerance < 0._wp .or. settings%cache_ulps < 0._wp .or. settings%tail_limit < 0._wp) return
    if (settings%floor_frequencies(1) <= 0._wp .or. &
        any(settings%floor_frequencies(2:) <= settings%floor_frequencies(:n_floor_frequencies-1))) return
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
    context%settings = settings
    best = huge(1._wp)
    selected = 0
    result%status = NEUTRAL_DEGENERATE
    candidates = size(trial_sets,2)
    allocate(conditions(candidates), admitted(candidates), floors(candidates,n_floor_frequencies))
    admitted = .false.
    do k = 1, candidates
      call prepare(state, trial_sets(:,k), gram, condition, trial_status, trial_slot=k, trial_count=candidates)
      if (trial_status /= NEUTRAL_OK) cycle
      if (.not. ieee_is_finite(condition)) cycle
      if (condition > settings%gram_cutoff .or. .not. allocated(gram)) cycle
      if (size(gram,1) == 0 .or. size(gram,1) /= size(gram,2) .or. .not. all(ieee_is_finite(gram))) cycle
      admitted(k) = .true.
      conditions(k) = condition
    end do
    do j = 1, n_floor_frequencies
      call measure_survey_floor(context, cmplx(settings%floor_frequencies(j), 0._wp, wp), floors(:,j), &
        result%floor_evaluations, result%floor_factorizations, admitted)
    end do
    do k = 1, candidates
      if (.not. admitted(k)) cycle
      floor = floors(k,:)
      if (.not. all(ieee_is_finite(floor)) .or. any(floor < 0._wp)) cycle
      middle = .true.
      middle(minloc(floor,dim=1)) = .false.
      middle(maxloc(floor,dim=1,mask=middle)) = .false.
      median = 0.5_wp*minval(floor,mask=middle)+0.5_wp*maxval(floor,mask=middle)
      if (median >= best) cycle
      best = median
      selected = k
      result%selected_set = trial_sets(:,k)
      result%gram_condition = conditions(k)
      result%floors = floor
    end do
    if (selected == 0) then
      call prepare(state, result%selected_set, gram, condition, trial_status, trial_slot=0)
      return
    end if

    call prepare(state, result%selected_set, gram, condition, result%status, trial_slot=selected)
    if (result%status /= NEUTRAL_OK) return
    context%floors = result%floors
    allocate(context%cache(settings%degrees(2)+1))
    first_root = 1
    do k = 1, settings%windows
      lo = band(1)+(band(2)-band(1))*real(k-1,wp)/settings%windows
      hi = band(1)+(band(2)-band(1))*real(k,wp)/settings%windows
      call survey_window([lo, hi], 0)
    end do
    search_rays = present(ray_limits)
    if (present(rays_if_no_nodeless)) then
      if (rays_if_no_nodeless) search_rays = search_rays .and. .not. any(all(result%node_counts == 0, dim=1) .and. &
        real(result%roots,wp) >= band(1) .and. real(result%roots,wp) < band(2))
    end if
    if (search_rays) then
      do k = 1, size(result%ray_floors)
        context%direction = merge(ii, -ii, k == 1)
        context%cached = 0
        first_root = size(result%roots)+1
        call measure_survey_floor(context, context%direction*(ray_limits(1)+0.5_wp*(ray_limits(2)-ray_limits(1))), &
          result%ray_floors(k:k), result%floor_evaluations, result%floor_factorizations)
        context%ray_floor = result%ray_floors(k)
        call survey_window(ray_limits, 0)
      end do
    end if
    result%survey_evaluations = context%evaluations
    result%survey_factorizations = context%factorizations
    if (size(result%incomplete_windows,2) > 0) result%status = NEUTRAL_BRANCH_LOST

  contains

    recursive subroutine survey_window(limits, depth)
      real(wp), intent(in) :: limits(2)
      integer, intent(in) :: depth
      type(sampled_qnm_report) :: segment
      complex(wp), allocatable :: roots(:), vectors(:,:)
      real(wp), allocatable :: estimates(:)
      real(wp) :: midpoint
      integer :: status, root, nodes(2)

      allocate(roots(0))
      status = NEUTRAL_BAD_INPUT
      if (context%ray_floor >= 0._wp .and. ieee_is_finite(context%ray_floor)) then
        call sampled_qnm_roots(gram=gram, roots=roots, estimates=estimates, status=status, window=limits, &
          vectors=vectors, report=segment, survey=context)
      end if
      if (status /= NEUTRAL_OK .or. .not. segment%converged) then
        midpoint = 0.5_wp*(limits(1)+limits(2))
        if (depth < settings%bisections .and. midpoint > limits(1) .and. midpoint < limits(2) .and. &
            context%ray_floor >= 0._wp .and. ieee_is_finite(context%ray_floor)) then
          call survey_window([limits(1), midpoint], depth+1)
          call survey_window([midpoint, limits(2)], depth+1)
          return
        end if
        result%incomplete_windows = reshape([result%incomplete_windows, context%direction*limits], &
          [2, size(result%incomplete_windows,2)+1])
      end if
      do root = 1, size(roots)
        if (any(abs(result%roots(first_root:)-roots(root)) <= settings%duplicate_tolerance*abs(roots(root)))) cycle
        call count_nodes(state, vectors(:,root), nodes)
        result%roots = [result%roots, roots(root)]
        result%estimates = [result%estimates, estimates(root)]
        result%tolerances = [result%tolerances, segment%tolerances(root)]
        result%node_counts = reshape([result%node_counts, nodes], [2, size(result%roots)])
      end do
    end subroutine survey_window
  end subroutine survey_qnm_band

  ! The A1 stencil uses the scatter of the true (unscaled) smallest eigenvalue about its affine fit.
  subroutine measure_survey_floor(context, omega, floor, evaluations, factorizations, admitted)
    type(qnm_survey_context), intent(inout) :: context
    complex(wp), intent(in) :: omega
    real(wp), intent(out) :: floor(:)
    integer, intent(inout) :: evaluations, factorizations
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
        evaluations = evaluations+1
        call context%evaluate(context%closure, x, stencil_values(k,trial), pencil, status, skip_rcond=.true., &
          trial_slot=slot, factorizations=n_factorizations)
        factorizations = factorizations+n_factorizations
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
