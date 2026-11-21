program test_qnm_band_survey
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, h_center, e_center, p_center, C, KSCALE, neutral_equilibrium_tol, initialize_theory
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE, NEUTRAL_BRANCH_LOST, NEUTRAL_LINEAR_FAILURE
  use perturbation_grid_mod, only: block_row, solve_block_system
  use qnm_mode_mod, only: survey_qnm_band, qnm_survey_settings, qnm_survey_result
  use displacement_qnm_mod, only: displacement_qnm_survey_state, prepare_survey_trial, evaluate_survey_trial, &
    survey_node_counts, displacement_qnm_setup, displacement_qnm_result, prepare_displacement_qnm, solve_displacement_qnm
  use test_utils, only: assert_true, test_summary
  implicit none

  ! Independent 1D shooting, records/qnm/m0_radial_qnm.md:110–112.
  real(wp), parameter :: shooting_hz(3) = [1442.45_wp, 3953.87_wp, 5914.63_wp], time_unit = 1.2241e-4_wp
  ! Pinned dev survey forced to (8,0) at the CI settings, records/qnm/qnm_survey_speed3.md.
  complex(wp), parameter :: scratch_omega(3) = [(1.10971299928268108_wp, -3.01061518048952765e-5_wp), &
    (3.04144319512819550_wp, -4.61707128146124726e-6_wp), (4.54964074448359845_wp, -3.56823354723722579e-6_wp)]
  character(len=2), parameter :: modes(3) = ['F ', 'H1', 'H2']
  integer, parameter :: parameter_unit = 21
  integer, parameter :: expected_degrees(2) = [6, 12]
  real(wp), parameter :: probe_window(2) = [1._wp, 2._wp]
  real(wp) :: background_energy = 0.89164e15_wp, band(2) = [0.3_wp, 5._wp]
  real(wp) :: shooting_bar = 2.e-3_wp, scratch_bar = 1.e-9_wp, forced_tolerance = 1.e-30_wp
  real(wp) :: variant_weight = 1._wp, variant_seed_shift = 1.e-3_wp
  integer :: n_mu = 6
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  type(displacement_qnm_survey_state) :: state
  type(qnm_survey_settings) :: settings, refusal_settings, probe_settings
  type(qnm_survey_result) :: result, refusal
  type(displacement_qnm_setup) :: variant_setup
  type(displacement_qnm_result) :: variant_root
  real(wp) :: expected(3), shooting_gap, scratch_gap, window_width, forced_band(2), nan, variant_gap
  real(wp) :: certificate_rcond, singular_rcond
  complex(wp) :: checked_omega(3)
  integer :: probe, certificate_status, singular_status, singular_factors
  integer :: ios, j, window, checked_calls
  logical :: degree_paths(2)
  namelist /qnm_band_survey/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, &
    n_mu, band, shooting_bar, scratch_bar, forced_tolerance, variant_weight, variant_seed_shift

  call get_command_argument(1, parameter_file)
  open(unit=parameter_unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) stop 1
  read(parameter_unit, nml=qnm_band_survey, iostat=ios)
  close(parameter_unit)
  if (ios /= 0) stop 2

  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = equation_of_state
  call initialize_theory()
  timing = .false.; shooting = SHOOT_2D; FIX2 = 'neutral'
  call loadEos
  call make_grid
  call GridTrig
  e_center = background_energy*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  r_ratio = 1._wp
  call sphere
  call rotation_solver
  state%n_s = SDIV; state%n_mu = n_mu

  write(*,'(A,1X,A,2I5,3ES17.8)') 'SURVEY_INPUT', trim(equation_of_state), SDIV, n_mu, background_energy, band
  call survey_qnm_band(state, prepare_survey_trial, evaluate_survey_trial, survey_node_counts, &
    .false., settings, band, result)
  write(*,'(A,5I6,ES17.8)') 'SURVEY_STATUS status, trial, floor calls, survey calls, Gram ', &
    result%status, result%selected_set, result%floor_evaluations, result%survey_evaluations, result%gram_condition
  write(*,'(A,4ES18.9)') 'SURVEY_FLOORS ', result%floors
  call assert_true('spherical band completed', result%status == NEUTRAL_OK)
  call assert_true('spherical band has no incomplete window', size(result%incomplete_windows,2) == 0)
  call assert_true('spherical band has three roots', size(result%roots) == size(expected))
  call assert_true('first admissible trial needs no floor in this band', all(result%selected_set == [8, 0]) .and. &
    result%floor_evaluations == 0 .and. size(result%floor_attempts) == 0 .and. &
    all(result%floors == 0._wp) .and. all(result%ray_floors == 0._wp))
  expected = 2._wp*acos(-1._wp)*time_unit*shooting_hz
  if (size(result%roots) == size(expected)) then
    do j = 1, size(expected)
      shooting_gap = abs(real(result%roots(j),wp)-expected(j))/expected(j)
      scratch_gap = abs(result%roots(j)-scratch_omega(j))/abs(scratch_omega(j))
      write(*,'(A,1X,A,2ES23.14,4ES13.5,2I5)') 'SURVEY_ROOT', trim(modes(j)), result%roots(j), shooting_gap, &
        scratch_gap, result%estimates(j), result%tolerances(j), result%node_counts(:,j)
      call assert_true(trim(modes(j))//' frequency against independent shooting', shooting_gap <= shooting_bar)
      call assert_true(trim(modes(j))//' complex root against dev forced to (8,0)', scratch_gap <= scratch_bar)
      call assert_true(trim(modes(j))//' pole and equator node counts', all(result%node_counts(:,j) == j-1))
    end do
  end if

  call survey_qnm_band(state, prepare_survey_trial, evaluate_survey_trial, survey_node_counts, &
    .false., settings, [band(1), band(1)], refusal)
  call assert_true('empty band refused before evaluation', refusal%status == NEUTRAL_BAD_INPUT .and. &
    refusal%floor_evaluations+refusal%survey_evaluations == 0 .and. size(refusal%roots) == 0)
  nan = ieee_value(1._wp, ieee_quiet_nan)
  call survey_qnm_band(state, prepare_survey_trial, evaluate_survey_trial, survey_node_counts, &
    .false., settings, [band(1), nan], refusal)
  call assert_true('non-finite band refused before evaluation', refusal%status == NEUTRAL_BAD_INPUT .and. &
    refusal%floor_evaluations+refusal%survey_evaluations == 0 .and. size(refusal%roots) == 0)
  refusal_settings = settings
  refusal_settings%gram_cutoff = 1._wp
  call survey_qnm_band(state, prepare_survey_trial, evaluate_survey_trial, survey_node_counts, &
    .false., refusal_settings, band, refusal)
  call assert_true('Gram cutoff refuses every trial set before evaluation', refusal%status == NEUTRAL_DEGENERATE .and. &
    refusal%floor_evaluations+refusal%survey_evaluations == 0 .and. size(refusal%roots) == 0)

  ! Use the survey window containing the known F frequency to exercise the failed certification and bisection.
  window_width = (band(2)-band(1))/settings%windows
  window = floor((expected(1)-band(1))/window_width)
  forced_band = band(1)+window_width*[window, window+1]
  refusal_settings = settings
  refusal_settings%windows = 1
  ! Use a shorter stencil and zero floor factor to keep the forced tolerance on retry.
  if (result%status == NEUTRAL_OK) refusal_settings%gram_cutoff = &
    result%gram_condition*(1._wp+8._wp*epsilon(1._wp))
  refusal_settings%stencil_radius = 1
  refusal_settings%tolerance_min = forced_tolerance
  refusal_settings%floor_factor = 0._wp
  call survey_qnm_band(state, prepare_survey_trial, evaluate_survey_trial, survey_node_counts, &
    .false., refusal_settings, forced_band, refusal)
  write(*,'(A,5I6)') 'SURVEY_FORCED status, leaves, roots, floor calls, survey calls ', refusal%status, &
    size(refusal%incomplete_windows,2), size(refusal%roots), refusal%floor_evaluations, refusal%survey_evaluations
  call assert_true('forced tolerance reports incomplete children and no root', refusal%status == NEUTRAL_BRANCH_LOST .and. &
    size(refusal%incomplete_windows,2) > 0 .and. size(refusal%roots) == 0)
  do j = 1, size(refusal%incomplete_windows,2)
    write(*,'(A,4ES20.11)') 'SURVEY_FAILED_LEAF ', refusal%incomplete_windows(:,j)
    call assert_true('incomplete leaf endpoints identify a child of the F window', &
      all(aimag(refusal%incomplete_windows(:,j)) == 0._wp) .and. &
      minval(abs(real(refusal%incomplete_windows(1,j),wp)-[forced_band(1), sum(forced_band)*0.5_wp])) &
        <= epsilon(window_width) .and. &
      abs(real(refusal%incomplete_windows(2,j)-refusal%incomplete_windows(1,j),wp)-0.5_wp*window_width) &
        <= epsilon(window_width))
  end do

  if (size(result%roots) == size(expected)) then
    call prepare_displacement_qnm(SDIV, n_mu, result%selected_set(1), result%selected_set(2), variant_setup, &
      surface_source_weight=variant_weight, coefficient_form=.true.)
    call assert_true('unit surface weight closure accepted', variant_setup%status == NEUTRAL_OK)
    call solve_displacement_qnm(variant_setup, result%roots(1)*[1._wp, 1._wp+variant_seed_shift, &
      1._wp-variant_seed_shift], variant_root, stagnation=.true.)
    variant_gap = abs(real(variant_root%omega-result%roots(1),wp))/abs(real(result%roots(1),wp))
    write(*,'(A,I5,3ES20.11,I5)') 'SURVEY_SURFACE_WEIGHT status, omega, relative shift, nodes ', &
      variant_root%status, variant_root%omega, variant_gap, variant_root%radial_nodes
    call assert_true('unit surface weight moves the F frequency', variant_root%status == NEUTRAL_OK .and. &
      variant_root%radial_nodes == 0 .and. variant_gap > shooting_bar)
  end if

  ! Put a scalar root on a sample node. A successful unchecked pencil must still be checked at certification.
  probe_settings%windows = 1
  probe_settings%bisections = 0
  probe_settings%degrees = [2, 4]
  probe_settings%stencil_radius = 1
  probe_settings%certification_calls = 1
  probe_settings%spherical_trials(:,2) = -1
  probe = 1
  certificate_status = NEUTRAL_OK; certificate_rcond = -1._wp
  call survey_qnm_band(probe, prepare_probe, evaluate_probe, survey_node_counts, &
    .false., probe_settings, [1._wp, 2._wp], refusal)
  write(*,'(A,I3,ES25.16)') 'SURVEY_CONDITION certificate status and rcond ', certificate_status, certificate_rcond
  call assert_true('certification checks a sampled root and refuses rcond below 64 eps', &
    certificate_status == NEUTRAL_LINEAR_FAILURE .and. certificate_rcond >= 0._wp .and. &
    certificate_rcond < 64._wp*epsilon(1._wp) .and. size(refusal%roots) == 0 .and. refusal%floor_evaluations == 0)

  probe = 2
  singular_status = NEUTRAL_OK; singular_rcond = 0._wp; singular_factors = 0
  call survey_qnm_band(probe, prepare_probe, evaluate_probe, survey_node_counts, &
    .false., probe_settings, [1._wp, 2._wp], refusal)
  write(*,'(A,2I3,ES25.16)') 'SURVEY_CONDITION singular sample status, LU count and rcond ', &
    singular_status, singular_factors, singular_rcond
  call assert_true('sampling refuses singular LU with rcond unestimated', singular_status == NEUTRAL_LINEAR_FAILURE .and. &
    singular_factors == 1 .and. singular_rcond == -1._wp .and. size(refusal%roots) == 0)

  probe_settings%degrees = settings%degrees
  do j = 1, size(expected_degrees)
    probe = j+2
    call survey_qnm_band(probe, prepare_probe, evaluate_probe, survey_node_counts, &
      .false., probe_settings, probe_window, refusal)
    write(*,'(A,2F6.2,A,I3,A,I3)') 'SURVEY_DEGREE window ', probe_window, &
      ' expected degree ', expected_degrees(j), ' search calls ', refusal%survey_evaluations
    degree_paths(j) = refusal%status == NEUTRAL_OK .and. size(refusal%roots) == 1 .and. &
      refusal%survey_evaluations == expected_degrees(j)+2
  end do
  call assert_true('coefficient tail selects the degree-6 and degree-12 paths', all(degree_paths))

  probe_settings%stencil_radius = 2
  probe = 5
  checked_calls = 0
  checked_omega = 0._wp
  call survey_qnm_band(probe, prepare_probe, evaluate_probe, survey_node_counts, &
    .false., probe_settings, probe_window, result=refusal, ray_limits=probe_window)
  call assert_true('local floors certify the real root and both rays after one checked call each', &
    refusal%status == NEUTRAL_OK .and. size(refusal%roots) == 3 .and. checked_calls == 3 .and. &
    refusal%floor_evaluations == 15 .and. size(refusal%floor_attempts) == 3)
  if (size(refusal%roots) == 3 .and. size(refusal%floor_attempts) == 3) then
    call assert_true('each valid stencil is centred on the exact checked root', all(refusal%floor_attempts%measured) .and. &
      all(refusal%floor_attempts%ray == [0, 1, -1]) .and. all(refusal%floor_attempts%omega == refusal%roots) .and. &
      all(checked_omega == refusal%roots))
    call assert_true('local floor raises the tolerance enough to certify', &
      all(refusal%estimates > probe_settings%tolerance_min) .and. all(refusal%estimates <= refusal%tolerances) .and. &
      all(refusal%tolerances == probe_settings%floor_factor*refusal%floor_attempts%value))
  end if

  probe = 6
  checked_calls = 0
  checked_omega = 0._wp
  call survey_qnm_band(probe, prepare_probe, evaluate_probe, survey_node_counts, .false., probe_settings, probe_window, refusal)
  call assert_true('failed stencil leaves the window incomplete and records the attempted frequency', &
    refusal%status == NEUTRAL_BRANCH_LOST .and. size(refusal%roots) == 0 .and. checked_calls == 1 .and. &
    refusal%floor_evaluations == 1 .and. &
    size(refusal%floor_attempts) == 1 .and. all(.not. refusal%floor_attempts%measured) .and. &
    all(refusal%floor_attempts%omega == checked_omega(1)) .and. all(refusal%floors == 0._wp))

  probe = 7
  probe_settings%spherical_trials = settings%spherical_trials
  probe_settings%gram_cutoff = 1._wp
  call survey_qnm_band(probe, prepare_probe, evaluate_probe, survey_node_counts, .false., probe_settings, probe_window, refusal)
  call assert_true('Gram cutoff admits the second trial at equality', refusal%status == NEUTRAL_OK .and. &
    all(refusal%selected_set == [5, 0]) .and. refusal%gram_condition == 1._wp .and. refusal%floor_evaluations == 0)

  probe = 8
  checked_calls = 0
  checked_omega = 0._wp
  probe_settings%certification_calls = 2
  probe_settings%tolerance_min = 1.e-18_wp
  call survey_qnm_band(probe, prepare_probe, evaluate_probe, survey_node_counts, .false., probe_settings, probe_window, refusal)
  call assert_true('certification checks a distinct frequency inside the sampling cache tolerance', &
    refusal%status == NEUTRAL_OK .and. size(refusal%roots) == 1 .and. checked_calls == 2 .and. &
    checked_omega(1) /= checked_omega(2) .and. all(refusal%roots == checked_omega(2)) .and. &
    abs(checked_omega(2)-checked_omega(1)) <= probe_settings%cache_ulps*epsilon(1._wp)*abs(checked_omega(2)) .and. &
    refusal%floor_evaluations == 0)
  call test_summary('qnm_band_survey')

contains

  subroutine prepare_probe(state, orders, gram, condition, status, trial_slot, trial_count)
    class(*), intent(inout), target :: state
    integer, intent(in) :: orders(2)
    real(wp), allocatable, intent(out) :: gram(:,:)
    real(wp), intent(out) :: condition
    integer, intent(out) :: status
    integer, intent(in), optional :: trial_slot, trial_count

    status = NEUTRAL_BAD_INPUT
    if (any(orders < 0)) return
    allocate(gram(1,1))
    gram = 1._wp
    condition = 1._wp
    if (probe == 7 .and. orders(1) == 8) condition = 2._wp
    status = NEUTRAL_OK
  end subroutine prepare_probe

  subroutine evaluate_probe(state, omega, value, pencil, status, skip_rcond, trial_slot, factorizations)
    class(*), intent(inout) :: state
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    complex(wp), allocatable, intent(out) :: pencil(:,:)
    integer, intent(out) :: status
    logical, intent(in), optional :: skip_rcond
    integer, intent(in), optional :: trial_slot
    integer, intent(out), optional :: factorizations
    type(block_row) :: rows(1)
    complex(wp) :: rhs(2,1), target
    real(wp) :: delta, residual, rcond
    integer :: n_factorizations
    logical :: singular

    if (probe == 6 .and. present(trial_slot)) then
      status = NEUTRAL_LINEAR_FAILURE
      if (present(factorizations)) factorizations = 0
      return
    end if
    singular = probe == 2 .and. omega == (1.5_wp, 0._wp)
    delta = 8._wp*epsilon(1._wp)
    if (singular) delta = 0._wp
    if (probe >= 3) delta = 1._wp
    rows(1)%diagonal = reshape([cmplx(1._wp, 0._wp, wp), cmplx(1._wp, 0._wp, wp), &
      cmplx(1._wp, 0._wp, wp), cmplx(1._wp+delta, 0._wp, wp)], [2,2])
    rhs = 0._wp
    call solve_block_system(rows, [1,3], [1._wp,1._wp], rhs, residual, status, n_factorizations, rcond, skip_rcond=skip_rcond)
    if (present(factorizations)) factorizations = n_factorizations
    if (singular) then
      singular_status = status; singular_rcond = rcond; singular_factors = n_factorizations
    end if
    if (present(skip_rcond)) then
      if (.not. skip_rcond) then
        certificate_status = status; certificate_rcond = rcond
      end if
    end if
    if (status /= NEUTRAL_OK) return
    value = omega-1.5_wp
    if (probe == 4) value = value*(1._wp+value**4)
    if (probe == 5 .or. probe == 6) then
      target = (1.5_wp, 0._wp)
      if (abs(aimag(omega)) > 0.5_wp) target = cmplx(0._wp, sign(1.5_wp, aimag(omega)), wp)
      value = omega-target
      if (present(trial_slot) .and. abs(value) < 1.e-12_wp) value = value+6.e-10_wp
    end if
    if (probe >= 5 .and. probe /= 7) then
      if (present(skip_rcond)) then
        if (.not. skip_rcond) then
          checked_calls = checked_calls+1
          if (checked_calls <= size(checked_omega)) checked_omega(checked_calls) = omega
          if (probe == 8) then
            value = merge(4._wp*epsilon(1._wp), 0._wp, checked_calls == 1)
          else
            value = value+6.e-10_wp
          end if
        end if
      end if
    end if
    allocate(pencil(1,1))
    pencil(1,1) = value
  end subroutine evaluate_probe
end program test_qnm_band_survey
