program test_qnm_band_survey
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, h_center, e_center, p_center, C, KSCALE, neutral_equilibrium_tol, initialize_theory, &
    surrogate, SURROGATE_RATIONAL, SURROGATE_LOEWNER
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE, NEUTRAL_BRANCH_LOST, NEUTRAL_LINEAR_FAILURE
  use perturbation_grid_mod, only: block_row, solve_block_system
  use qnm_mode_mod, only: survey_qnm_band, qnm_survey_settings, qnm_survey_result, barycentric_spectrum
  use lapack_interfaces_mod, only: zggev
  use displacement_qnm_mod, only: displacement_qnm_survey_state, prepare_survey_trial, evaluate_survey_trial, &
    evaluate_displacement_survey_split, survey_node_counts, displacement_qnm_setup, prepare_displacement_qnm, &
    evaluate_displacement_qnm, &
    displacement_qnm_result, solve_displacement_qnm, survey_displacement_background
  use test_utils, only: assert_true, max_or_nan, test_summary
  implicit none

  ! Independent 1D shooting, records/qnm/m0_radial_qnm.md:110–112.
  real(wp), parameter :: shooting_hz(3) = [1442.45_wp, 3953.87_wp, 5914.63_wp], time_unit = 1.2241e-4_wp
  ! Pointwise (8,0) roots at the CI settings, records/qnm/qnm_test_mdiv41.md.
  complex(wp), parameter :: scratch_omega(3) = [(1.1097250201327831_wp, -2.9880381198938997e-5_wp), &
    (3.0414592545117527_wp, -4.6632516669965306e-6_wp), (4.5496623479156559_wp, -3.6189067485226529e-6_wp)]
  character(len=2), parameter :: modes(3) = ['F ', 'H1', 'H2']
  integer, parameter :: parameter_unit = 21
  integer, parameter :: expected_degrees(2) = [6, 12]
  real(wp), parameter :: probe_window(2) = [1._wp, 2._wp]
  ! Zeros and common pole of the 2x2 rational probe diag((omega-z_k)/(omega-p)).
  complex(wp), parameter :: probe_zeros(2) = [(1.2_wp, -1.e-4_wp), (1.7_wp, -1.e-5_wp)], probe_pole = (1.5_wp, 0.2_wp)
  complex(wp), parameter :: bary_nodes(3) = [(-0.8_wp, 0._wp), (0.1_wp, 0._wp), (0.9_wp, 0._wp)]
  real(wp) :: background_energy = 0.89164e15_wp, band(2) = [0.3_wp, 5._wp]
  real(wp) :: shooting_bar = 2.e-3_wp, scratch_bar = 1.e-9_wp, forced_tolerance = 1.e-30_wp
  integer :: n_mu = 6
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  type(displacement_qnm_survey_state) :: state
  type(qnm_survey_settings) :: settings, refusal_settings, probe_settings, rational_settings
  type(qnm_survey_result) :: result, refusal
  real(wp) :: expected(3), shooting_gap, scratch_gap, window_width, forced_band(2), nan
  real(wp) :: certificate_rcond, singular_rcond, probe_gap, spectrum_gap, arrow_rwork(64)
  complex(wp) :: checked_omega(3), pole_t, bary_weights(3), bary_values(2,2,3), arrow_a(8,8), arrow_b(8,8)
  complex(wp) :: alpha(8), beta(8), arrow_work(64), unused(1,1)
  complex(wp), allocatable :: spectrum(:), spectrum_in(:), arrow_in(:)
  integer :: probe, certificate_status, singular_status, singular_factors, spectrum_status, arrow_info
  integer :: ios, j, k, window, checked_calls
  logical :: degree_paths(2), polish_roots = .false., production_survey = .false., use_split = .false.
  namelist /qnm_band_survey/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, &
    n_mu, band, shooting_bar, scratch_bar, forced_tolerance, polish_roots, production_survey, surrogate, use_split

  surrogate = 0
  call get_command_argument(1, parameter_file)
  open(unit=parameter_unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) stop 1
  read(parameter_unit, nml=qnm_band_survey, iostat=ios)
  close(parameter_unit)
  if (ios /= 0) stop 2
  if (production_survey) then
    if (surrogate /= SURROGATE_RATIONAL .and. surrogate /= SURROGATE_LOEWNER) &
      error stop 'test_qnm_band_survey: select the survey surrogate in the namelist'
  else
    if (.not. use_split) error stop 'test_qnm_band_survey: enable the split probes in the namelist'
  end if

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
  if (production_survey) then
    call check_displacement_background()
    call test_summary('qnm_band_survey')
    stop
  end if
  state%n_s = SDIV; state%n_mu = n_mu

  write(*,'(A,1X,A,2I5,3ES17.8)') 'SURVEY_INPUT', trim(equation_of_state), SDIV, n_mu, background_energy, band
  call survey_qnm_band(state, prepare_survey_trial, evaluate_survey_trial, survey_node_counts, &
    .false., settings, band, result)
  write(*,'(A,5I6,ES17.8)') 'SURVEY_STATUS status, trial, floor calls, survey calls, Gram ', &
    result%status, result%selected_set, result%floor_evaluations, result%survey_evaluations, result%gram_condition
  write(*,'(A,4ES18.9)') 'SURVEY_FLOORS ', result%floors
  write(*,'(A,4I6)') 'SURVEY_RATIONAL samples, passes, support, fallback windows ', result%rational_samples, &
    result%rational_passes, result%rational_degree, size(result%fallback_windows)
  call assert_true('spherical band completed', result%status == NEUTRAL_OK)
  call assert_true('spherical band has no incomplete window', size(result%incomplete_windows,2) == 0)
  call assert_true('spherical band has three roots', size(result%roots) == size(expected))
  call assert_true('first admissible trial needs no floor in this band', all(result%selected_set == [8, 0]) .and. &
    result%floor_evaluations == 0 .and. size(result%floor_attempts) == 0 .and. &
    all(result%floors == 0._wp) .and. all(result%ray_floors == 0._wp))
  if (result%status == NEUTRAL_OK) call check_affine_projection()
  expected = 2._wp*acos(-1._wp)*time_unit*shooting_hz
  if (size(result%roots) == size(expected)) then
    do j = 1, size(expected)
      shooting_gap = abs(real(result%roots(j),wp)-expected(j))/expected(j)
      scratch_gap = abs(result%roots(j)-scratch_omega(j))/abs(scratch_omega(j))
      write(*,'(A,1X,A,2ES23.14,4ES13.5,2I5)') 'SURVEY_ROOT', trim(modes(j)), result%roots(j), shooting_gap, &
        scratch_gap, result%estimates(j), result%tolerances(j), result%node_counts(:,j)
      call assert_true(trim(modes(j))//' frequency against independent shooting', shooting_gap <= shooting_bar)
      call assert_true(trim(modes(j))//' complex root against pointwise (8,0)', scratch_gap <= scratch_bar)
      call assert_true(trim(modes(j))//' pole and equator node counts', all(result%node_counts(:,j) == j-1))
    end do
  end if
  if (polish_roots .and. result%status == NEUTRAL_OK) call polish_pointwise_roots()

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
  if (size(result%roots) == size(expected)) call check_displacement_split(forced_band, result%roots(1), &
    result%node_counts(:,1))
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


  ! Put a scalar root on a sample node. A successful unchecked pencil must still be checked at certification.
  ! The probes pin call counts of the window rule.
  probe_settings%rational_search = .false.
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

  ! Rational stage on the 2x2 probe over one window of [1, 2]: level 2 (7 samples) fits it exactly; level 0 (3
  ! samples) cannot fit both halves, so the window falls back to the window rule.
  probe = 9
  rational_settings%windows = 1
  do j = 1, 2
    if (j == 2) rational_settings%rational_max_level = 0
    call survey_qnm_band(probe, prepare_probe, evaluate_probe, survey_node_counts, .false., rational_settings, &
      probe_window, refusal)
    probe_gap = huge(1._wp)
    if (size(refusal%roots) == 2) probe_gap = max_or_nan([minval(abs(refusal%roots-probe_zeros(1))), &
      minval(abs(refusal%roots-probe_zeros(2)))])
    write(*,'(A,I2,5I4,ES11.3)') 'SURVEY_RATIONAL_PROBE level, status, roots, samples, passes, fallbacks, gap ', &
      rational_settings%rational_max_level, refusal%status, size(refusal%roots), refusal%rational_samples, &
      refusal%rational_passes, size(refusal%fallback_windows), probe_gap
    if (j == 1) call assert_true('rational stage returns both probe zeros within 1e-12, no fallback, <= 49 samples', &
      refusal%status == NEUTRAL_OK .and. size(refusal%roots) == 2 .and. size(refusal%fallback_windows) == 0 .and. &
      refusal%rational_samples <= 49 .and. probe_gap <= 1.e-12_wp)
    if (j == 2) call assert_true('rational level 0 falls back and the window rule returns both probe zeros', &
      refusal%status == NEUTRAL_OK .and. size(refusal%roots) == 2 .and. size(refusal%fallback_windows) == 1 .and. &
      count(refusal%fallback_windows == 1) == 1 .and. probe_gap <= 1.e-9_wp)
  end do

  ! The probe's exact barycentric form in t = 2 omega - 3 on three nodes (weights (t_j-t_p)/l'(t_j)): its
  ! shift-invert zeros against the arrowhead pencil [0, w_j Y_j; I, t_j I] - t diag(0, I) (zggev).
  pole_t = 2._wp*probe_pole-3._wp
  do j = 1, 3
    bary_weights(j) = (bary_nodes(j)-pole_t)/product(bary_nodes(j)-bary_nodes, mask=[(k /= j, k = 1, 3)])
    bary_values(:,:,j) = 0._wp
    do k = 1, 2
      bary_values(k,k,j) = (0.5_wp*(bary_nodes(j)+3._wp)-probe_zeros(k))/(0.5_wp*(bary_nodes(j)+3._wp)-probe_pole)
    end do
  end do
  call barycentric_spectrum(bary_values, bary_nodes, bary_weights, (0.11_wp, 0.23_wp), spectrum, spectrum_status)
  arrow_a = 0._wp; arrow_b = 0._wp
  do j = 1, 3
    arrow_a(1:2,2*j+1:2*j+2) = bary_weights(j)*bary_values(:,:,j)
    do k = 1, 2
      arrow_a(2*j+k,k) = 1._wp
      arrow_a(2*j+k,2*j+k) = bary_nodes(j)
      arrow_b(2*j+k,2*j+k) = 1._wp
    end do
  end do
  call zggev('N', 'N', 8, arrow_a, 8, arrow_b, 8, alpha, beta, unused, 1, unused, 1, arrow_work, size(arrow_work), &
    arrow_rwork, arrow_info)
  allocate(spectrum_in(0), arrow_in(0))
  do j = 1, size(spectrum)
    if (abs(spectrum(j)-1._wp)+abs(spectrum(j)+1._wp) <= 1.1_wp+1._wp/1.1_wp) spectrum_in = [spectrum_in, spectrum(j)]
  end do
  do j = 1, size(beta)
    if (abs(beta(j)) <= tiny(1._wp)) cycle
    if (abs(alpha(j)/beta(j)-1._wp)+abs(alpha(j)/beta(j)+1._wp) <= 1.1_wp+1._wp/1.1_wp) arrow_in = [arrow_in, alpha(j)/beta(j)]
  end do
  spectrum_gap = huge(1._wp)
  if (size(spectrum_in) == 2 .and. size(arrow_in) == 2) then
    spectrum_gap = 0._wp
    do j = 1, 2
      spectrum_gap = max_or_nan([spectrum_gap, minval(abs(arrow_in-spectrum_in(j))), minval(abs(spectrum_in-arrow_in(j)))])
    end do
  end if
  write(*,'(A,2I3,ES11.3)') 'SURVEY_SPECTRUM in-ellipse zeros, arrowhead, gap ', size(spectrum_in), size(arrow_in), &
    spectrum_gap
  call assert_true('barycentric spectrum equals the arrowhead pencil zeros to 1e-10', spectrum_status == 0 .and. &
    arrow_info == 0 .and. spectrum_gap <= 1.e-10_wp)
  call check_confluent_spectrum()
  call test_summary('qnm_band_survey')

contains

  subroutine check_confluent_spectrum()
    complex(wp), parameter :: nodes(2) = [(-1._wp, 0._wp), (1._wp, 0._wp)]
    complex(wp), parameter :: expected_zeros(2) = [(0.17_wp, -0.012_wp), (0.17003_wp, -0.01199_wp)]
    complex(wp) :: values(2,2,2), jets(2,2,2,2), exact(2,2,0:2), weights(6), difference, node
    complex(wp), allocatable :: zeros(:), inside(:)
    real(wp) :: gap
    integer :: multiplicity, i, j, info

    exact = 0._wp
    exact(1,1,:) = [0.4_wp, 0.2_wp, 0.3_wp]
    exact(2,2,:) = [0.6_wp, 0.3_wp, 0.1_wp]
    do j = 1, 2
      node = nodes(j)
      values(:,:,j) = -exact(:,:,0)-node*(exact(:,:,1)+node*exact(:,:,2))
      jets(:,:,j,1) = -exact(:,:,1)-2._wp*node*exact(:,:,2)
      jets(:,:,j,2) = -2._wp*exact(:,:,2)
      do i = 1, 2
        values(i,i,j) = values(i,i,j)+node-expected_zeros(i)
        jets(i,i,j,1) = jets(i,i,j,1)+1._wp
      end do
    end do
    do multiplicity = 2, 3
      ! Partial fractions of 1/[(t+1)(t-1)]**multiplicity.
      do j = 1, 2
        difference = 2._wp*nodes(j)
        weights(2*multiplicity-2+j) = difference**(-multiplicity)
        weights(2*multiplicity-4+j) = -multiplicity*difference**(-multiplicity-1)
        if (multiplicity == 3) weights(j) = 6._wp*difference**(-5)
      end do
      call barycentric_spectrum(values, nodes, weights(:2*multiplicity), cmplx(0._wp,0._wp,wp), &
        zeros, info, jets(:,:,:,:multiplicity-1), exact)
      inside = pack(zeros, abs(zeros-1._wp)+abs(zeros+1._wp) <= 1.1_wp+1._wp/1.1_wp)
      gap = huge(1._wp)
      if (size(inside) == size(expected_zeros)) then
        gap = max_or_nan([(minval(abs(inside-expected_zeros(i)))/abs(expected_zeros(i)), i=1,2)])
      end if
      write(*,'(A,2I3,ES11.3)') 'SURVEY_CONFLUENT multiplicity, zeros, gap ', multiplicity, size(inside), gap
      call assert_true('confluent spectrum resolves both members of a close pair to 1e-10', info == 0 .and. gap <= 1.e-10_wp)
    end do
  end subroutine check_confluent_spectrum

  subroutine check_displacement_background()
    complex(wp), allocatable :: roots(:)
    integer, allocatable :: nodes(:,:)
    integer :: grid(2), status, trials(2), counts(2), i
    character(len=80) :: unavailable

    call survey_displacement_background(band(2), grid, status, trials, counts, unavailable, roots, nodes)
    call assert_true('displacement survey completed on its production grid', &
      status == NEUTRAL_OK .and. all(grid == [SDIV, 8]) .and. all(trials == [8, 0]))
    call assert_true('displacement survey found three roots and completed every window', all(counts == [3, 0]))
    if (counts(1) /= size(shooting_hz)) return
    expected = 2._wp*acos(-1._wp)*time_unit*shooting_hz
    do i = 1, size(roots)
      call assert_true(trim(modes(i))//' production frequency against independent shooting', &
        abs(real(roots(i),wp)-expected(i)) <= shooting_bar*expected(i))
      call assert_true(trim(modes(i))//' production pole and equator node counts', all(nodes(:,i) == i-1))
    end do
  end subroutine check_displacement_background

  subroutine check_displacement_split(limits, native_root, native_nodes)
    real(wp), intent(in) :: limits(2)
    complex(wp), intent(in) :: native_root
    integer, intent(in) :: native_nodes(2)
    type(qnm_survey_settings) :: split_settings
    type(qnm_survey_result) :: split_result
    integer :: run
    logical :: window_samples

    split_settings%windows = 1
    do run = 1, 3
      select case (run)
      case (2)
        split_settings%hermite_samples = 3
        split_settings%rational_held_out = forced_tolerance
      case (3)
        ! Admit the refined training fit measured on the preceding call, within the default bar.
        split_settings%rational_held_out = min(settings%rational_held_out, 8._wp*split_result%hermite_training_gap)
      end select
      call survey_qnm_band(state, prepare_survey_trial, evaluate_survey_trial, survey_node_counts, .false., &
        split_settings, limits, split_result, split=evaluate_displacement_survey_split, quadratic_exact=.true., &
        use_split=use_split)
      write(*,'(A,4(1X,I0),2(1X,ES14.6))') 'SURVEY_DISPLACEMENT_SPLIT', run, split_result%status, &
        split_result%rational_samples, size(split_result%fallback_windows), split_result%rational_gap, &
        split_result%loewner_condition
      write(*,'(A,2(1X,I0),1X,L1,2(1X,ES24.15))') 'SURVEY_DISPLACEMENT_TRAINING', split_result%hermite_samples, &
        split_result%survey_factorizations+split_result%floor_factorizations, split_result%hermite_refused, &
        split_result%hermite_training_gap, split_settings%rational_held_out
      call assert_true('displacement split completed with one certified root', &
        split_result%status == NEUTRAL_OK .and. size(split_result%roots) == 1)
      if (size(split_result%roots) == 1) then
        write(*,'(A,1X,I0,2(1X,ES24.15),2(1X,I0))') 'SURVEY_DISPLACEMENT_SPLIT_ROOT', run, &
          split_result%roots(1), split_result%node_counts(:,1)
        call assert_true('displacement split retains the native root and node counts', &
          abs(split_result%roots(1)-native_root) <= 1.e-8_wp*abs(native_root) .and. &
          all(split_result%node_counts(:,1) == native_nodes) .and. &
          split_result%estimates(1) <= split_result%tolerances(1))
      end if
      select case (run)
      case (1)
        call assert_true('displacement model supplies its root without fallback', &
          split_result%hermite_samples >= split_settings%hermite_samples .and. .not. split_result%hermite_refused .and. &
          size(split_result%fallback_windows) == 0 .and. size(split_result%incomplete_windows,2) == 0)
      case (2)
        call assert_true('two displacement fit refusals send the band to the native solver', &
          split_result%hermite_samples == 5 .and. split_result%hermite_refused .and. &
          split_result%hermite_training_gap > split_settings%rational_held_out .and. split_result%rational_samples > 5)
      case (3)
        window_samples = .true.
        if (allocated(split_result%rational_levels)) window_samples = any(split_result%rational_levels /= 0)
        call assert_true('displacement fit accepted after adding the two nested nodes', &
          split_result%hermite_samples == 5 .and. .not. split_result%hermite_refused .and. .not. window_samples .and. &
          split_result%hermite_training_gap <= split_settings%rational_held_out .and. &
          size(split_result%fallback_windows) == 0 .and. size(split_result%incomplete_windows,2) == 0)
      end select
    end do
  end subroutine check_displacement_split

  subroutine polish_pointwise_roots()
    type(displacement_qnm_setup) :: pointwise
    type(displacement_qnm_result) :: root
    complex(wp) :: starts(3)
    integer :: k

    write(*, nml=qnm_band_survey)
    call prepare_displacement_qnm(SDIV, n_mu, result%selected_set(1), result%selected_set(2), pointwise, &
      coefficient_form=.false.)
    do k = 1, size(result%roots)
      starts = result%roots(k)*[1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp]
      call solve_displacement_qnm(pointwise, starts, root, tolerance=1.e-12_wp)
      write(*,'(A,I4,4ES25.16,2I5)') 'SURVEY_POINTWISE ', k, root%omega, &
        abs(root%omega-result%roots(k)), root%reduced_residual, root%status, root%ray_nodes
      call assert_true('pointwise survey root converged', root%status == NEUTRAL_OK .and. &
        root%reduced_residual <= 1.e-8_wp .and. root%ray_nodes == k-1)
    end do
  end subroutine polish_pointwise_roots

  subroutine check_affine_projection()
    type(displacement_qnm_setup) :: pointwise
    complex(wp), allocatable :: affine_pencil(:,:), pointwise_pencil(:,:)
    complex(wp), parameter :: omega = (3.6456_wp, 1.e-4_wp)
    complex(wp) :: value
    integer :: affine_status, pointwise_status
    real(wp) :: gap

    call prepare_displacement_qnm(SDIV, n_mu, result%selected_set(1), result%selected_set(2), pointwise, &
      coefficient_form=.true.)
    call evaluate_displacement_qnm(pointwise, omega, value, pointwise_status, pencil=pointwise_pencil)
    call evaluate_survey_trial(state, omega, value, affine_pencil, affine_status)
    gap = huge(1._wp)
    if (affine_status == NEUTRAL_OK .and. pointwise_status == NEUTRAL_OK) then
      gap = sqrt(sum(abs(affine_pencil-pointwise_pencil)**2)/sum(abs(pointwise_pencil)**2))
    end if
    call assert_true('affine and pointwise survey pencils agree', gap <= 1.e-12_wp)
  end subroutine check_affine_projection

  subroutine prepare_probe(state, orders, gram, condition, status, trial_slot, trial_count)
    class(*), intent(inout), target :: state
    integer, intent(in) :: orders(2)
    real(wp), allocatable, intent(out) :: gram(:,:)
    real(wp), intent(out) :: condition
    integer, intent(out) :: status
    integer, intent(in), optional :: trial_slot, trial_count

    status = NEUTRAL_BAD_INPUT
    if (any(orders < 0)) return
    allocate(gram(merge(2, 1, probe == 9),merge(2, 1, probe == 9)))
    gram = 0._wp
    gram(1,1) = 1._wp
    gram(size(gram,1),size(gram,1)) = 1._wp
    condition = 1._wp
    if (probe == 7 .and. orders(1) == 8) condition = 2._wp
    status = NEUTRAL_OK
  end subroutine prepare_probe

  subroutine evaluate_probe(state, omega, value, pencil, status, skip_rcond, trial_slot, factorizations, margin, rcond)
    class(*), intent(inout) :: state
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    complex(wp), allocatable, intent(out) :: pencil(:,:)
    integer, intent(out) :: status
    logical, intent(in), optional :: skip_rcond
    integer, intent(in), optional :: trial_slot
    integer, intent(out), optional :: factorizations
    real(wp), intent(out), optional :: margin, rcond
    type(block_row) :: rows(1)
    complex(wp) :: rhs(2,1), target
    real(wp) :: delta, residual, checked_rcond
    integer :: n_factorizations
    logical :: singular

    if (present(margin)) margin = huge(1._wp)
    if (present(rcond)) rcond = -1._wp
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
    call solve_block_system(rows, [1,3], [1._wp,1._wp], rhs, residual, status, n_factorizations, checked_rcond, &
      skip_rcond=skip_rcond)
    if (present(rcond)) rcond = checked_rcond
    if (present(factorizations)) factorizations = n_factorizations
    if (singular) then
      singular_status = status; singular_rcond = checked_rcond; singular_factors = n_factorizations
    end if
    if (present(skip_rcond)) then
      if (.not. skip_rcond) then
        certificate_status = status; certificate_rcond = checked_rcond
      end if
    end if
    if (status /= NEUTRAL_OK) return
    if (probe == 9) then
      allocate(pencil(2,2))
      pencil = 0._wp
      pencil(1,1) = (omega-probe_zeros(1))/(omega-probe_pole)
      pencil(2,2) = (omega-probe_zeros(2))/(omega-probe_pole)
      value = merge(pencil(1,1), pencil(2,2), abs(pencil(1,1)) <= abs(pencil(2,2)))
      return
    end if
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
