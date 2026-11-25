program test_qnm_sampled_roots
  ! Sampled matrix model of the projected pencil (sampled_qnm_roots, records/qnm/qnm_block_assembly_smodel.md): known
  ! answers of a polynomial pencil (rules 1-3), then on the nonrotating N=1 K=100 model at e_c = 2.0e15 (CI grid) the
  ! seeded model against Muller from the same start (IL l = 2 f-mode, displacement radial F), the IL band without a
  ! seed against its Muller roots, the incoming-phase variant and the refusals.
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, h_center, e_center, p_center, C, KSCALE, neutral_equilibrium_tol, &
    initialize_theory
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_DEGENERATE
  use qnm_mode_mod, only: smallest_qnm_eigenvalue, sampled_qnm_roots, sampled_qnm_report, &
    survey_qnm_band, qnm_survey_settings, qnm_survey_result, taylor_accepted, taylor_pole_limit
  use potential_qnm_mod, only: potential_qnm_setup, potential_qnm_result, prepare_potential_qnm, &
    evaluate_potential_qnm, solve_potential_qnm
  use displacement_qnm_mod, only: displacement_qnm_setup, displacement_qnm_result, prepare_displacement_qnm, &
    solve_displacement_qnm
  use test_utils, only: assert_true, test_summary
  implicit none
  type known_survey_state
    integer :: samples = 0
    logical :: refuse = .false.
    real(wp) :: sample_shift = 0._wp, pole_distance = huge(1._wp)
  end type known_survey_state
  integer, parameter :: clock_kind = selected_int_kind(18)
  real(wp), parameter :: start_offsets(3) = [1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp]
  integer :: n_mu = 6, j_max = 8
  real(wp) :: background_energy = 2.0e15_wp, band(2) = [1.2_wp, 5.2_wp], root_bar = 1.e-9_wp
  real(wp) :: variant_bar = 1.e-6_wp, pole_radius = 0.5_wp, known_bar = 1.e-12_wp
  complex(wp) :: il_seed = (1.695053_wp, 0._wp), radial_seed = (0.6477178_wp, 0._wp)
  real(wp) :: band_seeds(3) = [2.49_wp, 3.57_wp, 4.86_wp]
  ! Require the band model to recover the well-resolved roots, starting with the seeded f-mode.
  logical :: band_resolved(4) = .true., band_muller_ok(4)
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  type(potential_qnm_setup) :: il
  type(displacement_qnm_setup) :: radial
  type(potential_qnm_result) :: il_result
  type(displacement_qnm_result) :: radial_result
  type(sampled_qnm_report) :: report
  type(qnm_survey_settings) :: fallback_settings
  type(qnm_survey_result) :: fallback_survey, taylor_survey
  type(known_survey_state) :: known_state
  complex(wp), allocatable :: roots(:)
  real(wp), allocatable :: estimates(:)
  real(wp) :: identity(2,2) = reshape([1._wp, 0._wp, 0._wp, 1._wp], [2, 2]), nan
  complex(wp) :: muller_root, il_muller, band_roots(4)
  integer :: unit, ios, status, k, muller_evaluations
  integer(clock_kind) :: muller_started, muller_finished, clock_rate
  logical :: use_split = .false.
  namelist /qnm_sampled_roots/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, n_mu, &
    j_max, il_seed, radial_seed, band, band_seeds, band_resolved, root_bar, variant_bar, pole_radius, known_bar, use_split

  nan = ieee_value(1._wp, ieee_quiet_nan)
  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_qnm_sampled_roots: missing parameter file'
  read(unit, nml=qnm_sampled_roots, iostat=ios); close(unit)
  if (ios /= 0) error stop 'test_qnm_sampled_roots: invalid parameters'
  if (.not. use_split) error stop 'test_qnm_sampled_roots: enable the split probes in the namelist'

  ! Known answers: S = diag(omega^2 + 0.04, omega - 1.5), G = I (roots 1.5, +-0.2 i, the latter lambda = -+0.2).
  call sampled_qnm_roots(known_pencil, identity, roots, estimates, status, seed=(1.49_wp, 0._wp), report=report)
  call known('seeded', [(1.5_wp, 0._wp)])
  call sampled_qnm_roots(known_pencil, identity, roots, estimates, status, window=[1.2_wp, 2._wp], report=report)
  call known('window', [(1.5_wp, 0._wp)])
  call sampled_qnm_roots(known_pencil, identity, roots, estimates, status, radius=0.5_wp, report=report)
  call known('circle', [(0._wp, 0.2_wp), (0._wp, -0.2_wp)])
  fallback_settings%windows = 1
  call survey_qnm_band(known_state, prepare_known_trial, evaluate_known_trial, known_nodes, .false., &
    fallback_settings, [1.2_wp, 2._wp], fallback_survey, split=known_split, use_split=use_split)
  call assert_true('Hermite split with zero exact part', known_state%samples == fallback_settings%hermite_samples .and. &
    size(fallback_survey%fallback_windows) == 0 .and. fallback_survey%status == NEUTRAL_OK .and. &
    size(fallback_survey%roots) == 1 .and. any(abs(fallback_survey%roots-1.5_wp) <= known_bar))
  known_state = known_survey_state(refuse=.true.)
  call survey_qnm_band(known_state, prepare_known_trial, evaluate_known_trial, known_nodes, .false., &
    fallback_settings, [1.2_wp, 2._wp], fallback_survey, split=known_split, use_split=use_split)
  call assert_true('refused split uses the native band solver', known_state%samples == 1 .and. &
    fallback_survey%hermite_refused .and. fallback_survey%status == NEUTRAL_OK .and. &
    size(fallback_survey%incomplete_windows,2) == 0 .and. size(fallback_survey%roots) == 1 .and. &
    any(abs(fallback_survey%roots-1.5_wp) <= known_bar))

  known_state = known_survey_state(sample_shift=1.e-7_wp)
  call survey_qnm_band(known_state, prepare_known_trial, evaluate_known_trial, known_nodes, .false., &
    fallback_settings, [1.2_wp, 2._wp], taylor_survey, split=known_split, exact_certification=.true.)
  known_state = known_survey_state(sample_shift=1.e-7_wp, pole_distance=1.e-6_wp)
  call survey_qnm_band(known_state, prepare_known_trial, evaluate_known_trial, known_nodes, .false., &
    fallback_settings, [1.2_wp, 2._wp], fallback_survey, split=known_split, exact_certification=.true.)
  call assert_true('Taylor certificate and pole send-back both reached', &
    any(taylor_survey%taylor_attempts%outcome == taylor_accepted) .and. &
    any(fallback_survey%taylor_attempts%outcome == taylor_pole_limit))
  call assert_true('Taylor and two-call certificates found the known root', &
    size(taylor_survey%roots) == 1 .and. size(fallback_survey%roots) == 1 .and. &
    any(abs(fallback_survey%roots-1.5_wp) <= known_bar))
  if (size(taylor_survey%roots) == 1 .and. size(fallback_survey%roots) == 1) then
    call assert_true('Taylor and two-call certificate frequency and damping agree', &
      abs(real(taylor_survey%roots(1)-fallback_survey%roots(1),wp)) <= known_bar*abs(fallback_survey%roots(1)) .and. &
      abs(aimag(taylor_survey%roots(1)-fallback_survey%roots(1))) <= 1.e-13_wp .and. &
      abs(taylor_survey%roots(1)-taylor_survey%certificates(1)%omega) <= 1.e-6_wp*abs(taylor_survey%roots(1)))
  end if

  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = equation_of_state
  call initialize_theory()
  timing = .false.
  shooting = SHOOT_2D; FIX2 = 'neutral'
  call loadEos
  e_center = background_energy*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  call make_grid
  call GridTrig
  r_ratio = 1._wp
  call sphere
  call rotation_solver
  call prepare_potential_qnm(2, SDIV, n_mu, j_max, 1, il)
  call prepare_displacement_qnm(SDIV, n_mu, j_max, 0, radial)
  call assert_true('setups accepted', il%status == NEUTRAL_OK .and. radial%status == NEUTRAL_OK)

  ! B1: the seeded model against Muller from the same start (the CI harness seeds).
  call solve_potential_qnm(il, il_seed*start_offsets, il_result, newton=.false.)
  muller_root = il_result%omega; muller_evaluations = il_result%iterations+3; il_muller = muller_root
  band_muller_ok(1) = il_result%status == NEUTRAL_OK
  call solve_potential_qnm(il, il_seed*start_offsets, il_result, sampled=.true.)
  call compare('IL l = 2 f-mode', muller_root, [il_result%omega], il_result%status, il_result%iterations, il_result%last_step)
  call solve_displacement_qnm(radial, radial_seed*[1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp], radial_result)
  muller_root = radial_result%omega; muller_evaluations = radial_result%iterations+3
  call solve_displacement_qnm(radial, radial_seed*[1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp], radial_result, sampled=.true.)
  call compare('displacement radial F', muller_root, [radial_result%omega], radial_result%status, &
    radial_result%iterations, radial_result%last_step)

  ! B2: the unseeded IL band model against direct Muller solves from independent seeds.
  band_roots(1) = il_muller
  call system_clock(muller_started, clock_rate)
  do k = 2, size(band_roots)
    call solve_potential_qnm(il, cmplx(band_seeds(k-1)*start_offsets, 0._wp, wp), il_result, newton=.false.)
    band_roots(k) = il_result%omega
    band_muller_ok(k) = il_result%status == NEUTRAL_OK
    write(*,'(A,F7.3,A,2ES22.13,A,I3)') 'SAMPLED_BAND Muller seed ', band_seeds(k-1), &
      '  root ', band_roots(k), '  status ', il_result%status
  end do
  call system_clock(muller_finished)
  write(*,'(A,F8.3)') 'SAMPLED_BAND additional Muller wall s ', real(muller_finished-muller_started, wp)/real(clock_rate, wp)
  call sampled_qnm_roots(il_pencil, il%gram, roots, estimates, status, window=band, report=report)
  write(*,'(A,2F6.2,A,I3,A,I3,A,I3,A,ES10.2,A,I2)') 'SAMPLED_BAND window ', band, '  samples ', report%samples, &
    '  evaluations ', report%evaluations, '  degree ', report%degree, '  held-out ', report%held_out, '  status ', status
  do k = 1, size(roots)
    write(*,'(A,2ES22.13,A,ES10.2,A,ES10.2)') 'SAMPLED_BAND root ', roots(k), '  estimate ', estimates(k), &
      '  nearest Muller root ', minval(abs(band_roots-roots(k)), mask=band_muller_ok)/abs(roots(k))
  end do
  if (allocated(report%coarse_roots)) then
    do k = 1, size(report%coarse_roots)
      write(*,'(A,2ES22.13,A,ES10.2)') 'SAMPLED_BAND half-degree model root ', report%coarse_roots(k), &
        '  nearest returned root ', minval(abs(roots-report%coarse_roots(k)))/abs(report%coarse_roots(k))
    end do
  end if
  call assert_true('band: accepted', status == NEUTRAL_OK .and. all(band_muller_ok))
  do k = 1, size(roots)
    call compare('band: every certified root is a Muller root', roots(k), pack(band_roots, band_muller_ok))
  end do
  do k = 1, size(band_roots)
    if (band_resolved(k)) call compare('band: resolved Muller root found', band_roots(k), roots)
  end do

  ! B5: a model of the incoming-phase operator must not reproduce the outgoing root.
  call solve_potential_qnm(il, il_seed*[1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp], il_result, incoming_phase=.true., &
    sampled=.true.)
  write(*,'(A,I2,A,2ES22.13,A,ES10.2)') 'SAMPLED_VARIANT incoming phase: status ', il_result%status, '  root ', &
    il_result%omega, '  shift from the outgoing root ', abs(il_result%omega-il_muller)/abs(il_muller)
  call assert_true('incoming phase misses the outgoing root', il_result%status /= NEUTRAL_OK .or. &
    abs(il_result%omega-il_muller) > variant_bar*abs(il_muller))

  ! B6: refusals.
  call sampled_qnm_roots(il_pencil, il%gram, roots, estimates, status, window=[-0.5_wp, 0.5_wp], report=report)
  call refused('window containing lambda = 0', 0)
  call sampled_qnm_roots(banded_pencil, identity, roots, estimates, status, window=[1.2_wp, 2._wp], report=report)
  call refused('window crossing a refused band', -1)
  call sampled_qnm_roots(il_pencil, il%gram, roots, estimates, status, seed=il_seed, degree=1, report=report)
  call refused('fewer samples than the model needs', 0)
  call sampled_qnm_roots(nan_pencil, identity, roots, estimates, status, window=[1.2_wp, 2._wp], report=report)
  call refused('non-finite samples', -1)
  call sampled_qnm_roots(il_pencil, il%gram, roots, estimates, status, radius=pole_radius, degree=2, report=report)
  write(*,'(A,ES10.2,A,ES10.2)') 'SAMPLED_REFUSAL disk around the IL pole at lambda = 0: Laurent ratio ', &
    report%laurent_ratio, '  bar ', report%laurent_bar
  call refused('disk containing a pole of S', -1)
  call assert_true('pole refusal is the Laurent test', status == NEUTRAL_DEGENERATE .and. &
    report%laurent_ratio > report%laurent_bar)
  call test_summary('qnm_sampled_roots')

contains

  subroutine prepare_known_trial(state, orders, gram, gram_condition, status, trial_slot, trial_count)
    class(*), intent(inout), target :: state
    integer, intent(in) :: orders(2)
    real(wp), allocatable, intent(out) :: gram(:,:)
    real(wp), intent(out) :: gram_condition
    integer, intent(out) :: status
    integer, intent(in), optional :: trial_slot, trial_count

    gram = identity; gram_condition = 1._wp; status = NEUTRAL_OK
  end subroutine prepare_known_trial

  subroutine evaluate_known_trial(state, omega, value, pencil, status, skip_rcond, trial_slot, factorizations, margin, rcond)
    class(*), intent(inout) :: state
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    complex(wp), allocatable, intent(out) :: pencil(:,:)
    integer, intent(out) :: status
    logical, intent(in), optional :: skip_rcond
    integer, intent(in), optional :: trial_slot
    integer, intent(out), optional :: factorizations
    real(wp), intent(out), optional :: margin, rcond

    if (present(factorizations)) factorizations = 0
    if (present(margin)) margin = huge(1._wp)
    if (present(rcond)) rcond = -1._wp
    call known_pencil(omega, value, pencil, status)
  end subroutine evaluate_known_trial

  subroutine known_nodes(state, vector, nodes)
    class(*), intent(in) :: state
    complex(wp), intent(in) :: vector(:)
    integer, intent(out) :: nodes(2)

    nodes = 0
  end subroutine known_nodes

  subroutine known_split(state, omega, status, factorizations, pencil, pencil_dlambda, pencil_dlambda2, &
      exact, exact_dlambda, exact_dlambda2, skip_rcond, pole_distance, margin, rcond)
    class(*), intent(inout) :: state
    complex(wp), intent(in) :: omega
    integer, intent(out) :: status, factorizations
    complex(wp), allocatable, intent(out), optional :: pencil(:,:), pencil_dlambda(:,:), pencil_dlambda2(:,:)
    complex(wp), allocatable, intent(out), optional :: exact(:,:), exact_dlambda(:,:), exact_dlambda2(:,:)
    logical, intent(in), optional :: skip_rcond
    real(wp), intent(out), optional :: pole_distance, margin, rcond
    complex(wp) :: value, sample_omega

    status = NEUTRAL_DEGENERATE; factorizations = 0
    if (present(margin)) margin = huge(1._wp)
    if (present(rcond)) rcond = -1._wp
    select type (state)
    type is(known_survey_state)
      if (present(pole_distance)) then
        pole_distance = state%pole_distance
        status = NEUTRAL_OK
      end if
      if (.not. present(pencil)) return
      sample_omega = omega
      if (present(skip_rcond)) then
        if (skip_rcond) then
          state%samples = state%samples+1
          sample_omega = omega+state%sample_shift
        end if
      end if
      if (state%refuse) return
      call known_pencil(sample_omega, value, pencil, status)
      if (present(pencil_dlambda)) pencil_dlambda = &
        reshape([(0._wp, -2._wp)*sample_omega, (0._wp, 0._wp), (0._wp, 0._wp), (0._wp, -1._wp)], [2, 2])
      if (present(pencil_dlambda2)) pencil_dlambda2 = &
        reshape([(-2._wp, 0._wp), (0._wp, 0._wp), (0._wp, 0._wp), (0._wp, 0._wp)], [2, 2])
    end select
  end subroutine known_split

  subroutine known_pencil(omega, value, pencil, status)
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    complex(wp), allocatable, intent(out) :: pencil(:,:)
    integer, intent(out) :: status
    complex(wp) :: vector(2)
    real(wp) :: isolation
    pencil = reshape([omega**2+0.04_wp, (0._wp, 0._wp), (0._wp, 0._wp), omega-1.5_wp], [2, 2])
    call smallest_qnm_eigenvalue(pencil, identity, value, vector, isolation, status)
  end subroutine known_pencil

  ! The known pencil, refused (as the admission rule does) on 1.6 <= Re omega <= 1.7.
  subroutine banded_pencil(omega, value, pencil, status)
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    complex(wp), allocatable, intent(out) :: pencil(:,:)
    integer, intent(out) :: status
    call known_pencil(omega, value, pencil, status)
    if (real(omega, wp) >= 1.6_wp .and. real(omega, wp) <= 1.7_wp) status = NEUTRAL_DEGENERATE
  end subroutine banded_pencil

  subroutine nan_pencil(omega, value, pencil, status)
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    complex(wp), allocatable, intent(out) :: pencil(:,:)
    integer, intent(out) :: status
    call known_pencil(omega, value, pencil, status)
    pencil(1,2) = cmplx(nan, 0._wp, wp)
  end subroutine nan_pencil

  subroutine il_pencil(omega, value, pencil, status)
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    complex(wp), allocatable, intent(out) :: pencil(:,:)
    integer, intent(out) :: status
    call evaluate_potential_qnm(il, omega, value, status, pencil=pencil)
  end subroutine il_pencil

  subroutine known(label, expected)
    character(len=*), intent(in) :: label
    complex(wp), intent(in) :: expected(:)
    integer :: i
    write(*,'(A,A,A,I2,A,I3,A,I3,A,ES10.2)') 'SAMPLED_KNOWN ', label, ': status ', status, '  roots ', size(roots), &
      '  evaluations ', report%evaluations, '  held-out ', report%held_out
    call assert_true('known answer, '//label//': all roots and no other', status == NEUTRAL_OK .and. &
      size(roots) == size(expected))
    do i = 1, size(expected)
      call assert_true('known answer, '//label//': root', any(abs(roots-expected(i)) <= known_bar))
    end do
  end subroutine known

  subroutine compare(label, reference_root, candidates, status, evaluations, estimate)
    character(len=*), intent(in) :: label
    complex(wp), intent(in) :: reference_root, candidates(:)
    integer, intent(in), optional :: status, evaluations
    real(wp), intent(in), optional :: estimate
    logical :: matches

    matches = any(abs(candidates-reference_root) <= root_bar*abs(reference_root))
    if (present(status) .and. present(evaluations) .and. present(estimate)) then
      write(*,'(A,A,A,2ES22.13,A,I3,A,2ES22.13,A,I3,A,ES10.2,A,ES10.2,A,I2)') 'SAMPLED_SEEDED ', label, &
        ': Muller ', reference_root, ' evaluations ', muller_evaluations, '  model ', candidates(1), ' evaluations ', &
        evaluations, '  estimate ', estimate, '  shift ', abs(candidates(1)-reference_root)/abs(reference_root), &
        '  status ', status
      call assert_true('seeded model: '//label//' certified', status == NEUTRAL_OK)
      call assert_true('seeded model: '//label//' equals the Muller root', matches)
    else
      call assert_true(label, matches)
    end if
  end subroutine compare

  ! Refused with a status and no root; evaluations bars the cost when it is not negative.
  subroutine refused(label, evaluations)
    character(len=*), intent(in) :: label
    integer, intent(in) :: evaluations
    write(*,'(A,A,A,I2,A,I3,A,I3)') 'SAMPLED_REFUSAL ', label, ': status ', status, '  roots ', size(roots), &
      '  evaluations ', report%evaluations
    call assert_true('refused: '//label, status /= NEUTRAL_OK .and. size(roots) == 0)
    if (evaluations >= 0) call assert_true('refused before sampling: '//label, report%evaluations == evaluations)
  end subroutine refused
end program test_qnm_sampled_roots
