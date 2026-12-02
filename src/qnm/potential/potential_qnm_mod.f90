module potential_qnm_mod
  ! Role: dynamical modes only; the zero-frequency stability boundary is located by the neutral solver (neutral_constraint_mod).
  ! IL92 potential solver (records/qnm/fullgr_qnm_lane3.md): ten helicity coefficients of h on the grid, V = delta p/H
  ! on trial functions; the metric is eliminated by one band solve and the weak form of R30 is projected on the trials.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use lapack_interfaces_mod, only: dgemm, zgemm
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE, NEUTRAL_BRANCH_LOST
  use toolkit_mod, only: radial_interp_stencil, prepare_radial_stencil, complex_radial_value, &
    interp_stencil, n_order, max_or_nan
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry, circular_velocity, trace_reversed_stress
  use perturbation_grid_mod, only: surface_fitted_quadrature, uniform_background_enthalpy, &
    solve_block_system, block_row, block_sample_factor, surface_product_quadrature, perturbation_radial_nodes, &
    surface_product_set, surface_product_points, surface_moment_rows, add_surface_matter, SURFACE_KERNEL_HALF_WIDTH
  use trial_functions_mod, only: make_trial_functions, orthonormal_trial_basis
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows
  use qnm_tensor_grid_mod, only: qnm_grid, prepare_qnm_grid, helicity_powers, helicity_components, outgoing_factor, &
    qnm_node_block, qnm_unknown_index, qnm_radial_blocks, assemble_qnm_field_band, vacuum_node_terms, &
    outgoing_phase_argument, helicity_field_jets, subtract_metric_derivative, &
    metric_jets_from_units, classify_qnm_root
  use qnm_mode_mod, only: smallest_qnm_eigenvalue, muller_qnm_root, sampled_qnm_roots, sampled_qnm_report, newton_qnm_root, &
    survey_qnm_band, qnm_survey_settings, qnm_survey_result, survey_result_modes, &
    sign_changes, qnm_gram_condition, survey_trial_request
  use qnm_survey_route_mod, only: qnm_survey_route, quasiradial_omega_per_hz, &
    potential_spherical_trials, potential_rotating_trials, potential_nested_set
  use potential_closure_mod, only: potential_point, prepare_potential_point, evaluate_potential_closure, rigid_admission
  implicit none
  private
  public :: potential_qnm_setup, potential_qnm_result, prepare_potential_qnm, evaluate_potential_qnm, &
    solve_potential_qnm
  public :: survey_potential_band, potential_qnm_survey_work, potential_qnm_node_counts
  public :: survey_potential_background, potential_frequency_hull, potential_qnm_reflection_check
  public :: survey_nonradial_background, nonradial_mode_branch, nonradial_azimuthal_orders
  public :: potential_spherical_trials, potential_rotating_trials, nested_columns

  complex(wp), parameter :: ii = (0._wp, 1._wp)
  integer, parameter :: root_max_iterations = 30
  integer, parameter :: clock_kind = selected_int_kind(18)
  integer, parameter :: nonradial_azimuthal_orders(2) = [2, -2]
  real(wp), parameter :: node_clearance = 0.02_wp

  ! omega-independent data: grid, fluid state on the grid, trial jets, surface-fitted quadrature and Gram matrix.
  ! Every trial array is on the orthonormal basis of orthonormal_trial_basis (coefficients c on it are transform c on
  ! the trials of make_trial_functions, trial coefficients c are inverse c on it; gram_condition is that of the trial
  ! Gram); for a truncation estimate the nested columns are orthonormalised first, so they keep their span.
  ! density_rhs is the unphased EOS density moment times the trial potential and density-only stress components.
  ! With coefficient_form (prepare_potential_form): vacuum_terms, the vacuum node blocks A0 + l A1 + l^2 A2 packed as
  ! one block row (600, n_s n_mu); per fluid grid node matter_terms(:,:,:,c,i,j) (unit jets t = 1..3) and
  ! rhs_terms(:,:,c,i,j) (right-hand sides times chi), c = 1 constant, 1+k residue of pole grid_poles(k,i,j); per
  ! quadrature node weak_terms(3,33,c,i,j) (term, flux_r, flux_theta of the unit u jets (t-1)*10+k and of the unit V
  ! jets 31..33), c = 1 constant, 2 lambda, 2+k residue of quad_poles(k,i,j); interp_stencil weights of x(i,j).
  type potential_qnm_setup
    integer :: status = NEUTRAL_BAD_INPUT
    type(qnm_grid) :: grid
    integer :: m_mode = 0, nt = 0, powers(2,10) = 0
    real(wp) :: mass = 0._wp, Omega = 0._wp, gram_condition = huge(1._wp)
    logical, allocatable :: fluid(:,:), quad_fluid(:,:)
    real(wp), allocatable :: e(:,:), p(:,:), cs2(:,:), trial_jets(:,:,:,:)
    complex(wp), allocatable :: density_rhs(:,:,:,:)
    real(wp), allocatable :: x(:,:), q(:,:,:,:), qe(:,:), qp(:,:), qcs2(:,:), volume(:,:), quad_trials(:,:,:,:)
    real(wp), allocatable :: gram(:,:), transform(:,:), inverse(:,:)
    logical :: coefficient_form = .false.
    integer :: poles = 0
    real(wp) :: coefficient_gap = huge(1._wp)
    real(wp) :: pole_hull(2) = [huge(1._wp), -huge(1._wp)]
    real(wp) :: clearance_edges(2) = [huge(1._wp), -huge(1._wp)]
    integer, allocatable :: block_first(:), stencil_first(:,:)
    type(block_row), allocatable :: vacuum_terms(:,:)
    real(wp), allocatable :: grid_poles(:,:,:), quad_poles(:,:,:), stencil_weights(:,:,:)
    real(wp), allocatable :: grid_admission(:,:,:), quad_admission(:,:,:)
    complex(wp), allocatable :: matter_terms(:,:,:,:,:,:), rhs_terms(:,:,:,:,:), weak_terms(:,:,:,:,:)
    real(wp) :: cowling_map = 0._wp
    integer :: cowling_exterior_terms = 3
    integer, private :: cowling_full_terms = 3
    complex(wp), allocatable :: cowling_terms(:,:)
    ! Surface package (records/qnm/il_surface_package_design.md): support nodes per ray, the deconvolution kernel,
    ! product points (ray, cell, position, weights w(endpoint, kind), background jets, p/(e+p), trial jets, unphased
    ! density factor).
    integer, allocatable :: surface_first(:), surface_last(:), point_ray(:), point_cell(:)
    real(wp), allocatable :: surface_first_weight(:)
    real(wp) :: surface_kernel(-SURFACE_KERNEL_HALF_WIDTH:SURFACE_KERNEL_HALF_WIDTH) = 0._wp
    real(wp), allocatable :: point_x(:), point_w(:,:,:), point_q(:,:,:), point_ratio(:), point_trials(:,:,:)
    complex(wp), allocatable :: point_density(:,:,:)
    ! With coefficient_form: pole form of the product points as at grid nodes (point_admission = [u^t, kappa^2]).
    real(wp), allocatable :: point_poles(:,:), point_admission(:,:)
    complex(wp), allocatable :: point_matter(:,:,:,:,:), point_rhs(:,:,:,:)
    ! The block solver's workspace, reused by every frequency.
    type(block_sample_factor) :: factor
  end type potential_qnm_setup

  type potential_qnm_result
    integer :: status = NEUTRAL_BAD_INPUT, iterations = 0
    complex(wp) :: omega = (0._wp, 0._wp), value = (0._wp, 0._wp)
    real(wp) :: last_step = huge(1._wp), spread = huge(1._wp), isolation = huge(1._wp), rcond = 0._wp
    real(wp) :: band_residual = huge(1._wp), reduced_residual = huge(1._wp), margin = 0._wp
    real(wp) :: lagrangian_ratio = huge(1._wp), lorenz_ratio = huge(1._wp), tt_ratio = huge(1._wp)
    complex(wp), allocatable :: coefficients(:), metric(:)
    integer :: evaluations = 0, form_factorizations = 0, pointwise_factorizations = 0
    logical :: muller_fallback = .false.
    integer :: newton_status = NEUTRAL_OK
    complex(wp), allocatable :: newton_trace(:,:)
  end type potential_qnm_result

  type potential_qnm_survey_work
    integer :: setups = 0, sample_calls = 0, certification_calls = 0, admission_refusals = 0
    real(wp) :: minimum_margin = huge(1._wp), survey_wall = 0._wp
    real(wp), allocatable :: setup_wall(:)
  end type potential_qnm_survey_work

  type nonradial_mode_branch
    integer :: trials(2) = -1, incomplete_windows = 0
    character(len=80) :: unavailable = 'survey has not run'
    complex(wp), allocatable :: omega(:), truncation_shifts(:)
    integer, allocatable :: nodes(:,:), degrees(:)
  end type nonradial_mode_branch

  type potential_qnm_reflection_check
    type(potential_qnm_setup), allocatable :: setup
    integer :: status = NEUTRAL_BAD_INPUT, calls = 0, factorizations = 0
    real(wp) :: pencil_gap = huge(1._wp), gram_gap = huge(1._wp), setup_wall = 0._wp
  end type potential_qnm_reflection_check

  type potential_qnm_survey_trial
    type(potential_qnm_setup), allocatable :: setup
    real(wp), allocatable :: retained_gram(:,:)
    real(wp) :: gram_condition = huge(1._wp)
    integer :: orders(2) = -1
    integer :: status = NEUTRAL_BAD_INPUT
  end type potential_qnm_survey_trial

  type potential_qnm_survey_state
    integer :: n_s = 0, n_mu = 0, m_mode = 0, selected = 0
    logical :: reflected = .false.
    real(wp) :: lower_edge
    type(potential_qnm_survey_trial), allocatable :: trials(:)
    type(potential_qnm_survey_work) :: work
  end type potential_qnm_survey_state

contains

  function nested_columns(orders) result(columns)
    integer, intent(in) :: orders(2)
    integer, allocatable :: columns(:)
    integer :: j, k

    ! Both survey primaries and the original (8,1) estimator fixture use (6,1).
    if (all(orders == potential_spherical_trials(:,1)) .or. all(orders == potential_rotating_trials(:,1)) .or. &
        all(orders == [8, 1])) then
      columns = [((k*(orders(1)+1)+j+1, j = 0, potential_nested_set(1)), k = 0, potential_nested_set(2))]
    else
      allocate(columns(0))
    end if
  end function nested_columns

  subroutine survey_potential_band(m_mode, n_s, n_mu, settings, band, result, work, selected_setup)
    use para_mod, only: Omega_e, surrogate
    integer, intent(in) :: m_mode, n_s, n_mu
    type(qnm_survey_settings), intent(in) :: settings
    real(wp), intent(in) :: band(2)
    type(qnm_survey_result), intent(out) :: result
    type(potential_qnm_survey_work), intent(out) :: work
    type(potential_qnm_setup), allocatable, intent(out), optional :: selected_setup
    type(potential_qnm_survey_state) :: state
    integer(clock_kind) :: started, finished, rate
    integer :: truncation_set(2)
    logical :: rotating, loewner

    if (.not. qnm_survey_route(surrogate, loewner)) return
    rotating = Omega_e /= 0._wp
    truncation_set = merge(settings%rotating_trials(:,1), settings%spherical_trials(:,1), rotating)
    state%m_mode = m_mode; state%n_s = n_s; state%n_mu = n_mu
    call system_clock(started, rate)
    call survey_qnm_band(state, prepare_potential_survey_trial, evaluate_potential_survey_trial, &
      count_potential_survey_nodes, rotating, settings, band, result, &
      split=evaluate_potential_survey_split, use_split=loewner, exact_certification=.true., &
      truncation_set=truncation_set, truncation_columns=nested_columns(truncation_set))
    call system_clock(finished)
    work = state%work
    work%survey_wall = real(finished-started, wp)/real(rate, wp)
    if (present(selected_setup) .and. state%selected > 0) then
      call prepare_cowling_compression(state%trials(state%selected)%setup)
      call move_alloc(state%trials(state%selected)%setup, selected_setup)
    end if
  end subroutine survey_potential_band

  ! Roots are in positive-frequency coordinates for m_mode, then -m_mode. The optional independent
  ! signed check certifies the pencil map before searching the reflected band and also returns its setup.
  subroutine survey_potential_background(m_mode, upper_edge, results, bands, work, settings, n_mu, n_s, &
      selected_setup, reflection)
    integer, intent(in) :: m_mode
    real(wp), intent(in) :: upper_edge
    type(qnm_survey_result), intent(out) :: results(2)
    real(wp), intent(out) :: bands(2,2)
    type(potential_qnm_survey_work), intent(out) :: work(2)
    type(qnm_survey_settings), intent(in), optional :: settings
    integer, intent(in), optional :: n_mu, n_s
    type(potential_qnm_setup), allocatable, intent(out), optional :: selected_setup
    type(potential_qnm_reflection_check), intent(out), optional :: reflection

    call run_potential_background_survey(m_mode, upper_edge, results, bands, work, settings, n_mu, n_s, &
      selected_setup, reflection)
    if (present(selected_setup)) then
      if (allocated(selected_setup)) call prepare_cowling_compression(selected_setup)
    end if
  end subroutine survey_potential_background

  subroutine run_potential_background_survey(m_mode, upper_edge, results, bands, work, settings, n_mu, n_s, &
      selected_setup, reflection)
    use para_mod, only: Omega_e, solver_type, surrogate, qnm_n_mu, qnm_lower_edge_hz
    integer, intent(in) :: m_mode
    real(wp), intent(in) :: upper_edge
    type(qnm_survey_result), intent(out) :: results(2)
    real(wp), intent(out) :: bands(2,2)
    type(potential_qnm_survey_work), intent(out) :: work(2)
    type(qnm_survey_settings), intent(in), optional :: settings
    integer, intent(in), optional :: n_mu, n_s
    type(potential_qnm_setup), allocatable, intent(out), optional :: selected_setup
    type(potential_qnm_reflection_check), intent(out), optional :: reflection
    type(potential_qnm_survey_state) :: state
    type(qnm_survey_settings) :: preferences
    logical :: rotating, loewner
    integer :: branch, edge_status, truncation_set(2)
    integer(clock_kind) :: started, finished, rate

    bands(1,:) = qnm_lower_edge_hz*quasiradial_omega_per_hz
    bands(2,:) = upper_edge
    if (.not. ieee_is_finite(Omega_e) .or. trim(solver_type) /= 'uniform') return
    if (.not. qnm_survey_route(surrogate, loewner)) return
    rotating = Omega_e /= 0._wp
    state%m_mode = m_mode; state%n_s = perturbation_radial_nodes(); state%n_mu = qnm_n_mu
    if (present(n_s)) state%n_s = n_s
    if (present(n_mu)) state%n_mu = n_mu
    preferences%spherical_trials = potential_spherical_trials
    preferences%rotating_trials = potential_rotating_trials
    if (present(settings)) preferences = settings
    truncation_set = merge(preferences%rotating_trials(:,1), preferences%spherical_trials(:,1), rotating)

    do branch = 1, 2
      state%reflected = branch == 2
      state%lower_edge = bands(1,branch)
      state%work = potential_qnm_survey_work()
      if (state%reflected .and. present(reflection) .and. state%selected > 0) then
        call resolve_potential_survey_lower(state, bands(1,branch), edge_status)
        if (edge_status == NEUTRAL_OK .and. bands(1,branch) < upper_edge) then
          call check_potential_pencil_reflection(state%trials(state%selected)%setup, results(1)%selected_set, &
            bands(:,branch), reflection)
          if (reflection%status /= NEUTRAL_OK) then
            results(2)%status = reflection%status
            exit
          end if
        end if
      end if
      if (state%reflected .and. .not. rotating) then
        results(branch) = results(1)
        bands(:,branch) = bands(:,1)
        work(branch) = work(1)
        exit
      end if
      call system_clock(started, rate)
      call survey_qnm_band(state, prepare_potential_survey_trial, evaluate_potential_survey_trial, &
        count_potential_survey_nodes, rotating, preferences, bands(:,branch), results(branch), &
        resolve_lower=resolve_potential_survey_lower, split=evaluate_potential_survey_split, use_split=loewner, &
        exact_certification=.true., truncation_set=truncation_set, truncation_columns=nested_columns(truncation_set))
      call system_clock(finished)
      bands(1,branch) = state%lower_edge
      work(branch) = state%work
      work(branch)%survey_wall = real(finished-started, wp)/real(rate, wp)
    end do
    if (present(selected_setup) .and. state%selected > 0) &
      call move_alloc(state%trials(state%selected)%setup, selected_setup)
  end subroutine run_potential_background_survey

  subroutine survey_nonradial_background(upper_edge, modes)
    use para_mod, only: Omega_e, solver_type, active_theory, THEORY_GR, n_PT, r_e
    real(wp), intent(in) :: upper_edge
    type(nonradial_mode_branch), intent(out) :: modes(2)
    type(qnm_survey_result) :: results(2)
    type(potential_qnm_survey_work) :: work(2)
    real(wp) :: bands(2,2)
    real(wp), allocatable :: frequency(:)
    character(len=80) :: unavailable
    type(potential_qnm_setup), allocatable :: selected
    integer :: branch, n, root

    call run_potential_background_survey(nonradial_azimuthal_orders(1), upper_edge, results, bands, work, &
      selected_setup=selected)
    unavailable = ''
    if (.not. ieee_is_finite(Omega_e)) then
      unavailable = 'non-finite Omega'
    else if (trim(solver_type) /= 'uniform') then
      unavailable = 'differential rotation'
    else if (.not. allocated(results(1)%roots)) then
      unavailable = 'invalid QNM surrogate'
    else if (active_theory /= THEORY_GR) then
      unavailable = 'requires GR'
    else if (n_PT > 0) then
      unavailable = 'EOS has phase transitions'
    else if (perturbation_radial_nodes() < 8 .or. r_e <= 0._wp) then
      unavailable = 'invalid IL background grid or radius'
    end if
    modes%unavailable = unavailable
    if (len_trim(unavailable) > 0) return

    do branch = 1, size(modes)
      select case (results(branch)%status)
      case (NEUTRAL_OK, NEUTRAL_BRANCH_LOST)
        modes(branch)%trials = results(branch)%selected_set
        modes(branch)%incomplete_windows = size(results(branch)%incomplete_windows,2)
        frequency = real(results(branch)%roots,wp)
        call survey_result_modes(results(branch), frequency, &
          frequency >= bands(1,branch) .and. frequency < bands(2,branch), modes(branch)%omega, modes(branch)%nodes)
        allocate(modes(branch)%degrees(size(modes(branch)%omega)))
        modes(branch)%degrees = -1
        if (size(results(branch)%truncation_shifts) == size(results(branch)%roots)) &
          allocate(modes(branch)%truncation_shifts(size(modes(branch)%omega)))
        do n = 1, size(modes(branch)%omega)
          root = minloc(abs(results(branch)%roots-modes(branch)%omega(n)), dim=1)
          if (allocated(modes(branch)%truncation_shifts)) &
            modes(branch)%truncation_shifts(n) = results(branch)%truncation_shifts(root)
          if (allocated(selected)) modes(branch)%degrees(n) = dominant_trial_degree(selected, modes(branch)%trials, &
            results(branch)%vectors(:,root))
        end do
      case (NEUTRAL_BAD_INPUT)
        modes(branch)%unavailable = 'invalid IL survey band or frequency hull'
      case (NEUTRAL_DEGENERATE)
        modes(branch)%unavailable = 'no admissible IL trial set'
      case default
        write(modes(branch)%unavailable,'(A,I0,A)') 'IL survey failed (status ', results(branch)%status, ')'
      end select
    end do
  end subroutine survey_nonradial_background

  ! l = |m|+2k of the trial family of largest Gram norm in an eigenvector: the degree itself without rotation,
  ! the dominant one with rotation; -1 if undetermined. The family part of the trial coefficients (transform vector)
  ! is inverse(:,family) times them on the orthonormal basis.
  integer function dominant_trial_degree(setup, trials, vector) result(degree)
    type(potential_qnm_setup), intent(in) :: setup
    integer, intent(in) :: trials(2)
    complex(wp), intent(in) :: vector(:)
    real(wp) :: norms(0:trials(2))
    complex(wp) :: trial(size(vector)), part(size(vector))
    integer :: k, first, last

    degree = -1
    if (any(trials < 0) .or. size(vector) /= setup%nt .or. setup%nt /= product(trials+1)) return
    trial = matmul(setup%transform, vector)
    do k = 0, trials(2)
      first = k*(trials(1)+1)+1; last = first+trials(1)
      part = matmul(setup%inverse(:,first:last), trial(first:last))
      norms(k) = real(dot_product(part, matmul(setup%gram, part)), wp)
    end do
    if (.not. all(ieee_is_finite(norms))) return
    if (maxval(norms) > 0._wp) degree = abs(setup%m_mode)+2*(maxloc(norms, dim=1)-1)
  end function dominant_trial_degree

  subroutine potential_frequency_hull(setup, hull, status, clearance_edges)
    type(potential_qnm_setup), intent(in) :: setup
    real(wp), intent(out) :: hull(2)
    integer, intent(out) :: status
    real(wp), intent(out), optional :: clearance_edges(2)

    hull = ieee_value(1._wp, ieee_quiet_nan)
    if (present(clearance_edges)) clearance_edges = hull
    status = NEUTRAL_BAD_INPUT
    if (setup%status /= NEUTRAL_OK .or. .not. setup%coefficient_form) return
    hull = setup%pole_hull
    if (present(clearance_edges)) clearance_edges = setup%clearance_edges
    status = NEUTRAL_OK
  end subroutine potential_frequency_hull

  subroutine resolve_potential_survey_lower(state, lower, status)
    use para_mod, only: qnm_lower_edge_hz
    class(*), intent(inout) :: state
    real(wp), intent(out) :: lower
    integer, intent(out) :: status
    real(wp) :: hull(2), clearance_edges(2), fallback_lower_edge

    fallback_lower_edge = qnm_lower_edge_hz*quasiradial_omega_per_hz
    lower = fallback_lower_edge
    status = NEUTRAL_BAD_INPUT
    select type(state)
    type is(potential_qnm_survey_state)
      if (state%selected < 1) return
      call potential_frequency_hull(state%trials(state%selected)%setup, hull, status, clearance_edges)
      if (status /= NEUTRAL_OK) return
      if (state%trials(state%selected)%setup%Omega /= 0._wp) then
        lower = merge(-clearance_edges(1), clearance_edges(2), state%reflected)
        if (lower <= 0._wp) lower = fallback_lower_edge
      end if
      state%lower_edge = lower
    end select
  end subroutine resolve_potential_survey_lower

  subroutine check_potential_pencil_reflection(setup, orders, band, check)
    type(potential_qnm_setup), intent(inout) :: setup
    integer, intent(in) :: orders(2)
    real(wp), intent(in) :: band(2)
    type(potential_qnm_reflection_check), intent(out) :: check
    complex(wp), allocatable :: pencil(:,:), opposite(:,:)
    complex(wp) :: omega, value
    real(wp) :: probe, scale
    integer(clock_kind) :: started, finished, rate
    integer :: k, count

    call system_clock(started, rate)
    allocate(check%setup)
    call prepare_potential_qnm(-setup%m_mode, setup%grid%n_s, setup%grid%n_mu, orders(1), orders(2), check%setup)
    call system_clock(finished)
    check%setup_wall = real(finished-started, wp)/real(rate, wp)
    check%status = check%setup%status
    if (check%status /= NEUTRAL_OK) return
    check%status = NEUTRAL_DEGENERATE
    if (setup%nt /= check%setup%nt) return
    check%gram_gap = maxval(abs(setup%gram-check%setup%gram))/max(maxval(abs(setup%gram)), tiny(1._wp))
    check%pencil_gap = 0._wp
    probe = band(1)+min(0.25_wp, 0.5_wp*(band(2)-band(1)))
    do k = 0, 1
      omega = cmplx(probe, 0.05_wp*k, wp)
      call evaluate_potential_qnm(setup, -conjg(omega), value, check%status, pencil=pencil, factorizations=count)
      check%calls = check%calls+1
      check%factorizations = check%factorizations+count
      if (check%status /= NEUTRAL_OK) return
      call evaluate_potential_qnm(check%setup, omega, value, check%status, pencil=opposite, factorizations=count)
      check%calls = check%calls+1
      check%factorizations = check%factorizations+count
      if (check%status /= NEUTRAL_OK) return
      scale = max(sqrt(sum(abs(pencil)**2)), sqrt(sum(abs(opposite)**2)), tiny(1._wp))
      check%pencil_gap = max_or_nan([check%pencil_gap, sqrt(sum(abs(opposite+conjg(pencil))**2))/scale])
    end do
    if (.not. (max_or_nan([check%gram_gap, check%pencil_gap]) <= 1.e-12_wp)) check%status = NEUTRAL_DEGENERATE
  end subroutine check_potential_pencil_reflection

  subroutine prepare_potential_survey_trial(state, orders, gram, gram_condition, status, trial_slot, trial_count)
    class(*), intent(inout), target :: state
    integer, intent(in) :: orders(2)
    real(wp), allocatable, intent(out) :: gram(:,:)
    real(wp), intent(out) :: gram_condition
    integer, intent(out) :: status
    integer, intent(in), optional :: trial_slot, trial_count
    integer(clock_kind) :: started, finished, rate
    integer :: slot, j
    integer, allocatable :: cols(:)
    logical :: reset, valid, nested

    status = NEUTRAL_BAD_INPUT
    gram_condition = huge(1._wp)
    call survey_trial_request(trial_slot, slot, trial_count, reset, valid)
    if (.not. valid) return
    select type(state)
    type is(potential_qnm_survey_state)
      if (reset .and. present(trial_count)) then
        if (.not. allocated(state%trials)) allocate(state%trials(trial_count))
        allocate(state%work%setup_wall(trial_count))
        state%work%setup_wall = 0._wp
      end if
      if (.not. allocated(state%trials)) return
      if (.not. present(trial_count)) state%selected = slot
      if (slot < 1 .or. slot > size(state%trials)) return
      associate(trial => state%trials(slot))
        if (present(trial_count) .and. .not. allocated(trial%setup) .and. .not. allocated(trial%retained_gram)) then
          if (state%m_mode < -5 .or. state%m_mode > 5) return
          if (abs(state%m_mode) < 2) return
          call system_clock(started, rate)
          trial%orders = orders
          nested = .false.
          if (slot == 2 .and. all(orders == potential_nested_set)) then
            cols = nested_columns(state%trials(1)%orders)
            if (size(cols) > 0 .and. allocated(state%trials(1)%setup)) &
              nested = state%trials(1)%setup%status == NEUTRAL_OK
          end if
          if (nested) then
            call prepare_cowling_compression(state%trials(1)%setup)
            ! The reflected search repeats the same Gram test. Retain that matrix when moving the setup.
            state%trials(1)%retained_gram = state%trials(1)%setup%gram
            call move_alloc(state%trials(1)%setup, trial%setup)
            associate(setup => trial%setup)
              if (allocated(setup%cowling_terms)) setup%cowling_terms = &
                setup%cowling_terms([(cols+(cols(j)-1)*setup%nt, j = 1, size(cols))],:)
              setup%nt = size(cols)
              setup%gram = setup%gram(cols,cols)
              setup%trial_jets = setup%trial_jets(:,:,:,cols)
              setup%quad_trials = setup%quad_trials(:,:,:,cols)
              setup%density_rhs = setup%density_rhs(:,cols,:,:)
              setup%point_trials = setup%point_trials(:,cols,:)
              setup%point_density = setup%point_density(:,cols,:)
              if (allocated(setup%rhs_terms)) setup%rhs_terms = setup%rhs_terms(:,cols,:,:,:)
              if (allocated(setup%point_rhs)) setup%point_rhs = setup%point_rhs(:,cols,:,:)
              ! The nested columns were orthonormalised first: transform and inverse keep their (cols, cols) blocks,
              ! and the trial Gram of the nested set is inverse^T gram inverse, of condition cond(inverse)^2.
              setup%transform = setup%transform(cols,cols)
              setup%inverse = setup%inverse(cols,cols)
              call qnm_gram_condition(setup%inverse, setup%gram_condition, setup%status)
              if (setup%status == NEUTRAL_OK) setup%gram_condition = setup%gram_condition**2
            end associate
          else
            allocate(trial%setup)
            call prepare_potential_qnm(state%m_mode, state%n_s, state%n_mu, orders(1), orders(2), trial%setup, &
              coefficient_form=.false.)
            if (trial%setup%status == NEUTRAL_OK) then
              call prepare_potential_form(trial%setup, status, prefix_only=.true.)
              trial%setup%status = status
            end if
            state%work%setups = state%work%setups+1
          end if
          trial%status = trial%setup%status
          trial%gram_condition = trial%setup%gram_condition
          call system_clock(finished)
          state%work%setup_wall(slot) = real(finished-started, wp)/real(rate, wp)
        end if
        status = trial%status
        if (status /= NEUTRAL_OK) return
        if (allocated(trial%retained_gram)) then
          gram = trial%retained_gram
        else
          gram = trial%setup%gram
        end if
        gram_condition = trial%gram_condition
      end associate
    end select
  end subroutine prepare_potential_survey_trial

  subroutine evaluate_potential_survey_trial(state, omega, value, pencil, status, skip_rcond, trial_slot, factorizations, &
      margin, rcond)
    class(*), intent(inout) :: state
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    complex(wp), allocatable, intent(out) :: pencil(:,:)
    integer, intent(out) :: status
    logical, intent(in), optional :: skip_rcond
    integer, intent(in), optional :: trial_slot
    integer, intent(out), optional :: factorizations
    real(wp), intent(out), optional :: margin, rcond
    real(wp) :: checked_margin, checked_rcond
    complex(wp) :: sample_omega
    integer :: slot
    logical :: check_condition

    status = NEUTRAL_BAD_INPUT
    value = (0._wp, 0._wp)
    if (present(factorizations)) factorizations = 0
    if (present(margin)) margin = huge(1._wp)
    if (present(rcond)) rcond = -1._wp
    check_condition = .true.
    if (present(skip_rcond)) check_condition = .not. skip_rcond
    select type(state)
    type is(potential_qnm_survey_state)
      slot = state%selected
      if (.not. allocated(state%trials)) return
      if (slot < 1 .or. slot > size(state%trials)) return
      sample_omega = omega
      if (state%reflected) sample_omega = -conjg(omega)
      associate(trial => state%trials(slot))
        if (trial%status /= NEUTRAL_OK) return
        if (check_condition) then
          state%work%certification_calls = state%work%certification_calls+1
          call evaluate_potential_qnm(trial%setup, sample_omega, value, status, rcond=checked_rcond, &
            margin=checked_margin, pencil=pencil, factorizations=factorizations)
          if (present(rcond)) rcond = checked_rcond
        else
          if (.not. present(trial_slot)) state%work%sample_calls = state%work%sample_calls+1
          call evaluate_potential_qnm(trial%setup, sample_omega, value, status, margin=checked_margin, pencil=pencil, &
            factorizations=factorizations)
        end if
      end associate
      if (state%reflected .and. status == NEUTRAL_OK) then
        value = -conjg(value)
        pencil = -conjg(pencil)
      end if
      if (present(margin)) margin = checked_margin
      if (ieee_is_finite(checked_margin)) state%work%minimum_margin = min(state%work%minimum_margin, checked_margin)
      if (status == NEUTRAL_DEGENERATE .and. .not. ieee_is_finite(checked_margin)) &
        state%work%admission_refusals = state%work%admission_refusals+1
    end select
  end subroutine evaluate_potential_survey_trial

  subroutine evaluate_potential_survey_split(state, omega, status, factorizations, pencil, pencil_dlambda, &
      pencil_dlambda2, exact, exact_dlambda, exact_dlambda2, skip_rcond, pole_distance, margin, rcond)
    class(*), intent(inout) :: state
    complex(wp), intent(in) :: omega
    integer, intent(out) :: status, factorizations
    complex(wp), allocatable, intent(out), optional :: pencil(:,:), pencil_dlambda(:,:), pencil_dlambda2(:,:)
    complex(wp), allocatable, intent(out), optional :: exact(:,:), exact_dlambda(:,:), exact_dlambda2(:,:)
    logical, intent(in), optional :: skip_rcond
    real(wp), intent(out), optional :: pole_distance, margin, rcond
    complex(wp) :: native, unused
    real(wp) :: checked_margin, checked_rcond, slope
    integer :: i, j, k
    logical :: check_condition

    status = NEUTRAL_BAD_INPUT; factorizations = 0
    if (present(pole_distance)) pole_distance = huge(1._wp)
    if (present(margin)) margin = huge(1._wp)
    if (present(rcond)) rcond = -1._wp
    check_condition = .false.
    if (present(skip_rcond)) check_condition = .not. skip_rcond
    select type(state)
    type is(potential_qnm_survey_state)
      if (state%selected < 1) return
      native = omega
      if (state%reflected) native = -conjg(omega)
      associate(setup => state%trials(state%selected)%setup)
        if (.not. setup%coefficient_form) return
        if (present(pole_distance)) then
          do j = 1, setup%grid%n_mu
            do i = 1, size(setup%quad_fluid,1)
              if (.not. setup%quad_fluid(i,j)) cycle
              slope = setup%quad_admission(1,i,j)
              if (slope == 0._wp) cycle
              do k = 1, setup%poles
                if (all(setup%weak_terms(:,31:33,2+k,i,j) == 0._wp)) cycle
                pole_distance = min(pole_distance, &
                  abs(native+real(setup%m_mode,wp)*setup%Omega-setup%quad_poles(k,i,j)/slope))
              end do
            end do
          end do
          status = NEUTRAL_OK
        end if
        if (present(pencil)) then
          if (check_condition) then
            state%work%certification_calls = state%work%certification_calls+1
            call evaluate_potential_qnm(setup, native, unused, status, rcond=checked_rcond, margin=checked_margin, pencil=pencil, &
              pencil_dlambda=pencil_dlambda, pencil_dlambda2=pencil_dlambda2, factorizations=factorizations, pencil_only=.true.)
            if (present(rcond)) rcond = checked_rcond
          else
            state%work%sample_calls = state%work%sample_calls+1
            call evaluate_potential_qnm(setup, native, unused, status, margin=checked_margin, pencil=pencil, &
              pencil_dlambda=pencil_dlambda, pencil_dlambda2=pencil_dlambda2, factorizations=factorizations, pencil_only=.true.)
          end if
          if (present(margin)) margin = checked_margin
          if (ieee_is_finite(checked_margin)) state%work%minimum_margin = min(state%work%minimum_margin, checked_margin)
          if (status == NEUTRAL_DEGENERATE .and. .not. ieee_is_finite(checked_margin)) &
            state%work%admission_refusals = state%work%admission_refusals+1
          if (status /= NEUTRAL_OK) return
          if (state%reflected) then
            pencil = -conjg(pencil)
            if (present(pencil_dlambda)) pencil_dlambda = -conjg(pencil_dlambda)
            if (present(pencil_dlambda2)) pencil_dlambda2 = -conjg(pencil_dlambda2)
          end if
        end if
        if (present(exact)) then
          call evaluate_potential_qnm(setup, native, unused, status, cowling=.true., pencil=exact, &
            pencil_dlambda=exact_dlambda, pencil_dlambda2=exact_dlambda2, pencil_only=.true.)
          if (status /= NEUTRAL_OK) return
          if (state%reflected) then
            exact = -conjg(exact)
            if (present(exact_dlambda)) exact_dlambda = -conjg(exact_dlambda)
            if (present(exact_dlambda2)) exact_dlambda2 = -conjg(exact_dlambda2)
          end if
        end if
      end associate
    end select
  end subroutine evaluate_potential_survey_split

  subroutine count_potential_survey_nodes(state, vector, nodes)
    class(*), intent(in) :: state
    complex(wp), intent(in) :: vector(:)
    integer, intent(out) :: nodes(2)

    nodes = -1
    select type(state)
    type is(potential_qnm_survey_state)
      if (state%selected > 0) call potential_qnm_node_counts(state%trials(state%selected)%setup, vector, nodes)
    end select
  end subroutine count_potential_survey_nodes

  ! Use the pole-most and equator-most fluid rays. Remove the arbitrary complex phase at peak |V|.
  subroutine potential_qnm_node_counts(setup, vector, nodes)
    type(potential_qnm_setup), intent(in) :: setup
    complex(wp), intent(in) :: vector(:)
    integer, intent(out) :: nodes(2)
    complex(wp), allocatable :: v(:)
    integer :: rays(2), ray, i, j
    real(wp) :: amplitude

    nodes = -1
    if (setup%status /= NEUTRAL_OK .or. size(vector) /= setup%nt) return
    if (.not. all(ieee_is_finite(real(vector, wp))) .or. .not. all(ieee_is_finite(aimag(vector)))) return
    rays = [maxloc(setup%grid%mu, dim=1), minloc(setup%grid%mu, dim=1)]
    do ray = 1, size(nodes)
      j = rays(ray)
      if (.not. any(setup%quad_fluid(:,j))) cycle
      allocate(v(size(setup%quad_fluid,1)))
      do i = 1, size(v)
        v(i) = sum(vector*setup%quad_trials(1,i,j,:))
      end do
      v = pack(v, setup%quad_fluid(:,j))
      i = maxloc(abs(v), dim=1)
      amplitude = abs(v(i))
      if (amplitude > tiny(1._wp)) nodes(ray) = sign_changes(real(v*conjg(v(i))/amplitude, wp)/amplitude)
      deallocate(v)
    end do
  end subroutine potential_qnm_node_counts

  ! Even reflection sector, m = +-2..+-5, on the GRASS background held in para_mod: n_s perturbation radial nodes
  ! (n_s = perturbation_radial_nodes() reaches SMAX), n_mu angular nodes,
  ! trials make_trial_functions(|m|, j_max, k_max). coefficient_form (default on) adds the exact coefficient
  ! form of the metric evaluation (prepare_potential_form); its degree guard failing refuses the setup.
  subroutine prepare_potential_qnm(m_mode, n_s, n_mu, j_max, k_max, setup, coefficient_form)
    use para_mod, only: r_e, Omega_e, enthalpy_min, mass, G, C, KAPPA, active_theory, THEORY_GR, n_PT
    use eos_mod, only: pe_at_h, p_at_e_dual
    use ad_mod, only: dual, dual_var
    integer, intent(in) :: m_mode, n_s, n_mu, j_max, k_max
    type(potential_qnm_setup), intent(out) :: setup
    logical, intent(in), optional :: coefficient_form
    type(dual) :: p_dual
    type(stationary_point) :: geometry
    complex(wp), parameter :: zero_h(4,4) = (0._wp, 0._wp), zero_velocity(4) = (0._wp, 0._wp)
    complex(wp) :: stress(4,4), density_components(10)
    real(wp), allocatable :: trial(:,:,:), radial_slope(:,:,:), polar_slope(:,:,:), work(:)
    real(wp) :: nodal_response(n_s,n_mu)
    real(wp) :: q(4,6), sn, norm_u, log_h
    type(surface_product_set) :: products
    integer :: i, j, k, status, n_q

    setup%status = NEUTRAL_BAD_INPUT
    if (active_theory /= THEORY_GR .or. n_PT > 0) return
    if (n_s < 8 .or. n_s > perturbation_radial_nodes() .or. n_mu < 1 .or. r_e <= 0._wp) return
    setup%m_mode = m_mode
    setup%Omega = Omega_e
    setup%mass = mass*G/(C*C*sqrt(KAPPA))
    call prepare_qnm_grid(n_s, n_mu, setup%grid)
    call helicity_powers(m_mode, 1, setup%powers)
    allocate(setup%fluid(n_s,n_mu), setup%e(n_s,n_mu), setup%p(n_s,n_mu), setup%cs2(n_s,n_mu))
    setup%fluid = .false.; setup%e = 0._wp; setup%p = 0._wp; setup%cs2 = 0._wp
    nodal_response = 0._wp
    associate(grid => setup%grid)
      ! Fluid state at grid nodes, as solve_stationary_f_mode (stationary_f_mode_mod.f90:118-133).
      do j = 1, n_mu
        sn = sqrt(1._wp-grid%mu(j)**2)
        do i = 2, n_s-1
          q = grid%potentials(:,:,i,j)
          norm_u = exp(q(1,1)+q(2,1))-grid%r(i)**2*sn**2*exp(q(1,1)-q(2,1))*(Omega_e-q(4,1))**2
          if (grid%r(i) > r_e .or. norm_u <= 0._wp) cycle
          log_h = uniform_background_enthalpy(grid%r(i), grid%mu(j), q(:,1))
          if (log_h <= enthalpy_min) cycle
          call pe_at_h(log_h, setup%p(i,j), setup%e(i,j))
          p_dual = p_at_e_dual(dual_var(setup%e(i,j)))
          setup%cs2(i,j) = p_dual%der
          setup%fluid(i,j) = setup%e(i,j)+setup%p(i,j) > 0._wp .and. setup%cs2(i,j) > 0._wp
          if (setup%fluid(i,j)) nodal_response(i,j) = (setup%e(i,j)+setup%p(i,j))/setup%cs2(i,j)
        end do
      end do
      ! Trials are used within the fluid and its stencils only; r/r_e is capped to keep r^degree finite at SMAX.
      call make_trial_functions(abs(m_mode), j_max, k_max, min(grid%r/r_e, 4._wp), grid%mu, trial, status, &
        radial_slope=radial_slope, polar_slope=polar_slope)
      if (status /= NEUTRAL_OK) return
      setup%nt = size(trial,3)
      allocate(setup%trial_jets(3,n_s,n_mu,setup%nt))
      setup%trial_jets(1,:,:,:) = trial
      setup%trial_jets(2,:,:,:) = radial_slope/r_e
      setup%trial_jets(3,:,:,:) = polar_slope
      call surface_fitted_quadrature(grid%s, grid%mu, grid%wm, setup%x, setup%q, setup%qe, &
        setup%qp, setup%qcs2, setup%volume)
      n_q = size(setup%x,1)-1
      allocate(setup%quad_fluid(n_q,n_mu), setup%quad_trials(3,n_q,n_mu,setup%nt))
      setup%quad_fluid = setup%qe(1:n_q,:)+setup%qp(1:n_q,:) > 0._wp .and. setup%qcs2(1:n_q,:) > 0._wp
      ! Nodal density response here; the corrected surface moments of the density, pressure/velocity and matter
      ! terms come from the product points per lambda (surface_rows).
      call surface_product_quadrature(grid%s, grid%mu, grid%potentials(:,1,:,:), setup%x(n_q+1,:), status, products)
      if (status /= NEUTRAL_OK) return
      allocate(setup%density_rhs(10,setup%nt,n_s,n_mu))
      setup%density_rhs = 0._wp
      do j = 1, n_mu
        do i = 2, n_s-1
          if (nodal_response(i,j) == 0._wp) cycle
          call prepare_point_geometry(grid%r(i), grid%mu(j), grid%potentials(:,:,i,j), geometry)
          call circular_velocity(geometry%g, geometry%dg, setup%Omega, norm_u, geometry%u, geometry%uc, geometry%grad_log_ut)
          if (norm_u <= 0._wp) return
          geometry%e = 0._wp; geometry%p = 0._wp
          call trace_reversed_stress(geometry, nodal_response(i,j), 0._wp, zero_velocity, zero_h, stress)
          call helicity_components(grid%r(i), grid%mu(j), 8._wp*acos(-1._wp)*stress, density_components)
          do k = 1, setup%nt
            setup%density_rhs(:,k,i,j) = density_components*setup%trial_jets(1,i,j,k)
          end do
        end do
      end do
      do j = 1, n_mu
        call make_trial_functions(abs(m_mode), j_max, k_max, setup%x(1:n_q,j)/(1._wp-setup%x(1:n_q,j)), grid%mu(j:j), &
          trial, status, radial_slope=radial_slope, polar_slope=polar_slope)
        if (status /= NEUTRAL_OK) return
        setup%quad_trials(1,:,j,:) = trial(:,1,:)
        setup%quad_trials(2,:,j,:) = radial_slope(:,1,:)/r_e
        setup%quad_trials(3,:,j,:) = polar_slope(:,1,:)
      end do
    end associate
    call prepare_surface_points(setup, products, j_max, k_max, status)
    if (status /= NEUTRAL_OK) return
    if (.not. all(ieee_is_finite(setup%trial_jets))) return
    ! Every trial array moves to the orthonormal basis of the volume Gram before any pencil is assembled.
    call orthonormal_trial_basis(reshape(setup%quad_trials(1,:,:,:), [n_q*n_mu, setup%nt]), &
      reshape(setup%volume, [n_q*n_mu]), setup%transform, status, setup%inverse, setup%gram_condition, setup%gram, &
      nested_columns([j_max, k_max]))
    if (status /= NEUTRAL_OK) return
    ! The rows of each trial array times transform, through one work buffer.
    allocate(work(3*max(n_s, n_q)*n_mu*setup%nt))
    call dgemm('N', 'N', 3*n_s*n_mu, setup%nt, setup%nt, 1._wp, setup%trial_jets, 3*n_s*n_mu, setup%transform, &
      setup%nt, 0._wp, work, 3*n_s*n_mu)
    setup%trial_jets = reshape(work(:size(setup%trial_jets)), shape(setup%trial_jets))
    call dgemm('N', 'N', 3*n_q*n_mu, setup%nt, setup%nt, 1._wp, setup%quad_trials, 3*n_q*n_mu, setup%transform, &
      setup%nt, 0._wp, work, 3*n_q*n_mu)
    setup%quad_trials = reshape(work(:size(setup%quad_trials)), shape(setup%quad_trials))
    do j = 1, n_mu
      do i = 1, n_s
        setup%density_rhs(:,:,i,j) = matmul(setup%density_rhs(:,:,i,j), setup%transform)
      end do
    end do
    do k = 1, size(setup%point_x)
      setup%point_trials(:,:,k) = matmul(setup%point_trials(:,:,k), setup%transform)
      setup%point_density(:,:,k) = matmul(setup%point_density(:,:,k), setup%transform)
    end do
    setup%status = NEUTRAL_OK
    if (present(coefficient_form)) then
      if (.not. coefficient_form) return
    end if
    call prepare_potential_form(setup, status)
    if (status /= NEUTRAL_OK) setup%status = status
  end subroutine prepare_potential_qnm

  ! Product points of the corrected surface moments (records/qnm/il_surface_package_design.md): the points of
  ! surface_product_points, with analytic trial jets and the unphased density factor 8 pi H[stress(delta e = 1)] V.
  subroutine prepare_surface_points(setup, products, j_max, k_max, status)
    type(potential_qnm_setup), intent(inout) :: setup
    type(surface_product_set), intent(in) :: products
    integer, intent(in) :: j_max, k_max
    integer, intent(out) :: status
    type(stationary_point) :: geometry
    complex(wp), parameter :: zero_h(4,4) = (0._wp, 0._wp), zero_velocity(4) = (0._wp, 0._wp)
    complex(wp) :: stress(4,4), components(10)
    real(wp), allocatable :: trial(:,:,:), radial_slope(:,:,:), polar_slope(:,:,:), log_h(:)
    real(wp) :: r, norm_u
    integer :: n_points, j, point, first, last_point, k

    status = NEUTRAL_BAD_INPUT
    associate(grid => setup%grid, nt => setup%nt)
      call surface_product_points(products, grid%s, grid%mu, grid%r_e, setup%point_x, &
        setup%point_ray, setup%point_cell, setup%point_w, setup%point_q, log_h, setup%point_ratio)
      n_points = size(setup%point_x)
      allocate(setup%point_trials(3,nt,n_points), setup%point_density(10,nt,n_points))
      setup%surface_first = products%first
      setup%surface_first_weight = products%first_weight
      setup%surface_last = products%last
      setup%surface_kernel = products%kernel
      do j = 1, grid%n_mu
        first = count(setup%point_ray < j)+1
        last_point = count(setup%point_ray <= j)
        if (last_point < first) cycle
        call make_trial_functions(abs(setup%m_mode), j_max, k_max, setup%point_x(first:last_point)/ &
          (1._wp-setup%point_x(first:last_point)), grid%mu(j:j), trial, status, radial_slope=radial_slope, &
          polar_slope=polar_slope)
        if (status /= NEUTRAL_OK) return
        status = NEUTRAL_BAD_INPUT
        do point = first, last_point
          k = point-first+1
          setup%point_trials(1,:,point) = trial(k,1,:)
          setup%point_trials(2,:,point) = radial_slope(k,1,:)/grid%r_e
          setup%point_trials(3,:,point) = polar_slope(k,1,:)
          r = grid%r_e*setup%point_x(point)/(1._wp-setup%point_x(point))
          call prepare_point_geometry(r, grid%mu(j), setup%point_q(:,:,point), geometry)
          call circular_velocity(geometry%g, geometry%dg, setup%Omega, norm_u, geometry%u, geometry%uc, &
            geometry%grad_log_ut)
          if (norm_u <= 0._wp) return
          geometry%e = 0._wp; geometry%p = 0._wp
          call trace_reversed_stress(geometry, 1._wp, 0._wp, zero_velocity, zero_h, stress)
          call helicity_components(r, grid%mu(j), 8._wp*acos(-1._wp)*stress, components)
          do k = 1, nt
            setup%point_density(:,k,point) = components*setup%point_trials(1,k,point)
          end do
        end do
      end do
    end associate
    if (.not. all(ieee_is_finite(setup%point_q)) .or. .not. all(ieee_is_finite(setup%point_trials))) return
    status = NEUTRAL_OK
  end subroutine prepare_surface_points

  ! mu(omega) is the smallest-modulus eigenvalue of (S(omega), G) at lambda = i omega.
  ! Route                              Evaluation
  ! Outgoing coefficient metric        evaluate_potential_form, with optional pencil jets and eigenvalue slope
  ! Outgoing coefficient Cowling       evaluate_potential_form with pencil_only, fluid projection only
  ! Pointwise reference or Cowling QZ   node closures and direct weak projection
  ! Incoming phase control             pointwise evaluation with the phase reversed
  ! Admission precedes assembly. pencil_only returns the coefficient pencil and requested jets without QZ.
  subroutine evaluate_potential_qnm(setup, omega, value, status, cowling, incoming_phase, coefficients, metric, &
      isolation, rcond, band_residual, reduced_residual, margin, lagrangian_ratio, pencil, pencil_dlambda, value_domega, &
      factorizations, pointwise, pencil_dlambda2, pencil_only)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    integer, intent(out) :: status
    logical, intent(in), optional :: cowling, incoming_phase, pointwise, pencil_only
    complex(wp), allocatable, intent(out), optional :: coefficients(:), metric(:), pencil(:,:)
    complex(wp), allocatable, intent(out), optional :: pencil_dlambda(:,:), pencil_dlambda2(:,:)
    complex(wp), intent(out), optional :: value_domega
    integer, intent(out), optional :: factorizations
    real(wp), intent(out), optional :: isolation, rcond, band_residual, reduced_residual, margin, lagrangian_ratio
    type(potential_point) :: point
    complex(wp), allocatable :: matter(:,:,:,:,:), solutions(:,:), S(:,:), combined_metric(:), ratio_weights(:)
    complex(wp), allocatable :: vector(:), lagrangian(:,:,:), potential(:,:,:), rhs(:,:), sources(:,:)
    complex(wp), allocatable :: grid_s(:,:), quad_s(:,:)
    complex(wp), allocatable :: grid_slope(:,:), quad_slope(:,:), dS(:,:), d2S(:,:)
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    integer, allocatable :: block_first(:)
    complex(wp) :: lambda, phase_lambda, block(10,10,6), unit_jets(6,10,10,6), unit_gradient(4,4,4,10,6)
    complex(wp) :: chi, shifted_lambda
    real(wp) :: nan, min_margin, residual, lagrangian_max, potential_max, local_rcond, local_isolation, node_margin
    integer :: n_s, n_mu, n_q, nt, n, i, j, kk, jj, band, n_factorizations
    logical :: drop_metric, form_route, with_derivative, only_pencil, form_cowling
    logical :: mixed_nodes(setup%grid%n_s,setup%grid%n_mu)

    nan = ieee_value(1._wp, ieee_quiet_nan)
    value = cmplx(nan, nan, wp)
    if (present(value_domega)) value_domega = value
    if (present(factorizations)) factorizations = 0
    if (present(isolation)) isolation = nan
    if (present(rcond)) rcond = nan
    if (present(band_residual)) band_residual = nan
    if (present(reduced_residual)) reduced_residual = nan
    if (present(margin)) margin = nan
    if (present(lagrangian_ratio)) lagrangian_ratio = nan
    status = NEUTRAL_BAD_INPUT
    if (setup%status /= NEUTRAL_OK) return
    if (.not. ieee_is_finite(real(omega, wp)) .or. .not. ieee_is_finite(aimag(omega))) return
    lambda = ii*omega
    status = NEUTRAL_DEGENERATE
    if (lambda == (0._wp, 0._wp)) return
    drop_metric = .false.
    if (present(cowling)) drop_metric = cowling
    only_pencil = .false.
    if (present(pencil_only)) only_pencil = pencil_only
    phase_lambda = lambda
    if (present(incoming_phase)) then
      if (incoming_phase) phase_lambda = -lambda
    end if
    form_route = setup%coefficient_form .and. phase_lambda == lambda .and. (.not. drop_metric .or. only_pencil)
    if (present(pointwise)) form_route = form_route .and. .not. pointwise
    form_cowling = form_route .and. drop_metric
    with_derivative = present(pencil_dlambda) .or. present(value_domega) .or. present(pencil_dlambda2)
    if ((with_derivative .or. only_pencil) .and. .not. form_route) then
      status = NEUTRAL_BAD_INPUT
      return
    end if
    if (only_pencil .and. (present(coefficients) .or. present(metric) .or. present(value_domega) .or. &
        present(isolation) .or. present(reduced_residual) .or. present(lagrangian_ratio))) then
      status = NEUTRAL_BAD_INPUT
      return
    end if
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt; n_q = size(setup%quad_fluid,1)
    n = qnm_unknown_index(n_mu, setup%powers, 10, n_s, n_mu)
    ! Admission at every fluid grid and quadrature node before any assembly.
    if (form_route) allocate(grid_s(n_s,n_mu), quad_s(n_q,n_mu))
    if (with_derivative) allocate(grid_slope(n_s,n_mu), quad_slope(n_q,n_mu))
    min_margin = huge(1._wp)
    shifted_lambda = lambda+ii*real(setup%m_mode,wp)*setup%Omega
    do j = 1, n_mu
      do i = 1, n_s
        if (setup%fluid(i,j)) then
          if (form_route) then
            grid_s(i,j) = -ii*setup%grid_admission(1,i,j)*shifted_lambda
            call rigid_admission(grid_s(i,j), setup%grid_admission(2,i,j), status, node_margin)
            if (with_derivative) grid_slope(i,j) = -ii*setup%grid_admission(1,i,j)
          else
            call grid_point(i, j)
            if (status /= NEUTRAL_OK) return
            node_margin = point%margin
          end if
          if (status /= NEUTRAL_OK) return
          min_margin = min(min_margin, node_margin)
        end if
      end do
      do i = 1, n_q
        if (setup%quad_fluid(i,j)) then
          if (form_route) then
            quad_s(i,j) = -ii*setup%quad_admission(1,i,j)*shifted_lambda
            call rigid_admission(quad_s(i,j), setup%quad_admission(2,i,j), status, node_margin)
            if (with_derivative) quad_slope(i,j) = -ii*setup%quad_admission(1,i,j)
          else
            call quadrature_point(i, j)
            if (status /= NEUTRAL_OK) return
            node_margin = point%margin
          end if
          if (status /= NEUTRAL_OK) return
          min_margin = min(min_margin, node_margin)
        end if
      end do
    end do
    if (present(margin)) margin = min_margin
    if (form_route) then
      if (present(pencil_dlambda2)) then
        call evaluate_potential_form(setup, lambda, grid_s, quad_s, S, solutions, status, rcond, band_residual, &
          grid_slope, quad_slope, dS, factorizations, d2S, form_cowling)
      else if (with_derivative) then
        call evaluate_potential_form(setup, lambda, grid_s, quad_s, S, solutions, status, rcond, band_residual, &
          grid_slope, quad_slope, dS, factorizations, cowling=form_cowling)
      else
        call evaluate_potential_form(setup, lambda, grid_s, quad_s, S, solutions, status, rcond, band_residual, &
          metric_factorizations=factorizations, cowling=form_cowling)
      end if
      if (status /= NEUTRAL_OK) return
      if (only_pencil) then
        if (present(pencil)) call move_alloc(S, pencil)
        if (present(pencil_dlambda)) call move_alloc(dS, pencil_dlambda)
        if (present(pencil_dlambda2)) call move_alloc(d2S, pencil_dlambda2)
        return
      end if
      call finish_evaluation()
      return
    end if
    allocate(solutions(n,nt))
    solutions = 0._wp
    if (.not. drop_metric) then
      ! Matter block (h part of the stress) and right-hand sides (V part), both over chi.
      allocate(matter(10,10,6,n_s,n_mu), rhs(n,nt), sources(10,nt))
      matter = 0._wp; rhs = 0._wp
      do j = 1, n_mu
        do i = 2, n_s-1
          if (.not. setup%fluid(i,j) .and. all(setup%density_rhs(:,:,i,j) == 0._wp)) cycle
          sources = 0._wp
          if (setup%fluid(i,j)) then
            call grid_point(i, j)
            if (status /= NEUTRAL_OK) return
            call qnm_node_block(point%geometry, setup%grid%s(i), setup%grid%r_e, setup%mass, lambda, setup%m_mode, &
              block, status, unit_jets=unit_jets, unit_gradient=unit_gradient, incoming_phase=incoming_phase, skip_rows=.true.)
            if (status /= NEUTRAL_OK) return
            call potential_node_sources(setup, setup%grid%r(i), setup%grid%mu(j), setup%trial_jets(:,i,j,:), point, &
              unit_jets, unit_gradient, matter(:,:,:,i,j), sources, status)
            if (status /= NEUTRAL_OK) return
          end if
          chi = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, phase_lambda)
          sources = (sources+setup%density_rhs(:,:,i,j))/chi
          do jj = 1, nt
            do kk = 1, 10
              rhs(qnm_unknown_index(n_mu, setup%powers, kk, i, j),jj) = sources(kk,jj)
            end do
          end do
        end do
      end do
      mixed_nodes = .false.
      if (allocated(setup%point_x)) then
        call surface_rows()
        if (status /= NEUTRAL_OK) return
      end if
      call qnm_radial_blocks(n_s, n_mu, setup%powers, block_first)
      call assemble_qnm_field_band(setup%grid, lambda, setup%m_mode, setup%mass, setup%powers, matrix, row_scale, &
        band, status, matter_block=matter, incoming_phase=incoming_phase, block_first=block_first, &
        mixed_nodes=mixed_nodes, rhs=rhs, residual=residual, factors=n_factorizations, rcond=local_rcond, &
        skip_rcond=.not. present(rcond), factor=setup%factor, skip_residual=.not. present(band_residual))
      if (n_factorizations < 0) return
      if (present(factorizations)) factorizations = n_factorizations
      if (present(rcond)) rcond = local_rcond
      if (present(band_residual)) band_residual = residual
      if (status /= NEUTRAL_OK) return
      call move_alloc(rhs, solutions)
    end if
    call project_pointwise(solutions, .true.)
    if (status /= NEUTRAL_OK) return
    call finish_evaluation()

  contains

    ! Corrected surface rows of T1-T3 on the support (records/qnm/il_surface_package_d1.md, revision): the row is
    ! D_i[S - chi M J_u]/chi(s_i), the moments acting on C-equation terms; product points at lambda deconvolved by the
    ! kernel, minus the own nodal row of this assembly, each carried by chi(y)/chi(s_i); matter zeroth and first
    ! moments to jets 1-5.
    subroutine surface_rows()
      type(potential_point) :: at
      complex(wp), allocatable :: delta_rhs(:,:,:,:), zeroth(:,:,:,:,:), first_moment(:,:,:,:,:), rows(:,:,:,:), &
        nodal_matter(:,:,:,:,:), point_sources(:,:,:,:), point_matter(:,:,:,:,:), point_factor(:)
      complex(wp) :: node_factor(n_s), point_block(10,10,6)
      real(wp), allocatable :: point_phase(:)
      real(wp) :: node_phase(n_s), x, r
      integer :: j, i, index, node, row, lo, hi, first, last

      do i = 1, n_s
        node_factor(i) = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, phase_lambda)
        node_phase(i) = outgoing_phase_argument(setup%grid%s(i), setup%grid%r_e, setup%mass)
      end do
      do j = 1, n_mu
        lo = setup%surface_first(j); hi = setup%surface_last(j)
        if (hi < lo) cycle
        mixed_nodes(lo:hi,j) = .true.
        first = count(setup%point_ray < j)+1; last = count(setup%point_ray <= j)
        allocate(point_sources(10,nt,0:0,first:last), point_matter(10,10,3,0:0,first:last), point_factor(first:last), &
          point_phase(first:last), rows(10,nt,0:0,lo:hi), nodal_matter(10,10,3,0:0,lo:hi))
        do index = first, last
          x = setup%point_x(index)
          r = setup%grid%r_e*x/(1._wp-x)
          call potential_surface_point(setup, index, lambda, at, status)
          if (status /= NEUTRAL_OK) return
          call qnm_node_block(at%geometry, x, setup%grid%r_e, setup%mass, lambda, setup%m_mode, block, status, &
            unit_jets=unit_jets, unit_gradient=unit_gradient, incoming_phase=incoming_phase, skip_rows=.true.)
          if (status /= NEUTRAL_OK) return
          call potential_node_sources(setup, r, setup%grid%mu(j), setup%point_trials(:,:,index), at, unit_jets, &
            unit_gradient, point_block, point_sources(:,:,0,index), status)
          if (status /= NEUTRAL_OK) return
          point_matter(:,:,:,0,index) = point_block(:,:,1:3)
          point_factor(index) = outgoing_factor(x, setup%grid%r_e, setup%mass, phase_lambda)
          point_phase(index) = outgoing_phase_argument(x, setup%grid%r_e, setup%mass)
        end do
        rows = 0._wp; nodal_matter = 0._wp
        do node = lo, hi
          row = qnm_unknown_index(n_mu, setup%powers, 1, node, j)
          rows(:,:,0,node) = rhs(row:row+9,:)
          nodal_matter(:,:,:,0,node) = matter(:,:,1:3,node,j)
        end do
        allocate(delta_rhs(10,nt,lo:hi,0:0), zeroth(10,10,3,lo:hi,0:0), first_moment(10,10,3,lo:hi,0:0))
        call surface_moment_rows(setup%surface_kernel, lo, hi, setup%surface_first_weight(j), setup%grid%s, &
          node_factor, node_phase, &
          setup%point_cell(first:last), setup%point_x(first:last), setup%point_w(:,:,first:last), point_factor, &
          point_phase, setup%point_density(:,:,first:last), point_sources, point_matter, rows, nodal_matter, delta_rhs, &
          zeroth, first_moment)
        do i = lo, hi
          row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
          rhs(row:row+9,:) = rhs(row:row+9,:)+delta_rhs(:,:,i,0)
          call add_surface_matter(matter(:,:,:,i,j), zeroth(:,:,:,i,0), first_moment(:,:,:,i,0), &
            setup%grid%r_e/(1._wp-setup%grid%s(i))**2)
        end do
        deallocate(delta_rhs, zeroth, first_moment, point_sources, point_matter, point_factor, point_phase, rows, &
          nodal_matter)
      end do
      status = NEUTRAL_OK
    end subroutine surface_rows

    ! Pointwise R30 and Delta p/H use the trial columns, or just the combined eigenmode after a form solve.
    subroutine project_pointwise(metric_columns, project_pencil)
      complex(wp), intent(in) :: metric_columns(:,:)
      logical, intent(in) :: project_pencil
      complex(wp), allocatable :: u_jets(:,:,:,:,:), field(:,:,:,:)
      complex(wp) :: force(4), velocity(4), density, pressure, stress(4,4), flux(4), source(2)
      complex(wp) :: jets(6,10), gradient(4,4,4), rows(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4)
      complex(wp) :: chi, u_point(6,10), v_jets(3), term
      type(radial_interp_stencil) :: stencil
      integer :: n_columns, i, j, k, t, jj, b

      n_columns = size(metric_columns,2)
      status = NEUTRAL_OK
      if (.not. drop_metric) then
        allocate(u_jets(6,n_s,n_mu,10,n_columns))
        u_point(4:6,:) = 0._wp
        do jj = 1, n_columns
          call helicity_field_jets(setup%grid, setup%powers, metric_columns(:,jj), field, first_order_only=.true.)
          u_jets(:,:,:,:,jj) = field
        end do
      end if
      ! Weak form of R30 on the trials (bilinear, surface flux zero since H = 0 there), and Delta p/H per trial.
      if (project_pencil) then
        allocate(S(nt,nt))
        S = 0._wp
      end if
      allocate(lagrangian(n_q,n_mu,n_columns), potential(n_q,n_mu,n_columns))
      lagrangian = 0._wp; potential = 0._wp
      do j = 1, n_mu
        do i = 1, n_q
          if (.not. setup%quad_fluid(i,j)) cycle
          call quadrature_point(i, j)
          if (status /= NEUTRAL_OK) return
          if (.not. drop_metric) then
            call qnm_node_block(point%geometry, setup%x(i,j), setup%grid%r_e, setup%mass, lambda, setup%m_mode, &
              block, status, unit_jets=unit_jets, incoming_phase=incoming_phase, skip_rows=.true.)
            if (status /= NEUTRAL_OK) return
            chi = outgoing_factor(setup%x(i,j), setup%grid%r_e, setup%mass, phase_lambda)
          end if
          if (.not. drop_metric) call prepare_radial_stencil(setup%grid%s, n_s, setup%x(i,j), stencil)
          do jj = 1, n_columns
            jets = 0._wp; gradient = 0._wp
            if (.not. drop_metric) then
              do k = 1, 10
                do t = 1, 3
                  u_point(t,k) = complex_radial_value(stencil, u_jets(t,:,j,k,jj))
                end do
              end do
              jets = chi*metric_jets_from_units(unit_jets, u_point)
              jets(4:6,:) = 0._wp
              call evaluate_qnm_metric_rows(point%geometry, lambda, setup%m_mode, jets, rows, ricci, lorenz, &
                lorenz_gradient, gradient, status, gradient_only=.true.)
              if (status /= NEUTRAL_OK) return
            end if
            if (project_pencil) then
              v_jets = cmplx(setup%quad_trials(:,i,j,jj), 0._wp, wp)
            else
              do t = 1, 3
                v_jets(t) = sum(setup%quad_trials(t,i,j,:)*vector)
              end do
            end if
            call evaluate_potential_closure(point, jets, gradient, v_jets, force, velocity, density, pressure, stress, &
              flux, source, status)
            if (status /= NEUTRAL_OK) return
            if (project_pencil) then
              term = lambda*flux(1)+ii*real(setup%m_mode, wp)*flux(4)+source(1)+source(2)
              do b = 1, nt
                S(b,jj) = S(b,jj)+setup%volume(i,j)*(setup%quad_trials(1,i,j,b)*term- &
                  setup%quad_trials(2,i,j,b)*flux(2)-setup%quad_trials(3,i,j,b)*flux(3))
              end do
            end if
            ! Delta p/H = V + xi.grad log u^t, xi = Q W/s (gauge invariant; zero for pure gauge).
            potential(i,j,jj) = v_jets(1)
            lagrangian(i,j,jj) = v_jets(1)+sum(flux*point%geometry%grad_log_ut)/(point%enthalpy*point%s)
          end do
        end do
      end do
    end subroutine project_pointwise

    ! Eigenvalue of the pencil and the requested diagnostics.
    subroutine finish_evaluation()
      allocate(vector(nt))
      if (present(value_domega)) then
        call smallest_qnm_eigenvalue(S, setup%gram, value, vector, local_isolation, status, &
          pencil_dlambda=dS, value_domega=value_domega)
      else
        call smallest_qnm_eigenvalue(S, setup%gram, value, vector, local_isolation, status)
      end if
      if (status /= NEUTRAL_OK) return
      if (present(pencil)) pencil = S
      if (present(pencil_dlambda)) call move_alloc(dS, pencil_dlambda)
      if (present(pencil_dlambda2)) call move_alloc(d2S, pencil_dlambda2)
      if (present(isolation)) isolation = local_isolation
      if (present(reduced_residual)) reduced_residual = norm2(abs(matmul(S, vector)))/ &
        (sqrt(sum(abs(S)**2))*norm2(abs(vector)))
      if (present(lagrangian_ratio)) then
        if (form_route) then
          combined_metric = matmul(solutions, vector)
          call project_pointwise(reshape(combined_metric, [n,1]), .false.)
          if (status /= NEUTRAL_OK) return
          ratio_weights = [(1._wp, 0._wp)]
        else
          ratio_weights = vector
        end if
        lagrangian_max = 0._wp; potential_max = 0._wp
        do j = 1, n_mu
          do i = 1, n_q
            lagrangian_max = max_or_nan([lagrangian_max, abs(sum(lagrangian(i,j,:)*ratio_weights))])
            potential_max = max(potential_max, abs(sum(potential(i,j,:)*ratio_weights)))
          end do
        end do
        lagrangian_ratio = lagrangian_max/max(potential_max, tiny(1._wp))
      end if
      if (present(coefficients)) coefficients = vector
      if (present(metric)) then
        if (allocated(combined_metric)) then
          call move_alloc(combined_metric, metric)
        else
          metric = matmul(solutions, vector)
        end if
      end if
      status = NEUTRAL_OK
    end subroutine finish_evaluation

    subroutine grid_point(i, j)
      integer, intent(in) :: i, j

      call potential_grid_point(setup, i, j, lambda, point, status)
    end subroutine grid_point

    subroutine quadrature_point(i, j)
      integer, intent(in) :: i, j

      call potential_quadrature_point(setup, i, j, lambda, point, status)
    end subroutine quadrature_point
  end subroutine evaluate_potential_qnm

  ! Native fluid point for admission and regular stress. The density source is assembled from density_rhs.
  subroutine potential_grid_point(setup, i, j, lambda, point, status, poles, projectors, pole_count)
    type(potential_qnm_setup), intent(in) :: setup
    integer, intent(in) :: i, j
    complex(wp), intent(in) :: lambda
    type(potential_point), intent(out) :: point
    integer, intent(out) :: status
    real(wp), intent(out), optional :: poles(3)
    complex(wp), intent(out), optional :: projectors(4,4,3)
    integer, intent(out), optional :: pole_count

    call prepare_potential_point(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), setup%Omega, &
      setup%m_mode, lambda, setup%e(i,j), setup%p(i,j), setup%cs2(i,j), point, status, poles, projectors, pole_count)
    point%geometry%density_response = 0._wp
  end subroutine potential_grid_point

  ! Surface product point for the regular stress per unit e+p: the V stress is linear in e+p and the matter stress is
  ! e+p times terms in p/(e+p) (stationary_metric_mod.f90 trace_reversed_stress); the density source is point_density.
  subroutine potential_surface_point(setup, index, lambda, point, status, poles, projectors, pole_count)
    type(potential_qnm_setup), intent(in) :: setup
    integer, intent(in) :: index
    complex(wp), intent(in) :: lambda
    type(potential_point), intent(out) :: point
    integer, intent(out) :: status
    real(wp), intent(out), optional :: poles(3)
    complex(wp), intent(out), optional :: projectors(4,4,3)
    integer, intent(out), optional :: pole_count
    real(wp) :: x

    x = setup%point_x(index)
    call prepare_potential_point(setup%grid%r_e*x/(1._wp-x), setup%grid%mu(setup%point_ray(index)), &
      setup%point_q(:,:,index), setup%Omega, setup%m_mode, lambda, 1._wp-setup%point_ratio(index), &
      setup%point_ratio(index), 1._wp, point, status, poles, projectors, pole_count)
    point%geometry%density_response = 0._wp
  end subroutine potential_surface_point

  ! Potential point at quadrature node (i,j).
  subroutine potential_quadrature_point(setup, i, j, lambda, point, status, poles, projectors, pole_count)
    type(potential_qnm_setup), intent(in) :: setup
    integer, intent(in) :: i, j
    complex(wp), intent(in) :: lambda
    type(potential_point), intent(out) :: point
    integer, intent(out) :: status
    real(wp), intent(out), optional :: poles(3)
    complex(wp), intent(out), optional :: projectors(4,4,3)
    integer, intent(out), optional :: pole_count

    call prepare_potential_point(setup%grid%r_e*setup%x(i,j)/(1._wp-setup%x(i,j)), setup%grid%mu(j), &
      setup%q(:,:,i,j), setup%Omega, setup%m_mode, lambda, setup%qe(i,j), setup%qp(i,j), setup%qcs2(i,j), point, &
      status, poles, projectors, pole_count)
  end subroutine potential_quadrature_point

  ! Matter block and the regular, unphased V source from the unit metric jets and gradients of qnm_node_block, at
  ! radius r on the ray mu with trial jets trials(:,trial) (value, d_r, d_theta).
  subroutine potential_node_sources(setup, r, mu, trials, point, unit_jets, unit_gradient, matter, sources, status)
    type(potential_qnm_setup), intent(in) :: setup
    real(wp), intent(in) :: r, mu, trials(:,:)
    type(potential_point), intent(in) :: point
    complex(wp), intent(in) :: unit_jets(6,10,10,6), unit_gradient(4,4,4,10,6)
    complex(wp), intent(out) :: matter(10,10,6), sources(:,:)
    integer, intent(out) :: status
    complex(wp), parameter :: zero_jets(6,10) = (0._wp, 0._wp), zero_gradient(4,4,4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero_potential(3) = (0._wp, 0._wp)
    complex(wp) :: force(4), velocity(4), density, pressure, stress(4,4), flux(4), source(2), v_jets(3)
    real(wp) :: eight_pi
    integer :: k, t, jj

    eight_pi = 8._wp*acos(-1._wp)
    do t = 1, 6
      do k = 1, 10
        call evaluate_potential_closure(point, unit_jets(:,:,k,t), unit_gradient(:,:,:,k,t), zero_potential, &
          force, velocity, density, pressure, stress, flux, source, status)
        if (status /= NEUTRAL_OK) return
        call helicity_components(r, mu, -eight_pi*stress, matter(:,k,t))
      end do
    end do
    do jj = 1, setup%nt
      v_jets = cmplx(trials(:,jj), 0._wp, wp)
      call evaluate_potential_closure(point, zero_jets, zero_gradient, v_jets, force, velocity, density, &
        pressure, stress, flux, source, status)
      if (status /= NEUTRAL_OK) return
      call helicity_components(r, mu, eight_pi*stress, sources(:,jj))
    end do
  end subroutine potential_node_sources

  ! Weak-form integrand of R30 at a quadrature point from the metric jets (chi included), their gradient and the
  ! V jets: term = lambda F_t + i m F_phi + source(1) + source(2) and the flux F = H Q W. The pointwise quadrature of
  ! evaluate_potential_qnm keeps the same lines in place: moved here they change its rounding.
  subroutine potential_weak_terms(point, jets, gradient, v_jets, term, flux, status)
    type(potential_point), intent(in) :: point
    complex(wp), intent(in) :: jets(6,10), gradient(4,4,4), v_jets(3)
    complex(wp), intent(out) :: term, flux(4)
    integer, intent(out) :: status
    complex(wp) :: force(4), velocity(4), density, pressure, stress(4,4), source(2)

    call evaluate_potential_closure(point, jets, gradient, v_jets, force, velocity, density, pressure, stress, &
      flux, source, status)
    if (status /= NEUTRAL_OK) return
    term = point%lambda*flux(1)+ii*real(point%m_mode, wp)*flux(4)+source(1)+source(2)
  end subroutine potential_weak_terms

  ! Exact coefficient form of the metric evaluation (records/qnm/il_phase1.md). Vacuum node blocks A0 + l A1 + l^2 A2
  ! by vacuum_node_terms on the node blocks packed as one block row, each unit jet sampled by its degree in
  ! lambda (t = 4..6 constant, t = 2, 3 linear, t = 1 quadratic); at every fluid
  ! grid node the matter block and the right-hand sides times chi, at every quadrature node the weak-form maps of
  ! the unit u jets t = 1..3 and of the unit V jets, each as polynomial part + sum_k residue_k/(s-pole_k). A residue
  ! is the map at the pole frequency with Q = P_k minus the same with Q = 0 (the closure is affine in Q); the
  ! polynomial part comes from s = i c for sources and s = i c, -i c for weak maps, c = max(1, kappa).
  ! The pole identities follow from the coded closure (wolfram/egal_il_setup_guards.wl, sections 2 and 3).
  ! Point admission at all three sample frequencies and finiteness of stored terms are required.
  subroutine prepare_potential_form(setup, status, prefix_only)
    type(potential_qnm_setup), intent(inout) :: setup
    integer, intent(out) :: status
    logical, intent(in), optional :: prefix_only
    complex(wp), parameter :: probe = (1._wp, 0._wp), zero_inverse(4,4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero_jets(6,10) = (0._wp, 0._wp), zero_gradient(4,4,4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero_potential(3) = (0._wp, 0._wp)
    complex(wp), parameter :: sample_s(3) = [(0._wp, 1._wp), (0._wp, -1._wp), (0._wp, 2._wp)]
    type(potential_point) :: point, sample
    complex(wp), allocatable :: sources(:,:), free_sources(:,:)
    complex(wp) :: projectors(4,4,3), lambda, lambdas(3), block(10,10,6), unit_jets(6,10,10,6)
    complex(wp) :: unit_gradient(4,4,4,10,6), matter(10,10,6), free_matter(10,10,6), units(6,10,30)
    complex(wp) :: gradients(4,4,4,30), maps(3,33), free_maps(3,33), residues(3,33,3), poly(3,33,3), slope(3,33)
    real(wp) :: poles(3), c, gap, x_point
    integer :: n_s, n_mu, n_q, nt, i, j, np, pole_count, n_points, index

    status = NEUTRAL_BAD_INPUT
    setup%coefficient_form = .false.
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt; n_q = size(setup%quad_fluid,1)
    call qnm_radial_blocks(n_s, n_mu, setup%powers, setup%block_first)
    call vacuum_node_terms(setup%grid, setup%mass, setup%m_mode, setup%vacuum_terms, gap, status)
    if (status /= NEUTRAL_OK) return
    allocate(setup%grid_poles(3,n_s,n_mu), setup%quad_poles(3,n_q,n_mu), setup%matter_terms(10,10,3,4,n_s,n_mu), &
      setup%rhs_terms(10,nt,4,n_s,n_mu), setup%weak_terms(3,33,5,n_q,n_mu), setup%stencil_first(n_q,n_mu), &
      setup%stencil_weights(2*n_order+3,n_q,n_mu), sources(10,nt), free_sources(10,nt))
    allocate(setup%grid_admission(2,n_s,n_mu), setup%quad_admission(2,n_q,n_mu))
    setup%grid_poles = 0._wp; setup%quad_poles = 0._wp; setup%matter_terms = 0._wp; setup%rhs_terms = 0._wp
    setup%weak_terms = 0._wp; setup%stencil_first = 1; setup%stencil_weights = 0._wp
    np = -1
    do j = 1, n_mu
      do i = 2, n_s-1
        if (.not. setup%fluid(i,j)) cycle
        call grid_node(i, j)
        if (status /= NEUTRAL_OK) return
      end do
    end do
    if (allocated(setup%point_x) .and. np > 0) then
      n_points = size(setup%point_x)
      allocate(setup%point_poles(3,n_points), setup%point_admission(2,n_points), &
        setup%point_matter(10,10,3,4,n_points), setup%point_rhs(10,nt,4,n_points))
      setup%point_poles = 0._wp; setup%point_admission = 0._wp; setup%point_matter = 0._wp; setup%point_rhs = 0._wp
      do index = 1, n_points
        x_point = setup%point_x(index)
        call source_node(index, 0, 0, setup%grid%r_e*x_point/(1._wp-x_point), setup%grid%mu(setup%point_ray(index)), &
          x_point, setup%point_trials(:,:,index), setup%point_matter(:,:,:,:,index), setup%point_rhs(:,:,:,index), &
          setup%point_poles(:,index), setup%point_admission(:,index))
        if (status /= NEUTRAL_OK) return
      end do
    end if
    do j = 1, n_mu
      do i = 1, n_q
        if (.not. setup%quad_fluid(i,j)) cycle
        call quadrature_node(i, j)
        if (status /= NEUTRAL_OK) return
        call interp_stencil(setup%grid%s, setup%x(i,j), setup%stencil_first(i,j), setup%stencil_weights(:,i,j))
      end do
    end do
    setup%poles = max(np, 0)
    setup%coefficient_gap = gap
    status = NEUTRAL_DEGENERATE
    if (np < 1) return
    call prepare_cowling_compression(setup, prefix_only)
    setup%coefficient_form = .true.
    status = NEUTRAL_OK

  contains

    ! Poles and projectors at a node (probe lambda = 1 is admitted at every node); the pole count is uniform.
    subroutine node_poles(found)
      integer, intent(in) :: found
      real(wp) :: left, right, limit, roundoff

      status = NEUTRAL_DEGENERATE
      if (found == 0) return
      if (np < 0) np = found
      if (found /= np) return
      c = max(1._wp, sqrt(point%kappa2))
      left = aimag(node_lambda(cmplx(minval(poles(:np)), 0._wp, wp)))
      right = aimag(node_lambda(cmplx(maxval(poles(:np)), 0._wp, wp)))
      setup%pole_hull(1) = min(setup%pole_hull(1), left)
      setup%pole_hull(2) = max(setup%pole_hull(2), right)
      limit = max(maxval(abs(poles(:np))), sqrt(point%kappa2)+node_clearance)
      left = aimag(node_lambda(cmplx(-limit, 0._wp, wp)))
      right = aimag(node_lambda(cmplx(limit, 0._wp, wp)))
      roundoff = 8._wp*spacing(max(1._wp, abs(left), abs(right)))
      setup%clearance_edges(1) = min(setup%clearance_edges(1), left-roundoff)
      setup%clearance_edges(2) = max(setup%clearance_edges(2), right+roundoff)
      status = NEUTRAL_OK
    end subroutine node_poles

    complex(wp) function node_lambda(s)
      complex(wp), intent(in) :: s

      node_lambda = ii*s/point%geometry%u(1)-ii*real(setup%m_mode, wp)*setup%Omega
    end function node_lambda

    subroutine grid_node(i, j)
      integer, intent(in) :: i, j

      call source_node(0, i, j, setup%grid%r(i), setup%grid%mu(j), setup%grid%s(i), setup%trial_jets(:,i,j,:), &
        setup%matter_terms(:,:,:,:,i,j), setup%rhs_terms(:,:,:,i,j), setup%grid_poles(:,i,j), setup%grid_admission(:,i,j))
    end subroutine grid_node

    ! Matter block and right-hand sides of one source point in pole form: grid node (i,j) for index 0, else surface
    ! product point index; the pole hull and clearance edges come from the grid nodes.
    subroutine source_node(index, i, j, r, mu, s_node, trials, matter_terms, rhs_terms, node_pole_values, admission)
      integer, intent(in) :: index, i, j
      real(wp), intent(in) :: r, mu, s_node, trials(:,:)
      complex(wp), intent(inout) :: matter_terms(:,:,:,:), rhs_terms(:,:,:)
      real(wp), intent(inout) :: node_pole_values(:), admission(:)
      complex(wp) :: denominator
      integer :: k, x, t, column, row

      call node_point(index, i, j, probe, point, poles, projectors, pole_count)
      if (status /= NEUTRAL_OK) return
      if (index == 0) then
        call node_poles(pole_count)
      else
        status = NEUTRAL_DEGENERATE
        if (pole_count /= np) return
        c = max(1._wp, sqrt(point%kappa2))
        status = NEUTRAL_OK
      end if
      if (status /= NEUTRAL_OK) return
      node_pole_values = poles
      admission = [point%geometry%u(1), point%kappa2]
      do k = 1, np
        lambda = node_lambda(cmplx(poles(k), 0._wp, wp))
        call matter_units(point, s_node, lambda)
        if (status /= NEUTRAL_OK) return
        sample = point
        sample%lambda = lambda; sample%s = poles(k); sample%inverse = projectors(:,:,k)
        call potential_node_sources(setup, r, mu, trials, sample, unit_jets, unit_gradient, matter, sources, status)
        if (status /= NEUTRAL_OK) return
        sample%inverse = zero_inverse
        call potential_node_sources(setup, r, mu, trials, sample, unit_jets, unit_gradient, free_matter, &
          free_sources, status)
        if (status /= NEUTRAL_OK) return
        matter_terms(:,:,:,1+k) = matter(:,:,1:3)-free_matter(:,:,1:3)
        rhs_terms(:,:,1+k) = sources-free_sources
      end do
      do x = 1, 3
        lambda = node_lambda(c*sample_s(x))
        call node_point(index, i, j, lambda, sample)
        if (status /= NEUTRAL_OK) return
        if (x > 1) cycle
        call matter_units(sample, s_node, lambda)
        if (status /= NEUTRAL_OK) return
        call potential_node_sources(setup, r, mu, trials, sample, unit_jets, unit_gradient, matter, sources, status)
        if (status /= NEUTRAL_OK) return
        do k = 1, np
          denominator = sample%s-poles(k)
          ! Preserve the scalar complex division of the original matter fit.
          do t = 1, 3
            do column = 1, 10
              !GCC$ novector
              !GCC$ unroll 1
              do row = 1, 10
                matter(row,column,t) = matter(row,column,t)-matter_terms(row,column,t,1+k)/denominator
              end do
            end do
          end do
          sources = sources-rhs_terms(:,:,1+k)/(sample%s-poles(k))
        end do
        matter_terms(:,:,:,1) = matter(:,:,1:3)
        rhs_terms(:,:,1) = sources
      end do
      status = NEUTRAL_DEGENERATE
      if (.not. all(ieee_is_finite(real(matter_terms, wp))) .or. .not. all(ieee_is_finite(aimag(matter_terms)))) return
      if (.not. all(ieee_is_finite(real(rhs_terms, wp))) .or. .not. all(ieee_is_finite(aimag(rhs_terms)))) return
      status = NEUTRAL_OK
    end subroutine source_node

    subroutine node_point(index, i, j, lambda, at, pole_values, projector_values, count)
      integer, intent(in) :: index, i, j
      complex(wp), intent(in) :: lambda
      type(potential_point), intent(out) :: at
      real(wp), intent(out), optional :: pole_values(3)
      complex(wp), intent(out), optional :: projector_values(4,4,3)
      integer, intent(out), optional :: count

      if (index == 0) then
        call potential_grid_point(setup, i, j, lambda, at, status, pole_values, projector_values, count)
      else
        call potential_surface_point(setup, index, lambda, at, status, pole_values, projector_values, count)
      end if
    end subroutine node_point

    ! Unit metric jets and gradients t = 1..3 at s_node; t = 4..6 carry no matter (second jets only).
    subroutine matter_units(at, s_node, lambda)
      type(potential_point), intent(in) :: at
      real(wp), intent(in) :: s_node
      complex(wp), intent(in) :: lambda

      call qnm_node_block(at%geometry, s_node, setup%grid%r_e, setup%mass, lambda, setup%m_mode, block, &
        status, unit_jets=unit_jets, unit_gradient=unit_gradient, skip_rows=.true., max_jet=3)
      unit_jets(:,:,:,4:6) = 0._wp; unit_gradient(:,:,:,:,4:6) = 0._wp
    end subroutine matter_units

    subroutine quadrature_node(i, j)
      integer, intent(in) :: i, j
      complex(wp) :: denominator
      integer :: k, x, column, row

      call potential_quadrature_point(setup, i, j, probe, point, status, poles, projectors, pole_count)
      if (status /= NEUTRAL_OK) return
      call node_poles(pole_count)
      if (status /= NEUTRAL_OK) return
      setup%quad_poles(:,i,j) = poles
      setup%quad_admission(:,i,j) = [point%geometry%u(1), point%kappa2]
      do k = 1, np
        lambda = node_lambda(cmplx(poles(k), 0._wp, wp))
        call unit_rows(point, i, j, lambda)
        if (status /= NEUTRAL_OK) return
        sample = point
        sample%lambda = lambda; sample%s = poles(k); sample%inverse = projectors(:,:,k)
        call weak_maps(sample, maps)
        if (status /= NEUTRAL_OK) return
        sample%inverse = zero_inverse
        call weak_maps(sample, free_maps)
        if (status /= NEUTRAL_OK) return
        residues(:,:,k) = maps-free_maps
      end do
      do x = 1, 3
        lambdas(x) = node_lambda(c*sample_s(x))
        call potential_quadrature_point(setup, i, j, lambdas(x), sample, status)
        if (status /= NEUTRAL_OK) return
        if (x > 2) cycle
        call unit_rows(sample, i, j, lambdas(x))
        if (status /= NEUTRAL_OK) return
        call weak_maps(sample, maps)
        if (status /= NEUTRAL_OK) return
        do k = 1, np
          denominator = sample%s-poles(k)
          ! Preserve the scalar complex division of the original weak fit.
          do column = 1, 33
            !GCC$ novector
            !GCC$ unroll 1
            do row = 1, 3
              maps(row,column) = maps(row,column)-residues(row,column,k)/denominator
            end do
          end do
        end do
        poly(:,:,x) = maps
      end do
      slope = (poly(:,:,2)-poly(:,:,1))/(lambdas(2)-lambdas(1))
      setup%weak_terms(:,:,1,i,j) = poly(:,:,1)-slope*lambdas(1)
      setup%weak_terms(:,:,2,i,j) = slope
      setup%weak_terms(:,:,3:2+np,i,j) = residues(:,:,1:np)
      status = NEUTRAL_DEGENERATE
      if (.not. all(ieee_is_finite(real(setup%weak_terms(:,:,:,i,j), wp))) .or. &
          .not. all(ieee_is_finite(aimag(setup%weak_terms(:,:,:,i,j))))) return
      status = NEUTRAL_OK
    end subroutine quadrature_node

    ! Metric jets (t = 1..3, second jets dropped as in the pointwise quadrature) and gradients of the unit u jets.
    subroutine unit_rows(at, i, j, lambda)
      type(potential_point), intent(in) :: at
      integer, intent(in) :: i, j
      complex(wp), intent(in) :: lambda
      complex(wp) :: rows(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4)
      integer :: k, t

      call qnm_node_block(at%geometry, setup%x(i,j), setup%grid%r_e, setup%mass, lambda, setup%m_mode, block, &
        status, unit_jets=unit_jets, skip_rows=.true., max_jet=3)
      if (status /= NEUTRAL_OK) return
      do t = 1, 3
        do k = 1, 10
          units(:,:,(t-1)*10+k) = unit_jets(:,:,k,t)
          units(4:6,:,(t-1)*10+k) = 0._wp
          call evaluate_qnm_metric_rows(at%geometry, lambda, setup%m_mode, units(:,:,(t-1)*10+k), rows, ricci, &
            lorenz, lorenz_gradient, gradients(:,:,:,(t-1)*10+k), status, gradient_only=.true.)
          if (status /= NEUTRAL_OK) return
        end do
      end do
    end subroutine unit_rows

    ! (term, flux_r, flux_theta) of the 30 unit u jets of unit_rows and of the 3 unit V jets.
    subroutine weak_maps(at, outputs)
      type(potential_point), intent(in) :: at
      complex(wp), intent(out) :: outputs(3,33)
      complex(wp) :: term, flux(4), v_jets(3)
      integer :: o, b

      do o = 1, 30
        call potential_weak_terms(at, units(:,:,o), gradients(:,:,:,o), zero_potential, term, flux, status)
        if (status /= NEUTRAL_OK) return
        outputs(:,o) = [term, flux(2), flux(3)]
      end do
      do b = 1, 3
        v_jets = 0._wp; v_jets(b) = 1._wp
        call potential_weak_terms(at, zero_jets, zero_gradient, v_jets, term, flux, status)
        if (status /= NEUTRAL_OK) return
        outputs(:,30+b) = [term, flux(2), flux(3)]
      end do
    end subroutine weak_maps
  end subroutine prepare_potential_form

  ! Project the affine and corotation terms exactly and the inertial residues onto the paired disk basis.
  subroutine prepare_cowling_compression(setup, prefix_only)
    type(potential_qnm_setup), intent(inout) :: setup
    logical, intent(in), optional :: prefix_only
    integer, parameter :: batch = 96
    real(wp), parameter :: tolerance = 1.e-14_wp
    complex(wp), allocatable :: weighted(:,:), residues(:,:)
    complex(wp) :: integral(setup%nt,setup%nt), output(3,setup%nt), mapping(3,3)
    complex(wp) :: unit_pole, square_pole, mapped_pole, coefficient
    real(wp) :: trial(3,setup%nt), ut, t, a, center, half, extent, radius(2), rate(2)
    integer :: i, j, k, n, order, n_pending, component, nterms, pairs(2)

    if (allocated(setup%cowling_terms)) then
      if (size(setup%cowling_terms,2) == setup%cowling_full_terms) return
      deallocate(setup%cowling_terms)
    end if
    n = setup%nt
    center = 0.5_wp*sum(setup%pole_hull)+real(setup%m_mode,wp)*setup%Omega
    half = 0.5_wp*(setup%pole_hull(2)-setup%pole_hull(1))
    nterms = 3
    if (half > 0._wp) then
      extent = 1._wp+node_clearance/half
      radius(1) = half/(half+node_clearance+sqrt(node_clearance*(2._wp*half+node_clearance)))
      ! The exterior bounds hold at these extents and improve as clearance increases (paired_disk.wl).
      a = 0._wp
      rate(1) = radius(1)**2
      if (extent >= 1.05204_wp) then
        a = 0.264_wp; rate(1) = 0.305_wp
      else if (extent >= 1.01419_wp) then
        a = 0.402_wp; rate(1) = 0.439_wp
      end if
      ! An ellipse of constant disk radius lies within its semiminor axis of the pole segment.
      radius(2) = half/(node_clearance+abs(cmplx(half,node_clearance,wp)))
      t = radius(2)**2
      rate(2) = (t+a)/(1._wp+a*t)
      pairs = max(1, ceiling(log(tolerance*(1._wp-radius)/2._wp)/log(max(rate,tiny(1._wp)))))
      setup%cowling_exterior_terms = 4+2*pairs(1)
      nterms = max(setup%cowling_exterior_terms, 4+2*pairs(2))
      setup%cowling_full_terms = nterms
      if (present(prefix_only)) then
        if (prefix_only) nterms = setup%cowling_exterior_terms
      end if
      setup%cowling_map = a
      allocate(residues(n*n,batch), weighted(batch,nterms-3))
    end if
    a = setup%cowling_map
    allocate(setup%cowling_terms(n*n,nterms))
    setup%cowling_terms = 0._wp
    n_pending = 0
    do j = 1, size(setup%quad_fluid,2)
      do i = 1, size(setup%quad_fluid,1)
        if (.not. setup%quad_fluid(i,j)) cycle
        trial = setup%quad_trials(:,i,j,:)
        ut = setup%quad_admission(1,i,j)
        do k = 1, 2+setup%poles
          mapping = setup%weak_terms(:,31:33,k,i,j)
          if (k > 2) mapping = mapping/ut
          output = matmul(mapping,trial)
          integral = 0._wp
          call add_potential_weak_projection(trial, setup%volume(i,j), output, integral)
          component = min(k, 3)
          if (k > 2) then
            if (setup%quad_poles(k-2,i,j) /= 0._wp) component = 0
          end if
          if (component > 0) then
            setup%cowling_terms(:,component) = setup%cowling_terms(:,component)+reshape(integral,[n*n])
          else
            t = (setup%quad_poles(k-2,i,j)/ut-center)/half
            t = max(-1._wp,min(1._wp,t))
            unit_pole = cmplx(t,sqrt((1._wp-t)*(1._wp+t)),wp)
            square_pole = unit_pole**2
            mapped_pole = (square_pole-a)/(1._wp-a*square_pole)
            coefficient = (1._wp-a*a)/(1._wp-a*square_pole)
            n_pending = n_pending+1
            residues(:,n_pending) = reshape(integral,[n*n])
            weighted(n_pending,1) = 1._wp
            do order = 1, (nterms-4)/2
              weighted(n_pending,2*order) = 2._wp*real(coefficient,wp)
              weighted(n_pending,2*order+1) = 2._wp*real(unit_pole*coefficient,wp)
              coefficient = coefficient*mapped_pole
            end do
            if (n_pending == batch) call accumulate_batch()
          end if
        end do
      end do
    end do
    if (n_pending > 0) call accumulate_batch()

  contains

    subroutine accumulate_batch()
      call zgemm('N', 'N', n*n, nterms-3, n_pending, (1._wp,0._wp), residues, n*n, weighted, batch, &
        (1._wp,0._wp), setup%cowling_terms(:,4:), n*n)
      n_pending = 0
    end subroutine accumulate_batch
  end subroutine prepare_cowling_compression

  ! Apply the same coefficient matrices to the value and the requested lambda derivatives.
  subroutine evaluate_cowling_compression(setup, lambda, S, dS, d2S)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: lambda
    complex(wp), allocatable, intent(out) :: S(:,:)
    complex(wp), allocatable, intent(out), optional :: dS(:,:), d2S(:,:)
    complex(wp) :: y, z, sroot, q, q1, q2, g, g1, g2, v, v1, v2, b, b1, b2, u, u1, u2, a
    complex(wp) :: even(0:2), odd(0:2), pole
    ! Keep the weight leading dimension identical whether or not the full series has been built.
    complex(wp) :: weights(setup%cowling_full_terms,0:2), pencil(setup%nt**2,0:2)
    real(wp) :: half, side
    integer :: n, nterms, term, jets

    n = setup%nt
    nterms = size(setup%cowling_terms,2)
    jets = 1
    if (present(dS)) jets = 2
    if (present(d2S)) jets = 3
    pole = 1._wp/(-ii*lambda+real(setup%m_mode,wp)*setup%Omega)
    weights(1,:) = [(1._wp,0._wp),(0._wp,0._wp),(0._wp,0._wp)]
    weights(2,:) = [lambda,(1._wp,0._wp),(0._wp,0._wp)]
    weights(3,:) = [pole,ii*pole**2,-2._wp*pole**3]
    if (nterms > 3) then
      half = 0.5_wp*(setup%pole_hull(2)-setup%pole_hull(1))
      y = -ii*lambda-0.5_wp*sum(setup%pole_hull)
      if (abs(real(y,wp)) >= half+node_clearance) then
        nterms = setup%cowling_exterior_terms
      else if (nterms < setup%cowling_full_terms) then
        call prepare_cowling_compression(setup)
        nterms = size(setup%cowling_terms,2)
      end if
      side = sign(1._wp,real(y,wp))
      z = side*y/half
      sroot = sqrt(z-1._wp)*sqrt(z+1._wp)
      g = side/(half*sroot)
      q = side/(z+sroot)
      g1 = -y*g**3
      g2 = -g**3+3._wp*y*y*g**5
      q1 = -q*g
      q2 = q*(g*g-g1)
      a = setup%cowling_map
      v = q*q
      v1 = 2._wp*q*q1
      v2 = 2._wp*(q1*q1+q*q2)
      b = 1._wp/(1._wp-a*v)
      b1 = a*b*b*v1
      b2 = a*b*b*v2+2._wp*a*a*b**3*v1*v1
      u = (v-a)*b
      u1 = (1._wp-a*a)*b*b*v1
      u2 = (1._wp-a*a)*(b*b*v2+2._wp*a*b**3*v1*v1)
      weights(4,:) = [-g,ii*g1,g2]
      even = [g*b,g1*b+g*b1,g2*b+2._wp*g1*b1+g*b2]
      do term = 5, nterms, 2
        odd = [q*even(0),q1*even(0)+q*even(1),q2*even(0)+2._wp*q1*even(1)+q*even(2)]
        weights(term,:) = [even(0),-ii*even(1),-even(2)]
        weights(term+1,:) = [odd(0),-ii*odd(1),-odd(2)]
        even = [u*even(0),u1*even(0)+u*even(1),u2*even(0)+2._wp*u1*even(1)+u*even(2)]
      end do
    end if
    call zgemm('N', 'N', n*n, jets, nterms, (1._wp,0._wp), setup%cowling_terms, n*n, weights, size(weights,1), &
      (0._wp,0._wp), pencil, n*n)
    S = reshape(pencil(:,0),[n,n])
    if (present(dS)) dS = reshape(pencil(:,1),[n,n])
    if (present(d2S)) d2S = reshape(pencil(:,2),[n,n])
  end subroutine evaluate_cowling_compression

  subroutine add_potential_weak_projection(trial, volume, outputs, S)
    real(wp), intent(in) :: trial(:,:), volume
    complex(wp), intent(in) :: outputs(:,:)
    complex(wp), intent(inout) :: S(:,:)
    integer :: jj

    do jj = 1, size(S,2)
      S(:,jj) = S(:,jj)+volume*(trial(1,:)*outputs(1,jj)-trial(2,:)*outputs(2,jj)-trial(3,:)*outputs(3,jj))
    end do
  end subroutine add_potential_weak_projection

  ! At the admitted grid_s and quad_s, evaluate the metric sources B/chi; the node blocks N (closure_terms) and
  ! A = J N, including the boundary and surface rows, are formed per assembly window while A is factored once.
  ! Solve for U, then U' and U'' as requested, subtracting operator-derivative products from each differentiated RHS.
  ! Project S = D + chi C U and its jets using the quadrature maps and the product rule.
  ! The Cowling restriction evaluates D and its jets alone.
  subroutine evaluate_potential_form(setup, lambda, grid_s, quad_s, S, solutions, status, rcond, band_residual, &
      grid_slope, quad_slope, dS, metric_factorizations, d2S, cowling)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: lambda, grid_s(:,:), quad_s(:,:)
    complex(wp), allocatable, intent(out) :: S(:,:), solutions(:,:)
    integer, intent(out) :: status
    real(wp), intent(out), optional :: rcond, band_residual
    complex(wp), intent(in), optional :: grid_slope(:,:), quad_slope(:,:)
    complex(wp), allocatable, intent(out), optional :: dS(:,:), d2S(:,:)
    integer, intent(out), optional :: metric_factorizations
    logical, intent(in), optional :: cowling
    integer, parameter :: chunk = 256
    complex(wp), allocatable :: u_jets(:,:,:,:,:), field(:,:,:,:), y(:,:), outputs(:,:,:)
    complex(wp), allocatable :: sources(:,:)
    complex(wp), allocatable :: dsolution(:,:), du_jets(:,:,:,:,:), dy(:,:), dsources(:,:)
    complex(wp), allocatable :: d2solution(:,:), d2u_jets(:,:,:,:,:), d2y(:,:), d2sources(:,:)
    complex(wp), allocatable :: f_grid(:,:,:), df_grid(:,:,:), d2f_grid(:,:,:), surface_dmatter(:,:,:,:,:,:)
    complex(wp), allocatable :: surface_u_jets(:,:,:,:,:), surface_du_jets(:,:,:,:,:), surface_field(:,:,:,:)
    integer, allocatable :: closure_width(:,:), jet_first(:), jet_last(:)
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    real(wp), allocatable :: operand(:,:,:,:), projection(:,:,:,:)
    complex(wp) :: f(3), chi, maps(3,33)
    complex(wp) :: df(3), dmaps(3,33)
    complex(wp) :: d2f(3), d2maps(3,33)
    real(wp) :: residual, local_rcond, phase, omega_real, nearest_pole, weights(3)
    integer :: n_s, n_mu, nt, n, np, i, j, k, t, jj, first, last, row, band, factorizations, map_first, map_last
    integer :: n_q, i0, chunk_row, chunk_width, order, last_order, plane
    logical :: with_derivative, with_second, with_metric, projected_cowling
    logical :: mixed_nodes(setup%grid%n_s,setup%grid%n_mu)

    status = NEUTRAL_BAD_INPUT
    if (present(metric_factorizations)) metric_factorizations = 0
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt; np = setup%poles
    n = qnm_unknown_index(n_mu, setup%powers, 10, n_s, n_mu)
    with_derivative = present(dS)
    with_second = present(d2S)
    if (with_second .and. .not. with_derivative) return
    with_metric = .true.
    if (present(cowling)) with_metric = .not. cowling
    map_first = merge(1, 31, with_metric)
    if (with_metric) then
      ! Matter pole factors per node (closure_terms adds the matter to the vacuum rows at lambda) and the unphased
      ! sources divided by chi.
      allocate(solutions(n,nt), sources(10,nt), f_grid(np,n_s,n_mu))
      solutions = 0._wp
      if (with_derivative) then
        allocate(dsolution(n,nt), dsources(10,nt), df_grid(np,n_s,n_mu))
        dsolution = 0._wp
      end if
      if (with_second) then
        allocate(d2solution(n,nt), d2sources(10,nt), d2f_grid(np,n_s,n_mu))
        d2solution = 0._wp
      end if
      do j = 1, n_mu
        do i = 2, n_s-1
          if (.not. setup%fluid(i,j) .and. all(setup%density_rhs(:,:,i,j) == 0._wp)) cycle
          sources = 0._wp
          if (with_derivative) dsources = 0._wp
          if (with_second) d2sources = 0._wp
          if (setup%fluid(i,j)) then
            f(1:np) = 1._wp/(grid_s(i,j)-setup%grid_poles(1:np,i,j))
            if (.not. all(ieee_is_finite(real(f(1:np), wp))) .or. .not. all(ieee_is_finite(aimag(f(1:np))))) return
            f_grid(:,i,j) = f(1:np)
            sources = setup%rhs_terms(:,:,1,i,j)
            do k = 1, np
              sources = sources+f(k)*setup%rhs_terms(:,:,1+k,i,j)
            end do
            if (with_derivative) then
              df_grid(:,i,j) = -grid_slope(i,j)*f(1:np)**2
              do k = 1, np
                dsources = dsources+df_grid(k,i,j)*setup%rhs_terms(:,:,1+k,i,j)
              end do
            end if
            if (with_second) then
              d2f_grid(:,i,j) = 2._wp*grid_slope(i,j)**2*f(1:np)**3
              do k = 1, np
                d2sources = d2sources+d2f_grid(k,i,j)*setup%rhs_terms(:,:,1+k,i,j)
              end do
            end if
          end if
          chi = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, lambda)
          row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
          solutions(row:row+9,:) = (sources+setup%density_rhs(:,:,i,j))/chi
          if (with_derivative) then
            phase = outgoing_phase_argument(setup%grid%s(i), setup%grid%r_e, setup%mass)
            dsolution(row:row+9,:) = dsources/chi+phase*solutions(row:row+9,:)
          end if
          if (with_second) then
            d2solution(row:row+9,:) = (d2sources+2._wp*phase*dsources)/chi+phase**2*solutions(row:row+9,:)
          end if
        end do
      end do
      mixed_nodes = .false.
      if (allocated(setup%point_matter)) then
        call surface_rows_form()
        if (status /= NEUTRAL_OK) return
      end if
      call assemble_qnm_field_band(setup%grid, lambda, setup%m_mode, setup%mass, setup%powers, matrix, row_scale, &
        band, status, block_first=setup%block_first, mixed_nodes=mixed_nodes, rhs=solutions, residual=residual, &
        factors=factorizations, rcond=local_rcond, skip_rcond=.not. present(rcond), factor=setup%factor, &
        skip_residual=.not. present(band_residual), vacuum_terms=setup%vacuum_terms, closure_terms=closure_terms)
      if (factorizations < 0) return
      if (present(rcond)) rcond = local_rcond
      if (present(band_residual)) band_residual = residual
      if (present(metric_factorizations)) metric_factorizations = factorizations
      if (status /= NEUTRAL_OK) return
      ! Projection: value, d_r, d_theta of the ten u_k interpolated with the stored weights, mapped per node.
      allocate(jet_first(n_mu), jet_last(n_mu))
      jet_first = 1; jet_last = 0
      if (with_derivative) then
        closure_width = merge(3,0,setup%fluid)
        if (allocated(surface_dmatter)) then
          jet_first = setup%surface_first; jet_last = setup%surface_last
          do j = 1, n_mu
            closure_width(jet_first(j):jet_last(j),j) = 5
          end do
        end if
      end if
      allocate(u_jets(3,n_s,n_mu,10,nt), y(30,nt))
      allocate(surface_u_jets(2,max(0,maxval(jet_last-jet_first+1)),n_mu,10,nt))
      do jj = 1, nt
        call helicity_field_jets(setup%grid, setup%powers, solutions(:,jj), field, radial_reach=setup%grid%radial_reach, &
          jet_count=3, higher_first=jet_first, higher_last=jet_last, surface_jets=surface_field)
        u_jets(:,:,:,:,jj) = field
        surface_u_jets(:,:,:,:,jj) = surface_field
      end do
      if (with_derivative) then
        ! Subtract A' U in unscaled rows.
        call subtract_metric_derivative(setup%grid, setup%powers, setup%vacuum_terms, setup%mass, lambda, u_jets, 1, &
          1._wp, dsolution, closure_terms, closure_width, jet_first, surface_u_jets)
        call solve_block_system(setup%block_first, dsolution, residual, status, factorizations, &
          skip_rcond=.true., sample_factor=setup%factor, skip_residual=.true.)
        if (present(metric_factorizations)) metric_factorizations = metric_factorizations+factorizations
        if (status /= NEUTRAL_OK) return
        if (.not. with_second) jet_last = jet_first-1
        allocate(du_jets(3,n_s,n_mu,10,nt), dy(30,nt))
        allocate(surface_du_jets(2,max(0,maxval(jet_last-jet_first+1)),n_mu,10,nt))
        do jj = 1, nt
          call helicity_field_jets(setup%grid, setup%powers, dsolution(:,jj), field, radial_reach=setup%grid%radial_reach, &
            jet_count=3, higher_first=jet_first, higher_last=jet_last, surface_jets=surface_field)
          du_jets(:,:,:,:,jj) = field
          surface_du_jets(:,:,:,:,jj) = surface_field
        end do
      end if
      if (with_second) then
        ! Unscaled second derivative RHS: b'' - 2 A' U' - A'' U.
        call subtract_metric_derivative(setup%grid, setup%powers, setup%vacuum_terms, setup%mass, lambda, du_jets, 1, &
          2._wp, d2solution, closure_terms, closure_width, jet_first, surface_du_jets)
        call subtract_metric_derivative(setup%grid, setup%powers, setup%vacuum_terms, setup%mass, lambda, u_jets, 2, &
          1._wp, d2solution, closure_terms, closure_width, jet_first, surface_u_jets)
        call solve_block_system(setup%block_first, d2solution, residual, status, factorizations, &
          skip_rcond=.true., sample_factor=setup%factor, skip_residual=.true.)
        if (present(metric_factorizations)) metric_factorizations = metric_factorizations+factorizations
        if (status /= NEUTRAL_OK) return
        allocate(d2u_jets(3,n_s,n_mu,10,nt), d2y(30,nt))
        do jj = 1, nt
          call helicity_field_jets(setup%grid, setup%powers, d2solution(:,jj), field, &
            radial_reach=setup%grid%radial_reach, jet_count=3)
          d2u_jets(:,:,:,:,jj) = field
        end do
      end if
    end if
    omega_real = aimag(lambda)
    nearest_pole = max(setup%pole_hull(1),min(omega_real,setup%pole_hull(2)))
    projected_cowling = setup%Omega == 0._wp .or. abs(cmplx(omega_real-nearest_pole,real(lambda,wp),wp)) >= node_clearance
    if (projected_cowling) then
      call evaluate_cowling_compression(setup, lambda, S, dS, d2S)
      status = NEUTRAL_OK
      if (.not. with_metric) return
    else
      allocate(S(nt,nt))
      S = 0._wp
      if (with_derivative) then
        allocate(dS(nt,nt))
        dS = 0._wp
      end if
      if (with_second) then
        allocate(d2S(nt,nt))
        d2S = 0._wp
      end if
    end if
    map_last = merge(30, 33, projected_cowling)
    n_q = size(setup%quad_fluid,1)
    last_order = merge(1,0,with_derivative)+merge(1,0,with_second)
    allocate(outputs(3,nt,0:last_order), operand(3*chunk,nt,2,0:last_order), projection(nt,nt,2,0:last_order))
    projection = 0._wp
    status = NEUTRAL_BAD_INPUT
    do j = 1, n_mu
      i0 = 1
      do while (i0 <= n_q)
        if (.not. setup%quad_fluid(i0,j)) then
          i0 = i0+1
          cycle
        end if
        do i = i0, min(n_q,i0+chunk-1)
          if (.not. setup%quad_fluid(i,j)) exit
          f(1:np) = 1._wp/(quad_s(i,j)-setup%quad_poles(1:np,i,j))
          if (.not. all(ieee_is_finite(real(f(1:np), wp))) .or. .not. all(ieee_is_finite(aimag(f(1:np))))) return
          maps(:,map_first:map_last) = setup%weak_terms(:,map_first:map_last,1,i,j)+ &
            lambda*setup%weak_terms(:,map_first:map_last,2,i,j)
          do k = 1, np
            maps(:,map_first:map_last) = maps(:,map_first:map_last)+f(k)*setup%weak_terms(:,map_first:map_last,2+k,i,j)
          end do
          if (with_derivative) then
            df(1:np) = -quad_slope(i,j)*f(1:np)**2
            dmaps(:,map_first:map_last) = setup%weak_terms(:,map_first:map_last,2,i,j)
            do k = 1, np
              dmaps(:,map_first:map_last) = dmaps(:,map_first:map_last)+df(k)*setup%weak_terms(:,map_first:map_last,2+k,i,j)
            end do
          end if
          if (with_second) then
            d2f(1:np) = 2._wp*quad_slope(i,j)**2*f(1:np)**3
            d2maps(:,map_first:map_last) = 0._wp
            do k = 1, np
              d2maps(:,map_first:map_last) = d2maps(:,map_first:map_last)+d2f(k)*setup%weak_terms(:,map_first:map_last,2+k,i,j)
            end do
          end if
          if (projected_cowling) then
            outputs(:,:,0) = 0._wp
            if (with_derivative) outputs(:,:,1) = 0._wp
            if (with_second) outputs(:,:,2) = 0._wp
          else
            outputs(:,:,0) = matmul(maps(:,31:33), setup%quad_trials(:,i,j,:))
            if (with_derivative) outputs(:,:,1) = matmul(dmaps(:,31:33), setup%quad_trials(:,i,j,:))
            if (with_second) outputs(:,:,2) = matmul(d2maps(:,31:33), setup%quad_trials(:,i,j,:))
          end if
          if (with_metric) then
            first = setup%stencil_first(i,j)
            last = min(n_s, first+size(setup%stencil_weights,1)-1)
            do jj = 1, nt
              do t = 1, 3
                do k = 1, 10
                  y((t-1)*10+k,jj) = sum(setup%stencil_weights(1:last-first+1,i,j)*u_jets(t,first:last,j,k,jj))
                  if (with_derivative) &
                    dy((t-1)*10+k,jj) = sum(setup%stencil_weights(1:last-first+1,i,j)*du_jets(t,first:last,j,k,jj))
                  if (with_second) &
                    d2y((t-1)*10+k,jj) = sum(setup%stencil_weights(1:last-first+1,i,j)*d2u_jets(t,first:last,j,k,jj))
                end do
              end do
            end do
            chi = outgoing_factor(setup%x(i,j), setup%grid%r_e, setup%mass, lambda)
            outputs(:,:,0) = chi*matmul(maps(:,1:30), y)+outputs(:,:,0)
            if (with_derivative) then
              phase = outgoing_phase_argument(setup%x(i,j), setup%grid%r_e, setup%mass)
              outputs(:,:,1) = chi*(matmul(dmaps(:,1:30)-phase*maps(:,1:30), y)+matmul(maps(:,1:30), dy))+outputs(:,:,1)
            end if
            if (with_second) then
              outputs(:,:,2) = chi*(matmul(d2maps(:,1:30)-2._wp*phase*dmaps(:,1:30)+phase**2*maps(:,1:30), y)+ &
                2._wp*matmul(dmaps(:,1:30)-phase*maps(:,1:30), dy)+matmul(maps(:,1:30), d2y))+outputs(:,:,2)
            end if
          end if
          chunk_row = 3*(i-i0)
          weights = setup%volume(i,j)*[1._wp,-1._wp,-1._wp]
          do order = 0, last_order
            do jj = 1, nt
              operand(chunk_row+1:chunk_row+3,jj,1,order) = weights*real(outputs(:,jj,order),wp)
              operand(chunk_row+1:chunk_row+3,jj,2,order) = weights*aimag(outputs(:,jj,order))
            end do
          end do
        end do
        ! The first chunk point is a row of the full trial matrix, with no change of leading dimension.
        chunk_width = 3*(i-i0)
        do order = 0, last_order
          do plane = 1, 2
            call dgemm('T', 'N', nt, nt, chunk_width, 1._wp, setup%quad_trials(1,i0,j,1), 3*n_q*n_mu, &
              operand(:,:,plane,order), 3*chunk, 1._wp, projection(:,:,plane,order), nt)
          end do
        end do
        i0 = i
      end do
    end do
    S = S+cmplx(projection(:,:,1,0), projection(:,:,2,0), wp)
    if (with_derivative) dS = dS+cmplx(projection(:,:,1,1), projection(:,:,2,1), wp)
    if (with_second) d2S = d2S+cmplx(projection(:,:,1,2), projection(:,:,2,2), wp)
    status = NEUTRAL_OK

  contains

    ! The matter poles and the surface moments at node (i,j) (order 0, for assemble_qnm_field_band) and their lambda
    ! derivatives (orders 1, 2, for subtract_metric_derivative).
    subroutine closure_terms(i, j, order, dnode)
      integer, intent(in) :: i, j, order
      complex(wp), intent(inout) :: dnode(600)
      integer :: k

      if (setup%fluid(i,j)) then
        if (order == 0) dnode(1:300) = dnode(1:300)+reshape(setup%matter_terms(:,:,:,1,i,j), [300])
        do k = 1, np
          if (order == 0) then
            dnode(1:300) = dnode(1:300)+f_grid(k,i,j)*reshape(setup%matter_terms(:,:,:,k+1,i,j), [300])
          else if (order == 1) then
            dnode(1:300) = dnode(1:300)+df_grid(k,i,j)*reshape(setup%matter_terms(:,:,:,k+1,i,j), [300])
          else
            dnode(1:300) = dnode(1:300)+d2f_grid(k,i,j)*reshape(setup%matter_terms(:,:,:,k+1,i,j), [300])
          end if
        end do
      end if
      if (allocated(surface_dmatter)) then
        if (i >= setup%surface_first(j) .and. i <= setup%surface_last(j)) dnode(1:500) = dnode(1:500)+ &
          reshape(surface_dmatter(:,:,:,i-setup%surface_first(j)+1,j,order), [500])
      end if
    end subroutine closure_terms

    ! Corrected surface rows of T1-T3 (records/qnm/il_surface_package_d1.md, revision) in the coefficient form: the
    ! row D_i[S - chi M J_u]/chi(s_i) with product points from their pole form, minus the own nodal row,
    ! each term carried by chi(y)/chi(s_i) and its lambda derivatives; matter moments to jets 1-5 and to dnode.
    subroutine surface_rows_form()
      complex(wp), allocatable :: delta(:,:,:,:), zeroth(:,:,:,:,:), first_moment(:,:,:,:,:), rows(:,:,:,:), &
        nodal_matter(:,:,:,:,:), sources_point(:,:,:,:), matter_point(:,:,:,:,:), point_factor(:)
      complex(wp) :: pf(3), dpf(3), d2pf(3), s_point, slope, node_factor(n_s)
      real(wp), allocatable :: point_phase(:)
      real(wp) :: node_phase(n_s), scale
      integer :: j, i, index, node, row, lo, hi, order, k, o, first, last

      order = 0
      if (with_derivative) order = 1
      if (with_second) order = 2
      allocate(surface_dmatter(10,10,5,maxval(setup%surface_last-setup%surface_first)+1,n_mu,0:order))
      surface_dmatter = 0._wp
      do i = 1, n_s
        node_factor(i) = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, lambda)
        node_phase(i) = outgoing_phase_argument(setup%grid%s(i), setup%grid%r_e, setup%mass)
      end do
      do j = 1, n_mu
        lo = setup%surface_first(j); hi = setup%surface_last(j)
        if (hi < lo) cycle
        mixed_nodes(lo:hi,j) = .true.
        first = count(setup%point_ray < j)+1; last = count(setup%point_ray <= j)
        allocate(sources_point(10,nt,0:order,first:last), matter_point(10,10,3,0:order,first:last), &
          point_factor(first:last), point_phase(first:last), rows(10,nt,0:order,lo:hi), &
          nodal_matter(10,10,3,0:order,lo:hi))
        sources_point = 0._wp; matter_point = 0._wp
        do index = first, last
          slope = -ii*setup%point_admission(1,index)
          s_point = slope*(lambda+ii*real(setup%m_mode,wp)*setup%Omega)
          pf(1:np) = 1._wp/(s_point-setup%point_poles(1:np,index))
          status = NEUTRAL_BAD_INPUT
          if (.not. all(ieee_is_finite(real(pf(1:np), wp))) .or. .not. all(ieee_is_finite(aimag(pf(1:np))))) return
          dpf(1:np) = -slope*pf(1:np)**2
          d2pf(1:np) = 2._wp*slope**2*pf(1:np)**3
          matter_point(:,:,:,0,index) = setup%point_matter(:,:,:,1,index)
          sources_point(:,:,0,index) = setup%point_rhs(:,:,1,index)
          do k = 1, np
            matter_point(:,:,:,0,index) = matter_point(:,:,:,0,index)+pf(k)*setup%point_matter(:,:,:,1+k,index)
            sources_point(:,:,0,index) = sources_point(:,:,0,index)+pf(k)*setup%point_rhs(:,:,1+k,index)
            if (order >= 1) then
              matter_point(:,:,:,1,index) = matter_point(:,:,:,1,index)+dpf(k)*setup%point_matter(:,:,:,1+k,index)
              sources_point(:,:,1,index) = sources_point(:,:,1,index)+dpf(k)*setup%point_rhs(:,:,1+k,index)
            end if
            if (order >= 2) then
              matter_point(:,:,:,2,index) = matter_point(:,:,:,2,index)+d2pf(k)*setup%point_matter(:,:,:,1+k,index)
              sources_point(:,:,2,index) = sources_point(:,:,2,index)+d2pf(k)*setup%point_rhs(:,:,1+k,index)
            end if
          end do
          point_factor(index) = outgoing_factor(setup%point_x(index), setup%grid%r_e, setup%mass, lambda)
          point_phase(index) = outgoing_phase_argument(setup%point_x(index), setup%grid%r_e, setup%mass)
        end do
        rows = 0._wp; nodal_matter = 0._wp
        do node = lo, hi
          row = qnm_unknown_index(n_mu, setup%powers, 1, node, j)
          rows(:,:,0,node) = solutions(row:row+9,:)
          if (order >= 1) rows(:,:,1,node) = dsolution(row:row+9,:)
          if (order >= 2) rows(:,:,2,node) = d2solution(row:row+9,:)
          if (.not. setup%fluid(node,j)) cycle
          pf(1:np) = 1._wp/(grid_s(node,j)-setup%grid_poles(1:np,node,j))
          nodal_matter(:,:,:,0,node) = setup%matter_terms(:,:,:,1,node,j)
          do k = 1, np
            nodal_matter(:,:,:,0,node) = nodal_matter(:,:,:,0,node)+pf(k)*setup%matter_terms(:,:,:,1+k,node,j)
            if (order >= 1) nodal_matter(:,:,:,1,node) = nodal_matter(:,:,:,1,node)+ &
              df_grid(k,node,j)*setup%matter_terms(:,:,:,1+k,node,j)
            if (order >= 2) nodal_matter(:,:,:,2,node) = nodal_matter(:,:,:,2,node)+ &
              d2f_grid(k,node,j)*setup%matter_terms(:,:,:,1+k,node,j)
          end do
        end do
        allocate(delta(10,nt,lo:hi,0:order), zeroth(10,10,3,lo:hi,0:order), first_moment(10,10,3,lo:hi,0:order))
        call surface_moment_rows(setup%surface_kernel, lo, hi, setup%surface_first_weight(j), setup%grid%s, &
          node_factor, node_phase, &
          setup%point_cell(first:last), setup%point_x(first:last), setup%point_w(:,:,first:last), point_factor, &
          point_phase, setup%point_density(:,:,first:last), sources_point, matter_point, rows, nodal_matter, delta, &
          zeroth, first_moment)
        do i = lo, hi
          row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
          solutions(row:row+9,:) = solutions(row:row+9,:)+delta(:,:,i,0)
          if (order >= 1) dsolution(row:row+9,:) = dsolution(row:row+9,:)+delta(:,:,i,1)
          if (order >= 2) d2solution(row:row+9,:) = d2solution(row:row+9,:)+delta(:,:,i,2)
          scale = setup%grid%r_e/(1._wp-setup%grid%s(i))**2
          do o = 0, order
            call add_surface_matter(surface_dmatter(:,:,:,i-lo+1,j,o), zeroth(:,:,:,i,o), first_moment(:,:,:,i,o), scale)
          end do
        end do
        deallocate(delta, zeroth, first_moment, sources_point, matter_point, point_factor, point_phase, rows, nodal_matter)
      end do
      status = NEUTRAL_OK
    end subroutine surface_rows_form
  end subroutine evaluate_potential_form

  ! Root of mu(omega), then certify it. Newton starts at start(1) and retries via Muller on failure.
  ! sampled selects the seeded model instead: iterations is its true evaluation count and last_step its estimate.
  ! pointwise_certification selects the independent final evaluation without changing the search route.
  subroutine solve_potential_qnm(setup, start, result, tolerance, cowling, incoming_phase, stagnation, sampled, newton, &
      pointwise_certification)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: start(3)
    type(potential_qnm_result), intent(out) :: result
    real(wp), intent(in), optional :: tolerance
    logical, intent(in), optional :: cowling, incoming_phase, stagnation, sampled, newton
    logical, intent(in), optional :: pointwise_certification
    type(sampled_qnm_report) :: report
    complex(wp), allocatable :: roots(:)
    complex(wp) :: trace(3,root_max_iterations), evaluated_root
    real(wp), allocatable :: estimates(:)
    real(wp) :: stop_tolerance
    integer :: newton_failure, trace_size, evaluations, form_factors, pointwise_factors
    logical :: drop_metric, model_driver, form_search, form_certification, newton_driver

    stop_tolerance = 1.e-10_wp
    if (present(tolerance)) stop_tolerance = tolerance
    drop_metric = .false.
    if (present(cowling)) drop_metric = cowling
    model_driver = .false.
    if (present(sampled)) model_driver = sampled
    form_search = setup%coefficient_form .and. .not. drop_metric
    if (present(incoming_phase)) form_search = form_search .and. .not. incoming_phase
    form_certification = form_search
    if (present(pointwise_certification)) form_certification = form_certification .and. .not. pointwise_certification
    newton_driver = form_search
    if (present(newton)) newton_driver = newton
    newton_failure = NEUTRAL_OK; trace_size = 0
    evaluations = 0; form_factors = 0; pointwise_factors = 0
    if (newton_driver .and. .not. model_driver) then
      call newton_qnm_root(mu_with_slope, start(1), stop_tolerance, root_max_iterations, result%omega, result%iterations, &
        result%status, result%last_step, result%spread, stagnation, mu_of_omega, start, newton_failure)
    else if (model_driver) then
      call sampled_qnm_roots(gram=setup%gram, roots=roots, estimates=estimates, status=result%status, seed=start(1), &
        tolerance=stop_tolerance, stagnation=stagnation, report=report, sample_jet=pencil_of_omega, evaluated_root=evaluated_root)
      result%iterations = report%evaluations
      if (result%status == NEUTRAL_OK) then
        result%omega = evaluated_root; result%last_step = estimates(1)
      end if
    else
      call muller_qnm_root(mu_of_omega, start, stop_tolerance, root_max_iterations, result%omega, result%value, &
        result%iterations, result%status, result%last_step, result%spread, stagnation)
    end if
    if (result%status == NEUTRAL_OK) call final_evaluation()
    if (model_driver .and. result%status == NEUTRAL_OK) result%omega = roots(1)
    call report_work()

  contains

    subroutine final_evaluation()
      integer :: count, status

      call evaluate_potential_qnm(setup, result%omega, result%value, result%status, cowling, incoming_phase, &
        result%coefficients, result%metric, result%isolation, result%rcond, result%band_residual, &
        result%reduced_residual, result%margin, result%lagrangian_ratio, factorizations=count, &
        pointwise=.not. form_certification)
      call tally_evaluation(count, form_certification)
      if (result%status /= NEUTRAL_OK .or. drop_metric) return
      call classify_qnm_root(setup%grid, setup%powers, ii*result%omega, setup%m_mode, setup%mass, result%metric, &
        result%lorenz_ratio, result%tt_ratio, status, incoming_phase)
      if (status /= NEUTRAL_OK) result%status = status
    end subroutine final_evaluation

    subroutine report_work()
      result%evaluations = evaluations
      result%form_factorizations = form_factors
      result%pointwise_factorizations = pointwise_factors
      result%newton_status = newton_failure
      result%muller_fallback = newton_failure /= NEUTRAL_OK
      if (trace_size > 0) result%newton_trace = trace(:,:trace_size)
    end subroutine report_work

    subroutine tally_evaluation(count, used_form)
      integer, intent(in) :: count
      logical, intent(in) :: used_form

      evaluations = evaluations+1
      if (used_form) then
        form_factors = form_factors+count
      else
        pointwise_factors = pointwise_factors+count
      end if
    end subroutine tally_evaluation

    subroutine mu_of_omega(omega, value, status)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      integer, intent(out) :: status
      integer :: count

      call evaluate_potential_qnm(setup, omega, value, status, cowling, incoming_phase, factorizations=count)
      call tally_evaluation(count, form_search)
    end subroutine mu_of_omega

    subroutine mu_with_slope(omega, value, slope, status)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value, slope
      integer, intent(out) :: status
      integer :: count

      call evaluate_potential_qnm(setup, omega, value, status, cowling, incoming_phase, value_domega=slope, &
        factorizations=count)
      call tally_evaluation(count, form_search)
      trace_size = trace_size+1
      trace(:,trace_size) = [omega, value, slope]
    end subroutine mu_with_slope

    subroutine pencil_of_omega(omega, value, pencil, status, pencil_dlambda)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      complex(wp), allocatable, intent(out) :: pencil(:,:)
      integer, intent(out) :: status
      complex(wp), allocatable, intent(out), optional :: pencil_dlambda(:,:)
      integer :: count

      if (present(pencil_dlambda) .and. form_search) then
        call evaluate_potential_qnm(setup, omega, value, status, cowling, incoming_phase, pencil=pencil, &
          pencil_dlambda=pencil_dlambda, factorizations=count)
      else
        call evaluate_potential_qnm(setup, omega, value, status, cowling, incoming_phase, pencil=pencil, factorizations=count)
      end if
      call tally_evaluation(count, form_search)
    end subroutine pencil_of_omega
  end subroutine solve_potential_qnm

end module potential_qnm_mod
