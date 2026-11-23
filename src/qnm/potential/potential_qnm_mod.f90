module potential_qnm_mod
  ! Role: dynamical modes only; the zero-frequency stability boundary is located by the neutral solver (neutral_constraint_mod).
  ! IL92 potential solver (records/qnm/fullgr_qnm_lane3.md): ten helicity coefficients of h on the grid, V = delta p/H
  ! on trial functions; the metric is eliminated by one band solve and the weak form of R30 is projected on the trials.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE, NEUTRAL_BRANCH_LOST
  use toolkit_mod, only: interp_stencil, n_order, max_or_nan
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry, circular_velocity, trace_reversed_stress
  use perturbation_grid_mod, only: surface_fitted_quadrature, uniform_background_enthalpy, &
    solve_block_system, block_row, block_sample_factor, surface_density_moments, perturbation_radial_nodes, &
    surface_product_set, SURFACE_PRODUCT_NODES
  use trial_functions_mod, only: make_trial_functions
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows
  use qnm_tensor_grid_mod, only: qnm_grid, prepare_qnm_grid, helicity_powers, helicity_components, outgoing_factor, &
    qnm_node_block, qnm_unknown_index, qnm_radial_blocks, assemble_qnm_field_band, quadratic_block_terms, &
    quadratic_block_value, outgoing_phase, outgoing_phase_argument, helicity_field_jets, metric_jets_from_units, classify_qnm_root
  use qnm_mode_mod, only: smallest_qnm_eigenvalue, muller_qnm_root, sampled_qnm_roots, sampled_qnm_report, newton_qnm_root, &
    survey_qnm_band, qnm_survey_settings, qnm_survey_result, survey_result_modes, &
    sign_changes, qnm_gram_condition, survey_trial_request
  use qnm_survey_route_mod, only: qnm_survey_route, quasiradial_omega_per_hz
  use potential_closure_mod, only: potential_point, prepare_potential_point, evaluate_potential_closure, rigid_admission
  implicit none
  private
  public :: potential_qnm_setup, potential_qnm_result, prepare_potential_qnm, evaluate_potential_qnm, &
    solve_potential_qnm
  public :: survey_potential_band, potential_qnm_survey_work, potential_qnm_node_counts
  public :: survey_potential_background, potential_frequency_hull, potential_qnm_reflection_check
  public :: survey_nonradial_background, nonradial_mode_branch, nonradial_azimuthal_orders
  public :: potential_spherical_trials, potential_rotating_trials

  complex(wp), parameter :: ii = (0._wp, 1._wp)
  integer, parameter :: root_max_iterations = 30
  integer, parameter :: clock_kind = selected_int_kind(18)
  integer, parameter :: nonradial_azimuthal_orders(2) = [2, -2]
  integer, parameter :: potential_spherical_trials(2,2) = reshape([8, 1, 6, 1], [2, 2])
  integer, parameter :: potential_rotating_trials(2,3) = reshape([8, 1, 6, 1, 8, 2], [2, 3])
  integer, parameter :: nested_columns(14) = [1, 2, 3, 4, 5, 6, 7, 10, 11, 12, 13, 14, 15, 16]
  real(wp), parameter :: node_clearance = 0.02_wp

  ! omega-independent data: grid, fluid state on the grid, trial jets, surface-fitted quadrature and Gram matrix.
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
    real(wp) :: mass = 0._wp, Omega = 0._wp
    logical, allocatable :: fluid(:,:), quad_fluid(:,:)
    real(wp), allocatable :: e(:,:), p(:,:), cs2(:,:), trial_jets(:,:,:,:)
    complex(wp), allocatable :: density_rhs(:,:,:,:)
    real(wp), allocatable :: x(:,:), q(:,:,:,:), qe(:,:), qp(:,:), qcs2(:,:), volume(:,:), quad_trials(:,:,:,:)
    real(wp), allocatable :: gram(:,:)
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
    ! Surface package (records/qnm/il_surface_package_design.md): support nodes per ray, the corrected-moment kernel,
    ! product points (ray, cell, position, weights w(endpoint, kind), background jets, p/(e+p), trial jets, unphased
    ! density factor) and the one-sided projection stencils of the quadrature nodes next to the surface.
    integer, allocatable :: surface_first(:), surface_last(:), point_ray(:), point_cell(:), one_sided_first(:,:)
    real(wp) :: surface_kernel(-6:4) = 0._wp
    real(wp), allocatable :: point_x(:), point_w(:,:,:), point_q(:,:,:), point_ratio(:), point_trials(:,:,:)
    complex(wp), allocatable :: point_density(:,:,:)
    logical, allocatable :: one_sided(:,:)
    real(wp), allocatable :: one_sided_weights(:,:,:), one_sided_slopes(:,:,:)
    ! With coefficient_form: pole form of the product points as at grid nodes (point_admission = [u^t, kappa^2]).
    real(wp), allocatable :: point_poles(:,:), point_admission(:,:)
    complex(wp), allocatable :: point_matter(:,:,:,:,:), point_rhs(:,:,:,:)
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
    logical :: loewner

    if (.not. qnm_survey_route(surrogate, loewner)) return
    state%m_mode = m_mode; state%n_s = n_s; state%n_mu = n_mu
    call system_clock(started, rate)
    call survey_qnm_band(state, prepare_potential_survey_trial, evaluate_potential_survey_trial, &
      count_potential_survey_nodes, Omega_e /= 0._wp, settings, band, result, &
      split=evaluate_potential_survey_split, use_split=loewner, exact_certification=.true., &
      truncation_set=[8, 1], truncation_columns=nested_columns)
    call system_clock(finished)
    work = state%work
    work%survey_wall = real(finished-started, wp)/real(rate, wp)
    if (present(selected_setup) .and. state%selected > 0) then
      call move_alloc(state%trials(state%selected)%setup, selected_setup)
    end if
  end subroutine survey_potential_band

  ! Roots are in positive-frequency coordinates for m_mode, then -m_mode. The optional independent
  ! signed check certifies the pencil map before searching the reflected band and also returns its setup.
  subroutine survey_potential_background(m_mode, upper_edge, results, bands, work, settings, n_mu, n_s, &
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
    integer :: branch, edge_status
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
        exact_certification=.true., truncation_set=[8, 1], truncation_columns=nested_columns)
      call system_clock(finished)
      bands(1,branch) = state%lower_edge
      work(branch) = state%work
      work(branch)%survey_wall = real(finished-started, wp)/real(rate, wp)
    end do
    if (present(selected_setup) .and. state%selected > 0) &
      call move_alloc(state%trials(state%selected)%setup, selected_setup)
  end subroutine survey_potential_background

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

    call survey_potential_background(nonradial_azimuthal_orders(1), upper_edge, results, bands, work, &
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
  ! the dominant one with rotation; -1 if undetermined.
  integer function dominant_trial_degree(setup, trials, vector) result(degree)
    type(potential_qnm_setup), intent(in) :: setup
    integer, intent(in) :: trials(2)
    complex(wp), intent(in) :: vector(:)
    real(wp) :: norms(0:trials(2))
    integer :: k, first, last

    degree = -1
    if (any(trials < 0) .or. size(vector) /= setup%nt .or. setup%nt /= product(trials+1)) return
    do k = 0, trials(2)
      first = k*(trials(1)+1)+1; last = first+trials(1)
      norms(k) = real(dot_product(vector(first:last), matmul(setup%gram(first:last,first:last), vector(first:last))), wp)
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
    integer :: slot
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
          nested = slot == 2 .and. all(orders == [6, 1]) .and. all(state%trials(1)%orders == [8, 1]) .and. &
            allocated(state%trials(1)%setup)
          if (nested) nested = state%trials(1)%setup%status == NEUTRAL_OK
          if (nested) then
            ! The reflected search repeats the same Gram test. Retain that matrix when moving the setup.
            state%trials(1)%retained_gram = state%trials(1)%setup%gram
            call move_alloc(state%trials(1)%setup, trial%setup)
            associate(setup => trial%setup, cols => nested_columns)
              ! Each angular family keeps radial orders 0 through 6 from its original nine columns.
              setup%nt = size(cols)
              setup%gram = setup%gram(cols,cols)
              setup%trial_jets = setup%trial_jets(:,:,:,cols)
              setup%quad_trials = setup%quad_trials(:,:,:,cols)
              setup%density_rhs = setup%density_rhs(:,cols,:,:)
              setup%point_trials = setup%point_trials(:,cols,:)
              setup%point_density = setup%point_density(:,cols,:)
              if (allocated(setup%rhs_terms)) setup%rhs_terms = setup%rhs_terms(:,cols,:,:,:)
              if (allocated(setup%point_rhs)) setup%point_rhs = setup%point_rhs(:,cols,:,:)
            end associate
          else
            allocate(trial%setup)
            call prepare_potential_qnm(state%m_mode, state%n_s, state%n_mu, orders(1), orders(2), trial%setup)
            state%work%setups = state%work%setups+1
          end if
          trial%status = trial%setup%status
          if (trial%status == NEUTRAL_OK) call qnm_gram_condition(trial%setup%gram, trial%gram_condition, trial%status)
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
            do i = 1, setup%grid%n_s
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
      allocate(v(setup%grid%n_s))
      do i = 1, setup%grid%n_s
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
    real(wp), allocatable :: trial(:,:,:), radial_slope(:,:,:), polar_slope(:,:,:)
    real(wp), allocatable :: density_moment(:,:)
    real(wp) :: nodal_response(n_s,n_mu)
    real(wp) :: q(4,6), sn, norm_u, log_h
    type(surface_product_set) :: products
    integer :: i, j, k, b, status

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
      call surface_fitted_quadrature(grid%s, grid%mu, grid%wm, grid%potentials, setup%x, setup%q, setup%qe, &
        setup%qp, setup%qcs2, setup%volume)
      allocate(setup%quad_fluid(n_s,n_mu), setup%quad_trials(3,n_s,n_mu,setup%nt), setup%gram(setup%nt,setup%nt))
      setup%quad_fluid = setup%qe(1:n_s,:)+setup%qp(1:n_s,:) > 0._wp .and. setup%qcs2(1:n_s,:) > 0._wp
      ! Nodal density response here; the corrected surface moments of the density, pressure/velocity and matter
      ! terms come from the product points per lambda (surface_rows). The body's blended moments are not used.
      call surface_density_moments(grid%s, grid%mu, grid%potentials(:,1,:,:), setup%x(n_s+1,:), nodal_response, &
        density_moment, status, products=products)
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
        call make_trial_functions(abs(m_mode), j_max, k_max, setup%x(1:n_s,j)/(1._wp-setup%x(1:n_s,j)), grid%mu(j:j), &
          trial, status, radial_slope=radial_slope, polar_slope=polar_slope)
        if (status /= NEUTRAL_OK) return
        setup%quad_trials(1,:,j,:) = trial(:,1,:)
        setup%quad_trials(2,:,j,:) = radial_slope(:,1,:)/r_e
        setup%quad_trials(3,:,j,:) = polar_slope(:,1,:)
      end do
    end associate
    call prepare_surface_points(setup, products, j_max, k_max, status)
    if (status /= NEUTRAL_OK) return
    call prepare_one_sided_stencils(setup)
    do k = 1, setup%nt
      do b = 1, setup%nt
        setup%gram(b,k) = sum(setup%volume*setup%quad_trials(1,:,:,b)*setup%quad_trials(1,:,:,k))
      end do
    end do
    if (.not. all(ieee_is_finite(setup%gram)) .or. .not. all(ieee_is_finite(setup%trial_jets))) return
    setup%status = NEUTRAL_OK
    if (present(coefficient_form)) then
      if (.not. coefficient_form) return
    end if
    call prepare_potential_form(setup, status)
    if (status /= NEUTRAL_OK) setup%status = status
  end subroutine prepare_potential_qnm

  ! Product points of the corrected surface moments (records/qnm/il_surface_package_design.md): the nodes and weights
  ! of surface_density_moments' products on every support cell and part, with background jets interpolated as in
  ! surface_fitted_quadrature, p/(e+p) (the matter factor per unit e+p), analytic trial jets and the unphased density
  ! factor 8 pi H[stress(delta e = 1)] V.
  subroutine prepare_surface_points(setup, products, j_max, k_max, status)
    use para_mod, only: enthalpy_min
    use toolkit_mod, only: interp
    use eos_mod, only: pe_at_h
    type(potential_qnm_setup), intent(inout) :: setup
    type(surface_product_set), intent(in) :: products
    integer, intent(in) :: j_max, k_max
    integer, intent(out) :: status
    type(stationary_point) :: geometry
    complex(wp), parameter :: zero_h(4,4) = (0._wp, 0._wp), zero_velocity(4) = (0._wp, 0._wp)
    complex(wp) :: stress(4,4), components(10)
    real(wp), allocatable :: trial(:,:,:), radial_slope(:,:,:), polar_slope(:,:,:)
    real(wp) :: r, log_h, p, e, norm_u
    integer :: n_points, j, i, part, n, a, b, point, first, last_point, k

    status = NEUTRAL_BAD_INPUT
    associate(grid => setup%grid, nt => setup%nt)
      n_points = count(any(any(any(products%w /= 0._wp, dim=1), dim=1), dim=1))*SURFACE_PRODUCT_NODES
      allocate(setup%point_x(n_points), setup%point_ray(n_points), setup%point_cell(n_points), &
        setup%point_w(2,2,n_points), setup%point_q(4,6,n_points), setup%point_ratio(n_points), &
        setup%point_trials(3,nt,n_points), setup%point_density(10,nt,n_points))
      setup%surface_first = products%first
      setup%surface_last = products%last
      setup%surface_kernel = products%kernel
      point = 0
      do j = 1, grid%n_mu
        first = point+1
        do i = 1, grid%n_s
          do part = 1, 2
            if (all(products%w(:,:,:,part,i,j) == 0._wp)) cycle
            do n = 1, SURFACE_PRODUCT_NODES
              point = point+1
              setup%point_x(point) = products%x(n,part,i,j)
              setup%point_ray(point) = j
              setup%point_cell(point) = i
              setup%point_w(:,:,point) = products%w(n,:,:,part,i,j)
              do a = 1, 4
                do b = 1, 6
                  call interp(grid%s, grid%potentials(a,b,:,j), grid%n_s, setup%point_x(point), setup%point_q(a,b,point))
                end do
              end do
              r = grid%r_e*setup%point_x(point)/(1._wp-setup%point_x(point))
              log_h = uniform_background_enthalpy(r, grid%mu(j), setup%point_q(:,1,point))
              call pe_at_h(max(log_h, enthalpy_min), p, e)
              setup%point_ratio(point) = 0._wp
              if (e+p > 0._wp) setup%point_ratio(point) = p/(e+p)
            end do
          end do
        end do
        if (point < first) cycle
        last_point = point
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
        point = last_point
      end do
    end associate
    if (.not. all(ieee_is_finite(setup%point_q)) .or. .not. all(ieee_is_finite(setup%point_trials))) return
    status = NEUTRAL_OK
  end subroutine prepare_surface_points

  ! Quadrature nodes whose nearest grid node n is within 5 of the last fluid node c: value and theta jet from the
  ! interpolant on s(1:c), radial derivative from its slope on node values (no grid value or FD jet in vacuum).
  subroutine prepare_one_sided_stencils(setup)
    type(potential_qnm_setup), intent(inout) :: setup
    integer :: i, j, last_fluid, nearest

    associate(grid => setup%grid)
      allocate(setup%one_sided(grid%n_s,grid%n_mu), setup%one_sided_first(grid%n_s,grid%n_mu), &
        setup%one_sided_weights(2*n_order+3,grid%n_s,grid%n_mu), setup%one_sided_slopes(2*n_order+3,grid%n_s,grid%n_mu))
      setup%one_sided = .false.; setup%one_sided_first = 1
      setup%one_sided_weights = 0._wp; setup%one_sided_slopes = 0._wp
      do j = 1, grid%n_mu
        last_fluid = 0
        do i = 1, grid%n_s
          if (setup%fluid(i,j)) last_fluid = i
        end do
        if (last_fluid < 2*n_order+1) cycle
        do i = 1, grid%n_s
          if (.not. setup%quad_fluid(i,j)) cycle
          nearest = minloc(abs(grid%s-setup%x(i,j)), dim=1)
          if (nearest < last_fluid-5) cycle
          setup%one_sided(i,j) = .true.
          call interp_stencil(grid%s(1:last_fluid), setup%x(i,j), setup%one_sided_first(i,j), &
            setup%one_sided_weights(:,i,j), derivative_weights=setup%one_sided_slopes(:,i,j))
          setup%one_sided_slopes(:,i,j) = setup%one_sided_slopes(:,i,j)*(1._wp-setup%x(i,j))**2/grid%r_e
        end do
      end do
    end associate
  end subroutine prepare_one_sided_stencils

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
    type(block_row), allocatable :: blocks(:)
    integer, allocatable :: block_first(:)
    complex(wp) :: lambda, phase_lambda, block(10,10,6), unit_jets(6,10,10,6), unit_gradient(4,4,4,10,6)
    complex(wp) :: chi, shifted_lambda
    real(wp) :: nan, min_margin, residual, lagrangian_max, potential_max, local_rcond, local_isolation, node_margin
    integer :: n_s, n_mu, nt, n, i, j, kk, jj, band, n_factorizations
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
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt
    n = qnm_unknown_index(n_mu, setup%powers, 10, n_s, n_mu)
    ! Admission at every fluid grid and quadrature node before any assembly.
    if (form_route) allocate(grid_s(n_s,n_mu), quad_s(n_s,n_mu))
    if (with_derivative) allocate(grid_slope(n_s,n_mu), quad_slope(n_s,n_mu))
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
        band, status, matter_block=matter, incoming_phase=incoming_phase, block_first=block_first, blocks=blocks, &
        mixed_nodes=mixed_nodes)
      if (status /= NEUTRAL_OK) return
      deallocate(matter)
      call solve_block_system(blocks, block_first, row_scale, rhs, residual, status, n_factorizations, local_rcond, &
        skip_rcond=.not. present(rcond), skip_residual=.not. present(band_residual))
      if (present(factorizations)) factorizations = n_factorizations
      if (present(rcond)) rcond = local_rcond
      if (present(band_residual)) band_residual = residual
      if (status /= NEUTRAL_OK) return
      deallocate(blocks)
      call move_alloc(rhs, solutions)
    end if
    call project_pointwise(solutions, .true.)
    if (status /= NEUTRAL_OK) return
    call finish_evaluation()

  contains

    ! Corrected surface moments of T1-T3 on the support (records/qnm/il_surface_package_d1.md, revision): the row is
    ! R_i[S - chi M J_u]/chi(s_i), the moments acting on C-equation terms; product points at lambda minus the kernel
    ! times the nodal rows of this assembly, each carried by chi(y)/chi(s_i); matter zeroth and first moments to jets 1-5.
    subroutine surface_rows()
      type(potential_point) :: at
      complex(wp), allocatable :: delta_rhs(:,:,:), zeroth(:,:,:,:), first_moment(:,:,:,:)
      complex(wp) :: point_matter(10,10,6), point_sources(10,nt), nodal(10,nt), node_chi, weight
      real(wp) :: x, r, scale
      integer :: j, i, index, d, node, endpoint, row, lo, hi

      do j = 1, n_mu
        lo = setup%surface_first(j); hi = setup%surface_last(j)
        if (hi < lo) cycle
        mixed_nodes(lo:hi,j) = .true.
        allocate(delta_rhs(10,nt,lo:hi), zeroth(10,10,3,lo:hi), first_moment(10,10,3,lo:hi))
        delta_rhs = 0._wp; zeroth = 0._wp; first_moment = 0._wp
        do index = 1, size(setup%point_x)
          if (setup%point_ray(index) /= j) cycle
          x = setup%point_x(index)
          r = setup%grid%r_e*x/(1._wp-x)
          call potential_surface_point(setup, index, lambda, at, status)
          if (status /= NEUTRAL_OK) return
          call qnm_node_block(at%geometry, x, setup%grid%r_e, setup%mass, lambda, setup%m_mode, block, status, &
            unit_jets=unit_jets, unit_gradient=unit_gradient, incoming_phase=incoming_phase, skip_rows=.true.)
          if (status /= NEUTRAL_OK) return
          call potential_node_sources(setup, r, setup%grid%mu(j), setup%point_trials(:,:,index), at, unit_jets, &
            unit_gradient, point_matter, point_sources, status)
          if (status /= NEUTRAL_OK) return
          chi = outgoing_factor(x, setup%grid%r_e, setup%mass, phase_lambda)
          do endpoint = 1, 2
            node = setup%point_cell(index)+endpoint-1
            if (node < lo .or. node > hi) cycle
            node_chi = outgoing_factor(setup%grid%s(node), setup%grid%r_e, setup%mass, phase_lambda)
            nodal = setup%point_w(endpoint,1,index)*setup%point_density(:,:,index)
            nodal = nodal+setup%point_w(endpoint,2,index)*point_sources
            delta_rhs(:,:,node) = delta_rhs(:,:,node)+nodal/node_chi
            weight = setup%point_w(endpoint,2,index)*chi/node_chi
            zeroth(:,:,:,node) = zeroth(:,:,:,node)+weight*point_matter(:,:,1:3)
            first_moment(:,:,:,node) = first_moment(:,:,:,node)+weight*(x-setup%grid%s(node))*point_matter(:,:,1:3)
          end do
        end do
        do i = lo, hi
          do d = -6, 4
            node = i+d
            if (node < 2 .or. node > n_s-1) cycle
            weight = setup%surface_kernel(d)*outgoing_factor(setup%grid%s(node), setup%grid%r_e, setup%mass, &
              phase_lambda)/outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, phase_lambda)
            row = qnm_unknown_index(n_mu, setup%powers, 1, node, j)
            delta_rhs(:,:,i) = delta_rhs(:,:,i)-weight*rhs(row:row+9,:)
            zeroth(:,:,:,i) = zeroth(:,:,:,i)-weight*matter(:,:,1:3,node,j)
            first_moment(:,:,:,i) = first_moment(:,:,:,i)- &
              weight*(setup%grid%s(node)-setup%grid%s(i))*matter(:,:,1:3,node,j)
          end do
        end do
        do i = lo, hi
          row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
          rhs(row:row+9,:) = rhs(row:row+9,:)+delta_rhs(:,:,i)
          scale = setup%grid%r_e/(1._wp-setup%grid%s(i))**2
          matter(:,:,1:3,i,j) = matter(:,:,1:3,i,j)+zeroth(:,:,:,i)
          matter(:,:,2,i,j) = matter(:,:,2,i,j)+scale*first_moment(:,:,1,i)
          matter(:,:,4,i,j) = matter(:,:,4,i,j)+scale*first_moment(:,:,2,i)
          matter(:,:,5,i,j) = matter(:,:,5,i,j)+scale*first_moment(:,:,3,i)
        end do
        deallocate(delta_rhs, zeroth, first_moment)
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
      integer :: n_columns, i, j, k, t, jj, b, first, last
      logical :: one_sided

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
      allocate(lagrangian(n_s,n_mu,n_columns), potential(n_s,n_mu,n_columns))
      lagrangian = 0._wp; potential = 0._wp
      do j = 1, n_mu
        do i = 1, n_s
          if (.not. setup%quad_fluid(i,j)) cycle
          call quadrature_point(i, j)
          if (status /= NEUTRAL_OK) return
          if (.not. drop_metric) then
            call qnm_node_block(point%geometry, setup%x(i,j), setup%grid%r_e, setup%mass, lambda, setup%m_mode, &
              block, status, unit_jets=unit_jets, incoming_phase=incoming_phase, skip_rows=.true.)
            if (status /= NEUTRAL_OK) return
            chi = outgoing_factor(setup%x(i,j), setup%grid%r_e, setup%mass, phase_lambda)
          end if
          do jj = 1, n_columns
            jets = 0._wp; gradient = 0._wp
            if (.not. drop_metric) then
              one_sided = .false.
              if (allocated(setup%one_sided)) one_sided = setup%one_sided(i,j)
              do k = 1, 10
                if (one_sided) then
                  first = setup%one_sided_first(i,j)
                  last = min(n_s, first+size(setup%one_sided_weights,1)-1)
                  u_point(1,k) = sum(setup%one_sided_weights(1:last-first+1,i,j)*u_jets(1,first:last,j,k,jj))
                  u_point(2,k) = sum(setup%one_sided_slopes(1:last-first+1,i,j)*u_jets(1,first:last,j,k,jj))
                  u_point(3,k) = sum(setup%one_sided_weights(1:last-first+1,i,j)*u_jets(3,first:last,j,k,jj))
                  cycle
                end if
                do t = 1, 3
                  call interpolate_complex(u_jets(t,:,j,k,jj), setup%x(i,j), u_point(t,k))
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
          do i = 1, n_s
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

    subroutine interpolate_complex(values, x, result)
      use toolkit_mod, only: interp
      complex(wp), intent(in) :: values(:)
      real(wp), intent(in) :: x
      complex(wp), intent(out) :: result
      real(wp) :: re_part, im_part

      call interp(setup%grid%s, real(values, wp), n_s, x, re_part)
      call interp(setup%grid%s, aimag(values), n_s, x, im_part)
      result = cmplx(re_part, im_part, wp)
    end subroutine interpolate_complex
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
  ! by quadratic_block_terms on the node blocks packed as one block row, each unit jet sampled by its degree in
  ! lambda (t = 4..6 constant, t = 2, 3 linear, t = 1 quadratic); at every fluid
  ! grid node the matter block and the right-hand sides times chi, at every quadrature node the weak-form maps of
  ! the unit u jets t = 1..3 and of the unit V jets, each as polynomial part + sum_k residue_k/(s-pole_k). A residue
  ! is the map at the pole frequency with Q = P_k minus the same with Q = 0 (the closure is affine in Q); the
  ! polynomial part comes from s = i c for sources and s = i c, -i c for weak maps, c = max(1, kappa).
  ! The pole identities follow from the coded closure (wolfram/egal_il_setup_guards.wl, sections 2 and 3).
  ! Point admission at all three sample frequencies and finiteness of stored terms are required.
  subroutine prepare_potential_form(setup, status)
    type(potential_qnm_setup), intent(inout) :: setup
    integer, intent(out) :: status
    complex(wp), parameter :: probe = (1._wp, 0._wp), zero_inverse(4,4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero_jets(6,10) = (0._wp, 0._wp), zero_gradient(4,4,4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero_potential(3) = (0._wp, 0._wp)
    complex(wp), parameter :: sample_s(3) = [(0._wp, 1._wp), (0._wp, -1._wp), (0._wp, 2._wp)]
    type(potential_point) :: point, sample
    complex(wp), allocatable :: sources(:,:), free_sources(:,:), vacuum_one(:,:), vacuum_minus(:,:)
    complex(wp) :: projectors(4,4,3), lambda, lambdas(3), block(10,10,6), unit_jets(6,10,10,6)
    complex(wp) :: unit_gradient(4,4,4,10,6), matter(10,10,6), free_matter(10,10,6), units(6,10,30)
    complex(wp) :: gradients(4,4,4,30), maps(3,33), free_maps(3,33), residues(3,33,3), poly(3,33,3), slope(3,33)
    real(wp) :: poles(3), c, gap, x_point
    integer :: n_s, n_mu, nt, i, j, np, pole_count, n_points, index

    status = NEUTRAL_BAD_INPUT
    setup%coefficient_form = .false.
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt
    call qnm_radial_blocks(n_s, n_mu, setup%powers, setup%block_first)
    call quadratic_block_terms(vacuum_nodes, setup%vacuum_terms, gap, status)
    if (status /= NEUTRAL_OK) return
    allocate(setup%grid_poles(3,n_s,n_mu), setup%quad_poles(3,n_s,n_mu), setup%matter_terms(10,10,3,4,n_s,n_mu), &
      setup%rhs_terms(10,nt,4,n_s,n_mu), setup%weak_terms(3,33,5,n_s,n_mu), setup%stencil_first(n_s,n_mu), &
      setup%stencil_weights(2*n_order+3,n_s,n_mu), sources(10,nt), free_sources(10,nt))
    allocate(setup%grid_admission(2,n_s,n_mu), setup%quad_admission(2,n_s,n_mu))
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
      do i = 1, n_s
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
    setup%coefficient_form = .true.
    status = NEUTRAL_OK

  contains

    ! Node blocks of the vacuum rows at lambda at the nodes of the assembly (i = 2..n_s-1), column i+(j-1) n_s,
    ! rows 1:100, 101:300, 301:600 the unit jets t = 1, 2..3, 4..6. After lambda = 1 the samples of
    ! quadratic_block_terms at lambda = -1 and 2 evaluate t <= 3 and t = 1 only: t = 4..6 repeat lambda = 1 and
    ! t = 2, 3 at lambda = 2 are the line through lambda = 1, -1.
    subroutine vacuum_nodes(lambda, blocks, status)
      complex(wp), intent(in) :: lambda
      type(block_row), allocatable, intent(out) :: blocks(:)
      integer, intent(out) :: status
      type(stationary_point) :: geometry
      complex(wp) :: node_block(10,10,6)
      integer :: i, j, max_jet

      max_jet = 6
      if (lambda == (-1._wp, 0._wp) .and. allocated(vacuum_one)) max_jet = 3
      if (lambda == (2._wp, 0._wp) .and. allocated(vacuum_minus)) max_jet = 1
      allocate(blocks(1))
      allocate(blocks(1)%diagonal(600,n_s*n_mu))
      blocks(1)%diagonal = 0._wp
      status = NEUTRAL_OK
      do j = 1, n_mu
        do i = 2, n_s-1
          call prepare_point_geometry(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), geometry)
          call qnm_node_block(geometry, setup%grid%s(i), setup%grid%r_e, setup%mass, lambda, setup%m_mode, &
            node_block, status, max_jet=max_jet)
          if (status /= NEUTRAL_OK) return
          blocks(1)%diagonal(1:100*max_jet,i+(j-1)*n_s) = reshape(node_block(:,:,1:max_jet), [100*max_jet])
        end do
      end do
      select case (max_jet)
      case (3)
        blocks(1)%diagonal(301:600,:) = vacuum_one(301:600,:)
        vacuum_minus = blocks(1)%diagonal
      case (1)
        blocks(1)%diagonal(101:300,:) = 1.5_wp*vacuum_one(101:300,:)-0.5_wp*vacuum_minus(101:300,:)
        blocks(1)%diagonal(301:600,:) = vacuum_one(301:600,:)
        deallocate(vacuum_one, vacuum_minus)
      case default
        if (lambda == (1._wp, 0._wp)) vacuum_one = blocks(1)%diagonal
      end select
    end subroutine vacuum_nodes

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

  ! At the admitted grid_s and quad_s, evaluate node blocks N and the metric sources B/chi.
  ! Assemble and scale A = J N, including the boundary and surface rows, and factor once.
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
    type(block_row), allocatable :: vacuum(:), blocks(:)
    type(block_sample_factor) :: factor
    complex(wp), allocatable :: nodes(:,:,:,:,:), u_jets(:,:,:,:,:), field(:,:,:,:), y(:,:), outputs(:,:)
    complex(wp), allocatable :: sources(:,:)
    complex(wp), allocatable :: dsolution(:,:), du_jets(:,:,:,:,:), dy(:,:), doutputs(:,:), dsources(:,:)
    complex(wp), allocatable :: d2solution(:,:), d2u_jets(:,:,:,:,:), d2y(:,:), d2outputs(:,:), d2sources(:,:)
    complex(wp), allocatable :: df_grid(:,:,:), d2f_grid(:,:,:), jet_columns(:,:), surface_dmatter(:,:,:,:,:,:)
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    complex(wp) :: f(3), chi, maps(3,33)
    complex(wp) :: df(3), dmaps(3,33), dnode(600), transform(6,6)
    complex(wp) :: d2f(3), d2maps(3,33)
    real(wp) :: residual, local_rcond, phase, centre_slope, stencil(2*n_order+3,3)
    integer :: n_s, n_mu, nt, n, np, i, j, k, t, jj, first, last, row, band, factorizations, map_first, jet_of(3)
    logical :: with_derivative, with_second, with_metric, one_sided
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
      ! Node blocks: vacuum rows at lambda plus the matter block, with unphased sources divided by chi.
      call quadratic_block_value(setup%vacuum_terms, lambda, vacuum)
      nodes = reshape(vacuum(1)%diagonal, [10, 10, 6, n_s, n_mu])
      deallocate(vacuum)
      allocate(solutions(n,nt), sources(10,nt))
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
            nodes(:,:,1:3,i,j) = nodes(:,:,1:3,i,j)+setup%matter_terms(:,:,:,1,i,j)
            sources = setup%rhs_terms(:,:,1,i,j)
            do k = 1, np
              nodes(:,:,1:3,i,j) = nodes(:,:,1:3,i,j)+f(k)*setup%matter_terms(:,:,:,1+k,i,j)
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
        band, status, matter_block=nodes, block_first=setup%block_first, blocks=blocks, node_blocks_given=.true., &
        mixed_nodes=mixed_nodes)
      if (status /= NEUTRAL_OK) return
      deallocate(nodes)
      if (with_derivative) then
        call solve_block_system(blocks, setup%block_first, row_scale, solutions, residual, status, factorizations, &
          local_rcond, skip_rcond=.not. present(rcond), sample_factor=factor, skip_residual=.not. present(band_residual))
      else
        call solve_block_system(blocks, setup%block_first, row_scale, solutions, residual, status, factorizations, &
          local_rcond, skip_rcond=.not. present(rcond), skip_residual=.not. present(band_residual))
      end if
      if (present(rcond)) rcond = local_rcond
      if (present(band_residual)) band_residual = residual
      if (present(metric_factorizations)) metric_factorizations = factorizations
      if (status /= NEUTRAL_OK) return
      if (.not. with_derivative) deallocate(blocks)
      ! Projection: value, d_r, d_theta of the ten u_k interpolated with the stored weights, mapped per node.
      allocate(u_jets(6,n_s,n_mu,10,nt), y(30,nt))
      do jj = 1, nt
        call helicity_field_jets(setup%grid, setup%powers, solutions(:,jj), field, first_order_only=.not. with_derivative, &
          radial_reach=setup%grid%radial_reach)
        u_jets(:,:,:,:,jj) = field
      end do
      if (with_derivative) then
        ! Subtract A' U in unscaled rows. The centre differentiates only the phase term and the outer row is constant.
        call outgoing_phase(0._wp, setup%grid%r_e, setup%mass, lambda, transform, log_slope_dlambda=centre_slope)
        do k = 1, 10
          row = qnm_unknown_index(n_mu, setup%powers, k, 1, 1)
          if (row > 0) dsolution(row,:) = -centre_slope*solutions(row,:)
        end do
        allocate(jet_columns(60,nt))
        call subtract_metric_derivative(dsolution, u_jets, 1, 1._wp)
        call solve_block_system(blocks, setup%block_first, row_scale, dsolution, residual, status, factorizations, &
          skip_rcond=.true., sample_factor=factor, skip_residual=.true.)
        if (present(metric_factorizations)) metric_factorizations = metric_factorizations+factorizations
        if (status /= NEUTRAL_OK) return
        allocate(du_jets(6,n_s,n_mu,10,nt), dy(30,nt))
        do jj = 1, nt
          call helicity_field_jets(setup%grid, setup%powers, dsolution(:,jj), field, first_order_only=.not. with_second, &
            radial_reach=setup%grid%radial_reach)
          du_jets(:,:,:,:,jj) = field
        end do
      end if
      if (with_second) then
        ! Unscaled second derivative RHS: b'' - 2 A' U' - A'' U. The centre row is affine in lambda.
        do k = 1, 10
          row = qnm_unknown_index(n_mu, setup%powers, k, 1, 1)
          if (row > 0) d2solution(row,:) = -2._wp*centre_slope*dsolution(row,:)
        end do
        call subtract_metric_derivative(d2solution, du_jets, 1, 2._wp)
        call subtract_metric_derivative(d2solution, u_jets, 2, 1._wp)
        call solve_block_system(blocks, setup%block_first, row_scale, d2solution, residual, status, factorizations, &
          skip_rcond=.true., sample_factor=factor, skip_residual=.true.)
        if (present(metric_factorizations)) metric_factorizations = metric_factorizations+factorizations
        if (status /= NEUTRAL_OK) return
        allocate(d2u_jets(6,n_s,n_mu,10,nt), d2y(30,nt))
        do jj = 1, nt
          call helicity_field_jets(setup%grid, setup%powers, d2solution(:,jj), field, first_order_only=.true., &
            radial_reach=setup%grid%radial_reach)
          d2u_jets(:,:,:,:,jj) = field
        end do
      end if
      if (allocated(blocks)) deallocate(blocks)
    end if
    allocate(outputs(3,nt), S(nt,nt))
    S = 0._wp
    if (with_derivative) then
      allocate(doutputs(3,nt), dS(nt,nt))
      dS = 0._wp
    end if
    if (with_second) then
      allocate(d2outputs(3,nt), d2S(nt,nt))
      d2S = 0._wp
    end if
    status = NEUTRAL_BAD_INPUT
    do j = 1, n_mu
      do i = 1, n_s
        if (.not. setup%quad_fluid(i,j)) cycle
        f(1:np) = 1._wp/(quad_s(i,j)-setup%quad_poles(1:np,i,j))
        if (.not. all(ieee_is_finite(real(f(1:np), wp))) .or. .not. all(ieee_is_finite(aimag(f(1:np))))) return
        maps(:,map_first:) = setup%weak_terms(:,map_first:,1,i,j)+lambda*setup%weak_terms(:,map_first:,2,i,j)
        do k = 1, np
          maps(:,map_first:) = maps(:,map_first:)+f(k)*setup%weak_terms(:,map_first:,2+k,i,j)
        end do
        if (with_derivative) then
          df(1:np) = -quad_slope(i,j)*f(1:np)**2
          dmaps(:,map_first:) = setup%weak_terms(:,map_first:,2,i,j)
          do k = 1, np
            dmaps(:,map_first:) = dmaps(:,map_first:)+df(k)*setup%weak_terms(:,map_first:,2+k,i,j)
          end do
        end if
        if (with_second) then
          d2f(1:np) = 2._wp*quad_slope(i,j)**2*f(1:np)**3
          d2maps(:,map_first:) = 0._wp
          do k = 1, np
            d2maps(:,map_first:) = d2maps(:,map_first:)+d2f(k)*setup%weak_terms(:,map_first:,2+k,i,j)
          end do
        end if
        outputs = matmul(maps(:,31:33), setup%quad_trials(:,i,j,:))
        if (with_derivative) doutputs = matmul(dmaps(:,31:33), setup%quad_trials(:,i,j,:))
        if (with_second) d2outputs = matmul(d2maps(:,31:33), setup%quad_trials(:,i,j,:))
        if (with_metric) then
          ! One-sided nodes: value and theta jet by the fluid-side interpolant, d_r by its slope on the values.
          one_sided = .false.
          if (allocated(setup%one_sided)) one_sided = setup%one_sided(i,j)
          if (one_sided) then
            first = setup%one_sided_first(i,j)
            stencil(:,1) = setup%one_sided_weights(:,i,j); stencil(:,2) = setup%one_sided_slopes(:,i,j)
            stencil(:,3) = setup%one_sided_weights(:,i,j)
            jet_of = [1, 1, 3]
          else
            first = setup%stencil_first(i,j)
            do t = 1, 3
              stencil(:,t) = setup%stencil_weights(:,i,j)
            end do
            jet_of = [1, 2, 3]
          end if
          last = min(n_s, first+size(stencil,1)-1)
          do jj = 1, nt
            do t = 1, 3
              do k = 1, 10
                y((t-1)*10+k,jj) = sum(stencil(1:last-first+1,t)*u_jets(jet_of(t),first:last,j,k,jj))
                if (with_derivative) &
                  dy((t-1)*10+k,jj) = sum(stencil(1:last-first+1,t)*du_jets(jet_of(t),first:last,j,k,jj))
                if (with_second) &
                  d2y((t-1)*10+k,jj) = sum(stencil(1:last-first+1,t)*d2u_jets(jet_of(t),first:last,j,k,jj))
              end do
            end do
          end do
          chi = outgoing_factor(setup%x(i,j), setup%grid%r_e, setup%mass, lambda)
          outputs = chi*matmul(maps(:,1:30), y)+outputs
          if (with_derivative) then
            phase = outgoing_phase_argument(setup%x(i,j), setup%grid%r_e, setup%mass)
            doutputs = chi*(matmul(dmaps(:,1:30)-phase*maps(:,1:30), y)+matmul(maps(:,1:30), dy))+doutputs
          end if
          if (with_second) then
            d2outputs = chi*(matmul(d2maps(:,1:30)-2._wp*phase*dmaps(:,1:30)+phase**2*maps(:,1:30), y)+ &
              2._wp*matmul(dmaps(:,1:30)-phase*maps(:,1:30), dy)+matmul(maps(:,1:30), d2y))+d2outputs
          end if
        end if
        do jj = 1, nt
          S(:,jj) = S(:,jj)+setup%volume(i,j)*(setup%quad_trials(1,i,j,:)*outputs(1,jj)- &
            setup%quad_trials(2,i,j,:)*outputs(2,jj)-setup%quad_trials(3,i,j,:)*outputs(3,jj))
          if (with_derivative) dS(:,jj) = dS(:,jj)+setup%volume(i,j)*(setup%quad_trials(1,i,j,:)*doutputs(1,jj)- &
            setup%quad_trials(2,i,j,:)*doutputs(2,jj)-setup%quad_trials(3,i,j,:)*doutputs(3,jj))
          if (with_second) d2S(:,jj) = d2S(:,jj)+setup%volume(i,j)*(setup%quad_trials(1,i,j,:)*d2outputs(1,jj)- &
            setup%quad_trials(2,i,j,:)*d2outputs(2,jj)-setup%quad_trials(3,i,j,:)*d2outputs(3,jj))
        end do
      end do
    end do
    status = NEUTRAL_OK

  contains

    subroutine subtract_metric_derivative(rhs, jets, order, multiplier)
      complex(wp), intent(inout) :: rhs(:,:)
      complex(wp), intent(in) :: jets(:,:,:,:,:)
      integer, intent(in) :: order
      real(wp), intent(in) :: multiplier
      integer :: i, j, k, t, node, row

      do j = 1, n_mu
        do i = 2, n_s-1
          node = i+(j-1)*n_s
          if (order == 1) then
            dnode = setup%vacuum_terms(1,1)%diagonal(:,node)+2._wp*lambda*setup%vacuum_terms(1,2)%diagonal(:,node)
          else
            dnode = 2._wp*setup%vacuum_terms(1,2)%diagonal(:,node)
          end if
          if (setup%fluid(i,j)) then
            do k = 1, np
              if (order == 1) then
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
          do t = 1, 6
            do k = 1, 10
              jet_columns((t-1)*10+k,:) = jets(t,i,j,k,:)
            end do
          end do
          row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
          rhs(row:row+9,:) = rhs(row:row+9,:)-multiplier*matmul(reshape(dnode, [10,60]), jet_columns)
        end do
      end do
    end subroutine subtract_metric_derivative

    ! Corrected surface moments of T1-T3 (records/qnm/il_surface_package_d1.md, revision) in the coefficient form: the
    ! row R_i[S - chi M J_u]/chi(s_i) with product points from their pole form, minus the kernel times the nodal rows,
    ! each term carried by chi(y)/chi(s_i) and its lambda derivatives; matter moments to jets 1-5 and to dnode.
    subroutine surface_rows_form()
      complex(wp), allocatable :: delta(:,:,:,:), zeroth(:,:,:,:,:), first_moment(:,:,:,:,:)
      complex(wp) :: matter_point(10,10,3,0:2), sources_point(10,nt,0:2), source(10,nt,0:2)
      complex(wp) :: pf(3), dpf(3), d2pf(3), s_point, slope, chi_node, rows(10,nt,0:2), nodal_matter(10,10,3,0:2)
      complex(wp) :: rho(0:2)
      real(wp) :: x, phi, scale
      integer :: j, i, index, d, node, endpoint, row, lo, hi, order, k, o

      order = 0
      if (with_derivative) order = 1
      if (with_second) order = 2
      if (order > 0) then
        allocate(surface_dmatter(10,10,5,maxval(setup%surface_last-setup%surface_first)+1,n_mu,order))
        surface_dmatter = 0._wp
      end if
      do j = 1, n_mu
        lo = setup%surface_first(j); hi = setup%surface_last(j)
        if (hi < lo) cycle
        mixed_nodes(lo:hi,j) = .true.
        allocate(delta(10,nt,lo:hi,0:order), zeroth(10,10,3,lo:hi,0:order), first_moment(10,10,3,lo:hi,0:order))
        delta = 0._wp; zeroth = 0._wp; first_moment = 0._wp
        do index = 1, size(setup%point_x)
          if (setup%point_ray(index) /= j) cycle
          x = setup%point_x(index)
          slope = -ii*setup%point_admission(1,index)
          s_point = slope*(lambda+ii*real(setup%m_mode,wp)*setup%Omega)
          pf(1:np) = 1._wp/(s_point-setup%point_poles(1:np,index))
          status = NEUTRAL_BAD_INPUT
          if (.not. all(ieee_is_finite(real(pf(1:np), wp))) .or. .not. all(ieee_is_finite(aimag(pf(1:np))))) return
          dpf(1:np) = -slope*pf(1:np)**2
          d2pf(1:np) = 2._wp*slope**2*pf(1:np)**3
          matter_point = 0._wp; sources_point = 0._wp
          matter_point(:,:,:,0) = setup%point_matter(:,:,:,1,index)
          sources_point(:,:,0) = setup%point_rhs(:,:,1,index)
          do k = 1, np
            matter_point(:,:,:,0) = matter_point(:,:,:,0)+pf(k)*setup%point_matter(:,:,:,1+k,index)
            matter_point(:,:,:,1) = matter_point(:,:,:,1)+dpf(k)*setup%point_matter(:,:,:,1+k,index)
            matter_point(:,:,:,2) = matter_point(:,:,:,2)+d2pf(k)*setup%point_matter(:,:,:,1+k,index)
            sources_point(:,:,0) = sources_point(:,:,0)+pf(k)*setup%point_rhs(:,:,1+k,index)
            sources_point(:,:,1) = sources_point(:,:,1)+dpf(k)*setup%point_rhs(:,:,1+k,index)
            sources_point(:,:,2) = sources_point(:,:,2)+d2pf(k)*setup%point_rhs(:,:,1+k,index)
          end do
          do endpoint = 1, 2
            node = setup%point_cell(index)+endpoint-1
            if (node < lo .or. node > hi) cycle
            ! Unphased sources over chi(s_node): d/dlambda of 1/chi(s_node) is phi(s_node)/chi(s_node).
            phi = outgoing_phase_argument(setup%grid%s(node), setup%grid%r_e, setup%mass)
            chi_node = outgoing_factor(setup%grid%s(node), setup%grid%r_e, setup%mass, lambda)
            source = 0._wp
            source(:,:,0) = setup%point_w(endpoint,1,index)*setup%point_density(:,:,index)
            source = source+setup%point_w(endpoint,2,index)*sources_point
            delta(:,:,node,0) = delta(:,:,node,0)+source(:,:,0)/chi_node
            if (order >= 1) delta(:,:,node,1) = delta(:,:,node,1)+(source(:,:,1)+phi*source(:,:,0))/chi_node
            if (order >= 2) delta(:,:,node,2) = delta(:,:,node,2)+ &
              (source(:,:,2)+2._wp*phi*source(:,:,1)+phi**2*source(:,:,0))/chi_node
            call phase_ratio(x, node, rho)
            rho = setup%point_w(endpoint,2,index)*rho
            call add_phased(zeroth(:,:,:,node,:), rho, matter_point, order)
            call add_phased(first_moment(:,:,:,node,:), (x-setup%grid%s(node))*rho, matter_point, order)
          end do
        end do
        do i = lo, hi
          do d = -6, 4
            node = i+d
            if (node < 2 .or. node > n_s-1) cycle
            call phase_ratio(setup%grid%s(node), i, rho)
            rho = -setup%surface_kernel(d)*rho
            row = qnm_unknown_index(n_mu, setup%powers, 1, node, j)
            rows(:,:,0) = solutions(row:row+9,:)
            if (order >= 1) rows(:,:,1) = dsolution(row:row+9,:)
            if (order >= 2) rows(:,:,2) = d2solution(row:row+9,:)
            delta(:,:,i,0) = delta(:,:,i,0)+rho(0)*rows(:,:,0)
            if (order >= 1) delta(:,:,i,1) = delta(:,:,i,1)+rho(0)*rows(:,:,1)+rho(1)*rows(:,:,0)
            if (order >= 2) delta(:,:,i,2) = delta(:,:,i,2)+rho(0)*rows(:,:,2)+2._wp*rho(1)*rows(:,:,1)+ &
              rho(2)*rows(:,:,0)
            if (.not. setup%fluid(node,j)) cycle
            pf(1:np) = 1._wp/(grid_s(node,j)-setup%grid_poles(1:np,node,j))
            nodal_matter = 0._wp
            nodal_matter(:,:,:,0) = setup%matter_terms(:,:,:,1,node,j)
            do k = 1, np
              nodal_matter(:,:,:,0) = nodal_matter(:,:,:,0)+pf(k)*setup%matter_terms(:,:,:,1+k,node,j)
              if (order >= 1) nodal_matter(:,:,:,1) = nodal_matter(:,:,:,1)+ &
                df_grid(k,node,j)*setup%matter_terms(:,:,:,1+k,node,j)
              if (order >= 2) nodal_matter(:,:,:,2) = nodal_matter(:,:,:,2)+ &
                d2f_grid(k,node,j)*setup%matter_terms(:,:,:,1+k,node,j)
            end do
            call add_phased(zeroth(:,:,:,i,:), rho, nodal_matter, order)
            call add_phased(first_moment(:,:,:,i,:), (setup%grid%s(node)-setup%grid%s(i))*rho, nodal_matter, order)
          end do
        end do
        do i = lo, hi
          row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
          solutions(row:row+9,:) = solutions(row:row+9,:)+delta(:,:,i,0)
          if (order >= 1) dsolution(row:row+9,:) = dsolution(row:row+9,:)+delta(:,:,i,1)
          if (order >= 2) d2solution(row:row+9,:) = d2solution(row:row+9,:)+delta(:,:,i,2)
          scale = setup%grid%r_e/(1._wp-setup%grid%s(i))**2
          nodes(:,:,1:3,i,j) = nodes(:,:,1:3,i,j)+zeroth(:,:,:,i,0)
          nodes(:,:,2,i,j) = nodes(:,:,2,i,j)+scale*first_moment(:,:,1,i,0)
          nodes(:,:,4,i,j) = nodes(:,:,4,i,j)+scale*first_moment(:,:,2,i,0)
          nodes(:,:,5,i,j) = nodes(:,:,5,i,j)+scale*first_moment(:,:,3,i,0)
          do o = 1, order
            surface_dmatter(:,:,1:3,i-lo+1,j,o) = zeroth(:,:,:,i,o)
            surface_dmatter(:,:,2,i-lo+1,j,o) = surface_dmatter(:,:,2,i-lo+1,j,o)+scale*first_moment(:,:,1,i,o)
            surface_dmatter(:,:,4,i-lo+1,j,o) = scale*first_moment(:,:,2,i,o)
            surface_dmatter(:,:,5,i-lo+1,j,o) = scale*first_moment(:,:,3,i,o)
          end do
        end do
        deallocate(delta, zeroth, first_moment)
      end do
      status = NEUTRAL_OK
    end subroutine surface_rows_form

    ! chi(y)/chi(s_target) and its first two lambda derivatives (d/dlambda is -(phi(y)-phi(s_target)) times it).
    subroutine phase_ratio(y, target, ratio)
      real(wp), intent(in) :: y
      integer, intent(in) :: target
      complex(wp), intent(out) :: ratio(0:2)
      real(wp) :: shift

      shift = outgoing_phase_argument(y, setup%grid%r_e, setup%mass)- &
        outgoing_phase_argument(setup%grid%s(target), setup%grid%r_e, setup%mass)
      ratio(0) = outgoing_factor(y, setup%grid%r_e, setup%mass, lambda)/ &
        outgoing_factor(setup%grid%s(target), setup%grid%r_e, setup%mass, lambda)
      ratio(1) = -shift*ratio(0)
      ratio(2) = shift**2*ratio(0)
    end subroutine phase_ratio

    ! target += ratio x block with the product rule through the derivative order of this evaluation.
    subroutine add_phased(target, ratio, block_terms, order)
      complex(wp), intent(inout) :: target(:,:,:,0:)
      integer, intent(in) :: order
      complex(wp), intent(in) :: ratio(0:2), block_terms(:,:,:,0:)

      target(:,:,:,0) = target(:,:,:,0)+ratio(0)*block_terms(:,:,:,0)
      if (order >= 1) target(:,:,:,1) = target(:,:,:,1)+ratio(0)*block_terms(:,:,:,1)+ratio(1)*block_terms(:,:,:,0)
      if (order >= 2) target(:,:,:,2) = target(:,:,:,2)+ratio(0)*block_terms(:,:,:,2)+ &
        2._wp*ratio(1)*block_terms(:,:,:,1)+ratio(2)*block_terms(:,:,:,0)
    end subroutine add_phased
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
    type(potential_qnm_result) :: empty_result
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
        result%status, result%last_step, result%spread, stagnation)
      if (result%status == NEUTRAL_OK) call final_evaluation()
      if (result%status == NEUTRAL_OK) then
        call report_work()
        return
      end if
      newton_failure = result%status
      result = empty_result
    end if
    if (model_driver) then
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
