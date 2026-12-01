program test_potential_qnm
  ! IL potential QNM solver on the N=1 K=100 polytrope, m = +-2, even sector, l = 2 f-mode, nonrotating
  ! (records/qnm/fullgr_qnm_lane3.md) and rigidly rotating at fixed central energy density
  ! (records/qnm/fullgr_qnm_lane4.md). Arguments: parameter file, mode (ci | root | mirror | variants | damping |
  ! surface | cutcell | rotating | single | conjugate | rotating_ci | equilibrium | band | survey),
  ! then optional SDIV, n_mu, j_max and
  ! a seed omega (real, imaginary). CI and root use start_omega if arguments 6-7 are absent; survey finds roots
  ! without a seed. Single and conjugate take the axis ratio (8).
  ! Single also takes m (9); equilibrium takes the axis ratios from the namelist.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use, intrinsic :: iso_fortran_env, only: output_unit
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, THEORY_ST, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, G, KAPPA, KSCALE, n_PT, &
    neutral_equilibrium_tol, mass, r_circ, initialize_theory, Omega_e, Omega_K, T_kin, mass_p, mass_0, MSUN, &
    FIX1, Mb_goal, SHOOT_FIX1_HC, ACCURACY, surrogate, SURROGATE_RATIONAL, SURROGATE_LOEWNER
  use eos_mod, only: loadEos, p_at_e, h_at_p, e_at_h
  use shoot_mod, only: shoot_single
  use cheb_mod, only: cheb_std_base, cheb_get_val_point, cheb_get_deriv_point
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use miscellaneous_mod, only: quasiradial_omega_per_hz
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE, NEUTRAL_LINEAR_FAILURE
  use qnm_tensor_grid_mod, only: helicity_powers, qnm_unknown_index
  use qnm_mode_mod, only: qnm_survey_settings, qnm_survey_result
  use qnm_survey_route_mod, only: potential_spherical_trials, potential_rotating_trials
  use potential_qnm_mod, only: potential_qnm_setup, potential_qnm_result, prepare_potential_qnm, &
    evaluate_potential_qnm, solve_potential_qnm, potential_qnm_node_counts, &
    survey_potential_band, potential_qnm_survey_work, survey_potential_background, potential_frequency_hull, &
    potential_qnm_reflection_check, nested_columns
  use test_utils, only: assert_true, max_or_nan, test_summary
  implicit none
  integer, parameter :: clock_kind = selected_int_kind(18)
  integer :: n_mu = 6, j_max = 8, k_max = 1, m_mode = 2
  real(wp) :: background_energy = 2.0e15_wp, reference_mass = 0.06535976371508003512_wp
  real(wp) :: reference_radius = 0.3260337980537311950_wp, re_bar = 1.e-3_wp, im_bar = 0.1_wp
  real(wp) :: residual_bar = 1.e-8_wp, cowling_start = 0._wp
  ! Baryon mass goal [Msun]: > 0 solves every equilibrium at that baryon mass (shoot_single, FIX1 Mb_goal); 0 keeps
  ! the central energy density fixed. reference_omega = 0 makes the reference comparison report-only.
  real(wp) :: baryon_mass_goal = 0._wp
  complex(wp) :: reference_omega = (1.66144677455371066_wp, 8.1934163269157647e-4_wp)
  ! Rotating modes (parameter file potential_qnm_rotating.nml).
  real(wp) :: axis_ratios(8) = 0._wp, ci_axis_ratio = 0._wp, cut_bar = 0._wp, r3_bar = 0._wp
  real(wp) :: ci_re_bar = 0._wp, ci_im_bar = 0._wp
  complex(wp) :: nonrotating_root = (0._wp, 0._wp), start_omega = (0._wp, 0._wp), rotating_reference = (0._wp, 0._wp)
  real(wp) :: survey_band(2) = [0.3_wp, 11.5_wp], survey_axis = 1._wp
  integer :: survey_spherical_trials(2,2) = potential_spherical_trials
  integer :: survey_rotating_trials(2,3) = potential_rotating_trials
  complex(wp) :: survey_reference_roots(4) = (0._wp, 0._wp)
  logical :: survey_reconverge = .false.
  logical :: survey_measure = .false.
  integer :: survey_hermite_samples = 9
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file, argument
  character(len=256) :: survey_reference_file = ''
  character(len=16) :: mode = 'ci'
  character(len=7) :: root_driver = 'default'
  type(potential_qnm_setup), target :: setup
  type(potential_qnm_result) :: result
  real(wp) :: model_mass, model_radius, allowance, nan, t0, t1
  complex(wp) :: seed
  integer :: unit, ios, n, directory_end
  logical :: seeded
  logical :: separate_m_setup = .false., matched_admission = .false., pointwise_search = .false.
  namelist /potential_qnm/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, n_mu, &
    j_max, k_max, reference_omega, reference_mass, reference_radius, re_bar, im_bar, residual_bar, cowling_start, &
    axis_ratios, ci_axis_ratio, cut_bar, r3_bar, ci_re_bar, ci_im_bar, nonrotating_root, start_omega, &
    rotating_reference, baryon_mass_goal, root_driver, separate_m_setup, matched_admission, survey_band, &
    survey_spherical_trials, survey_reference_roots, survey_reconverge, m_mode, survey_axis, survey_rotating_trials, &
    pointwise_search, survey_measure, survey_hermite_samples, surrogate, survey_reference_file
  namelist /survey_reference/ survey_reference_roots

  nan = ieee_value(1._wp, ieee_quiet_nan)
  surrogate = 0
  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_potential_qnm: missing parameter file'
  read(unit, nml=potential_qnm, iostat=ios)
  if (ios /= 0) error stop 'test_potential_qnm: invalid parameters'
  if (len_trim(survey_reference_file) > 0) then
    close(unit)
    directory_end = index(parameter_file, '/', back=.true.)
    open(newunit=unit, file=parameter_file(:directory_end)//trim(survey_reference_file), status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'test_potential_qnm: missing survey reference file'
    survey_reference_roots = (0._wp, 0._wp)
  end if
  read(unit, nml=survey_reference, iostat=ios); close(unit)
  if (ios > 0) error stop 'test_potential_qnm: invalid survey reference block'
  if (len_trim(survey_reference_file) > 0) then
    if (ios /= 0 .or. .not. all(abs(survey_reference_roots) > 0._wp)) &
      error stop 'test_potential_qnm: invalid survey reference roots'
  end if
  if (root_driver /= 'default' .and. root_driver /= 'muller' .and. root_driver /= 'newton') &
    error stop 'test_potential_qnm: invalid root_driver'
  if (command_argument_count() >= 2) call get_command_argument(2, mode)
  if (mode == 'survey' .and. surrogate /= SURROGATE_RATIONAL .and. surrogate /= SURROGATE_LOEWNER) &
    error stop 'test_potential_qnm: select the survey surrogate in the namelist'
  if (command_argument_count() >= 3) call integer_argument(3, SDIV)
  if (command_argument_count() >= 4) call integer_argument(4, n_mu)
  if (command_argument_count() >= 5) call integer_argument(5, j_max)
  seeded = command_argument_count() >= 7
  if (seeded) seed = cmplx(real_argument(6), real_argument(7), wp)
  if ((mode == 'ci' .or. mode == 'root') .and. .not. seeded) then
    if (start_omega == (0._wp, 0._wp)) &
      error stop 'test_potential_qnm: ci and root need a seed. Use survey mode to find roots.'
    seed = start_omega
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
  if (baryon_mass_goal > 0._wp) call fix_baryon_mass()
  model_mass = mass*G/(C*C*sqrt(KAPPA)); model_radius = r_circ/sqrt(KAPPA)
  allowance = 0._wp
  if (reference_mass > 0._wp .and. reference_radius > 0._wp) allowance = &
    0.5_wp*(model_mass-reference_mass)/reference_mass-1.5_wp*(model_radius-reference_radius)/reference_radius
  write(*,'(A,A,3I5,2I4,A,A)') 'PQNM_INPUT eos SDIV MDIV n_mu j_max k_max: ', trim(equation_of_state), SDIV, MDIV, &
    n_mu, j_max, k_max, '  mode ', trim(mode)
  write(*,'(A,2ES20.12,A,ES12.4)') 'PQNM_BACKGROUND M, areal R (code): ', model_mass, model_radius, '  r_e ', r_e
  if (reference_mass > 0._wp .and. reference_radius > 0._wp) &
    write(*,'(A,2ES12.4,A,ES12.4)') 'PQNM_BACKGROUND dM/M, dR/R vs reference: ', &
      (model_mass-reference_mass)/reference_mass, (model_radius-reference_radius)/reference_radius, &
      '  expected relative shift 1/2 dM/M - 3/2 dR/R: ', allowance
  if (baryon_mass_goal > 0._wp) then
    write(*,'(A,ES22.14)') 'PQNM_UNITS omega code -> rad/s factor C/sqrt(KAPPA): ', C/sqrt(KAPPA)
    call report_model()
  end if

  select case (trim(mode))
  case ('ci', 'root')
    call cpu_time(t0)
    call prepare(m_mode, SDIV)
    if (mode == 'ci' .and. cowling_start /= 0._wp) then
      call solve_potential_qnm(setup, cowling_start*[1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp]*(1._wp, 0._wp), &
        result, cowling=.true.)
      write(*,'(A,2ES20.12,A,I3)') 'PQNM_START Cowling root ', result%omega, '  iterations ', result%iterations
      call assert_true('Cowling root converged', result%status == NEUTRAL_OK)
    end if
    call root_at(seed, 1.e-10_wp, .false.)
    call cpu_time(t1)
    write(*,'(A,F9.1)') 'PQNM_COST cpu s (setup and solves): ', t1-t0
    call assert_true('f-mode root converged', result%status == NEUTRAL_OK)
    call compare(result%omega)
    call report_nodes()
    call assert_true('reduced-system residual', result%reduced_residual <= residual_bar)
    if (trim(mode) == 'root') call pole_proximity()
    if (trim(mode) == 'ci') call route_check(result%omega)
    if (trim(mode) == 'ci') call refusals()
  case ('mirror')
    call mirror()
  case ('variants')
    call variants()
  case ('damping')
    call damping()
  case ('surface')
    call surface_node()
  case ('cutcell')
    call cut_cell_roots()
  case ('rotating')
    call rotating_sequence()
  case ('single')
    call single_model()
  case ('equilibrium')
    do n = 1, count(axis_ratios > 0._wp)
      call equilibrium(axis_ratios(n))
    end do
  case ('band')
    call band_report()
  case ('survey')
    call survey_report()
  case ('form_second')
    call prepare(2, SDIV)
    call second_form_check(1.5_wp)
    call second_form_check(7.5_wp)
    do n = 1, 3
      call equilibrium(1._wp-0.04_wp*n)
    end do
    call prepare(2, SDIV)
    call second_form_check(1.5_wp)
    call second_form_check(7.5_wp)
    call second_form_check(-3._wp)
    call second_form_check(-7.5_wp)
  case ('conjugate')
    call conjugate_symmetry()
  case ('rotating_ci')
    call rotating_ci()
  case ('anchor')
    write(*, nml=potential_qnm)
    call equilibrium(ci_axis_ratio)
    call prepare(m_mode, SDIV)
    call root_at(start_omega, 1.e-12_wp, .true.)
    call assert_true('pointwise anchor converged', result%status == NEUTRAL_OK .and. &
      result%reduced_residual <= residual_bar .and. result%pointwise_factorizations > 0)
  case default
    error stop 'test_potential_qnm: unknown mode'
  end select
  call test_summary('potential_qnm')

contains

  subroutine prepare(m, n_s)
    integer, intent(in) :: m, n_s
    call prepare_potential_qnm(m, n_s, n_mu, j_max, k_max, setup, coefficient_form=.not. pointwise_search)
    call assert_true('setup accepted', setup%status == NEUTRAL_OK)
  end subroutine prepare

  ! Coefficient form against the pointwise route at four frequencies
  ! around omega: relative Frobenius gap of the pencil, statuses and admission margins.
  subroutine route_check(omega)
    use perturbation_grid_mod, only: block_row
    use stationary_metric_mod, only: stationary_point, prepare_point_geometry
    use qnm_tensor_grid_mod, only: qnm_node_block, helicity_components, quadratic_block_value
    use potential_closure_mod, only: potential_point, prepare_potential_point, evaluate_potential_closure
    complex(wp), intent(in) :: omega
    complex(wp), parameter :: factors(4) = [(1._wp, 0._wp), (1.01_wp, 0.002_wp), (0.97_wp, 0._wp), (1.05_wp, -0.01_wp)]
    complex(wp), parameter :: ii = (0._wp, 1._wp), held_out = (0.5_wp, 0.5_wp), sample_s(2:3) = [-ii, 2._wp*ii]
    integer, parameter :: grid_source = 1, product_source = 2, quadrature = 3
    real(wp), parameter :: setup_bar = 1.e-12_wp
    complex(wp), allocatable :: s_form(:,:), s_point(:,:)
    complex(wp), allocatable :: slope(:,:), s_plus(:,:), s_minus(:,:)
    complex(wp), allocatable :: direct_vacuum(:,:)
    complex(wp) :: value_slope, value_plus, value_minus
    complex(wp) :: value, saved_coefficient, lambda, inverse_pole, vacuum_block(10,10,6)
    complex(wp) :: unit_jets(6,10,10,6), unit_gradient(4,4,4,10,6), jets(6,10), gradient(4,4,4), potential_jets(3)
    complex(wp) :: force(4), velocity(4), density, pressure, stress(4,4), flux(4), source(2)
    complex(wp) :: matter(10,30), rhs(10,setup%nt), weak(3,33)
    complex(wp) :: matter_terms(10,30,4), rhs_terms(10,setup%nt,4), weak_terms(3,33,5)
    type(block_row), allocatable :: fitted_vacuum(:)
    type(stationary_point) :: geometry
    type(potential_point) :: at
    real(wp) :: margin_form, margin_point, ratio, gap, h, value_gap, x, r, mu, e, p, cs2, q(4,6), c, eight_pi
    real(wp) :: poles(3), admission(2), trials(3,setup%nt), scale(2), setup_gap(0:3), wrong_gap
    integer :: k, status_form, status_point, status_plus, status_minus
    integer :: i, j, n_s, node, node_count, node_rows, map_kind, sample, column, t, n_trial, first_sample, counts(0:3)
    integer :: wrong
    call assert_true('coefficient form held', setup%coefficient_form)
    do k = 1, 4
      call evaluate_potential_qnm(setup, omega*factors(k), value, status_form, pencil=s_form, margin=margin_form)
      call evaluate_potential_qnm(setup, omega*factors(k), value, status_point, pencil=s_point, margin=margin_point, &
        lagrangian_ratio=ratio, pointwise=.true.)
      gap = huge(1._wp)
      if (status_form == NEUTRAL_OK .and. status_point == NEUTRAL_OK) &
        gap = sqrt(sum(abs(s_form-s_point)**2)/sum(abs(s_point)**2))
      write(*,'(A,2ES12.4,A,ES10.2,A,ES10.2)') 'PQNM_FORM omega ', omega*factors(k), '  pencil gap ', gap, &
        '  margin difference ', abs(margin_form-margin_point)
      call assert_true('coefficient form reproduces the pencil', gap <= 1.e-12_wp)
      call assert_true('both routes give one admission margin', abs(margin_form-margin_point) <= 1.e-14_wp*margin_point)
      if (k == 1) call assert_true('form root reproduces the pointwise Lagrangian ratio with no pointwise LU', &
        result%status == NEUTRAL_OK .and. result%pointwise_factorizations == 0 .and. &
        all(ieee_is_finite([ratio, result%lagrangian_ratio])) .and. &
        abs(result%lagrangian_ratio-ratio) <= 1.e-11_wp*abs(ratio))
    end do
    h = 1.e-5_wp*abs(omega)
    call evaluate_potential_qnm(setup, omega, value, status_form, pencil_dlambda=slope, value_domega=value_slope)
    call evaluate_potential_qnm(setup, omega+h, value_plus, status_plus, pencil=s_plus)
    call evaluate_potential_qnm(setup, omega-h, value_minus, status_minus, pencil=s_minus)
    gap = huge(1._wp); value_gap = gap
    if (all([status_form, status_plus, status_minus] == NEUTRAL_OK)) then
      gap = sqrt(sum(abs(slope-(s_plus-s_minus)/cmplx(0._wp, 2._wp*h, wp))**2)/sum(abs(slope)**2))
      value_gap = abs(value_slope-(value_plus-value_minus)/(2._wp*h))/abs(value_slope)
    end if
    write(*,'(A,2ES11.3)') 'PQNM_DERIVATIVE relative pencil, eigenvalue gaps ', gap, value_gap
    call assert_true('coefficient form pencil derivative', gap <= 1.e-7_wp)
    call assert_true('coefficient form eigenvalue derivative', value_gap <= 1.e-6_wp)

    n_s = setup%grid%n_s
    allocate(direct_vacuum(600,n_s*setup%grid%n_mu))
    direct_vacuum = 0._wp
    do j = 1, setup%grid%n_mu
      do i = 2, n_s-1
        call prepare_point_geometry(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), geometry)
        call qnm_node_block(geometry, setup%grid%s(i), setup%grid%r_e, setup%mass, held_out, setup%m_mode, &
          vacuum_block, status_point)
        call assert_true('direct vacuum block accepted', status_point == NEUTRAL_OK)
        if (status_point /= NEUTRAL_OK) return
        direct_vacuum(:,i+(j-1)*n_s) = reshape(vacuum_block, [600])
      end do
    end do
    scale(1) = max(maxval(abs(direct_vacuum)), tiny(1._wp))
    saved_coefficient = setup%vacuum_terms(1,0)%diagonal(1,2)
    do wrong = 0, 1
      if (wrong == 1) setup%vacuum_terms(1,0)%diagonal(1,2) = saved_coefficient+0.01_wp*scale(1)
      call quadratic_block_value(setup%vacuum_terms, held_out, fitted_vacuum)
      gap = max_or_nan([abs(fitted_vacuum(1)%diagonal-direct_vacuum)])/scale(1)
      if (wrong == 0) setup_gap(0) = gap
      if (wrong == 1) wrong_gap = gap
    end do
    setup%vacuum_terms(1,0)%diagonal(1,2) = saved_coefficient
    call assert_true('corrupt stored vacuum coefficient fails the held-out comparison', &
      ieee_is_finite(wrong_gap) .and. wrong_gap > setup_bar)

    ! Evaluate the same unit jets and point closure used by setup at every held-out point.
    counts = 0
    counts(0) = (n_s-2)*setup%grid%n_mu
    setup_gap(1:) = 0._wp
    eight_pi = 8._wp*acos(-1._wp)
    do map_kind = grid_source, quadrature
      node_rows = n_s
      if (map_kind == quadrature) node_rows = size(setup%quad_fluid,1)
      node_count = node_rows*setup%grid%n_mu
      n_trial = setup%nt
      first_sample = 2
      if (map_kind == product_source) then
        if (.not. allocated(setup%point_poles)) cycle
        node_count = size(setup%point_poles,2)
      else if (map_kind == quadrature) then
        n_trial = 3
        first_sample = 3
      end if
      do node = 1, node_count
        i = mod(node-1,node_rows)+1
        j = (node-1)/node_rows+1
        select case (map_kind)
        case (grid_source)
          if (.not. setup%fluid(i,j)) cycle
          x = setup%grid%s(i); q = setup%grid%potentials(:,:,i,j)
          e = setup%e(i,j); p = setup%p(i,j); cs2 = setup%cs2(i,j)
          trials = setup%trial_jets(:,i,j,:)
          poles = setup%grid_poles(:,i,j); admission = setup%grid_admission(:,i,j)
          matter_terms = reshape(setup%matter_terms(:,:,:,:,i,j), [10,30,4]); rhs_terms = setup%rhs_terms(:,:,:,i,j)
        case (product_source)
          j = setup%point_ray(node)
          x = setup%point_x(node); q = setup%point_q(:,:,node)
          p = setup%point_ratio(node); e = 1._wp-p; cs2 = 1._wp
          trials = setup%point_trials(:,:,node)
          poles = setup%point_poles(:,node); admission = setup%point_admission(:,node)
          matter_terms = reshape(setup%point_matter(:,:,:,:,node), [10,30,4]); rhs_terms = setup%point_rhs(:,:,:,node)
        case (quadrature)
          if (.not. setup%quad_fluid(i,j)) cycle
          x = setup%x(i,j); q = setup%q(:,:,i,j)
          e = setup%qe(i,j); p = setup%qp(i,j); cs2 = setup%qcs2(i,j)
          poles = setup%quad_poles(:,i,j); admission = setup%quad_admission(:,i,j)
          weak_terms = setup%weak_terms(:,:,:,i,j)
        end select
        r = setup%grid%r_e*x/(1._wp-x)
        mu = setup%grid%mu(j)
        c = max(1._wp, sqrt(admission(2)))
        do sample = first_sample, 3
          lambda = ii*(c*sample_s(sample))/admission(1)-ii*real(setup%m_mode,wp)*setup%Omega
          call prepare_potential_point(r, mu, q, setup%Omega, setup%m_mode, lambda, e, p, cs2, at, status_point)
          call assert_true('held-out fluid sample admitted', status_point == NEUTRAL_OK)
          if (status_point /= NEUTRAL_OK) return
          if (map_kind /= quadrature) at%geometry%density_response = 0._wp
          call qnm_node_block(at%geometry, x, setup%grid%r_e, setup%mass, lambda, setup%m_mode, vacuum_block, &
            status_point, unit_jets=unit_jets, unit_gradient=unit_gradient, skip_rows=.true., max_jet=3)
          call assert_true('held-out first jets accepted', status_point == NEUTRAL_OK)
          if (status_point /= NEUTRAL_OK) return
          do column = 1, 30+n_trial
            potential_jets = 0._wp
            if (column <= 30) then
              k = mod(column-1,10)+1
              t = (column-1)/10+1
              jets = unit_jets(:,:,k,t); gradient = unit_gradient(:,:,:,k,t)
            else
              jets = 0._wp; gradient = 0._wp
              if (map_kind == quadrature) then
                potential_jets(column-30) = 1._wp
              else
                potential_jets = cmplx(trials(:,column-30), 0._wp, wp)
              end if
            end if
            call evaluate_potential_closure(at, jets, gradient, potential_jets, force, velocity, density, pressure, &
              stress, flux, source, status_point)
            call assert_true('held-out fluid closure accepted', status_point == NEUTRAL_OK)
            if (status_point /= NEUTRAL_OK) return
            if (map_kind == quadrature) then
              weak(:,column) = [lambda*flux(1)+ii*real(setup%m_mode,wp)*flux(4)+source(1)+source(2), flux(2), flux(3)]
            else if (column <= 30) then
              call helicity_components(r, mu, -eight_pi*stress, matter(:,column))
            else
              call helicity_components(r, mu, eight_pi*stress, rhs(:,column-30))
            end if
          end do
          if (map_kind == quadrature) then
            scale(1) = max(maxval(abs(weak)), tiny(1._wp))
            do k = 1, setup%poles
              weak = weak-weak_terms(:,:,2+k)/(at%s-poles(k))
            end do
            gap = max_or_nan([abs(weak-(weak_terms(:,:,1)+lambda*weak_terms(:,:,2)))])/scale(1)
          else
            scale = max([maxval(abs(matter)), maxval(abs(rhs))], tiny(1._wp))
            do k = 1, setup%poles
              matter = matter-matter_terms(:,:,1+k)/(at%s-poles(k))
              rhs = rhs-rhs_terms(:,:,1+k)/(at%s-poles(k))
            end do
            gap = max_or_nan([abs(matter-matter_terms(:,:,1))/scale(1), abs(rhs-rhs_terms(:,:,1))/scale(2)])
          end if
          setup_gap(map_kind) = max_or_nan([setup_gap(map_kind), gap])
        end do
        counts(map_kind) = counts(map_kind)+1
      end do
    end do
    write(*,'(A,4I7,5ES13.4)') 'PQNM_SETUP_FORM nodes and gaps (vacuum, grid, product, weak), corrupt gap ', &
      counts, setup_gap, wrong_gap
    call assert_true('held-out comparisons covered all setup points', counts(grid_source) == count(setup%fluid) .and. &
      counts(quadrature) == count(setup%quad_fluid) .and. all(counts > 0))
    if (allocated(setup%point_x)) call assert_true('all surface product points checked', counts(product_source) == size(setup%point_x))
    call assert_true('all setup maps agree with the held-out assemblies', all(setup_gap <= setup_bar))
  end subroutine route_check

  subroutine second_form_check(frequency)
    real(wp), intent(in) :: frequency
    integer, parameter :: offsets(6) = [-3, -2, -1, 1, 2, 3], weights(6) = [-1, 9, -45, 45, -9, 1]
    complex(wp), allocatable :: derivative(:,:), second(:,:), numerical(:,:)
    complex(wp) :: value
    real(wp) :: h, gap
    integer :: k, status, factorizations

    h = 1.e-3_wp*abs(frequency)
    call evaluate_potential_qnm(setup, cmplx(frequency, 0._wp, wp), value, status, pencil_dlambda2=second, &
      factorizations=factorizations)
    call assert_true('second derivative uses one metric LU', status == NEUTRAL_OK .and. factorizations == 1)
    if (status /= NEUTRAL_OK) return
    allocate(numerical(size(second,1),size(second,2)))
    numerical = 0._wp
    do k = 1, size(offsets)
      call evaluate_potential_qnm(setup, cmplx(frequency+offsets(k)*h, 0._wp, wp), value, status, pencil_dlambda=derivative)
      call assert_true('first derivative stencil admitted', status == NEUTRAL_OK)
      if (status /= NEUTRAL_OK) return
      numerical = numerical+weights(k)*derivative
    end do
    numerical = numerical/cmplx(0._wp, 60._wp*h, wp)
    gap = sqrt(sum(abs(second-numerical)**2)/sum(abs(second)**2))
    write(*,'(A,F7.2,A,ES16.8)') 'PQNM_SECOND omega ', frequency, ' relative Frobenius gap ', gap
    call assert_true('second lambda derivative against the first derivative stencil', gap <= 1.e-9_wp)
  end subroutine second_form_check

  subroutine root_at(start, tolerance, stagnation, cowling, incoming, m, trial)
    complex(wp), intent(in) :: start
    real(wp), intent(in) :: tolerance
    logical, intent(in) :: stagnation
    logical, intent(in), optional :: cowling, incoming
    integer, intent(in), optional :: m
    type(potential_qnm_setup), target, intent(inout), optional :: trial
    type(potential_qnm_setup), pointer :: active_setup
    integer(clock_kind) :: started, finished, rate
    complex(wp) :: starts(3)
    integer :: k
    logical :: reflected

    active_setup => setup
    if (present(trial)) active_setup => trial
    starts = start*[1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp]
    reflected = .false.
    if (present(m)) reflected = m /= setup%m_mode
    if (reflected) starts = -conjg(starts)
    call system_clock(started, rate)
    if (root_driver == 'default') then
      call solve_potential_qnm(active_setup, starts, result, tolerance, cowling, incoming, stagnation)
    else
      call solve_potential_qnm(active_setup, starts, result, tolerance, cowling, incoming, stagnation, &
        newton=root_driver == 'newton')
    end if
    call system_clock(finished)
    if (reflected) call reflect_result()
    write(*,'(A,A,A,F10.4,A,3I5)') 'PQNM_SOLVER driver ', merge('newton', 'muller', allocated(result%newton_trace)), &
      '  wall s ', real(finished-started,wp)/real(rate,wp), '  evaluations, form LU, pointwise LU ', &
      result%evaluations, result%form_factorizations, result%pointwise_factorizations
    if (result%muller_fallback) write(*,'(A,I3)') 'PQNM_SOLVER fallback to Muller, Newton status ', result%newton_status
    if (allocated(result%newton_trace) .and. root_driver == 'newton') then
      do k = 1, size(result%newton_trace,2)
        write(*,'(A,I3,A,6ES24.15)') 'PQNM_NEWTON ', k, '  omega, mu, dmu/domega ', result%newton_trace(:,k)
      end do
    end if
    write(*,'(A,2ES22.13,A,I3,A,I2)') 'PQNM_ROOT omega ', result%omega, '  iterations ', result%iterations, &
      '  status ', result%status
    write(*,'(A,2ES11.3,A,ES11.3,A,ES11.3,A,ES11.3)') 'PQNM_ROOT last step, spread ', result%last_step, &
      result%spread, '  |mu| ', abs(result%value), '  isolation |mu2/mu1| ', result%isolation, &
      '  admission margin ', result%margin
    write(*,'(A,ES11.3,A,ES11.3,A,ES11.3)') 'PQNM_RESIDUAL reduced ', result%reduced_residual, '  band ', &
      result%band_residual, '  rcond ', result%rcond
    write(*,'(A,ES11.3,A,ES11.3,A,ES11.3)') 'PQNM_CLASSIFY Lorenz ratio ', result%lorenz_ratio, &
      '  interior Delta p/H ratio ', result%lagrangian_ratio, '  TT ratio ', result%tt_ratio
    if (allocated(result%coefficients)) write(*,'(A,99ES10.2)') 'PQNM_COEFFICIENTS |c| ', abs(result%coefficients)
  end subroutine root_at

  subroutine survey_report()
    type(qnm_survey_settings) :: settings
    type(qnm_survey_result) :: survey(2)
    type(potential_qnm_survey_work) :: work(2)
    type(potential_qnm_setup), allocatable :: trial
    type(potential_qnm_setup) :: small_trial
    type(potential_qnm_result) :: small_root
    type(potential_qnm_reflection_check) :: reflection
    real(wp) :: bands(2,2), hull(2), clearance(2)
    real(wp) :: invalid_bands(2,3), margin, frequency_shift, damping_shift
    complex(wp) :: value, omega, direct_shift, printed_shift
    complex(wp), allocatable :: refused_pencil(:,:)
    integer, allocatable :: cols(:)
    integer :: status, k, factorizations
    character(len=36) :: printed
    logical :: legacy_columns

    if (.not. ieee_is_finite(survey_axis)) error stop 'test_potential_qnm: invalid survey axis'
    if (survey_axis <= 0._wp .or. survey_axis > 1._wp) error stop 'test_potential_qnm: invalid survey axis'
    if (survey_reconverge .and. root_driver /= 'default') error stop 'test_potential_qnm: survey uses the default solver'
    settings%spherical_trials = survey_spherical_trials
    settings%rotating_trials = survey_rotating_trials
    settings%hermite_samples = survey_hermite_samples ! Hermite measurement
    if (survey_measure) then
      do k = 1, nint((1._wp-survey_axis)/0.04_wp)
        call equilibrium(1._wp-0.04_wp*k)
      end do
    end if
    if (survey_axis == 1._wp .or. (survey_measure .and. survey_axis < 0.88_wp)) then
      call survey_potential_band(m_mode, SDIV, n_mu, settings, survey_band, survey(1), work(1), trial)
      call report_survey_branch(m_mode, survey_band, survey(1), work(1), trial)
      if (any(abs(survey_reference_roots) > 0._wp)) then
        if (surrogate == SURROGATE_LOEWNER .and. size(survey(1)%roots) > 0) then
          cols = nested_columns([8, 1])
          legacy_columns = .false.
          if (size(cols) == 14) legacy_columns = all(cols == [(k, k = 1, 7), (k, k = 10, 16)])
          call assert_true('generated (8,1) to (6,1) columns match the original columns', legacy_columns)
          call assert_true('one trial truncation estimate per (8,1) root', &
            all(survey(1)%selected_set == [8, 1]) .and. size(survey(1)%truncation_shifts) == size(survey(1)%roots))
          if (size(survey(1)%truncation_shifts) > 0) then
            omega = survey(1)%roots(1)
            call prepare_potential_qnm(m_mode, SDIV, n_mu, 6, 1, small_trial)
            call solve_potential_qnm(small_trial, [omega, 0.999_wp*omega, 1.001_wp*omega], small_root, &
              newton=.true., tolerance=1.e-13_wp)
            write(printed,'(2ES18.9)') survey(1)%truncation_shifts(1)/quasiradial_omega_per_hz
            read(printed,'(2ES18.9)') frequency_shift, damping_shift
            printed_shift = cmplx(frequency_shift, damping_shift, wp)*quasiradial_omega_per_hz
            direct_shift = small_root%omega-omega
            call assert_true('printed trial truncation shift against a direct (6,1) root', &
              small_root%status == NEUTRAL_OK .and. &
              abs(printed_shift-direct_shift) <= max(1.e-3_wp*abs(direct_shift), 1.e-12_wp))
          end if
        end if
        call split_cowling_check(trial, cmplx(survey_band(1), 0.013_wp, wp)) ! Hermite measurement
        invalid_bands = reshape([0._wp, 1._wp, 1._wp, 1._wp, nan, 1._wp], [2,3])
        do k = 1, size(invalid_bands,2)
          call survey_potential_band(m_mode, SDIV, n_mu, settings, invalid_bands(:,k), survey(2), work(2))
          call assert_true('invalid survey band refused before setup', survey(2)%status == NEUTRAL_BAD_INPUT .and. &
            size(survey(2)%roots) == 0 .and. work(2)%setups == 0)
        end do
      end if
      return
    end if
    if (survey_measure) then
      call survey_potential_background(m_mode, survey_band(2), survey, bands, work, settings, n_mu=n_mu, n_s=SDIV)
      if (allocated(survey(1)%roots)) call report_survey_branch(m_mode, bands(:,1), survey(1), work(1), trial)
      if (allocated(survey(2)%roots)) call report_survey_branch(-m_mode, bands(:,2), survey(2), work(2), trial)
      return
    end if
    call equilibrium(survey_axis)
    call survey_potential_background(m_mode, survey_band(2), survey, bands, work, settings, n_mu=n_mu, &
      selected_setup=trial, reflection=reflection)
    if (allocated(trial)) then
      call potential_frequency_hull(trial, hull, status, clearance)
      write(*,'(A,I4,4ES24.15)') 'PQNM_SURVEY_HULL status, poles, clearance edges ', status, hull, clearance
      call evaluate_potential_qnm(trial, cmplx(-real(trial%m_mode, wp)*trial%Omega, 0._wp, wp), value, status, &
        margin=margin, pencil=refused_pencil, factorizations=factorizations)
      write(*,'(A,2I5)') 'PQNM_SURVEY_POLE_REFUSAL status, LU ', status, factorizations
      call assert_true('real pole refused before assembly', status == NEUTRAL_DEGENERATE .and. factorizations == 0 &
        .and. .not. allocated(refused_pencil) .and. .not. ieee_is_finite(margin))
    end if
    write(*,'(A,3I5,3ES24.15)') 'PQNM_SURVEY_REFLECTION status, calls, LU, pencil and Gram gaps, setup wall ', &
      reflection%status, reflection%calls, reflection%factorizations, reflection%pencil_gap, reflection%gram_gap, &
      reflection%setup_wall
    if (allocated(survey(1)%roots)) call report_survey_branch(m_mode, bands(:,1), survey(1), work(1), trial)
    if (allocated(survey(2)%roots)) call report_survey_branch(-m_mode, bands(:,2), survey(2), work(2), reflection%setup)
    if (reflection%calls > 0) call assert_true('survey signed pencil identity', reflection%status == NEUTRAL_OK)
  end subroutine survey_report

  subroutine split_cowling_check(trial, omega)
    type(potential_qnm_setup), intent(inout) :: trial
    complex(wp), intent(in) :: omega
    complex(wp), allocatable :: quick(:,:), reference(:,:), first(:,:), second(:,:)
    complex(wp) :: value
    type(potential_qnm_setup), allocatable :: exported
    type(qnm_survey_settings) :: settings
    type(qnm_survey_result) :: survey(2)
    type(potential_qnm_survey_work) :: work(2)
    real(wp) :: bands(2,2)
    integer(clock_kind) :: started, finished, rate
    integer :: quick_status, reference_status, factorizations, saved_surrogate

    call system_clock(started, rate)
    call evaluate_potential_qnm(trial, omega, value, reference_status, cowling=.true., pencil=reference)
    call evaluate_potential_qnm(trial, omega, value, quick_status, cowling=.true., pencil_only=.true., pencil=quick, &
      pencil_dlambda=first, pencil_dlambda2=second, factorizations=factorizations)
    call assert_true('exact Cowling pencil and derivative outputs', quick_status == NEUTRAL_OK .and. &
      reference_status == NEUTRAL_OK .and. allocated(first) .and. allocated(second) .and. factorizations == 0)
    if (allocated(quick) .and. allocated(reference)) call assert_true('exact Cowling coefficient identity', &
      sqrt(sum(abs(quick-reference)**2)/sum(abs(reference)**2)) <= 1.e-9_wp)

    if (trial%Omega == 0._wp) return
    ! An upper edge below either signed lower edge selects a setup without any pencil queries.
    settings%rotating_trials(:,1) = [j_max, k_max]
    saved_surrogate = surrogate
    surrogate = SURROGATE_LOEWNER
    call survey_potential_background(trial%m_mode, tiny(1._wp), survey, bands, work, settings, &
      n_mu=trial%grid%n_mu, n_s=trial%grid%n_s, selected_setup=exported)
    surrogate = saved_surrogate
    call system_clock(finished)
    write(*,'(A,F11.6)') 'PQNM_COWLING rotating public check wall s ', real(finished-started,wp)/real(rate,wp)
    call assert_true('Cowling survey selects the rotating trial without queries', &
      all(survey(1)%selected_set == [j_max, k_max]) .and. all(bands(1,:) > bands(2,:)) .and. all(work%sample_calls == 0))
    call assert_true('Cowling survey exports a setup', allocated(exported))
    if (.not. allocated(exported)) return
    call assert_true('Cowling survey exports coefficients', allocated(exported%cowling_terms))
    if (.not. allocated(exported%cowling_terms)) return
    call assert_true('Cowling export includes the general-complex tail', &
      size(exported%cowling_terms,2) > exported%cowling_exterior_terms)
    call assert_true('Cowling export has the eager coefficient shape', &
      all(shape(exported%cowling_terms) == shape(trial%cowling_terms)))
    if (any(shape(exported%cowling_terms) /= shape(trial%cowling_terms))) return
    call assert_true('Cowling export is byte-equal to eager preparation', &
      all(transfer(exported%cowling_terms, [0_clock_kind]) == transfer(trial%cowling_terms, [0_clock_kind])))
  end subroutine split_cowling_check

  subroutine report_survey_branch(m, band, survey, work, trial)
    integer, intent(in) :: m
    real(wp), intent(in) :: band(2)
    type(qnm_survey_result), intent(in) :: survey
    type(potential_qnm_survey_work), intent(in) :: work
    type(potential_qnm_setup), allocatable, intent(inout) :: trial
    logical, allocatable :: unused(:)
    integer :: k, nearest_root
    real(wp) :: gap

    write(*,'(A,I4,2ES24.15,4I5,ES14.5)') 'PQNM_SURVEY_BAND m, edges, status, roots, incomplete, refusals, margin ', &
      m, band, survey%status, size(survey%roots), size(survey%incomplete_windows,2), work%admission_refusals, &
      work%minimum_margin
    write(*,'(A,2I4,ES14.5,I4)') 'PQNM_SURVEY_TRIAL selected orders, Gram condition, setups ', &
      survey%selected_set, survey%gram_condition, work%setups
    if (work%setups > 0) write(*,'(A,3F12.6)') 'PQNM_SURVEY_SETUP wall s ', work%setup_wall(:work%setups)
    write(*,'(A,5I6)') 'PQNM_SURVEY_COST sample, certify, floor calls, survey and floor LU ', &
      work%sample_calls, work%certification_calls, survey%floor_evaluations, &
      survey%survey_factorizations, survey%floor_factorizations
    write(*,'(A,F12.6)') 'PQNM_SURVEY_WALL s ', work%survey_wall
    call assert_true('survey evaluation tally', work%sample_calls+work%certification_calls == survey%survey_evaluations)
    write(*,'(A,8I4)') 'PQNM_SURVEY_FALLBACK ', survey%fallback_windows
    write(*,'(A,3ES22.13)') 'PQNM_SURVEY_LOEWNER ', & ! Hermite measurement
      survey%loewner_condition, survey%rational_gap, survey%loewner_held_out ! Hermite measurement
    do k = 1, size(survey%incomplete_windows,2)
      write(*,'(A,I4,4ES24.15)') 'PQNM_SURVEY_INCOMPLETE ', m, survey%incomplete_windows(:,k)
    end do
    do k = 1, size(survey%roots)
      write(*,'(A,I4,2ES24.15,2I4,2ES14.5)') 'PQNM_SURVEY_ROOT ', m, survey%roots(k), survey%node_counts(:,k), &
        survey%estimates(k), survey%tolerances(k)
    end do
    if (any(abs(survey_reference_roots) > 0._wp)) then
      call assert_true('survey completed every window', survey%status == NEUTRAL_OK .and. &
        size(survey%incomplete_windows,2) == 0)
      call assert_true('survey root count', size(survey%roots) == size(survey_reference_roots))
      if (size(survey%roots) == size(survey_reference_roots)) then
        allocate(unused(size(survey%roots)))
        unused = .true.
        do k = 1, size(survey_reference_roots)
          nearest_root = minloc(abs(survey%roots-survey_reference_roots(k)), dim=1, mask=unused)
          unused(nearest_root) = .false.
          gap = abs(survey%roots(nearest_root)-survey_reference_roots(k))
          write(*,'(A,I4,ES16.8)') 'PQNM_SURVEY_REFERENCE gap ', k, gap
          call assert_true('survey archived root', gap <= 1.e-8_wp)
        end do
      end if
    end if
    if (.not. survey_reconverge .or. .not. allocated(trial)) return
    call prepare_potential_qnm(m, SDIV, n_mu, survey%selected_set(1), survey%selected_set(2), trial, &
      coefficient_form=.false.)
    do k = 1, size(survey%roots)
      call root_at(survey%roots(k), 1.e-12_wp, .true., trial=trial)
      gap = abs(result%omega-survey%roots(k))/abs(survey%roots(k))
      write(*,'(A,2I4,I4,L3,5ES24.15)') 'PQNM_SURVEY_RECONVERGE ', m, k, result%status, result%muller_fallback, &
        gap, result%reduced_residual, result%lorenz_ratio, result%tt_ratio, result%margin
      call assert_true('pointwise survey root converged', result%status == NEUTRAL_OK .and. &
        result%reduced_residual <= residual_bar .and. result%pointwise_factorizations > 0)
    end do
  end subroutine report_survey_branch

  ! Change the sign of m by conjugating the physical perturbation and exchanging the paired helicity basis vectors.
  subroutine reflect_result()
    integer, parameter :: paired(10) = [1, 2, 3, 4, 6, 5, 8, 7, 10, 9]
    integer :: powers(2,10), i, j, k, source, target
    complex(wp), allocatable :: reflected_metric(:)

    result%omega = -conjg(result%omega)
    result%value = -conjg(result%value)
    if (allocated(result%coefficients)) result%coefficients = conjg(result%coefficients)
    if (allocated(result%newton_trace)) then
      result%newton_trace = conjg(result%newton_trace)
      result%newton_trace(1:2,:) = -result%newton_trace(1:2,:)
    end if
    if (.not. allocated(result%metric)) return
    call helicity_powers(-setup%m_mode, 1, powers)
    allocate(reflected_metric(size(result%metric)))
    do i = 1, setup%grid%n_s
      do j = 1, setup%grid%n_mu
        do k = 1, 10
          target = qnm_unknown_index(setup%grid%n_mu, powers, k, i, j)
          if (target == 0) cycle
          source = qnm_unknown_index(setup%grid%n_mu, setup%powers, paired(k), i, j)
          reflected_metric(target) = conjg(result%metric(source))
        end do
      end do
    end do
    call move_alloc(reflected_metric, result%metric)
  end subroutine reflect_result

  subroutine compare(omega)
    complex(wp), intent(in) :: omega
    real(wp) :: gap_re, gap_im
    if (reference_omega == (0._wp, 0._wp)) then
      write(*,'(A,2ES22.13)') 'PQNM_F1 no reference (report only), omega: ', omega
      return
    end if
    gap_re = abs(real(omega-reference_omega, wp))/abs(reference_omega)
    gap_im = abs(aimag(omega-reference_omega))/abs(aimag(reference_omega))
    write(*,'(A,2ES12.4,A,2ES12.4)') 'PQNM_F1 |Re d omega|/|omega|, |Im d omega|/|Im omega|: ', gap_re, gap_im, &
      '  bars (Re incl. allowance, Im): ', re_bar+abs(allowance), im_bar
    call assert_true('Re omega against the reference', gap_re <= re_bar+abs(allowance))
    call assert_true('Im omega against the reference', gap_im <= im_bar)
  end subroutine compare

  ! Metric-pole proximity (plan P6): rcond of the band at the root and at omega (1 +- 1e-3).
  subroutine pole_proximity()
    complex(wp) :: value
    real(wp) :: rcond(3)
    integer :: k, status
    do k = 1, 3
      call evaluate_potential_qnm(setup, result%omega*(1._wp+1.e-3_wp*real(k-2, wp)), value, status, rcond=rcond(k))
    end do
    write(*,'(A,3ES11.3)') 'PQNM_POLE rcond at omega (1-1e-3), omega, omega (1+1e-3): ', rcond
  end subroutine pole_proximity

  ! F5: lambda = 0, non-finite input, admission failure (Omega_e > 0 on the static fields), n_PT > 0, non-GR.
  subroutine refusals()
    complex(wp) :: value
    real(wp), allocatable :: kappa2(:,:)
    integer :: status, factorizations
    type(potential_qnm_setup) :: refused
    call evaluate_potential_qnm(setup, (0._wp, 0._wp), value, status)
    call refusal('lambda = 0', status, value)
    call evaluate_potential_qnm(setup, cmplx(nan, 0._wp, wp), value, status)
    call refusal('non-finite omega', status, value)
    call solve_potential_qnm(setup, [cmplx(nan, 0._wp, wp), (1._wp, 0._wp), (1.1_wp, 0._wp)], result)
    call refusal('non-finite start', result%status, result%omega)
    setup%Omega = 0.3_wp
    ! Plant the inertial window of the synthetic rotation in the coefficient admission data.
    if (allocated(setup%grid_admission)) then
      kappa2 = setup%grid_admission(2,:,:)
      setup%grid_admission(2,:,:) = (0.02_wp*setup%grid_admission(1,:,:))**2
    end if
    call evaluate_potential_qnm(setup, (-0.59_wp, 0._wp), value, status, factorizations=factorizations)
    setup%Omega = 0._wp
    if (allocated(kappa2)) setup%grid_admission(2,:,:) = kappa2
    call refusal('admission (real s inside the inertial window)', status, value)
    call assert_true('inertial window refused before factorization', status == NEUTRAL_DEGENERATE .and. factorizations == 0)
    n_PT = 1
    call prepare_potential_qnm(m_mode, SDIV, n_mu, j_max, k_max, refused)
    n_PT = 0
    call evaluate_potential_qnm(refused, seed, value, status)
    call refusal('phase transition', status, value)
    active_theory = THEORY_ST
    call prepare_potential_qnm(m_mode, SDIV, n_mu, j_max, k_max, refused)
    active_theory = THEORY_GR
    call evaluate_potential_qnm(refused, seed, value, status)
    call refusal('scalar-tensor theory', status, value)
  end subroutine refusals

  subroutine refusal(label, status, value)
    character(len=*), intent(in) :: label
    integer, intent(in) :: status
    complex(wp), intent(in) :: value
    write(*,'(A,A,A,I0)') 'PQNM_REFUSAL ', label, ' status: ', status
    call assert_true('refused without a finite result: '//label, status /= NEUTRAL_OK .and. &
      .not. (ieee_is_finite(real(value, wp)) .and. ieee_is_finite(aimag(value))))
  end subroutine refusal

  ! F3: m = -2 against m = +2 from the same seed, iterated to 1e-12 or to the rounding floor.
  subroutine mirror()
    complex(wp) :: omega_plus
    real(wp) :: spread_plus, gap
    if (.not. seeded) error stop 'test_potential_qnm: mirror needs a seed'
    call prepare(2, SDIV)
    call root_at(seed, 1.e-12_wp, .true.)
    omega_plus = result%omega; spread_plus = result%spread
    call prepare(-2, SDIV)
    call root_at(seed, 1.e-12_wp, .true.)
    gap = abs(result%omega-omega_plus)/abs(omega_plus)
    write(*,'(A,ES11.3,A,2ES11.3)') 'PQNM_F3 |omega(-2) - omega(+2)|/|omega|: ', gap, &
      '  stagnation spreads (+2, -2): ', spread_plus, result%spread
    call assert_true('F3 m = -2 equals m = +2 (or rounding-limited)', gap <= 1.e-10_wp .or. &
      gap <= 3._wp*max_or_nan([spread_plus, result%spread]))
  end subroutine mirror

  ! F4: incoming phase and matter off (Cowling) from the seed; each must miss the F1 bars by 10x or not converge.
  subroutine variants()
    real(wp) :: gap_re, gap_im
    integer :: k
    if (.not. seeded) error stop 'test_potential_qnm: variants need a seed'
    call prepare(m_mode, SDIV)
    do k = 1, 2
      if (k == 1) call root_at(seed, 1.e-10_wp, .false., incoming=.true.)
      if (k == 2) call root_at(seed, 1.e-10_wp, .false., cowling=.true.)
      gap_re = abs(real(result%omega-reference_omega, wp))/abs(reference_omega)
      gap_im = abs(aimag(result%omega-reference_omega))/abs(aimag(reference_omega))
      write(*,'(A,A,2ES12.4,A,I2)') 'PQNM_F4 ', trim(merge('incoming phase', 'matter off    ', k == 1)), &
        gap_re, gap_im, '  status ', result%status
      call assert_true('F4 wrong variant misses', result%status /= NEUTRAL_OK .or. gap_re > 10._wp*re_bar .or. &
        gap_im > 10._wp*im_bar)
    end do
  end subroutine variants

  ! F6 (report): rcond and mu at Re omega = Re seed for Im omega r_e = 1e-3 .. 1; root with the outer node inward.
  subroutine damping()
    complex(wp) :: value
    real(wp) :: rcond, isolation, damping_values(4) = [1.e-3_wp, 1.e-2_wp, 1.e-1_wp, 1._wp]
    integer :: k, status
    complex(wp) :: omega_full
    if (.not. seeded) error stop 'test_potential_qnm: damping needs a seed'
    call prepare(m_mode, SDIV)
    do k = 1, 4
      call evaluate_potential_qnm(setup, cmplx(real(seed, wp), damping_values(k)/r_e, wp), value, status, &
        rcond=rcond, isolation=isolation)
      write(*,'(A,ES10.2,A,ES11.3,A,ES11.3,A,ES11.3,A,I2)') 'PQNM_F6 Im omega r_e ', damping_values(k), &
        '  rcond ', rcond, '  |mu| ', abs(value), '  isolation ', isolation, '  status ', status
    end do
    call root_at(seed, 1.e-10_wp, .false.)
    omega_full = result%omega
    call prepare(m_mode, SDIV-1)
    call root_at(seed, 1.e-10_wp, .false.)
    write(*,'(A,2ES12.4)') 'PQNM_F6 outer node one inward: relative shift Re, Im ', &
      abs(real(result%omega-omega_full, wp))/abs(omega_full), abs(aimag(result%omega-omega_full))/abs(omega_full)
  end subroutine damping

  ! Diagnostic of the surface node (outermost fluid grid node of each ray, where the N = 1 density response jumps):
  ! the root with the default aligned-node weight, then with that node's whole matter removed, then with only its
  ! density response removed (c_s^2 made huge; the remaining stress terms scale with e+p there).
  subroutine surface_node()
    integer :: i, j, last(n_mu), k
    complex(wp) :: removed(2)
    if (.not. seeded) error stop 'test_potential_qnm: surface needs a seed'
    call prepare(m_mode, SDIV)
    do j = 1, n_mu
      last(j) = 0
      do i = 1, SDIV
        if (setup%fluid(i,j)) last(j) = i
      end do
      write(*,'(A,I3,A,I5,A,ES22.14,A,2ES11.3)') 'PQNM_SURFACE ray ', j, ' outermost fluid node ', last(j), ' s ', &
        setup%grid%s(last(j)), '  e+p, (e+p)/cs2 ', setup%e(last(j),j)+setup%p(last(j),j), &
        (setup%e(last(j),j)+setup%p(last(j),j))/setup%cs2(last(j),j)
    end do
    call root_at(seed, 1.e-10_wp, .false.)
    call compare(result%omega)
    do k = 1, 2
      do j = 1, n_mu
        if (k == 1) setup%fluid(last(j),j) = .false.
        if (k == 2) then
          setup%fluid(last(j),j) = .true.
          setup%cs2(last(j),j) = huge(1._wp)
        end if
      end do
      call root_at(seed, 1.e-10_wp, .false.)
      removed(k) = result%omega
      call compare(result%omega)
    end do
    write(*,'(A,2ES11.3)') 'PQNM_SURFACE whole node vs density response only, relative difference Re, Im: ', &
      abs(real(removed(1)-removed(2), wp))/abs(removed(1)), abs(aimag(removed(1)-removed(2)))/abs(removed(1))
  end subroutine surface_node

  ! Rigidly rotating equilibrium at the fixed central energy density and the given axis ratio (warm start from the
  ! current fields); Omega_e/Omega_K as shoot_solver_2d_mod.f90:230, T/|W| as shoot_mod.f90:387.
  subroutine equilibrium(axis)
    real(wp), intent(in) :: axis
    real(wp) :: start
    integer :: k, n_steps
    if (.not. ieee_is_finite(axis) .or. axis <= 0._wp .or. axis > 1._wp) &
      error stop 'test_potential_qnm: invalid axis ratio'
    if (mode == 'equilibrium' .or. mode == 'single' .or. mode == 'conjugate') then
      write(*,'(A,ES23.15)') 'PQNM_EQUILIBRIUM_TARGET axis ', axis
      flush(output_unit)
    end if
    start = r_ratio
    r_ratio = axis
    if (baryon_mass_goal > 0._wp) then
      ! Walk from the current axis ratio in steps of at most 0.04, each at the baryon mass goal: a direct jump from the
      ! spherical star fails (brent_core) at some axis ratios below 0.6.
      n_steps = max(1, ceiling(abs(start-axis)/0.04_wp))
      do k = 1, n_steps
        r_ratio = merge(axis, start+(axis-start)*real(k, wp)/real(n_steps, wp), k == n_steps)
        call fix_baryon_mass()
      end do
    else
      call rotation_solver
    end if
    write(*,'(A,F8.4,A,ES16.8,A,ES12.4,A,ES12.4,A,2ES17.9,A,ES14.6)') 'PQNM_EQUILIBRIUM axis ', axis, &
      '  Omega_e ', Omega_e, '  Omega_e/Omega_K ', Omega_e*C/sqrt(KAPPA)/Omega_K, '  T/|W| ', &
      T_kin/abs(mass_p-mass+T_kin), '  M, areal R (code) ', mass*G/(C*C*sqrt(KAPPA)), r_circ/sqrt(KAPPA), &
      '  r_e ', r_e
    if (mode == 'equilibrium' .or. mode == 'single' .or. mode == 'conjugate') &
      write(*,'(A,4ES24.15)') 'PQNM_SPIN axis, Omega_e, Omega_e/Omega_K, T/|W| ', axis, Omega_e, &
        Omega_e*C/sqrt(KAPPA)/Omega_K, T_kin/abs(mass_p-mass+T_kin)
    if (baryon_mass_goal > 0._wp) call report_model()
  end subroutine equilibrium

  ! Baryon-mass goal at the current r_ratio: the production Newton in h_center (shoot_mod.f90 shoot_single, SHOOT_FIX1_HC,
  ! FIX1 Mb_goal, exit at ACCURACY), then the equilibrium re-solved at neutral_equilibrium_tol (SHOOT_2D, neutral).
  ! A stop inside shoot_single is read from the log (stalled / cannot be reached). The re-solve moves Mb by up to
  ! about 1e-6 (rotation_solver tolerance 1e-7 inside the shoot), so shoot_single is repeated, at most three times in
  ! all, until the re-solved state is within ACCURACY.
  subroutine fix_baryon_mass()
    real(wp) :: error
    integer :: pass
    do pass = 1, 3
      shooting = SHOOT_FIX1_HC; FIX1 = 'Mb_goal'; Mb_goal = baryon_mass_goal
      call shoot_single()
      shooting = SHOOT_2D; FIX2 = 'neutral'; output = .false.
      call rotation_solver
      error = mass_0/MSUN/baryon_mass_goal-1._wp
      write(*,'(A,F10.6,A,ES12.4,A,ES12.4,A,I2)') 'PQNM_MB axis ', r_ratio, '  relative Mb error ', error, &
        '  bar ', ACCURACY, '  pass ', pass
      flush(output_unit)
      if (abs(error) <= ACCURACY) return
    end do
    error stop 'test_potential_qnm: baryon mass goal not reached'
  end subroutine fix_baryon_mass

  ! Physical row of the current equilibrium: axis, e_c [g/cm^3], Mb, M [Msun], areal equatorial R [km], Omega_e/2pi [Hz],
  ! Omega_e/Omega_K, T/|W|, h_center (analysis_mod.f90:134-141,173; shoot_mod.f90:188,382,389,198).
  subroutine report_model()
    write(*,'(A,F10.6,9ES24.15)') 'PQNM_MODEL axis e_c Mb M R_e OmegaHz Om/OmK TW h_c OmKHz: ', r_ratio, &
      e_at_h(h_center)/(C*C*KSCALE), mass_0/MSUN, mass/MSUN, r_circ/1.e5_wp, Omega_e*C/sqrt(KAPPA)/(2._wp*acos(-1._wp)), &
      Omega_e*C/sqrt(KAPPA)/Omega_K, T_kin/abs(mass_p-mass+T_kin), h_center, Omega_K/(2._wp*acos(-1._wp))
    flush(output_unit)
  end subroutine report_model

  ! Where the real projection of a root (arguments as mode single: seed, axis, m) meets the excluded band
  ! s^2 in [0, kappa^2]: s and kappa of every fluid grid node through prepare_potential_point, called as
  ! potential_qnm_mod.f90:322. No solve.
  ! shortcut: grid nodes only, the surface quadrature nodes of the admission loop are not scanned; add them if a
  ! refusal is ever reported with no grid node in the band.
  subroutine band_report()
    use potential_closure_mod, only: potential_point, prepare_potential_point
    type(potential_point) :: point
    real(wp) :: axis, s, kappa, gap, worst_gap, worst(5), r_low, r_high, mu_low, mu_high
    integer :: m, i, j, status, inside, fluid_nodes
    if (.not. seeded .or. command_argument_count() < 9) error stop 'test_potential_qnm: band needs seed, axis, m'
    axis = real_argument(8)
    m = 0
    call integer_argument(9, m)
    call equilibrium(axis)
    call prepare(m, SDIV)
    if (setup%status /= NEUTRAL_OK) return
    inside = 0; fluid_nodes = 0; worst_gap = huge(1._wp); worst = nan
    r_low = huge(1._wp); r_high = 0._wp; mu_low = huge(1._wp); mu_high = -huge(1._wp)
    do j = 1, setup%grid%n_mu
      do i = 1, setup%grid%n_s
        if (.not. setup%fluid(i,j)) cycle
        call prepare_potential_point(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), setup%Omega, &
          setup%m_mode, (0._wp, 1._wp)*real(seed, wp), setup%e(i,j), setup%p(i,j), setup%cs2(i,j), point, status)
        if (.not. ieee_is_finite(real(point%s, wp)) .or. .not. ieee_is_finite(point%kappa2)) &
          error stop 'test_potential_qnm: band point not prepared'
        fluid_nodes = fluid_nodes+1
        s = abs(real(point%s, wp)); kappa = sqrt(point%kappa2); gap = s-kappa
        if (gap <= 0._wp) then
          inside = inside+1
          r_low = min(r_low, setup%grid%r(i)); r_high = max(r_high, setup%grid%r(i))
          mu_low = min(mu_low, setup%grid%mu(j)); mu_high = max(mu_high, setup%grid%mu(j))
        end if
        if (gap < worst_gap) then
          worst_gap = gap
          worst = [setup%grid%r(i)/setup%grid%r_e, setup%grid%mu(j), s, kappa, real(i, wp)]
        end if
        if (j == minloc(setup%grid%mu, dim=1) .and. (i == 1 .or. .not. setup%fluid(min(i+1, setup%grid%n_s),j))) &
          write(*,'(A,I5,3ES16.8)') 'PQNM_BAND equatorial ray node, r/r_e, |s|, kappa: ', i, &
            setup%grid%r(i)/setup%grid%r_e, s, kappa
        if (j == maxloc(setup%grid%mu, dim=1) .and. (i == 1 .or. .not. setup%fluid(min(i+1, setup%grid%n_s),j))) &
          write(*,'(A,I5,3ES16.8)') 'PQNM_BAND polar-most ray node, r/r_e, |s|, kappa: ', i, &
            setup%grid%r(i)/setup%grid%r_e, s, kappa
      end do
    end do
    write(*,'(A,ES22.14,A,I3,A,ES16.8)') 'PQNM_BAND Re omega ', real(seed, wp), '  m ', m, '  Omega_e ', setup%Omega
    write(*,'(A,I7,A,I7)') 'PQNM_BAND fluid grid nodes ', fluid_nodes, '  inside the band (|s| <= kappa) ', inside
    write(*,'(A,I5,A,4ES16.8)') 'PQNM_BAND smallest |s|-kappa at radial node ', nint(worst(5)), &
      '  r/r_e, mu, |s|, kappa: ', worst(1:4)
    if (inside > 0) write(*,'(A,4ES16.8)') 'PQNM_BAND inside nodes span r/r_e, mu: ', r_low/setup%grid%r_e, &
      r_high/setup%grid%r_e, mu_low, mu_high
  end subroutine band_report

  integer function last_fluid(j)
    integer, intent(in) :: j
    integer :: i
    last_fluid = 0
    do i = 1, setup%grid%n_s
      if (setup%fluid(i,j)) last_fluid = i
    end do
  end function last_fluid

  ! Surface cell of each ray: last fluid node, its s, the quadrature's surface, t and the density weights there.
  subroutine surface_cells()
    integer :: i, j, last
    real(wp) :: t
    if (.not. allocated(setup%fluid) .or. .not. allocated(setup%x)) return
    do j = 1, setup%grid%n_mu
      last = last_fluid(j)
      if (setup%status /= NEUTRAL_OK) then
        write(*,'(A,I3,A,F10.7,A,I5,A,ES23.15,A,*(I5))') 'PQNM_CELL_REFUSED ray ', j, ' mu ', setup%grid%mu(j), &
          ' last ', last, ' s_surface ', setup%x(size(setup%x,1),j), ' fluid indices ', &
          pack([(i, i = 1, setup%grid%n_s)], setup%fluid(:,j))
        cycle
      end if
      t = (setup%x(size(setup%x,1),j)-setup%grid%s(last))/(setup%grid%s(last+1)-setup%grid%s(last))
      write(*,'(A,I3,A,F8.5,A,I5,A,2ES22.14,A,ES11.3,A,2ES14.6)') 'PQNM_CELL ray ', j, ' mu ', setup%grid%mu(j), &
        ' last ', last, ' s, s_surface ', setup%grid%s(last), setup%x(size(setup%x,1),j), '  t ', t, &
        "  max density RHS at last and next rows ", maxval(abs(setup%density_rhs(:,:,last,j))), &
        maxval(abs(setup%density_rhs(:,:,last+1,j)))

    end do
  end subroutine surface_cells


  subroutine cut_cell_roots()
    real(wp) :: gap

    if (.not. seeded) error stop "test_potential_qnm: cutcell needs a seed"
    call prepare(m_mode, SDIV)
    call surface_cells()
    if (setup%status /= NEUTRAL_OK) return
    call root_at(seed, 1.e-10_wp, .false.)
    call assert_true("cut-cell root converged", result%status == NEUTRAL_OK)
    call compare(result%omega)
    gap = abs(real(result%omega-reference_omega, wp))/abs(reference_omega)
    call assert_true("cut-cell Re gap", gap <= cut_bar+abs(allowance))
  end subroutine cut_cell_roots


  ! Quadratic (fewer points: lower degree) fit of y(x) through the given points, evaluated at x_new (cheb_mod fit,
  ! extrapolation as analysis_mod.f90:256-258, :275); real and imaginary parts separately.
  complex(wp) function extrapolate(x, y, x_new)
    real(wp), intent(in) :: x(:), x_new
    complex(wp), intent(in) :: y(:)
    real(wp) :: re_c(0:2), im_c(0:2)
    integer :: n
    n = size(x)
    extrapolate = y(n)
    if (n < 2) return
    call cheb_std_base(n-1, n, x, real(y, wp), x(1), x(n), re_c(0:n-1))
    call cheb_std_base(n-1, n, x, aimag(y), x(1), x(n), im_c(0:n-1))
    extrapolate = cmplx(cheb_get_val_point(n-1, re_c(0:n-1), x(1), x(n), x_new), &
      cheb_get_val_point(n-1, im_c(0:n-1), x(1), x(n), x_new), wp)
  end function extrapolate

  ! Least-squares slope of y(x) (degree-1 cheb_mod fit).
  real(wp) function fitted_slope(x, y)
    real(wp), intent(in) :: x(:), y(:)
    real(wp) :: c(0:1)
    call cheb_std_base(1, size(x), x, y, x(1), x(size(x)), c)
    fitted_slope = cheb_get_deriv_point(1, c, x(1), x(size(x)), x(1), 1)
  end function fitted_slope

  ! Per root: admission of the real projection (a refused projection refuses the step) and the angular trial ratio
  ! max|c(l = 4 trials)|/max|c(l = 2 trials)|.
  subroutine step_report(axis, m, admitted)
    real(wp), intent(in) :: axis
    integer, intent(in) :: m
    logical, intent(out) :: admitted
    complex(wp) :: value, projection
    complex(wp), allocatable :: trial(:)
    real(wp) :: projection_margin, ratio
    integer :: status
    projection_margin = nan
    projection = cmplx(real(result%omega, wp), 0._wp, wp)
    if (m /= setup%m_mode) projection = -conjg(projection)
    if (projection /= (0._wp, 0._wp)) &
      call evaluate_potential_qnm(setup, projection, value, status, margin=projection_margin)
    admitted = ieee_is_finite(projection_margin)
    ratio = 0._wp
    if (allocated(result%coefficients)) then
      trial = matmul(setup%transform, result%coefficients)
      if (size(trial) > j_max+1) ratio = maxval(abs(trial(j_max+2:)))/maxval(abs(trial(1:j_max+1)))
    end if
    write(*,'(A,F8.4,A,I3,A,2ES22.13,A,ES11.3,A,ES11.3,A,L2,A,ES11.3)') 'PQNM_STEP axis ', axis, ' m ', m, &
      ' omega ', result%omega, '  margin ', result%margin, '  real projection margin ', projection_margin, &
      ' admitted', admitted, '  trial ratio l4/l2 ', ratio
    call report_nodes()
  end subroutine step_report

  ! Use the common nonrotating seed and the local zero of the comoving frequency on both routes.
  subroutine report_matched_admission(axis)
    real(wp), intent(in) :: axis
    complex(wp) :: samples(2), omega, value
    real(wp) :: margin
    integer :: k, status

    samples = [seed, cmplx(2._wp*setup%Omega, 0._wp, wp)]
    do k = 1, size(samples)
      omega = samples(k)
      if (setup%m_mode == 2) omega = -conjg(omega)
      call evaluate_potential_qnm(setup, omega, value, status, margin=margin)
      write(*,'(A,F8.4,I3,I4,ES24.15,1X,Z16.16)') 'PQNM_MATCHED ', axis, k, status, margin, transfer(margin, 0_clock_kind)
    end do
  end subroutine report_matched_admission

  subroutine report_nodes()
    integer :: nodes(2)

    if (.not. allocated(result%coefficients)) return
    call potential_qnm_node_counts(setup, result%coefficients, nodes)
    write(*,'(A,2I3)') 'PQNM_NODES V sign changes (equatorial, polar ray): ', nodes(2), nodes(1)
  end subroutine report_nodes

  ! Continuation in rotation at fixed central energy density: the Omega = 0 root (R1), then at each axis ratio the
  ! m = +2 (retrograde) and m = -2 (prograde) f-branches with Re omega > 0, each from a quadratic predictor in
  ! Omega_e; a step whose real projection is refused stops the sequence. R3 and R5 measures at the end.
  subroutine rotating_sequence()
    integer, parameter :: branch_m(2) = [2, -2]
    complex(wp) :: roots(0:8,2), even(3), extrapolated
    real(wp) :: omegas(0:8), gap, mean_exponent, difference_exponent
    integer :: n, b, steps
    logical :: admitted
    if (.not. seeded) error stop 'test_potential_qnm: rotating needs the Omega = 0 seed'
    steps = count(axis_ratios > 0._wp)
    call prepare(2, SDIV)
    call surface_cells()
    call root_at(seed, 1.e-10_wp, .false.)
    call assert_true('Omega = 0 root converged', result%status == NEUTRAL_OK)
    roots(0,:) = result%omega
    omegas(0) = 0._wp
    gap = abs(result%omega-nonrotating_root)/abs(nonrotating_root)
    write(*,'(A,ES11.3)') 'PQNM_R1 |omega(Omega = 0) - lane 3 401 x 8 root|/|omega|: ', gap
    call assert_true('R1 Omega = 0 root reproduces lane 3', gap <= 1.e-10_wp)
    do n = 1, steps
      call equilibrium(axis_ratios(n))
      omegas(n) = Omega_e
      do b = 1, 2
        if (b == 1 .or. separate_m_setup) call prepare(branch_m(b), SDIV)
        if (b == 1) call surface_cells()
        call root_at(extrapolate(omegas(max(0, n-3):n-1), roots(max(0, n-3):n-1,b), omegas(n)), 1.e-10_wp, &
          .false., m=branch_m(b))
        call assert_true('rotating root converged', result%status == NEUTRAL_OK)
        if (result%status /= NEUTRAL_OK) return
        roots(n,b) = result%omega
        call step_report(axis_ratios(n), branch_m(b), admitted)
        call assert_true('step admitted (real projection outside the excluded band)', admitted)
        if (.not. admitted) return
      end do
      if (matched_admission) call report_matched_admission(axis_ratios(n))
    end do
    do n = 0, steps
      write(*,'(A,ES16.8,A,2ES22.13,A,2ES22.13)') 'PQNM_BRANCH Omega_e ', omegas(n), '  m=+2 ', roots(n,1), &
        '  m=-2 ', roots(n,2)
    end do
    ! R3: even part E = (omega(+2)+omega(-2))/2, quadratic in Omega_e^2 through the three smallest steps.
    even = 0.5_wp*(roots(1:3,1)+roots(1:3,2))
    extrapolated = extrapolate(omegas(1:3)**2, even, 0._wp)
    gap = abs(extrapolated-nonrotating_root)/abs(nonrotating_root)
    write(*,'(A,2ES22.13,A,ES11.3,A,ES11.3)') 'PQNM_R3 E(Omega -> 0) ', extrapolated, '  distance to lane 3 root ', &
      gap, '  bar ', r3_bar
    do b = 1, 2
      extrapolated = extrapolate(omegas(1:3), roots(1:3,b), 0._wp)
      write(*,'(A,I3,A,2ES22.13,A,ES11.3)') 'PQNM_R3 per branch m ', branch_m(b), ' quadratic in Omega_e at 0 ', &
        extrapolated, '  distance ', abs(extrapolated-nonrotating_root)/abs(nonrotating_root)
    end do
    ! R5: log-log least-squares exponents over all steps of the mean shift and of the m = +-2 difference.
    do n = 1, steps
      write(*,'(A,ES16.8,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6)') 'PQNM_R5 Omega_e ', omegas(n), &
        '  Re(E - omega0) ', real(0.5_wp*(roots(n,1)+roots(n,2))-roots(0,1), wp), &
        '  Re(omega(+2) - omega(-2)) ', real(roots(n,1)-roots(n,2), wp), &
        '  Im(E - omega0) ', aimag(0.5_wp*(roots(n,1)+roots(n,2))-roots(0,1)), &
        '  Im(omega(+2) - omega(-2)) ', aimag(roots(n,1)-roots(n,2))
    end do
    mean_exponent = fitted_slope(log(omegas(1:steps)), &
      log(abs(real(0.5_wp*(roots(1:steps,1)+roots(1:steps,2))-roots(0,1), wp))))
    difference_exponent = fitted_slope(log(omegas(1:steps)), log(abs(real(roots(1:steps,1)-roots(1:steps,2), wp))))
    write(*,'(A,F8.4,A,F8.4)') 'PQNM_R5 exponents: mean shift ', mean_exponent, '  difference ', difference_exponent
    call assert_true('R5 mean-shift exponent 2 +- 0.4', abs(mean_exponent-2._wp) <= 0.4_wp)
    call assert_true('R5 difference exponent 1 +- 0.2', abs(difference_exponent-1._wp) <= 0.2_wp)
  end subroutine rotating_sequence

  ! One rotating model from the command-line seed (axis ratio argument 8, m argument 9, optional k_max argument 10).
  subroutine single_model()
    real(wp) :: axis
    integer :: m
    logical :: admitted
    if (.not. seeded .or. command_argument_count() < 9) error stop 'test_potential_qnm: single needs seed, axis, m'
    axis = real_argument(8)
    m = 0
    call integer_argument(9, m)
    if (command_argument_count() >= 10) call integer_argument(10, k_max)
    call equilibrium(axis)
    call prepare(merge(m, abs(m), separate_m_setup), SDIV)
    call surface_cells()
    if (setup%status /= NEUTRAL_OK) return
    if (.not. ieee_is_finite(real(seed, wp)) .or. .not. ieee_is_finite(aimag(seed)) .or. &
        seed == (0._wp, 0._wp)) error stop 'test_potential_qnm: invalid seed omega'
    write(*,'(A,2ES23.15)') 'PQNM_START omega ', seed
    flush(output_unit)
    call root_at(seed, 1.e-10_wp, .false., m=m)
    call assert_true('rotating root converged', result%status == NEUTRAL_OK)
    if (result%status /= NEUTRAL_OK) return
    call step_report(axis, m, admitted)
    call assert_true('reduced-system residual', result%reduced_residual <= residual_bar)
    call assert_true('step admitted (real projection outside the excluded band)', admitted)
  end subroutine single_model

  ! R4 at one rotating model (axis ratio argument 8): m = +2 root to 1e-12 (rounding-floor stop), then m = -2 from
  ! -conj(omega(+2)); the real background requires omega(-2) = -conj(omega(+2)).
  subroutine conjugate_symmetry()
    complex(wp) :: omega_plus
    real(wp) :: axis, spread_plus, gap
    logical :: admitted
    if (.not. seeded .or. command_argument_count() < 8) error stop 'test_potential_qnm: conjugate needs seed, axis'
    axis = real_argument(8)
    call equilibrium(axis)
    call prepare(2, SDIV)
    call surface_cells()
    if (setup%status /= NEUTRAL_OK) return
    call root_at(seed, 1.e-12_wp, .true.)
    call assert_true('m = +2 root converged', result%status == NEUTRAL_OK)
    call step_report(axis, 2, admitted)
    omega_plus = result%omega; spread_plus = result%spread
    if (separate_m_setup) then
      call prepare(-2, SDIV)
      call root_at(-conjg(omega_plus), 1.e-12_wp, .true.)
    else
      call reflect_result()
    end if
    call assert_true('m = -2 root converged', result%status == NEUTRAL_OK)
    call step_report(axis, -2, admitted)
    gap = abs(result%omega+conjg(omega_plus))/abs(omega_plus)
    write(*,'(A,ES11.3,A,2ES11.3)') 'PQNM_R4 |omega(-2) + conj(omega(+2))|/|omega|: ', gap, &
      '  stagnation spreads (+2, -2): ', spread_plus, result%spread
    call assert_true('R4 omega(-2) = -conj(omega(+2))', gap <= 1.e-9_wp)
  end subroutine conjugate_symmetry

  ! CI (rotating): cut-cell check; m = +2 root at ci_axis_ratio from the measured Omega = 0 root; residual,
  ! admission and its real projection, retrograde direction, pinned bars against the 401 x 8 root there; R7 refusals.
  subroutine rotating_ci()
    complex(wp) :: value, refusal_omega
    real(wp) :: gap_re, gap_im, band_margin, refusal_rcond, refusal_residual, refusal_ratio
    integer :: status, factorizations
    logical :: admitted
    call equilibrium(ci_axis_ratio)
    call prepare(2, SDIV)
    call root_at(start_omega, 1.e-10_wp, .false.)
    call assert_true('rotating f-mode root converged', result%status == NEUTRAL_OK)
    call assert_true('reduced-system residual', result%reduced_residual <= residual_bar)
    call assert_true('admission margin positive', result%margin > 0._wp)
    call step_report(ci_axis_ratio, 2, admitted)
    call assert_true('real projection admitted', admitted)
    call assert_true('retrograde branch: Re omega below the Omega = 0 root', real(result%omega, wp) < real(start_omega, wp))
    gap_re = abs(real(result%omega-rotating_reference, wp))/abs(rotating_reference)
    gap_im = abs(aimag(result%omega-rotating_reference))/abs(aimag(rotating_reference))
    write(*,'(A,2ES12.4,A,2ES12.4)') 'PQNM_CI |Re d omega|/|omega|, |Im d omega|/|Im omega| vs 401 x 8: ', gap_re, &
      gap_im, '  bars ', ci_re_bar, ci_im_bar
    call assert_true('Re omega against the 401 x 8 root', gap_re <= ci_re_bar)
    call assert_true('Im omega against the 401 x 8 root', gap_im <= ci_im_bar)
    call route_check(result%omega)
    call evaluate_potential_qnm(setup, cmplx(-1.9_wp*setup%Omega, 0._wp, wp), value, status, margin=band_margin)
    call refusal('real omega inside the excluded band (rotating)', status, value)
    call assert_true('band frequency refused by admission', .not. ieee_is_finite(band_margin))
    ! The imaginary offset admits corotation and exposes the metric conditioning check.
    refusal_omega = cmplx(-real(setup%m_mode, wp)*setup%Omega, 1.e-9_wp/r_e, wp)
    call evaluate_potential_qnm(setup, refusal_omega, value, status, rcond=refusal_rcond, band_residual=refusal_residual, &
      margin=band_margin, lagrangian_ratio=refusal_ratio, factorizations=factorizations)
    write(*,'(A,2I4,4ES24.15)') 'PQNM_CONDITION status, LU, omega, rcond, margin ', &
      status, factorizations, refusal_omega, refusal_rcond, band_margin
    call assert_true('form certificate refuses an admitted frequency by rcond', &
      status == NEUTRAL_LINEAR_FAILURE .and. factorizations == 1 .and. &
      refusal_rcond >= 0._wp .and. refusal_rcond < 64._wp*epsilon(1._wp) .and. &
      ieee_is_finite(band_margin) .and. band_margin > 0._wp .and. .not. ieee_is_finite(refusal_ratio))
    call evaluate_potential_qnm(setup, (0._wp, 0._wp), value, status)
    call refusal('lambda = 0 (rotating)', status, value)
    call split_cowling_check(setup, cmplx(real(result%omega,wp), 0.013_wp, wp))
  end subroutine rotating_ci

  subroutine integer_argument(position, value)
    integer, intent(in) :: position
    integer, intent(inout) :: value
    call get_command_argument(position, argument)
    read(argument, *) value
  end subroutine integer_argument

  real(wp) function real_argument(position)
    integer, intent(in) :: position
    call get_command_argument(position, argument)
    read(argument, *) real_argument
  end function real_argument
end program test_potential_qnm
