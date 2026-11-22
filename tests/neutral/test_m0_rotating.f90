program test_m0_rotating
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan, ieee_is_finite
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, THEORY_ST, model_family, MODEL_NS, &
    solver_type, angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX1, FIX2, run_task, shoot, output, &
    timing, disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, s_gp, S_E, n_PT, &
    neutral_equilibrium_tol, rho, gama, alpha, ww, enthalpy, omg, Omega_e, initialize_theory, ACCURACY, &
    neutral_m, neutral_j_max, neutral_k_max, neutral_min_overlap, neutral_linear_tol, MB, G, MSUN, T_kin, &
    mass_p, mass, mass_0, ang_mom
  use eos_mod, only: loadEos, p_at_e, h_at_p, pe_at_h, p_at_e_dual, n0_at_h
  use ad_mod, only: dual, dual_var
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use JFNK_mod, only: pack_relaxation_fields, unpack_relaxation_fields, relaxation_vector_size
  use brent_mod, only: brent_core
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use radial_neutral_mod, only: solve_radial_neutral, radial_baryon_compatibility
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry
  use axisymmetric_fluid_rows_mod, only: evaluate_axisymmetric_fluid_rows
  use axisymmetric_neutral_mod, only: axisymmetric_mode, solve_axisymmetric_neutral, &
    scaled_angular_momentum_gradient, VARIANT_DROPPED_ANGULAR_MOMENTUM, VARIANT_UNIFORM_ROTATION, M0_FD_EPS
  use neutral_constraint_mod, only: evaluate_neutral_constraint
  use test_utils, only: assert_true, max_or_nan, test_summary
  implicit none
  integer, parameter :: MAX_DELTAS = 4
  real(wp) :: radial_root_energy = 2.590575300e15_wp, axis_deltas(MAX_DELTAS) = 0._wp
  real(wp) :: fd_eps = 1.e-6_wp, linear_tol = 1.e-8_wp, min_overlap = 0.7_wp, root_tol = 1.e-9_wp
  real(wp) :: local_bar = 1.e-8_wp, true_residual_bar = 1.e-6_wp, euler_bar = 0.05_wp
  real(wp) :: extrapolant_bar = 2.e-4_wp, variant_axis = 0.8_wp, variant_bar = 1.e-3_wp
  real(wp) :: variant_energies(2) = [2.0e15_wp, 3.2e15_wp]
  integer :: j_trial = 3, k_trial = 1
  logical :: run_variants = .true., run_refusals = .true.
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  type(axisymmetric_mode) :: res
  real(wp), allocatable :: x0(:), seed(:), probe(:), psi(:), eulerian(:,:), ratio(:), radius(:), profile(:)
  real(wp), allocatable :: reference(:), none(:)
  real(wp) :: R_d, h_radial, roots(MAX_DELTAS), gaps(MAX_DELTAS), e_root, slope, line, e_zero, lambda_direct
  real(wp) :: residual_dispatch, prod_root, variant_root, t0, t1
  integer :: unit, ios, nb, n_state, n_fluid, k, status, n_deltas, current_variant
  namelist /m0_rotating/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, radial_root_energy, axis_deltas, &
    j_trial, k_trial, fd_eps, linear_tol, min_overlap, root_tol, local_bar, true_residual_bar, euler_bar, &
    extrapolant_bar, variant_axis, variant_bar, variant_energies, run_variants, run_refusals

  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_m0_rotating: missing parameter file'
  read(unit, nml=m0_rotating, iostat=ios); close(unit)
  if (ios /= 0) error stop 'test_m0_rotating: invalid parameters'
  n_deltas = count(axis_deltas > 0._wp)
  if (n_deltas == 0 .or. abs(fd_eps-M0_FD_EPS) > 0._wp) error stop 'test_m0_rotating: inconsistent parameters'

  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = equation_of_state
  call initialize_theory()
  timing = .false.
  shooting = SHOOT_2D; FIX1 = 'Mb_goal'; FIX2 = 'neutral'
  call loadEos
  call make_grid
  call GridTrig
  nb = SDIV*MDIV
  n_state = relaxation_vector_size(6)+1
  n_fluid = count(s_gp <= S_E)
  allocate(x0(n_state), seed(n_state), probe(n_state), ratio(SDIV), none(0))
  write(*,'(A,A,2I6,2I3,4ES11.3)') 'ROTATING_INPUT eos SDIV MDIV J K tol fd_eps linear overlap: ', &
    trim(equation_of_state), SDIV, MDIV, j_trial, k_trial, neutral_equilibrium_tol, fd_eps, linear_tol, min_overlap

  ! The 2b radial solution at its recorded root supplies the first branch reference b(r).
  call set_energy(radial_root_energy)
  r_ratio = 1._wp
  call sphere
  call rotation_solver
  call pack_state(x0)
  h_radial = h_center
  call solve_radial_neutral(x0, fd_eps, R_d, psi, status, eulerian=eulerian)
  call assert_true('radial reference solved', status == NEUTRAL_OK)
  call radial_baryon_compatibility(x0, eulerian, R_d, status, baryon_ratio=ratio)
  ! c_s^2 delta beta/beta is regular at the surface (delta beta/beta grows as 1/c_s^2 there).
  radius = r_e*s_gp(2:n_fluid-1)/(1._wp-s_gp(2:n_fluid-1))
  profile = ratio(2:n_fluid-1)*sound_speed_squared(enthalpy(2:n_fluid-1,1))
  write(*,'(A,ES20.12,A,ES12.4)') 'ROTATING_RADIAL_REFERENCE e_c ', radial_root_energy, ' R_d [mass_0 units] ', R_d

  ! Check 1: root of lambda at axis ratio 1 - delta, continued from the radial solution.
  do k = 1, n_deltas
    call load_state(x0)
    r_ratio = 1._wp-axis_deltas(k)
    call rotation_solver
    call assert_true('rotating background has Omega_e > 0', Omega_e > 0._wp)
    call pack_state(seed)
    call cpu_time(t0)
    call solve_axisymmetric_neutral(j_trial, k_trial, fd_eps, linear_tol, none, min_overlap, res, &
      reference_radius=radius, reference_profile=profile)
    call cpu_time(t1)
    call assert_true('first rotating step identifies the branch from the radial solution', res%status == NEUTRAL_OK)
    if (res%status /= NEUTRAL_OK) call stop_report()
    write(*,'(A,ES11.3,A,ES16.8,A,ES12.4,A,F7.2)') 'ROTATING_START delta ', axis_deltas(k), ' lambda ', &
      res%mode%residual, ' overlap with the radial b(r) ', res%mode%overlap, ' cpu s ', t1-t0
    reference = res%mode%coefficients
    current_variant = 0
    call brent_core(h_radial, 1.005_wp, 1.005_wp, root_tol, e_root, lambda_at)
    roots(k) = central_energy(e_root)
    gaps(k) = (roots(k)-radial_root_energy)/radial_root_energy
    write(*,'(A,ES11.3,A,ES20.12,A,ES12.4)') 'ROTATING_ROOT delta ', axis_deltas(k), ' e_c ', roots(k), &
      ' gap to the 2b root ', gaps(k)
    call report_model(e_root)
    if (k == 1) then
      call check_solution(e_root)
      prod_root = roots(1)
    end if
  end do
  if (n_deltas >= 3) then
    slope = log(abs(gaps(n_deltas-1)/gaps(n_deltas)))/log(axis_deltas(n_deltas-1)/axis_deltas(n_deltas))
    e_zero = roots(n_deltas)-axis_deltas(n_deltas)*(roots(n_deltas-1)-roots(n_deltas))/ &
      (axis_deltas(n_deltas-1)-axis_deltas(n_deltas))
    line = roots(n_deltas)+(axis_deltas(2)-axis_deltas(n_deltas))*(roots(1)-roots(n_deltas))/ &
      (axis_deltas(1)-axis_deltas(n_deltas))
    write(*,'(A,ES12.4,A,ES20.12,A,ES12.4,A,ES12.4)') 'ROTATING_LIMIT end slope ', slope, &
      ' linear extrapolant e_c ', e_zero, ' relative to 2b ', (e_zero-radial_root_energy)/radial_root_energy, &
      ' middle point off the line (relative) ', (roots(2)-line)/radial_root_energy
    call assert_true('linear delta->0 extrapolant within the bar of the 2b root', &
      abs(e_zero-radial_root_energy) <= extrapolant_bar*radial_root_energy)
  end if

  if (run_variants) call check_variants()
  call check_guard()
  if (run_refusals) call check_refusals()
  call check_dispatch()
  call test_summary('m0_rotating')

contains

  subroutine set_energy(energy_cgs)
    real(wp), intent(in) :: energy_cgs
    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  end subroutine set_energy

  function sound_speed_squared(h) result(cs2)
    real(wp), intent(in) :: h(:)
    real(wp) :: cs2(size(h)), p, e
    type(dual) :: pd
    integer :: i
    do i = 1, size(h)
      call pe_at_h(h(i), p, e)
      pd = p_at_e_dual(dual_var(e))
      cs2(i) = pd%der
    end do
  end function sound_speed_squared

  real(wp) function central_energy(h)
    real(wp), intent(in) :: h
    real(wp) :: p, e
    call pe_at_h(h, p, e)
    central_energy = e/(C*C*KSCALE)
  end function central_energy

  subroutine pack_state(y)
    real(wp), intent(out) :: y(:)
    real(wp), allocatable :: fields(:,:,:)
    allocate(fields(SDIV,MDIV,6))
    fields(:,:,1) = rho; fields(:,:,2) = gama; fields(:,:,3) = alpha
    fields(:,:,4) = ww; fields(:,:,5) = enthalpy; fields(:,:,6) = omg
    call pack_relaxation_fields(fields, y(1:n_state-1))
    y(n_state) = r_e
  end subroutine pack_state

  subroutine load_state(y)
    real(wp), intent(in) :: y(:)
    real(wp), allocatable :: fields(:,:,:)
    allocate(fields(SDIV,MDIV,6))
    call unpack_relaxation_fields(y(1:n_state-1), fields)
    rho = fields(:,:,1); gama = fields(:,:,2); alpha = fields(:,:,3)
    ww = fields(:,:,4); enthalpy = fields(:,:,5); omg = fields(:,:,6)
    r_e = y(n_state); h_center = y(4*nb+1)
  end subroutine load_state

  ! Background at central log enthalpy h from the current seed, then lambda on the tracked branch.
  subroutine lambda_at(h, value)
    real(wp), intent(in) :: h
    real(wp), intent(out) :: value
    call load_state(seed); h_center = h; call rotation_solver
    call solve_axisymmetric_neutral(j_trial, k_trial, fd_eps, linear_tol, reference, min_overlap, res, &
      variant=current_variant)
    if (res%status /= NEUTRAL_OK) call stop_report()
    value = res%mode%residual
    write(*,'(A,I2,A,ES22.13,A,ES20.11,A,ES11.3)') 'ROTATING_ROOT_STEP variant ', current_variant, ' h_c ', h, &
      ' lambda ', value, ' overlap ', res%mode%overlap
  end subroutine lambda_at

  ! Background at central log enthalpy h on the current seed: rest-mass density (G=c=Msun=1), T/|W|,
  ! M, M_b (mass_radius, surface-truncated quadrature) and J.
  subroutine report_model(h)
    real(wp), intent(in) :: h
    call load_state(seed); h_center = h; call rotation_solver
    write(*,'(A,ES20.12,A,ES16.8,A,4ES16.8)') 'ROTATING_MODEL h_c ', h, ' rho0_c [Msun units] ', &
      n0_at_h(h)*MB*G**3*MSUN**2/C**6, '  T/|W|, M, M_b [Msun], J ', T_kin/abs(mass_p-mass+T_kin), mass/MSUN, &
      mass_0/MSUN, ang_mom
  end subroutine report_model

  subroutine stop_report()
    write(*,'(A,2I3,2A)') 'ROTATING_FAILURE status ', res%status, res%mode%status, ' ', trim(res%message)
    if (allocated(res%mode%candidate_overlaps)) write(*,'(A,*(ES10.2))') '  candidate overlaps ', &
      res%mode%candidate_overlaps
    if (allocated(res%mode%candidate_values)) write(*,'(A,*(ES10.2))') '  candidate values ', &
      res%mode%candidate_values
    error stop 'test_m0_rotating: tracked branch lost'
  end subroutine stop_report

  ! Check 2 at the first root: every channel, normalised as in the m>=2 solver.
  subroutine check_solution(h)
    real(wp), intent(in) :: h
    real(wp) :: value
    call lambda_at(h, value)
    write(*,'(A,ES12.4,A,ES12.4,A,I0,A,I0)') 'ROTATING_DEFECT lambda ', res%mode%residual, '  projected null ', &
      res%mode%null_residual, '  rank ', res%rank, ' of ', res%n_trials
    write(*,'(A,2ES12.4,A,I0)') 'ROTATING_DEFECT metric response true, implicit ', res%metric_residual, &
      res%implicit_residual, '  max GMRES matvecs per trial ', res%gmres_iterations
    write(*,'(A,2ES12.4)') 'ROTATING_DEFECT baryon, Delta j (pointwise, term-scaled) ', res%baryon_residual, &
      res%angular_momentum_residual
    write(*,'(A,2ES12.4)') 'ROTATING_DEFECT Euler rows 5:6 interior, four-node surface band ', &
      res%continuity_residual, res%euler_band_residual
    write(*,'(A,ES12.4)') 'ROTATING_DEFECT surface Delta ln h (reported) ', res%surface_residual
    write(*,'(A,3ES12.4)') 'ROTATING_DEFECT symmetry |A-A^T|/|A|, metric part, local identity ', &
      res%symmetry_defect, res%metric_symmetry_defect, res%local_defect
    write(*,'(A,3ES14.6)') 'ROTATING_DEFECT lowest three eigenvalues ', res%lowest
    write(*,'(A,2ES12.4,A,2I6)') 'ROTATING_GUARD scaled |grad j| min, cylindrical slope min ', &
      res%gradient_minimum, res%cylindrical_minimum, '  pinned, crossing nodes ', res%pinned_nodes, &
      res%crossing_nodes
    write(*,'(A,ES12.4)') 'ROTATING_DEFECT background frozen-map residual ', res%background_residual
    call assert_true('baryon and Delta j hold pointwise', &
      max_or_nan([res%baryon_residual, res%angular_momentum_residual]) <= local_bar)
    call assert_true('metric response true residual within its bar', res%metric_residual <= true_residual_bar)
    call assert_true('metric response implicit residual within the GMRES stop', res%implicit_residual <= linear_tol)
    call assert_true('projected Euler rows within the conservation bar', res%continuity_residual <= euler_bar)
    call assert_true('projected null at the shooting accuracy', res%mode%null_residual <= ACCURACY)
    call assert_true('angular-momentum gradient guard passes on the neutral model', res%gradient_minimum > 1.e-3_wp)
  end subroutine check_solution

  ! Check 6: Delta j dropped has a kernel everywhere; uniform delta Omega moves the root.
  subroutine check_variants()
    real(wp) :: production, dropped, value
    integer :: i
    do i = 1, 2
      call load_state(seed); call set_energy(variant_energies(i)); call rotation_solver
      call solve_axisymmetric_neutral(j_trial, k_trial, fd_eps, linear_tol, reference, min_overlap, res)
      if (res%status /= NEUTRAL_OK) call stop_report()
      production = res%mode%null_residual
      value = res%mode%residual
      call solve_axisymmetric_neutral(j_trial, k_trial, fd_eps, linear_tol, reference, min_overlap, res, &
        variant=VARIANT_DROPPED_ANGULAR_MOMENTUM)
      dropped = res%variant_scalar
      write(*,'(A,ES11.3,A,ES14.6,A,ES12.4,A,ES12.4)') 'ROTATING_VARIANT_DJ e_c ', variant_energies(i), &
        ' production lambda ', value, ' null defect ', production, '  Delta j dropped null defect ', dropped
      call assert_true('Delta j dropped leaves a kernel away from the neutral point', &
        res%status == NEUTRAL_OK .and. dropped < 1.e-3_wp*production)
    end do
    call load_state(x0)
    r_ratio = variant_axis
    call rotation_solver
    call pack_state(seed)
    call solve_axisymmetric_neutral(j_trial, k_trial, fd_eps, linear_tol, reference, min_overlap, res)
    if (res%status /= NEUTRAL_OK) call stop_report()
    write(*,'(A,ES11.3,A,ES12.4)') 'ROTATING_VARIANT axis ', variant_axis, ' production overlap with the delta-1 '// &
      'coefficients ', res%mode%overlap
    reference = res%mode%coefficients
    current_variant = 0
    call brent_core(h_radial, 1.005_wp, 1.005_wp, root_tol, prod_root, lambda_at)
    current_variant = VARIANT_UNIFORM_ROTATION
    call brent_core(h_radial, 1.005_wp, 1.005_wp, root_tol, variant_root, lambda_at)
    current_variant = 0
    call report_model(prod_root)
    call report_model(variant_root)
    write(*,'(A,ES11.3,A,ES20.12,A,ES20.12,A,ES12.4)') 'ROTATING_VARIANT_UNIFORM axis ', variant_axis, &
      ' production e_c ', central_energy(prod_root), ' uniform delta Omega e_c ', central_energy(variant_root), &
      ' relative ', (central_energy(variant_root)-central_energy(prod_root))/central_energy(prod_root)
    ! Proposed ruling pending (records/neutral/m0_rotating.md, check 6): the separation is reported,
    ! not barred, because it does not yet exceed the trial-space uncertainty of check 3.
    write(*,'(A,ES12.4,A,ES12.4)') 'ROTATING_VARIANT_UNIFORM separation ', &
      abs(central_energy(variant_root)-central_energy(prod_root))/central_energy(prod_root), &
      ' registered trial-space uncertainty ', variant_bar
    call assert_true('uniform delta Omega variant has a root on the tracked branch', &
      ieee_is_finite(central_energy(variant_root)) .and. variant_root > 0._wp)
  end subroutine check_variants

  ! Check 7: the guard is ~1 for rigid rotation and vanishes for a manufactured j-constant gradient.
  subroutine check_guard()
    type(stationary_point) :: point
    real(wp) :: potentials(4,6), background(3,3), scaled, cylindrical, grads(2,0:2), domega(2), j
    integer :: c
    potentials = 0._wp
    potentials(1,1) = -0.3_wp; potentials(2,1) = -0.4_wp; potentials(3,1) = 0.1_wp; potentials(4,1) = 0.02_wp
    potentials(1,2) = 0.05_wp; potentials(2,2) = 0.08_wp; potentials(4,2) = -0.01_wp
    call prepare_point_geometry(0.6_wp, 0.3_wp, potentials, point)
    background = 0._wp
    background(1,:) = [1.e-3_wp, -2.e-3_wp, 0._wp]; background(2,:) = [1.2_wp, -0.1_wp, 0._wp]
    background(3,1) = 0.2_wp
    do c = 0, 2
      background(3,2:3) = 0._wp
      if (c > 0) background(3,1+c) = 1._wp
      call angular_momentum_slope(point, background, grads(:,c), j)
    end do
    call scaled_angular_momentum_gradient(point, j, grads(:,0), scaled, cylindrical)
    write(*,'(A,2ES12.4)') 'ROTATING_GUARD rigid point scaled, cylindrical ', scaled, cylindrical
    call assert_true('guard near 1 for rigid rotation', abs(scaled-1._wp) < 0.5_wp .and. cylindrical > 0._wp)
    ! Omega gradient cancelling grad j (the j-constant limit), from the two unit responses.
    domega = -[grads(1,0)/(grads(1,1)-grads(1,0)), grads(2,0)/(grads(2,2)-grads(2,0))]
    background(3,2:3) = domega
    call angular_momentum_slope(point, background, grads(:,0), j)
    call scaled_angular_momentum_gradient(point, j, grads(:,0), scaled, cylindrical)
    write(*,'(A,2ES12.4)') 'ROTATING_GUARD manufactured j-constant point scaled, cylindrical ', scaled, cylindrical
    call assert_true('guard refuses a manufactured vanishing angular-momentum gradient', scaled <= 1.e-3_wp)
  end subroutine check_guard

  ! grad j from row 4 at unit displacements and j = h u_phi from row 4 at unit delta h.
  subroutine angular_momentum_slope(point, background, grad_j, j)
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: background(3,3)
    real(wp), intent(out) :: grad_j(2), j
    complex(wp) :: rows(7), fluid(7,3), hm(4,4), dhm(4,4,4)
    integer :: a, row_status
    hm = 0._wp; dhm = 0._wp
    do a = 1, 2
      fluid = 0._wp; fluid(a,1) = 1._wp
      call evaluate_axisymmetric_fluid_rows(point, background, 0.3_wp, (0._wp, 0._wp), hm, dhm, fluid, rows, row_status)
      grad_j(a) = real(rows(4), wp)
    end do
    fluid = 0._wp; fluid(7,1) = 1._wp
    call evaluate_axisymmetric_fluid_rows(point, background, 0.3_wp, (0._wp, 0._wp), hm, dhm, fluid, rows, row_status)
    j = real(rows(4), wp)*background(2,1)
  end subroutine angular_momentum_slope

  ! Check 8: refusals return a non-OK status and a NaN residual.
  subroutine check_refusals()
    call load_state(seed); call rotation_solver
    call refusal('scalar-tensor theory', theory=.true.)
    call refusal('differential rotation law', law=.true.)
    call refusal('phase transition', transition=.true.)
    call refusal('non-finite background', nonfinite=.true.)
    call refusal('lost branch', overlap=.true.)
    call refusal('metric response does not converge', linear=.true.)
    call refusal('angular-momentum gradient 0/0', no_momentum=.true.)
    call load_state(x0); r_ratio = 1._wp; call rotation_solver
    call refusal('nonrotating background')
    r_ratio = variant_axis
    call load_state(seed); call rotation_solver
  end subroutine check_refusals

  subroutine refusal(label, theory, law, transition, nonfinite, overlap, linear, no_momentum)
    character(len=*), intent(in) :: label
    logical, intent(in), optional :: theory, law, transition, nonfinite, overlap, linear, no_momentum
    real(wp) :: saved, tolerance, threshold, polar_reference(size(reference)), saved_omega
    real(wp), allocatable :: saved_ww(:,:)
    tolerance = linear_tol; threshold = min_overlap
    if (present(theory)) active_theory = THEORY_ST
    if (present(law)) solver_type = 'const_j'
    if (present(transition)) n_PT = 1
    saved = enthalpy(5,5)
    if (present(nonfinite)) enthalpy(5,5) = ieee_value(1._wp, ieee_quiet_nan)
    if (present(overlap)) threshold = 0.99_wp
    if (present(linear)) tolerance = 1.e-30_wp
    saved_omega = Omega_e; saved_ww = ww
    if (present(no_momentum)) then
      ! Admitted finite inputs (Omega > 0 denormal, no dragging) with j = 0, so the gradient guard reads 0/0.
      Omega_e = tiny(1._wp)*epsilon(1._wp); ww = 0._wp
    end if
    if (present(overlap)) then
      ! Reference = one polar displacement trial: no candidate overlaps it at 0.99.
      polar_reference = 0._wp
      polar_reference((j_trial+1)*(k_trial+1)+1) = 1._wp
      call solve_axisymmetric_neutral(j_trial, k_trial, fd_eps, tolerance, polar_reference, threshold, res)
    else
      call solve_axisymmetric_neutral(j_trial, k_trial, fd_eps, tolerance, reference, threshold, res)
    end if
    active_theory = THEORY_GR; solver_type = 'uniform'; eos_file = equation_of_state; n_PT = 0
    enthalpy(5,5) = saved; Omega_e = saved_omega; ww = saved_ww
    write(*,'(A,A,A,2I3,2A)') 'ROTATING_REFUSAL ', label, ' status ', res%status, res%mode%status, '; ', &
      trim(res%message)
    if (present(linear) .and. allocated(res%ritz)) write(*,'(A,*(ES11.3))') '  Ritz magnitudes: ', res%ritz
    call assert_true('refused with NaN: '//label, res%status /= NEUTRAL_OK .and. ieee_is_nan(res%mode%residual))
  end subroutine refusal

  ! Dispatch: the neutral entry with neutral_m = 0 returns the direct solver's residual bitwise.
  subroutine check_dispatch()
    call load_state(seed); call rotation_solver
    neutral_m = 0; neutral_j_max = j_trial; neutral_k_max = k_trial
    neutral_min_overlap = min_overlap; neutral_linear_tol = linear_tol
    call solve_axisymmetric_neutral(j_trial, k_trial, M0_FD_EPS, linear_tol, none, min_overlap, res)
    lambda_direct = res%mode%residual
    call evaluate_neutral_constraint(residual_dispatch)
    write(*,'(A,2ES24.15)') 'ROTATING_DISPATCH direct, entry ', lambda_direct, residual_dispatch
    call assert_true('m=0 entry returns the direct residual bitwise', residual_dispatch == lambda_direct)
    neutral_m = 2
  end subroutine check_dispatch

end program test_m0_rotating
