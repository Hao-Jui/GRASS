program test_dirac_qnm
  ! Nonrotating m = 0 modes in maximal slicing and Dirac gauge (dirac_qnm_mod, records/qnm/qnm_dirac_monopole.md).
  ! One background per run, selected by the second argument: strict (default) pins F and H1, tests the lapse sign and
  ! the production entry. The certified spectrum case shares that cold donor and monopole solve. The spectrum case
  ! compares the spherical paths and measures the rotating spectrum on the requested axis ratios.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, THEORY_ST, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, h_center, e_center, p_center, C, KSCALE, neutral_equilibrium_tol, &
    initialize_theory, rho, gama, alpha, ww, enthalpy, omg, r_e, Omega_e, background_refinement, &
    mass, MSUN, KAPPA, r_circ, n_of_relaxation_steps
  use miscellaneous_mod, only: quasiradial_omega_per_hz
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use perturbation_grid_mod, only: perturbation_radial_nodes
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use displacement_qnm_mod, only: displacement_qnm_setup, prepare_displacement_qnm, displacement_grid_point, &
    displacement_grid_stress, displacement_point
  use dirac_qnm_mod, only: solve_dirac_qnm, dirac_background_modes, dirac_diagnostics, dirac_metric_jets, &
    project_dirac_rows, tensor_value
  use stationary_metric_mod, only: stationary_point, linearized_ricci
  use lapack_interfaces_mod, only: dposv
  use cheb_mod, only: cheb_std_base, cheb_get_deriv_point, cheb_get_val_point
  use test_utils, only: assert_true, max_or_nan, test_summary, inverse_matrix
  implicit none
  integer :: n_mu = 8, j_max = 8
  integer :: spherical_overtones = 1
  real(wp) :: background_energy = 2.0e15_wp, unstable_energy = 0._wp
  real(wp) :: strict_tolerance = 1.e-12_wp, loose_tolerance = 1.e-7_wp
  real(wp) :: reference_f = 0._wp, reference_h1 = 0._wp, reference_h2 = 0._wp, reference_h3 = 0._wp
  real(wp) :: reference_growth = 0._wp, pin_bar = 1.e-10_wp, drift_bar = 1.e-6_wp, lapse_bar = 1.e-3_wp
  real(wp) :: growth_bar = 1.e-10_wp, empty_band(2) = 0._wp
  real(wp) :: axis_ladder(4) = 1._wp
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  character(len=16) :: case_name
  type(displacement_qnm_setup) :: setup, refused
  complex(wp), allocatable :: omega(:), wrong(:), mode_omega(:)
  integer, allocatable :: nodes(:,:), wrong_nodes(:,:), mode_nodes(:,:)
  real(wp) :: frequency, references(4)
  integer :: unit, ios, status, mode, root, grid(2), trials(2), root_counts(2), n_s, equilibrium_iterations
  character(len=80) :: unavailable
  namelist /dirac_qnm/ SDIV, MDIV, equation_of_state, n_mu, j_max, background_energy, unstable_energy, &
    strict_tolerance, loose_tolerance, reference_f, reference_h1, reference_h2, reference_h3, reference_growth, &
    pin_bar, drift_bar, lapse_bar, growth_bar, empty_band, spherical_overtones, axis_ladder, background_refinement

  call get_command_argument(1, parameter_file)
  case_name = 'strict'
  if (command_argument_count() > 1) call get_command_argument(2, case_name)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_dirac_qnm: missing parameter file'
  read(unit, nml=dirac_qnm, iostat=ios); close(unit)
  if (ios /= 0) error stop 'test_dirac_qnm: invalid parameters'
  if (SDIV < 15 .or. background_refinement < 1) error stop 'test_dirac_qnm: invalid radial grid'
  if (background_refinement > (huge(SDIV)-1)/(SDIV-1)) error stop 'test_dirac_qnm: equilibrium grid too large'
  SDIV = background_refinement*(SDIV-1)+1
  n_s = perturbation_radial_nodes()

  select case (trim(case_name))
  case ('strict', 'spectrum', 'certify')
    call make_background(background_energy, strict_tolerance)
  case ('loose')
    call make_background(background_energy, loose_tolerance)
  case ('unstable')
    if (.not. (unstable_energy > 0._wp)) error stop 'test_dirac_qnm: unstable_energy required'
    call make_background(unstable_energy, strict_tolerance)
  case default
    error stop 'test_dirac_qnm: case is strict, loose, unstable, spectrum or certify'
  end select
  call prepare_displacement_qnm(n_s, n_mu, j_max, 0, setup)
  call assert_true('setup prepared', setup%status == NEUTRAL_OK)
  call solve_dirac_qnm(setup, omega, nodes, status)
  call assert_true('spectrum solved', status == NEUTRAL_OK)
  if (status /= NEUTRAL_OK) call test_summary('dirac_qnm')
  do root = 1, size(omega)
    write(*,'(A,3I5,2ES25.16)') 'DIRAC_ROOT ', root, nodes(:,root), omega(root)
  end do
  call assert_true('stable roots real, unstable roots imaginary', &
    all((real(omega,wp) == 0._wp .and. aimag(omega) < 0._wp) .or. aimag(omega) == 0._wp))
  call assert_true('pole and equator node counts agree', all(nodes(1,:) == nodes(2,:)))

  select case (trim(case_name))
  case ('strict', 'certify')
    call check_strict_monopole()
    if (case_name == 'certify') call measure_dirac_spectrum()
  case ('spectrum')
    call measure_dirac_spectrum()
  case ('loose')
    root = stable_root(omega, nodes, 0)
    call assert_true('loose F found', root > 0)
    if (root > 0) then
      write(*,'(A,ES25.16)') 'DIRAC_DRIFT relative F drift: ', abs(real(omega(root),wp)/reference_f-1._wp)
      call assert_true('donor tolerance drift', abs(real(omega(root),wp)/reference_f-1._wp) <= drift_bar)
    end if
  case ('unstable')
    call assert_true('nodeless growing root first', aimag(omega(1)) < 0._wp .and. nodes(1,1) == 0)
    write(*,'(A,2ES25.16)') 'DIRAC_GROWTH growth, relative error: ', -aimag(omega(1)), &
      -aimag(omega(1))/reference_growth-1._wp
    call assert_true('pinned growth', abs(-aimag(omega(1))/reference_growth-1._wp) <= growth_bar)
  end select
  call test_summary('dirac_qnm')

contains

  subroutine check_strict_monopole()
    references = [reference_f, reference_h1, reference_h2, reference_h3]
    do mode = 0, 3
      root = stable_root(omega, nodes, mode)
      if (references(mode+1) <= 0._wp) cycle
      call assert_true('mode with the expected node count found', root > 0)
      if (root == 0) cycle
      frequency = real(omega(root),wp)
      write(*,'(A,I2,2ES25.16)') 'DIRAC_MODE nodes, frequency, relative error: ', mode, frequency, &
        frequency/references(mode+1)-1._wp
      if (mode <= 1) call assert_true('pinned F and H1', abs(frequency/references(mode+1)-1._wp) <= pin_bar)
    end do
    if (empty_band(2) > empty_band(1)) then
      call assert_true('no root in the empty band', all(ieee_is_finite([real(omega,wp), aimag(omega)])) .and. &
        .not. any(real(omega,wp) >= empty_band(1) .and. real(omega,wp) <= empty_band(2)))
    end if

    call solve_dirac_qnm(setup, wrong, wrong_nodes, status, reversed_lapse=.true.)
    root = stable_root(wrong, wrong_nodes, 0)
    call assert_true('wrong lapse sign solved', status == NEUTRAL_OK .and. root > 0)
    if (root > 0) then
      write(*,'(A,ES25.16)') 'DIRAC_WRONG_LAPSE relative F move: ', abs(real(wrong(root),wp)/reference_f-1._wp)
      call assert_true('wrong lapse sign moves F', abs(real(wrong(root),wp)/reference_f-1._wp) > lapse_bar)
    end if

    if (n_mu == 8 .and. j_max == 12) then
      call dirac_background_modes(huge(1._wp), grid, status, trials, root_counts, unavailable, mode_omega, mode_nodes)
      call assert_true('solution_properties entry', status == NEUTRAL_OK .and. len_trim(unavailable) == 0 .and. &
        all(trials == [12, 0]) .and. all(grid == [n_s, 8]) .and. root_counts(1) == size(omega) .and. &
        root_counts(2) == 0)
      if (status == NEUTRAL_OK) call assert_true('entry roots equal the direct solve', &
        all(mode_omega == omega) .and. all(mode_nodes == nodes))
    end if

    call prepare_displacement_qnm(n_s+1, n_mu, j_max, 0, refused)
    call solve_dirac_qnm(refused, wrong, wrong_nodes, status)
    call assert_true('refused setup refused', refused%status /= NEUTRAL_OK .and. status == NEUTRAL_BAD_INPUT)
    active_theory = THEORY_ST
    call dirac_background_modes(huge(1._wp), grid, status, trials, root_counts, unavailable, mode_omega, mode_nodes)
    call assert_true('scalar-tensor background refused', status == NEUTRAL_BAD_INPUT .and. len_trim(unavailable) > 0)
    active_theory = THEORY_GR
  end subroutine check_strict_monopole

  subroutine measure_dirac_spectrum()
    integer, parameter :: k_max = 2
    real(wp), parameter :: lower = 0.3_wp, upper = 15000._wp*quasiradial_omega_per_hz
    character(len=1), parameter :: tab = achar(9)
    type(dirac_diagnostics) :: diagnostics
    real(wp), allocatable :: rho0(:,:), gama0(:,:), alpha0(:,:), ww0(:,:), enth0(:,:), omg0(:,:)
    real(wp), allocatable :: mass_action(:,:), fractions(:,:), gram_family(:,:), trial_coefficients(:,:), previous(:)
    real(wp), allocatable :: right(:,:), trial_gram(:,:), trial_inverse(:,:)
    real(wp) :: r_e0, h_center0, spin(3), sigma2(3), residual(3), delta(3), coeff(0:2), slope, gap, sigma0
    real(wp) :: overlap, best, previous_norm, root_norm
    integer :: step, family, n_r, radial_start, polar_start, gradient, k, f_root, ref_root, n_ladder
    integer :: indices(2*(j_max+1)+1)

    n_r = j_max+1
    if (.not. all(ieee_is_finite(axis_ladder))) error stop 'test_dirac_qnm: nonfinite axis ratio'
    if (any(axis_ladder <= 0._wp) .or. any(axis_ladder > 1._wp)) error stop 'test_dirac_qnm: axis ratio outside (0,1]'
    n_ladder = count(axis_ladder < 1._wp)
    if (any(axis_ladder(2:n_ladder) >= axis_ladder(1:n_ladder-1)) .or. any(axis_ladder(n_ladder+1:) /= 1._wp)) &
      error stop 'test_dirac_qnm: rotating axis ratios must decrease and precede any axis-1 entries'
    write(*,'(A,3I7)') 'DIRAC_RADIAL_GRID refinement, equilibrium nodes, perturbation nodes ', background_refinement, SDIV, n_s
    allocate(fractions(0:k_max,n_r*(2*k_max+1)+k_max))
    if (n_ladder > 0) then
      rho0 = rho; gama0 = gama; alpha0 = alpha; ww0 = ww; enth0 = enthalpy; omg0 = omg
      r_e0 = r_e; h_center0 = h_center
    end if
    do step = 0, n_ladder
      if (step > 0) then
        rho = rho0; gama = gama0; alpha = alpha0; ww = ww0; enthalpy = enth0; omg = omg0
        r_e = r_e0; h_center = h_center0; Omega_e = 0._wp
        r_ratio = axis_ladder(step)
        equilibrium_iterations = n_of_relaxation_steps
        call rotation_solver
        equilibrium_iterations = n_of_relaxation_steps-equilibrium_iterations
      end if
      write(*,'(A,5ES25.16,I8)') 'DIRAC_EQUILIBRIUM axis, M/Msun, R_e km, R_circ km, Omega_e, iterations ', &
        r_ratio, mass/MSUN, r_e*sqrt(KAPPA)/1.e5_wp, r_circ/1.e5_wp, Omega_e, equilibrium_iterations
      call prepare_displacement_qnm(n_s, n_mu, j_max, k_max, setup)
      if (setup%status /= NEUTRAL_OK) then
        write(*,'(A,F8.4,A,I5)') 'DIRAC_SETUP axis ', r_ratio, ' status ', setup%status
        call assert_true('five-field setup prepared', .false.)
        if (step == 0 .or. n_ladder >= 3) return
        cycle
      end if
      if (step == 1) call assert_dirac_parity(setup)
      call solve_dirac_qnm(setup, mode_omega, mode_nodes, status, diagnostics=diagnostics)
      write(*,'(A,F8.4,A,ES15.7,A,I5,A,ES13.5,A,F9.3)') 'DIRAC_AXIS ', r_ratio, ' spin ', Omega_e, &
        ' status ', status, ' block residual ', diagnostics%block_residual, ' wall s ', diagnostics%wall_seconds
      if (step == 0) then
        call assert_true('non-monopole spherical setup used five fields', status == NEUTRAL_OK .and. diagnostics%fields == 5)
      else
        call assert_true('rotating setup used five fields', status == NEUTRAL_OK .and. diagnostics%fields == 5)
      end if
      if (status /= NEUTRAL_OK) return
      call assert_true('metric block residual', diagnostics%block_residual <= 1.e-10_wp)

      ! Each fraction is a kinetic-Gram orthogonal projection onto one trial family, on the trials of
      ! make_trial_functions (coefficients transform c, Gram transform^-T G transform^-1).
      right = matmul(setup%transform, diagnostics%right)
      trial_inverse = inverse_matrix(setup%transform)
      trial_gram = matmul(transpose(trial_inverse), matmul(setup%gram, trial_inverse))
      mass_action = matmul(trial_gram, right)
      do family = 0, k_max
        radial_start = 1+family*n_r
        indices(:n_r) = [(k,k=radial_start,radial_start+n_r-1)]
        if (family == 0) then
          k = n_r
        else
          polar_start = 1+(k_max+family)*n_r
          gradient = (2*k_max+1)*n_r+family
          indices(n_r+1:2*n_r) = [(k,k=polar_start,polar_start+n_r-1)]
          indices(2*n_r+1) = gradient
          k = size(indices)
        end if
        gram_family = trial_gram(indices(:k),indices(:k))
        trial_coefficients = mass_action(indices(:k),:)
        call dposv('U', k, setup%nt, gram_family, k, trial_coefficients, k, status)
        if (status /= 0) error stop 'test_dirac_qnm: singular trial family'
        fractions(family,:) = sum(trial_coefficients*mass_action(indices(:k),:), dim=1)/ &
          sum(right*mass_action, dim=1)
      end do
      if (step == 0) then
        sigma0 = 0._wp
        do mode = 0, spherical_overtones
          ref_root = stable_root(omega, nodes, mode)
          call assert_true('single-ray spherical root available', ref_root > 0)
          if (ref_root == 0) return
          root = minloc(abs(mode_omega-omega(ref_root)), dim=1, mask=fractions(0,:) >= 0.5_wp)
          call assert_true('five-field spherical root available', root > 0)
          if (root == 0) return
          gap = abs(mode_omega(root)/omega(ref_root)-1._wp)
          write(*,'(A,I3,3ES25.16)') 'DIRAC_SPHERICAL ', mode, real(omega(ref_root),wp), real(mode_omega(root),wp), gap
          call assert_true('five-field spherical monopole root agrees', gap <= 1.e-12_wp)
          if (mode == 0) then
            sigma0 = real(omega(ref_root),wp)**2
            previous = right(:,root)
            write(*,'(A,ES25.16)') 'DIRAC_SPHERICAL_MOMENTUM ', diagnostics%radial_momentum(root)
            write(*,'(A,2(A,ES25.16),A,I4,8(A,ES25.16))') 'DIRAC_SPECTRUM', tab, r_ratio, tab, Omega_e, tab, root, &
              tab, real(mode_omega(root),wp), tab, aimag(mode_omega(root)), &
              (tab, fractions(family,root), family=0,k_max), tab, diagnostics%radial_momentum(root), &
              tab, diagnostics%block_residual, tab, diagnostics%wall_seconds
          end if
        end do
        cycle
      end if
      previous_norm = sqrt(dot_product(previous, matmul(trial_gram, previous)))
      best = -1._wp; f_root = 0
      do root = 1, size(mode_omega)
        if (real(mode_omega(root),wp) < lower .or. real(mode_omega(root),wp) >= upper) cycle
        root_norm = sqrt(dot_product(right(:,root), mass_action(:,root)))
        overlap = abs(dot_product(previous, mass_action(:,root)))/(previous_norm*root_norm)
        if (overlap > best) then
          best = overlap
          f_root = root
        end if
        write(*,'(A,2(A,ES25.16),A,I4,8(A,ES25.16))') 'DIRAC_SPECTRUM', tab, r_ratio, tab, Omega_e, tab, root, &
          tab, real(mode_omega(root),wp), tab, aimag(mode_omega(root)), &
          (tab, fractions(family,root), family=0,k_max), tab, diagnostics%radial_momentum(root), &
          tab, diagnostics%block_residual, tab, diagnostics%wall_seconds
      end do
      call assert_true('continued F found by kinetic Gram overlap', best >= 0.5_wp)
      if (f_root == 0) return
      previous = right(:,f_root)
      write(*,'(A,F8.4,I5,3ES25.16)') 'DIRAC_F ', r_ratio, f_root, real(mode_omega(f_root),wp), &
        diagnostics%radial_momentum(f_root), best
      if (step > 3) cycle
      spin(step) = Omega_e
      sigma2(step) = real(mode_omega(f_root),wp)**2
      residual(step) = diagnostics%radial_momentum(f_root)
    end do
    if (n_ladder < 3) return
    delta = 1._wp-axis_ladder(:3)
    call cheb_std_base(2, 3, delta, sigma2, delta(1), delta(3), coeff)
    gap = abs(cheb_get_val_point(2, coeff, delta(1), delta(3), 0._wp)/sigma0-1._wp)
    write(*,'(A,ES25.16)') 'DIRAC_CONTINUITY ', gap
    call assert_true('quadratic zero-spin intercept agrees', gap <= 1.e-6_wp)
    call assert_true('finite positive spin and momentum residual', all(spin > 0._wp) .and. all(residual > 0._wp))
    if (.not. all(spin > 0._wp) .or. .not. all(residual > 0._wp)) return
    spin = log(spin)
    call cheb_std_base(1, 3, spin, log(residual), spin(1), spin(3), coeff(:2))
    slope = cheb_get_deriv_point(1, coeff(:2), spin(1), spin(3), spin(1), 1)
    write(*,'(A,ES25.16)') 'DIRAC_MOMENTUM_SLOPE ', slope
    call assert_true('F radial momentum residual scales quadratically', slope >= 1.8_wp .and. slope <= 2.2_wp)
  end subroutine measure_dirac_spectrum

  subroutine assert_dirac_parity(trial_setup)
    type(displacement_qnm_setup), intent(in) :: trial_setup
    type(stationary_point) :: point
    complex(wp), parameter :: zero = (0._wp,0._wp), one = (1._wp,0._wp)
    complex(wp), parameter :: h0(4,4) = zero, dh0(4,4,4) = zero, ddh0(4,4,4,4) = zero
    complex(wp) :: jets(6,10), background(4,4), metric(4,4), stress(4,4), rows(5,-1:2), lambda, lapse_term
    real(wp) :: fields(5,6), xi(4), largest, row_scale(5), inverse_lapse, lapse_scale
    ! The trials of make_trial_functions on the setup's basis.
    real(wp) :: trial_columns(trial_setup%nt,trial_setup%nt)
    integer :: i, j, f, t, n
    integer, parameter :: even(3) = [1,3,5], odd(2) = [2,4]

    trial_columns = inverse_matrix(trial_setup%transform)
    i = minloc(abs(trial_setup%grid%r/trial_setup%grid%r_e-0.5_wp), dim=1)
    j = n_mu/2
    if (.not. trial_setup%fluid(i,j)) error stop 'test_dirac_qnm: parity point outside fluid'
    call displacement_grid_point(trial_setup, i, j, point)
    call linearized_ricci(point, h0, dh0, ddh0, background, background_only=.true.)
    inverse_lapse = sqrt(-point%gi(1,1))
    largest = 0._wp
    do f = 0, 5
      do t = 1, 6
        fields = 0._wp
        if (f > 0) fields(f,t) = 1._wp
        if (f == 0 .and. t > 1) cycle
        call dirac_metric_jets(point, trial_setup%grid%r(i), fields, jets)
        lapse_scale = 1._wp
        do n = -1, 2
          lambda = n*one
          if (f == 0) then
            xi = matmul(trial_setup%xi(:,i,j,:), trial_columns(:,2*(j_max+1)+1))
            call displacement_grid_stress(trial_setup, i, j, point, lambda, xi, stress, status)
          else
            metric = tensor_value(jets)
            metric(1,2:3) = lambda*metric(1,2:3)
            metric(2:3,1) = metric(1,2:3)
            xi = 0._wp
            call displacement_point(point, trial_setup%maps(i,j), lambda, xi, metric, status, stress)
          end if
          if (status /= NEUTRAL_OK) error stop 'test_dirac_qnm: parity stress refused'
          call project_dirac_rows(point, lambda, jets, stress, background, rows(:,n), status, .true.)
          if (status /= NEUTRAL_OK) error stop 'test_dirac_qnm: parity curvature refused'
          ! The lapse row subtracts the time-trace term. Scale by both operands before cancellation.
          lapse_term = lambda**2*rows(2,n)*inverse_lapse
          lapse_scale = max(lapse_scale, abs(lapse_term), abs(rows(3,n)+lapse_term))
          rows(2,n) = lambda*rows(2,n)
        end do
        row_scale = max(1._wp, maxval(abs(rows),dim=2))
        row_scale(3) = max(row_scale(3), lapse_scale)
        largest = max_or_nan([largest, abs(rows(odd,0))/row_scale(odd), &
          abs(rows(even,1)-rows(even,-1))/row_scale(even), &
          abs(rows(even,2)-rows(even,0))/row_scale(even), &
          abs(rows(odd,2)-2._wp*rows(odd,1))/row_scale(odd)])
        if (f == 2 .or. f == 4) largest = max_or_nan([largest, abs(rows(even,1))/row_scale(even)])
        if (f == 5) largest = max_or_nan([largest, abs(rows(odd,1))/row_scale(odd)])
      end do
    end do
    write(*,'(A,ES25.16)') 'DIRAC_PARITY ', largest
    call assert_true('frequency-independent Dirac blocks to rounding', largest <= 64._wp*epsilon(1._wp))
  end subroutine assert_dirac_parity

  subroutine make_background(energy, tolerance)
    real(wp), intent(in) :: energy, tolerance

    active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
    angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
    eos_file = equation_of_state; neutral_equilibrium_tol = tolerance
    call initialize_theory()
    timing = .false.
    shooting = SHOOT_2D; FIX2 = 'neutral'
    call loadEos
    call make_grid
    call GridTrig
    e_center = energy*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
    r_ratio = 1._wp
    call sphere
    equilibrium_iterations = n_of_relaxation_steps
    call rotation_solver
    equilibrium_iterations = n_of_relaxation_steps-equilibrium_iterations
    write(*,'(A,A,1X,A,2I5,2ES14.6)') 'DIRAC_BACKGROUND case eos SDIV MDIV e_c tolerance: ', trim(case_name), &
      trim(equation_of_state), SDIV, MDIV, energy, tolerance
  end subroutine make_background

  ! Lowest stable root with this node count on both rays, 0 if none.
  integer function stable_root(values, counts, mode) result(found)
    complex(wp), intent(in) :: values(:)
    integer, intent(in) :: counts(:,:), mode
    integer :: k

    found = 0
    do k = 1, size(values)
      if (aimag(values(k)) /= 0._wp .or. any(counts(:,k) /= mode)) cycle
      found = k
      return
    end do
  end function stable_root
end program test_dirac_qnm
