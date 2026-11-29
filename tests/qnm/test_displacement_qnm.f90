program test_displacement_qnm
  ! m = 0 displacement closure on the shared QNM bodies (records/qnm/m0_displacement_qnm.md), nonrotating N=1 K=100
  ! polytrope at e_c = 2.0e15, CI grid: l = 2 f-mode against the 1-D reference (m-degenerate), radial F mode against
  ! the Chandrasekhar reference, wrong variants (matter off, incoming phase, Gamma1 = 5/3) and refusals. The
  ! reference-free start (Kelvin -> Cowling -> real scan -> Muller) is the harness of test_potential_qnm.f90:108-162.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, THEORY_ST, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, G, KAPPA, KSCALE, n_PT, Omega_e, &
    neutral_equilibrium_tol, mass, r_circ, initialize_theory
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use neutral_result_mod, only: NEUTRAL_OK
  use f_mode_continuation_mod, only: real_generalized_eigenpairs
  use displacement_qnm_mod, only: displacement_qnm_setup, displacement_qnm_result, prepare_displacement_qnm, &
    evaluate_displacement_qnm, solve_displacement_qnm
  use perturbation_grid_mod, only: block_row
  use qnm_tensor_grid_mod, only: qnm_radial_blocks, assemble_qnm_field_band, quadratic_block_terms, &
    quadratic_block_value, helicity_field_jets, subtract_metric_derivative, outgoing_phase, qnm_unknown_index
  use test_utils, only: assert_true, test_summary
  implicit none
  integer :: n_mu = 6, j_max = 8, scan_points = 9, cowling_points = 31, radial_points = 12
  real(wp) :: background_energy = 2.0e15_wp, reference_mass = 0.06535976371508003512_wp
  real(wp) :: reference_radius = 0.3260337980537311950_wp, re_bar = 1.e-3_wp, im_bar = 0.1_wp
  real(wp) :: residual_bar = 1.e-8_wp, scan_low = 0.60_wp, scan_high = 1.00_wp
  real(wp) :: reference_sigma2 = 0.52590521661010_wp, sigma_bar = 1.e-3_wp, sigma_ci_bar = 2.3e-3_wp
  real(wp) :: radial_im_bar = 5.e-4_wp
  real(wp) :: radial_low = 0.2_wp, radial_high = 2.0_wp
  ! Metric operator held as A0 + lambda A1 + lambda^2 A2 (prepare_displacement_qnm coefficient_form).
  logical :: coefficient_form = .false.
  complex(wp) :: reference_omega = (1.66144677455371066_wp, 8.1934163269157647e-4_wp)
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  type(displacement_qnm_setup) :: setup
  type(displacement_qnm_result) :: result
  complex(wp), allocatable :: dense_matter(:,:,:,:,:)
  integer, allocatable :: dense_first(:)
  real(wp) :: model_mass, model_radius, kelvin, allowance, nan, t0, t1, gap_re, gap_im, sigma2_f
  complex(wp) :: seed, omega_cowling, omega_f, omega_radial
  integer :: unit, ios
  namelist /displacement_qnm/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, n_mu, &
    j_max, reference_omega, reference_mass, reference_radius, re_bar, im_bar, residual_bar, scan_low, scan_high, &
    scan_points, cowling_points, reference_sigma2, sigma_bar, sigma_ci_bar, radial_im_bar, radial_low, radial_high, &
    radial_points, coefficient_form

  nan = ieee_value(1._wp, ieee_quiet_nan)
  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_displacement_qnm: missing parameter file'
  read(unit, nml=displacement_qnm, iostat=ios); close(unit)
  if (ios /= 0) error stop 'test_displacement_qnm: invalid parameters'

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
  model_mass = mass*G/(C*C*sqrt(KAPPA)); model_radius = r_circ/sqrt(KAPPA)
  allowance = 0.5_wp*(model_mass-reference_mass)/reference_mass-1.5_wp*(model_radius-reference_radius)/reference_radius
  kelvin = sqrt(0.8_wp*model_mass/model_radius**3)
  write(*,'(A,A,3I5,I4)') 'DQNM_INPUT eos SDIV MDIV n_mu j_max: ', trim(equation_of_state), SDIV, MDIV, n_mu, j_max
  write(*,'(A,2ES20.12,A,ES12.4)') 'DQNM_BACKGROUND M, areal R (code): ', model_mass, model_radius, '  r_e ', r_e
  write(*,'(A,2ES12.4,A,ES12.4)') 'DQNM_BACKGROUND dM/M, dR/R vs reference: ', &
    (model_mass-reference_mass)/reference_mass, (model_radius-reference_radius)/reference_radius, &
    '  expected relative shift 1/2 dM/M - 3/2 dR/R: ', allowance

  ! Check 1: l = 2 content (trials (j_max, 1) without the l = 0 family), reference-free start.
  call cpu_time(t0)
  call prepare(1, .true.)
  call start_from_kelvin()
  call root_at(seed)
  call cpu_time(t1)
  write(*,'(A,F9.1)') 'DQNM_COST cpu s (l = 2 setup, start, root): ', t1-t0
  call assert_true('l = 2 f-mode root converged', result%status == NEUTRAL_OK)
  omega_f = result%omega
  call gaps(omega_f)
  write(*,'(A,2ES12.4,A,2ES12.4)') 'DQNM_CHECK1 |Re d omega|/|omega|, |Im d omega|/|Im omega|: ', gap_re, gap_im, &
    '  bars (Re incl. allowance, Im): ', re_bar+abs(allowance), im_bar
  call assert_true('l = 2: Re omega against the reference', gap_re <= re_bar+abs(allowance))
  call assert_true('l = 2: Im omega against the reference', gap_im <= im_bar)
  call assert_true('l = 2: reduced-system residual', result%reduced_residual <= residual_bar)

  ! Check 5: matter off (the Cowling root of the start) and incoming phase must miss check 1 by 10x its bar.
  call gaps(omega_cowling)
  write(*,'(A,2ES12.4)') 'DQNM_CHECK5 matter off: Re, Im gaps ', gap_re, gap_im
  call assert_true('matter off misses check 1 by 10x', gap_re > 10._wp*(re_bar+abs(allowance)) .or. &
    gap_im > 10._wp*im_bar)
  call root_at(omega_f, incoming=.true.)
  call gaps(result%omega)
  write(*,'(A,2ES12.4,A,I2)') 'DQNM_CHECK5 incoming phase: Re, Im gaps ', gap_re, gap_im, '  status ', result%status
  call assert_true('incoming phase misses check 1 by 10x', result%status /= NEUTRAL_OK .or. &
    gap_re > 10._wp*(re_bar+abs(allowance)) .or. gap_im > 10._wp*im_bar)
  call cowling_self_check()

  ! Check 3: l = 0 content (trials (j_max, 0)), real-frequency scan, F = no sign change of xi^r.
  call cpu_time(t0)
  call prepare(0, .false.)
  call start_radial()
  call root_at(seed)
  call cpu_time(t1)
  write(*,'(A,F9.1)') 'DQNM_COST cpu s (l = 0 setup, scan, root): ', t1-t0
  call assert_true('radial F root converged', result%status == NEUTRAL_OK)
  omega_radial = result%omega
  sigma2_f = real(omega_radial**2, wp)
  write(*,'(A,ES22.13,A,ES12.4,A,ES12.4,A,I3)') 'DQNM_CHECK3 sigma_F^2 ', sigma2_f, '  relative gap ', &
    abs(sigma2_f-reference_sigma2)/reference_sigma2, '  |Im omega|/Re omega ', &
    abs(aimag(omega_radial))/real(omega_radial, wp), '  xi^r sign changes ', result%radial_nodes
  ! The check-3 bar (sigma_bar) holds at 401; at the CI grid twice the measured 201 x 6 gap (lane-3 rule).
  call assert_true('radial F: sigma^2 against the reference', abs(sigma2_f-reference_sigma2) <= &
    sigma_ci_bar*reference_sigma2)
  call assert_true('radial F: Im omega', abs(aimag(omega_radial)) <= radial_im_bar*real(omega_radial, wp))
  call assert_true('radial F: no sign change of xi^r', result%radial_nodes == 0)
  call coefficient_self_check()

  ! Check 5: Gamma1 = 5/3 in row 7 (no entropy force) must move sigma_F^2 by 10x the check-3 bar.
  call adiabatic_variant()
  ! Check 6: refusals.
  call refusals()
  call test_summary('displacement_qnm')

contains

  subroutine prepare(k_max, exclude, adiabatic_index)
    integer, intent(in) :: k_max
    logical, intent(in) :: exclude
    real(wp), intent(in), optional :: adiabatic_index
    call prepare_displacement_qnm(SDIV, n_mu, j_max, k_max, setup, exclude_monopole=exclude, &
      adiabatic_index=adiabatic_index, coefficient_form=coefficient_form)
    if (coefficient_form) write(*,'(A,ES11.3,A,L2)') 'DQNM_SETUP coefficient form degree guard gap ', &
      setup%coefficient_gap, '  held ', setup%coefficient_form
    write(*,'(A,2I4,L2,A,I3,A,ES11.3)') 'DQNM_SETUP j_max k_max exclude l=0: ', j_max, k_max, exclude, &
      '  trials ', setup%nt, '  Gram condition ', setup%gram_condition
    call assert_true('setup accepted', setup%status == NEUTRAL_OK)
  end subroutine prepare

  ! Kelvin estimate -> Cowling root (first dip of |mu| on real omega in [0.5, 2] Kelvin, then real QZ) -> scan of
  ! the full problem on real omega in [scan_low, scan_high] omega_C (extended once at an end) -> seed.
  ! Second copy of the harness of test_potential_qnm.f90:108-162 (owner ruling 2026-11-16; hosting proposed).
  subroutine start_from_kelvin()
    real(wp), allocatable :: grid_omega(:), modulus(:), stiffness(:,:), kinetic(:,:), values(:), vectors(:,:)
    complex(wp), allocatable :: pencil(:,:)
    complex(wp) :: value
    real(wp) :: squared_frequency
    integer :: k, best, status, n, info
    allocate(grid_omega(cowling_points), modulus(cowling_points))
    do k = 1, cowling_points
      grid_omega(k) = kelvin*(0.5_wp+1.5_wp*real(k-1, wp)/real(cowling_points-1, wp))
      call evaluate_displacement_qnm(setup, cmplx(grid_omega(k), 0._wp, wp), value, status, cowling=.true.)
      modulus(k) = merge(abs(value), huge(1._wp), status == NEUTRAL_OK)
    end do
    best = first_dip(modulus)
    ! S(omega) = K - omega**2 G. Shift the real pencil at the first dip to its nearest eigenfrequency.
    call evaluate_displacement_qnm(setup, cmplx(grid_omega(best), 0._wp, wp), value, status, &
      cowling=.true., pencil=pencil, pencil_only=.true.)
    if (status /= NEUTRAL_OK) error stop 'test_displacement_qnm: Cowling pencil failed'
    if (any(aimag(pencil) /= 0._wp)) error stop 'test_displacement_qnm: Cowling pencil must be real'
    n = size(pencil, 1)
    allocate(values(n), vectors(n,n))
    stiffness = real(pencil, wp); kinetic = setup%gram
    call real_generalized_eigenpairs(stiffness, kinetic, values, vectors, info)
    if (info /= 0) error stop 'test_displacement_qnm: Cowling eigensolve failed'
    k = minloc(abs(values), dim=1)
    if (.not. ieee_is_finite(values(k)) .or. abs(values(k)) == huge(1._wp)) &
      error stop 'test_displacement_qnm: no finite real Cowling eigenvalue'
    squared_frequency = grid_omega(best)**2 + values(k)
    if (squared_frequency <= 0._wp) error stop 'test_displacement_qnm: nonpositive Cowling frequency squared'
    omega_cowling = cmplx(sqrt(squared_frequency), 0._wp, wp)
    call evaluate_displacement_qnm(setup, omega_cowling, value, status, cowling=.true.)
    write(*,'(A,ES14.6,A,2ES20.12,A,ES12.4)') 'DQNM_START Kelvin ', kelvin, '  Cowling root ', omega_cowling, &
      '  |mu| ', abs(value)
    call assert_true('Cowling root converged', status == NEUTRAL_OK .and. abs(value) <= 1.e-10_wp*squared_frequency)
    n = scan_points
    deallocate(grid_omega, modulus)
    allocate(grid_omega(n+4), modulus(n+4))
    do k = 1, n
      grid_omega(k) = real(omega_cowling, wp)*(scan_low+(scan_high-scan_low)*real(k-1, wp)/real(n-1, wp))
    end do
    call scan(grid_omega(1:n), modulus(1:n))
    best = minloc(modulus(1:n), dim=1)
    if (best == 1 .or. best == n) then
      do k = 1, 4
        grid_omega(n+k) = grid_omega(best)+real(merge(-k, k, best == 1), wp)*(grid_omega(2)-grid_omega(1))
      end do
      call scan(grid_omega(n+1:n+4), modulus(n+1:n+4))
      n = n+4
      best = minloc(modulus(1:n), dim=1)
    end if
    seed = cmplx(grid_omega(best), 0._wp, wp)
  end subroutine start_from_kelvin

  ! Radial start: scan of |mu| on real omega in [radial_low, radial_high] Kelvin, first dip (extended once by
  ! four points below the window if the first point is the minimum).
  subroutine start_radial()
    real(wp), allocatable :: grid_omega(:), modulus(:)
    integer :: k, best, n
    n = radial_points
    allocate(grid_omega(n+4), modulus(n+4))
    do k = 1, n
      grid_omega(k) = kelvin*(radial_low+(radial_high-radial_low)*real(k-1, wp)/real(n-1, wp))
    end do
    call scan(grid_omega(1:n), modulus(1:n))
    best = first_dip(modulus(1:n))
    if (best == 1) then
      do k = 1, 4
        grid_omega(n+k) = grid_omega(1)*real(5-k, wp)/5._wp
      end do
      call scan(grid_omega(n+1:n+4), modulus(n+1:n+4))
      best = minloc(modulus(1:n+4), dim=1)
    end if
    seed = cmplx(grid_omega(best), 0._wp, wp)
  end subroutine start_radial

  integer function first_dip(modulus)
    real(wp), intent(in) :: modulus(:)
    integer :: k
    first_dip = minloc(modulus, dim=1)
    do k = 2, size(modulus)-1
      if (modulus(k) < modulus(k-1) .and. modulus(k) <= modulus(k+1)) then
        first_dip = k
        return
      end if
    end do
  end function first_dip

  subroutine scan(omegas, modulus)
    real(wp), intent(in) :: omegas(:)
    real(wp), intent(out) :: modulus(:)
    complex(wp) :: value
    integer :: k, status
    do k = 1, size(omegas)
      call evaluate_displacement_qnm(setup, cmplx(omegas(k), 0._wp, wp), value, status)
      modulus(k) = merge(abs(value), huge(1._wp), status == NEUTRAL_OK)
      write(*,'(A,ES14.6,A,ES12.4,A,I2)') 'DQNM_SCAN omega ', omegas(k), '  |mu| ', modulus(k), '  status ', status
    end do
  end subroutine scan

  subroutine root_at(start, incoming)
    complex(wp), intent(in) :: start
    logical, intent(in), optional :: incoming
    call solve_displacement_qnm(setup, start*[1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp], result, &
      incoming_phase=incoming)
    write(*,'(A,2ES22.13,A,I3,A,I2)') 'DQNM_ROOT omega ', result%omega, '  iterations ', result%iterations, &
      '  status ', result%status
    write(*,'(A,2ES11.3,A,ES11.3,A,ES11.3)') 'DQNM_ROOT last step, spread ', result%last_step, result%spread, &
      '  |mu| ', abs(result%value), '  isolation |mu2/mu1| ', result%isolation
    write(*,'(A,ES11.3,A,ES11.3,A,ES11.3,A,ES11.3)') 'DQNM_RESIDUAL reduced ', result%reduced_residual, '  band ', &
      result%band_residual, '  rcond ', result%rcond, '  baryon number ratio ', result%baryon_ratio
    write(*,'(A,2ES11.3,A,ES11.3,A,ES11.3,A,I3)') 'DQNM_DEFECTS Euler rows 5:6 interior, band ', &
      result%euler_interior, result%euler_band, '  Lorenz ratio ', result%lorenz_ratio, '  TT ratio ', &
      result%tt_ratio, '  xi^r sign changes ', result%radial_nodes
    if (allocated(result%coefficients)) write(*,'(A,99ES10.2)') 'DQNM_COEFFICIENTS |c| ', abs(result%coefficients)
  end subroutine root_at

  subroutine gaps(omega)
    complex(wp), intent(in) :: omega
    gap_re = abs(real(omega-reference_omega, wp))/abs(reference_omega)
    gap_im = abs(aimag(omega-reference_omega))/abs(aimag(reference_omega))
  end subroutine gaps

  ! With G = T, the Cowling pencil is lambda^2 T + K with K independent of lambda, so mu + omega^2 does not
  ! depend on omega while the same eigenvalue is selected (a check of T and of the s-sampled delta q).
  subroutine cowling_self_check()
    complex(wp) :: value(2), omegas(2)
    integer :: status(2), k
    omegas = omega_cowling*[1._wp, 1._wp+1.e-3_wp]
    do k = 1, 2
      call evaluate_displacement_qnm(setup, omegas(k), value(k), status(k), cowling=.true.)
    end do
    write(*,'(A,ES11.3)') 'DQNM_SELF Cowling |(mu + omega^2) change| / omega^2: ', &
      abs(value(2)+omegas(2)**2-value(1)-omegas(1)**2)/abs(omegas(1)**2)
    call assert_true('Cowling pencil is lambda^2 T + constant', all(status == NEUTRAL_OK) .and. &
      abs(value(2)+omegas(2)**2-value(1)-omegas(1)**2) <= 1.e-9_wp*abs(omegas(1)**2))
  end subroutine cowling_self_check

  subroutine coefficient_self_check()
    type(displacement_qnm_setup) :: polynomial, pointwise
    complex(wp), allocatable :: a(:,:), b(:,:)
    complex(wp), parameter :: omega = (3.6456_wp, 1.e-4_wp)
    complex(wp) :: value
    integer :: status(2)
    real(wp) :: gap

    call prepare_displacement_qnm(SDIV, n_mu, j_max, 0, polynomial, coefficient_form=.true.)
    call prepare_displacement_qnm(SDIV, n_mu, j_max, 0, pointwise)
    call evaluate_displacement_qnm(polynomial, omega, value, status(1), pencil=a)
    call evaluate_displacement_qnm(pointwise, omega, value, status(2), pencil=b)
    gap = huge(1._wp)
    if (all(status == NEUTRAL_OK)) gap = sqrt(sum(abs(a-b)**2)/sum(abs(b)**2))
    call assert_true('coefficient and pointwise matter pencils agree', gap <= 1.e-12_wp)
    call derivative_product_check((0._wp, 1._wp)*omega)
  end subroutine coefficient_self_check

  ! Frequency-derivative products A'X1, 2 A'X2 and A''X1 of the node form (subtract_metric_derivative on the jets of
  ! two synthetic solution sets) against dense products of the same derivative node blocks: interior rows assembled by
  ! assemble_qnm_field_band, centre rows from the phase slope. Printed only: the gap of the dense operator held as
  ! A0 + lambda A1 + lambda^2 A2 (quadratic_block_terms over the assembly), which carries the error of that fit in row
  ! space. The surface rows enter through the same node blocks and are left out. Wrong variant: A''X1 against A'X1.
  subroutine derivative_product_check(lambda)
    complex(wp), intent(in) :: lambda
    complex(wp), parameter :: one = (1._wp, 0._wp), two = (2._wp, 0._wp)
    integer, parameter :: columns = 3
    type(block_row), allocatable :: terms(:,:), slope(:), vacuum(:), rows(:)
    complex(wp), allocatable :: x(:,:,:), jets(:,:,:,:,:,:), field(:,:,:,:), dense(:,:,:), node(:,:,:), exact(:,:,:)
    complex(wp), allocatable :: dnodes(:,:,:,:,:)
    real(wp), allocatable :: unused(:,:), scale(:)
    complex(wp) :: transform(6,6)
    real(wp) :: fit_gap, gap(3), fit(3), wrong_gap, centre_slope, multiplier
    logical, allocatable :: interior(:,:), mixed_nodes(:,:)
    integer :: n, n_s, i, c, p, k, row, status, band, set

    call prepare_displacement_qnm(SDIV, n_mu, j_max, 0, setup, coefficient_form=.true.)
    n_s = setup%grid%n_s
    allocate(dense_matter(10,10,6,n_s,n_mu), interior(n_s,n_mu), mixed_nodes(n_s,n_mu))
    dense_matter = 0._wp
    dense_matter(:,:,1,:,:) = setup%kernel_matter
    call qnm_radial_blocks(n_s, n_mu, setup%powers, dense_first)
    call quadratic_block_terms(dense_operator, terms, fit_gap, status)
    call assert_true('dense operator held as A0 + lambda A1 + lambda^2 A2', status == NEUTRAL_OK)
    if (status /= NEUTRAL_OK) return
    call quadratic_block_value(terms, lambda, slope, derivative=.true.)
    n = dense_first(size(dense_first))-1
    allocate(x(n,columns,2), jets(6,n_s,n_mu,10,columns,2), dense(n,columns,3), node(n,columns,3), exact(n,columns,3))
    do p = 1, 2
      do c = 1, columns
        do i = 1, n
          x(i,c,p) = cmplx(sin(0.37_wp*real(i*c, wp)+real(p, wp)), cos(0.011_wp*real(i, wp)+real(c*p, wp)), wp)
        end do
        call helicity_field_jets(setup%grid, setup%powers, x(:,c,p), field, radial_reach=setup%grid%radial_reach)
        jets(:,:,:,:,c,p) = field
      end do
    end do
    dense = 0._wp; node = 0._wp; exact = 0._wp
    call subtract_block_product(slope, dense_first, x(:,:,1), dense(:,:,1), one)
    call subtract_block_product(slope, dense_first, x(:,:,2), dense(:,:,2), two)
    call subtract_block_product(terms(:,2), dense_first, x(:,:,1), dense(:,:,3), two)
    interior = .false.; interior(2:n_s-1,:) = .true.; mixed_nodes = .false.
    call outgoing_phase(0._wp, setup%grid%r_e, setup%mass, lambda, transform, log_slope_dlambda=centre_slope)
    do p = 1, 3
      set = merge(2, 1, p == 2); multiplier = merge(2._wp, 1._wp, p == 2)
      if (p < 3) then
        call quadratic_block_value(setup%vacuum_terms, lambda, vacuum, derivative=.true.)
        dnodes = reshape(vacuum(1)%diagonal, [10, 10, 6, n_s, n_mu])
      else
        dnodes = reshape(2._wp*setup%vacuum_terms(1,2)%diagonal, [10, 10, 6, n_s, n_mu])
      end if
      call assemble_qnm_field_band(setup%grid, lambda, 0, setup%mass, setup%powers, unused, scale, band, status, &
        matter_block=dnodes, block_first=dense_first, blocks=rows, node_blocks_given=.true., mixed_nodes=mixed_nodes, &
        row_nodes=interior)
      call subtract_block_product(rows, dense_first, x(:,:,set), exact(:,:,p), cmplx(multiplier, 0._wp, wp))
      do k = 1, 10
        row = qnm_unknown_index(n_mu, setup%powers, k, 1, 1)
        if (row > 0 .and. p < 3) exact(row,:,p) = exact(row,:,p)-multiplier*centre_slope*x(row,:,set)
      end do
      call subtract_metric_derivative(setup%grid, setup%powers, setup%vacuum_terms, setup%mass, lambda, &
        jets(:,:,:,:,:,set), merge(2, 1, p == 3), multiplier, node(:,:,p), no_terms)
      gap(p) = sqrt(sum(abs(node(:,:,p)-exact(:,:,p))**2)/sum(abs(exact(:,:,p))**2))
      fit(p) = sqrt(sum(abs(dense(:,:,p)-exact(:,:,p))**2)/sum(abs(exact(:,:,p))**2))
    end do
    wrong_gap = sqrt(sum(abs(node(:,:,3)-exact(:,:,1))**2)/sum(abs(exact(:,:,1))**2))
    write(*,'(A,3ES12.4,A,ES12.4)') 'DQNM_G2 node vs assembled A''X1, 2A''X2, A''''X1 ', gap, '  wrong variant ', wrong_gap
    write(*,'(A,3ES12.4)') 'DQNM_G2 fitted dense operator vs assembled ', fit
    call assert_true('node derivative products equal the assembled products', all(gap <= 1.e-12_wp))
    call assert_true('node A'''' product misses the assembled A'' product', wrong_gap > 1.e-6_wp)
    deallocate(dense_matter, dense_first)
  end subroutine derivative_product_check

  ! rhs <- rhs - multiplier*A*x for the block rows of an unfactored operator.
  subroutine subtract_block_product(rows, block_first, x, rhs, multiplier)
    type(block_row), intent(in) :: rows(:)
    integer, intent(in) :: block_first(:)
    complex(wp), intent(in) :: x(:,:), multiplier
    complex(wp), intent(inout) :: rhs(:,:)
    integer :: b

    do b = 1, size(rows)
      if (.not. allocated(rows(b)%diagonal)) cycle
      rhs(block_first(b):block_first(b+1)-1,:) = rhs(block_first(b):block_first(b+1)-1,:)-multiplier* &
        matmul(rows(b)%diagonal, x(block_first(rows(b)%low):block_first(rows(b)%high+1)-1,:))
    end do
  end subroutine subtract_block_product

  ! The displacement operator in block storage (vacuum rows and the matter block, outgoing phase).
  subroutine dense_operator(lambda, blocks, status)
    complex(wp), intent(in) :: lambda
    type(block_row), allocatable, intent(out) :: blocks(:)
    integer, intent(out) :: status
    real(wp), allocatable :: unused(:,:), scale(:)
    integer :: band
    logical :: mixed_nodes(setup%grid%n_s,setup%grid%n_mu)

    mixed_nodes = .false.
    call assemble_qnm_field_band(setup%grid, lambda, 0, setup%mass, setup%powers, unused, scale, band, status, &
      matter_block=dense_matter, block_first=dense_first, blocks=blocks, mixed_nodes=mixed_nodes)
  end subroutine dense_operator

  subroutine no_terms(i, j, order, dnode)
    integer, intent(in) :: i, j, order
    complex(wp), intent(inout) :: dnode(600)
  end subroutine no_terms

  ! Gamma1 = 5/3 in row 7: Muller from the F root; the root may lie on the imaginary axis (sigma^2 < 0). If Muller
  ! fails, one evaluation at the F root: |mu|/omega_F^2 (= the sigma^2 shift with G = T) must exceed 10x the bar.
  subroutine adiabatic_variant()
    real(wp) :: shift
    complex(wp) :: value
    integer :: status
    call prepare(0, .false., 5._wp/3._wp)
    call root_at(omega_radial)
    if (result%status == NEUTRAL_OK) then
      shift = abs(real(result%omega**2, wp)-sigma2_f)/sigma2_f
      write(*,'(A,ES22.13,A,ES12.4)') 'DQNM_CHECK5 Gamma1 = 5/3 sigma_F^2 ', real(result%omega**2, wp), &
        '  relative shift ', shift
    else
      call evaluate_displacement_qnm(setup, omega_radial, value, status)
      shift = merge(abs(value)/abs(omega_radial**2), 0._wp, status == NEUTRAL_OK)
      write(*,'(A,ES12.4)') 'DQNM_CHECK5 Gamma1 = 5/3 Muller failed; |mu(omega_F)|/omega_F^2 ', shift
    end if
    call assert_true('Gamma1 = 5/3 moves sigma_F^2 by 10x the bar', shift > 10._wp*sigma_bar)
  end subroutine adiabatic_variant

  ! lambda = 0, non-finite omega and start, no finite output (omega^2 overflows), rotating background, scalar-tensor
  ! theory, phase transition, trial size beyond the shared limit.
  subroutine refusals()
    complex(wp) :: value
    integer :: status
    type(displacement_qnm_setup) :: refused
    call prepare(0, .false.)
    call evaluate_displacement_qnm(setup, (0._wp, 0._wp), value, status)
    call refusal('lambda = 0', status, value)
    call evaluate_displacement_qnm(setup, cmplx(nan, 0._wp, wp), value, status)
    call refusal('non-finite omega', status, value)
    call solve_displacement_qnm(setup, [cmplx(nan, 0._wp, wp), (1._wp, 0._wp), (1.1_wp, 0._wp)], result)
    call refusal('non-finite start', result%status, result%omega)
    call evaluate_displacement_qnm(setup, (1.e160_wp, 0._wp), value, status)
    call refusal('no finite output', status, value)
    Omega_e = 0.1_wp
    call prepare_displacement_qnm(SDIV, n_mu, j_max, 0, refused)
    Omega_e = 0._wp
    call evaluate_displacement_qnm(refused, omega_radial, value, status)
    call refusal('rotating background', status, value)
    active_theory = THEORY_ST
    call prepare_displacement_qnm(SDIV, n_mu, j_max, 0, refused)
    active_theory = THEORY_GR
    call evaluate_displacement_qnm(refused, omega_radial, value, status)
    call refusal('scalar-tensor theory', status, value)
    n_PT = 1
    call prepare_displacement_qnm(SDIV, n_mu, j_max, 0, refused)
    n_PT = 0
    call evaluate_displacement_qnm(refused, omega_radial, value, status)
    call refusal('phase transition', status, value)
    call prepare_displacement_qnm(SDIV, n_mu, 17, 0, refused)
    call evaluate_displacement_qnm(refused, omega_radial, value, status)
    call refusal('trial size beyond the shared limit', status, value)
  end subroutine refusals

  subroutine refusal(label, status, value)
    character(len=*), intent(in) :: label
    integer, intent(in) :: status
    complex(wp), intent(in) :: value
    write(*,'(A,A,A,I0)') 'DQNM_REFUSAL ', label, ' status: ', status
    call assert_true('refused without a finite result: '//label, status /= NEUTRAL_OK .and. &
      .not. (ieee_is_finite(real(value, wp)) .and. ieee_is_finite(aimag(value))))
  end subroutine refusal
end program test_displacement_qnm
