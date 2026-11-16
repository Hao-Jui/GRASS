program test_potential_qnm
  ! IL potential QNM solver on the nonrotating N=1 K=100 polytrope, m = 2, even sector, l = 2 f-mode
  ! (records/qnm/fullgr_qnm_lane3.md). Arguments: parameter file, mode (ci | root | mirror | variants | damping),
  ! then optional SDIV, n_mu, j_max and a seed omega (real, imaginary) for the ladder modes.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, THEORY_ST, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, G, KAPPA, KSCALE, n_PT, &
    neutral_equilibrium_tol, mass, r_circ, initialize_theory
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use neutral_result_mod, only: NEUTRAL_OK
  use potential_qnm_mod, only: potential_qnm_setup, potential_qnm_result, prepare_potential_qnm, &
    evaluate_potential_qnm, solve_potential_qnm
  use test_utils, only: assert_true, test_summary
  implicit none
  integer :: n_mu = 6, j_max = 8, k_max = 1, m_mode = 2, scan_points = 9, cowling_points = 31
  real(wp) :: background_energy = 2.0e15_wp, reference_mass = 0.06535976371508003512_wp
  real(wp) :: reference_radius = 0.3260337980537311950_wp, re_bar = 1.e-3_wp, im_bar = 0.1_wp
  real(wp) :: residual_bar = 1.e-8_wp, scan_low = 0.60_wp, scan_high = 1.00_wp
  complex(wp) :: reference_omega = (1.66144677455371066_wp, 8.1934163269157647e-4_wp)
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file, argument
  character(len=16) :: mode = 'ci'
  type(potential_qnm_setup) :: setup
  type(potential_qnm_result) :: result
  real(wp) :: model_mass, model_radius, kelvin, allowance, nan, t0, t1
  complex(wp) :: seed, omega_cowling
  integer :: unit, ios
  logical :: seeded
  namelist /potential_qnm/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, n_mu, &
    j_max, k_max, reference_omega, reference_mass, reference_radius, re_bar, im_bar, residual_bar, scan_low, &
    scan_high, scan_points, cowling_points

  nan = ieee_value(1._wp, ieee_quiet_nan)
  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_potential_qnm: missing parameter file'
  read(unit, nml=potential_qnm, iostat=ios); close(unit)
  if (ios /= 0) error stop 'test_potential_qnm: invalid parameters'
  if (command_argument_count() >= 2) call get_command_argument(2, mode)
  if (command_argument_count() >= 3) call integer_argument(3, SDIV)
  if (command_argument_count() >= 4) call integer_argument(4, n_mu)
  if (command_argument_count() >= 5) call integer_argument(5, j_max)
  seeded = command_argument_count() >= 7
  if (seeded) seed = cmplx(real_argument(6), real_argument(7), wp)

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
  write(*,'(A,A,3I5,2I4,A,A)') 'PQNM_INPUT eos SDIV MDIV n_mu j_max k_max: ', trim(equation_of_state), SDIV, MDIV, &
    n_mu, j_max, k_max, '  mode ', trim(mode)
  write(*,'(A,2ES20.12,A,ES12.4)') 'PQNM_BACKGROUND M, areal R (code): ', model_mass, model_radius, '  r_e ', r_e
  write(*,'(A,2ES12.4,A,ES12.4)') 'PQNM_BACKGROUND dM/M, dR/R vs reference: ', &
    (model_mass-reference_mass)/reference_mass, (model_radius-reference_radius)/reference_radius, &
    '  expected relative shift 1/2 dM/M - 3/2 dR/R: ', allowance

  select case (trim(mode))
  case ('ci', 'root')
    call cpu_time(t0)
    call prepare(m_mode, SDIV)
    if (.not. seeded) call start_from_kelvin()
    call root_at(seed, 1.e-10_wp, .false.)
    call cpu_time(t1)
    write(*,'(A,F9.1)') 'PQNM_COST cpu s (setup, start, root): ', t1-t0
    call assert_true('f-mode root converged', result%status == NEUTRAL_OK)
    call compare(result%omega)
    call assert_true('reduced-system residual', result%reduced_residual <= residual_bar)
    if (trim(mode) == 'root') call pole_proximity()
    if (trim(mode) == 'ci') call refusals()
  case ('mirror')
    call mirror()
  case ('variants')
    call variants()
  case ('damping')
    call damping()
  case ('surface')
    call surface_node()
  case default
    error stop 'test_potential_qnm: unknown mode'
  end select
  call test_summary('potential_qnm')

contains

  subroutine prepare(m, n_s)
    integer, intent(in) :: m, n_s
    call prepare_potential_qnm(m, n_s, n_mu, j_max, k_max, setup)
    call assert_true('setup accepted', setup%status == NEUTRAL_OK)
  end subroutine prepare

  ! Kelvin estimate -> Cowling root (first dip of |mu| on real omega in [0.5, 2] Kelvin, then Muller) -> scan of
  ! the full problem on real omega in [scan_low, scan_high] omega_C (extended once at an end) -> seed.
  subroutine start_from_kelvin()
    real(wp), allocatable :: grid_omega(:), modulus(:)
    complex(wp) :: value
    integer :: k, best, status, n
    allocate(grid_omega(cowling_points), modulus(cowling_points))
    do k = 1, cowling_points
      grid_omega(k) = kelvin*(0.5_wp+1.5_wp*real(k-1, wp)/real(cowling_points-1, wp))
      call evaluate_potential_qnm(setup, cmplx(grid_omega(k), 0._wp, wp), value, status, cowling=.true.)
      modulus(k) = merge(abs(value), huge(1._wp), status == NEUTRAL_OK)
    end do
    best = minloc(modulus, dim=1)
    do k = 2, cowling_points-1
      if (modulus(k) < modulus(k-1) .and. modulus(k) <= modulus(k+1)) then
        best = k
        exit
      end if
    end do
    call solve_potential_qnm(setup, grid_omega(best)*[1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp]*(1._wp, 0._wp), &
      result, cowling=.true.)
    omega_cowling = result%omega
    write(*,'(A,ES14.6,A,2ES20.12,A,I3)') 'PQNM_START Kelvin ', kelvin, '  Cowling root ', omega_cowling, &
      '  iterations ', result%iterations
    call assert_true('Cowling root converged', result%status == NEUTRAL_OK)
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

  subroutine scan(omegas, modulus)
    real(wp), intent(in) :: omegas(:)
    real(wp), intent(out) :: modulus(:)
    complex(wp) :: value
    integer :: k, status
    do k = 1, size(omegas)
      call evaluate_potential_qnm(setup, cmplx(omegas(k), 0._wp, wp), value, status)
      modulus(k) = merge(abs(value), huge(1._wp), status == NEUTRAL_OK)
      write(*,'(A,ES14.6,A,ES12.4,A,I2)') 'PQNM_SCAN omega ', omegas(k), '  |mu| ', modulus(k), '  status ', status
    end do
  end subroutine scan

  subroutine root_at(start, tolerance, stagnation, cowling, incoming)
    complex(wp), intent(in) :: start
    real(wp), intent(in) :: tolerance
    logical, intent(in) :: stagnation
    logical, intent(in), optional :: cowling, incoming
    call solve_potential_qnm(setup, start*[1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp], &
      result, tolerance, cowling, incoming, stagnation)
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

  subroutine compare(omega)
    complex(wp), intent(in) :: omega
    real(wp) :: gap_re, gap_im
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
    integer :: status
    type(potential_qnm_setup) :: refused
    call evaluate_potential_qnm(setup, (0._wp, 0._wp), value, status)
    call refusal('lambda = 0', status, value)
    call evaluate_potential_qnm(setup, cmplx(nan, 0._wp, wp), value, status)
    call refusal('non-finite omega', status, value)
    call solve_potential_qnm(setup, [cmplx(nan, 0._wp, wp), (1._wp, 0._wp), (1.1_wp, 0._wp)], result)
    call refusal('non-finite start', result%status, result%omega)
    setup%Omega = 0.3_wp
    call evaluate_potential_qnm(setup, (-0.59_wp, 0._wp), value, status)
    setup%Omega = 0._wp
    call refusal('admission (real s inside the inertial window)', status, value)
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
      gap <= 3._wp*max(spread_plus, result%spread))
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
