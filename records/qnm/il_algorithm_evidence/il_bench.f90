program il_bench
  ! DISPOSABLE research driver (IL QNM algorithm study, 2026-11-21). Not production, not a test.
  ! Arguments: nml mode SDIV n_mu j_max k_max Re_omega Im_omega axis m nrep
  ! mode profile: production evaluate_potential_qnm nrep times (wall each) and one timed replica.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use, intrinsic :: iso_fortran_env, only: output_unit, int64
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, G, KAPPA, KSCALE, &
    neutral_equilibrium_tol, mass, r_circ, initialize_theory, Omega_e, Omega_K
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use neutral_result_mod, only: NEUTRAL_OK
  use potential_qnm_mod, only: potential_qnm_setup, prepare_potential_qnm, evaluate_potential_qnm
  use il_bench_mod
  implicit none
  integer :: n_mu = 6, j_max = 8, k_max = 1, scan_points = 9, cowling_points = 31
  real(wp) :: background_energy = 2.0e15_wp, reference_mass = 0._wp, reference_radius = 0._wp
  real(wp) :: re_bar = 1.e-3_wp, im_bar = 0.1_wp, residual_bar = 1.e-8_wp, scan_low = 0.6_wp, scan_high = 1._wp
  real(wp) :: baryon_mass_goal = 0._wp
  complex(wp) :: reference_omega = (0._wp, 0._wp)
  real(wp) :: axis_ratios(8) = 0._wp, ci_axis_ratio = 0._wp, cut_bar = 0._wp, naive_miss = 0._wp, r3_bar = 0._wp
  real(wp) :: ci_re_bar = 0._wp, ci_im_bar = 0._wp, predictor_spins(3) = 0._wp
  complex(wp) :: predictor_roots(3) = (0._wp, 0._wp)
  complex(wp) :: nonrotating_root = (0._wp, 0._wp), start_omega = (0._wp, 0._wp), rotating_reference = (0._wp, 0._wp)
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file, argument
  character(len=16) :: mode = 'profile'
  type(potential_qnm_setup) :: setup
  complex(wp) :: omega, value, value2
  complex(wp), allocatable :: pencil(:,:)
  real(wp) :: axis, t_prepare, times(16), spread
  integer :: unit, ios, m_mode, nrep, k, status
  integer(int64) :: c0, c1, rate
  namelist /potential_qnm/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, n_mu, &
    j_max, k_max, reference_omega, reference_mass, reference_radius, re_bar, im_bar, residual_bar, scan_low, &
    scan_high, scan_points, cowling_points, axis_ratios, ci_axis_ratio, cut_bar, naive_miss, r3_bar, ci_re_bar, &
    ci_im_bar, nonrotating_root, start_omega, rotating_reference, predictor_spins, predictor_roots, baryon_mass_goal

  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'il_bench: missing parameter file'
  read(unit, nml=potential_qnm, iostat=ios); close(unit)
  if (ios /= 0) error stop 'il_bench: invalid parameters'
  call get_command_argument(2, mode)
  call integer_argument(3, SDIV)
  call integer_argument(4, n_mu)
  call integer_argument(5, j_max)
  call integer_argument(6, k_max)
  omega = cmplx(real_argument(7), real_argument(8), wp)
  axis = real_argument(9)
  m_mode = 2
  call integer_argument(10, m_mode)
  nrep = 1
  if (command_argument_count() >= 11) call integer_argument(11, nrep)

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
  if (axis < 1._wp) then
    r_ratio = axis
    call rotation_solver
  end if
  write(*,'(A,A,4I5,A,F8.4,A,I3,A,ES16.8,A,ES12.4)') 'ILB_INPUT ', trim(equation_of_state), SDIV, MDIV, n_mu, j_max, &
    '  axis ', axis, '  m ', m_mode, '  Omega_e ', Omega_e, '  Omega_e/Omega_K ', Omega_e*C/sqrt(KAPPA)/Omega_K
  flush(output_unit)
  call system_clock(c0, rate)
  call prepare_potential_qnm(m_mode, SDIV, n_mu, j_max, k_max, setup)
  call system_clock(c1)
  t_prepare = real(c1-c0, wp)/real(rate, wp)
  write(*,'(A,I3,A,F9.3,A,I8)') 'ILB_PREPARE status ', setup%status, '  wall s ', t_prepare, '  nt ', setup%nt
  flush(output_unit)
  if (setup%status /= NEUTRAL_OK) error stop 'il_bench: setup refused'

  select case (trim(mode))
  case ('profile')
    do k = 1, nrep
      call system_clock(c0)
      call evaluate_potential_qnm(setup, omega, value, status, pencil=pencil)
      call system_clock(c1)
      write(*,'(A,I3,A,I3,A,2ES24.15,A,F9.3)') 'ILB_PROD rep ', k, '  status ', status, '  mu ', value, &
        '  wall s ', real(c1-c0, wp)/real(rate, wp)
      flush(output_unit)
    end do
    call timed_replica(setup, omega, value2, status, times)
    write(*,'(A,I3,A,2ES24.15,A,ES10.2)') 'ILB_REPLICA status ', status, '  mu ', value2, '  |diff| ', abs(value2-value)
    call report_times(times)
  case ('structure')
    call structure_check(setup, omega*[(1._wp,0._wp), (1.3_wp,0.2_wp), (0.8_wp,-0.15_wp), (1.15_wp,-0.3_wp), &
      (0.9_wp,0.25_wp), (1.4_wp,-0.1_wp), (1.05_wp,0.05_wp), (0.7_wp,0.1_wp)])
  case ('fast')
    spread = 1._wp
    if (command_argument_count() >= 12) spread = real_argument(12)
    call fast_check(setup, omega, [(1._wp,0.7_wp), (0.4_wp,-0.9_wp), (1.6_wp,0.3_wp), (1._wp,0._wp), (1._wp,0._wp), &
      (1._wp,0._wp)], [omega, omega*(1.01_wp,0.002_wp), omega*(0.97_wp,0._wp), omega*(1.05_wp,-0.01_wp)])
  case ('newton')
    call newton_check(setup, omega, [1.e-4_wp, 1.e-3_wp, 1.e-2_wp, 3.e-2_wp])
  case ('model')
    call model_check(setup, real(omega, wp), aimag(omega), 0._wp)
  case ('solve')
    call solve_split(setup, omega)
  case default
    error stop 'il_bench: unknown mode'
  end select

contains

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
end program il_bench
