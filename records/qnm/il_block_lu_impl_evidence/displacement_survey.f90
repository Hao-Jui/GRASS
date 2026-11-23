! Disposable survey from /tmp/grass-disp-hermite.yM0ffX/inputs/payoff.f90,
! using the current survey_displacement_background callbacks and options.
program displacement_survey
  use iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, neutral_equilibrium_tol, &
    initialize_theory, rho, gama, alpha, ww, enthalpy, omg, Omega_e, mass, MSUN
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use spin_workspace_mod, only: dif
  use miscellaneous_mod, only: quasiradial_omega_per_hz
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BRANCH_LOST
  use qnm_mode_mod, only: survey_qnm_band, qnm_survey_settings, qnm_survey_result
  use displacement_qnm_mod, only: displacement_qnm_survey_state, prepare_survey_trial, evaluate_survey_trial, &
    survey_node_counts, evaluate_displacement_survey_split
  implicit none
  character(128) :: equation_of_state
  character(256) :: parameter_file
  real(wp), parameter :: lower_edge = 0.3_wp
  real(wp) :: energy, axis, band(2)
  real(wp), allocatable :: rho0(:,:), gama0(:,:), alpha0(:,:), ww0(:,:), enthalpy0(:,:), omg0(:,:), frequency(:)
  real(wp) :: r_e0, h_center0
  integer :: unit, k
  integer(int64) :: tick_rate, started, finished
  logical, allocatable :: kept(:)
  type(displacement_qnm_survey_state) :: state
  type(qnm_survey_settings) :: settings
  type(qnm_survey_result) :: result
  namelist /payoff/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, energy, axis

  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=parameter_file, status='old', action='read')
  read(unit, nml=payoff)
  close(unit)
  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = equation_of_state
  call initialize_theory()
  timing = .false.; shooting = SHOOT_2D; FIX2 = 'neutral'
  call loadEos
  call make_grid
  call GridTrig
  call model_at(energy, axis)
  if (.not. all(ieee_is_finite([Omega_e, mass, r_e, dif]))) stop 4
  if (r_ratio /= axis .or. ((Omega_e > 0._wp) .neqv. (axis < 1._wp))) stop 5
  if (dif > neutral_equilibrium_tol) stop 6
  state%n_s = SDIV; state%n_mu = 8
  band = [lower_edge, 15000._wp*quasiradial_omega_per_hz]
  write(*,'(A,1X,A,3(1X,I0),5(1X,ES24.16))') 'INPUT', trim(equation_of_state), SDIV, MDIV, state%n_mu, &
    energy, axis, band, neutral_equilibrium_tol
  write(*,'(A,4(1X,ES24.16))') 'EQUILIBRIUM omega_e M/Msun r_e convergence', Omega_e, mass/MSUN, r_e, dif
  flush(6)
  call system_clock(started, tick_rate)
  call survey_qnm_band(state, prepare_survey_trial, evaluate_survey_trial, survey_node_counts, Omega_e > 0._wp, &
    settings, band, result, [0.02_wp, 0.6_wp], rays_if_no_nodeless=.true., &
    split=evaluate_displacement_survey_split, quadratic_exact=.true., use_split=.true., correct_model_step=.true.)
  call system_clock(finished)
  if (result%status /= NEUTRAL_OK .and. result%status /= NEUTRAL_BRANCH_LOST) stop 7
  frequency = real(result%roots, wp)
  where (abs(frequency) < 0.5_wp*lower_edge) frequency = 0._wp
  kept = (frequency == 0._wp .or. frequency >= lower_edge) .and. frequency < band(2)
  write(*,'(A,6(1X,I0))') 'RESULT status radial angular roots incomplete raw_roots', &
    result%status, result%selected_set, count(kept), size(result%incomplete_windows,2), size(result%roots)
  write(*,'(A,3(1X,I0))') 'LUS survey floor total', result%survey_factorizations, result%floor_factorizations, &
    result%survey_factorizations+result%floor_factorizations
  write(*,'(A,1X,F13.6)') 'WALL survey', real(finished-started, wp)/real(tick_rate, wp)
  do k = 1, size(result%roots)
    if (kept(k)) write(*,'(A,4(1X,ES25.17),2(1X,I0))') 'ROOT', &
      result%roots(k), result%estimates(k), result%tolerances(k), result%node_counts(:,k)
  end do
  do k = 1, size(result%incomplete_windows, 2)
    write(*,'(A,4(1X,ES25.17))') 'INCOMPLETE', result%incomplete_windows(:,k)
  end do

contains

  include 'model_at.inc'

end program displacement_survey
