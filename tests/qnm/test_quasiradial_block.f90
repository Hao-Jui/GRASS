program test_quasiradial_block
  use para_mod, only: wp, initialize_theory, active_theory, THEORY_GR, solver_type, eos_file, &
    SDIV, MDIV, r_ratio, e_center_default, shooting, SHOOT_FIX1_HC, run_mode, MODE_DEFAULT, &
    run_task, OneModel, angular_collocation, COLLOCATION_LEG, quasi_radial_modes, &
    surrogate, SURROGATE_RATIONAL, SURROGATE_LOEWNER
  use eos_mod, only: loadEos
  use grid_mod, only: make_grid, GridTrig
  use starting_model_mod, only: initialize_starting_model
  implicit none
  integer, parameter :: parameter_unit = 21
  integer :: ios
  character(len=256) :: parameter_file
  ! r_ratio = 1 runs the nonrotating (Dirac) route; r_ratio < 1 runs the survey with the selected surrogate.
  namelist /quasiradial_block/ surrogate, r_ratio

  call get_command_argument(1, parameter_file)
  open(unit=parameter_unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_quasiradial_block: missing parameter file'
  surrogate = 0
  r_ratio = 1._wp
  read(parameter_unit, nml=quasiradial_block, iostat=ios)
  close(parameter_unit)
  if (ios /= 0 .or. (surrogate /= SURROGATE_RATIONAL .and. surrogate /= SURROGATE_LOEWNER)) &
    error stop 'test_quasiradial_block: select the survey surrogate in the namelist'

  active_theory = THEORY_GR
  solver_type = 'uniform'
  eos_file = 'neutral_N1_K100'
  SDIV = 201
  MDIV = 41
  shooting = SHOOT_FIX1_HC
  run_mode = MODE_DEFAULT
  run_task = OneModel
  angular_collocation = COLLOCATION_LEG
  quasi_radial_modes = .true.

  call initialize_theory()
  e_center_default = 0.89164e15_wp
  call loadEos
  call make_grid
  call GridTrig
  call initialize_starting_model()
  write(*,'(A)') 'test_quasiradial_block: OneModel returned'
  stop 1
end program test_quasiradial_block
