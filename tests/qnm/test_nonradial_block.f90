program test_nonradial_block
  use para_mod, only: wp, initialize_theory, active_theory, THEORY_GR, solver_type, eos_file, &
    SDIV, MDIV, r_ratio, e_center_default, shooting, SHOOT_FIX1_HC, run_mode, MODE_DEFAULT, &
    run_task, OneModel, angular_collocation, COLLOCATION_LEG, surrogate
  use para_mod, only: non_radial_modes
  use eos_mod, only: loadEos
  use grid_mod, only: make_grid, GridTrig
  use starting_model_mod, only: initialize_starting_model
  implicit none
  integer, parameter :: parameter_unit = 21
  integer :: ios
  logical :: enabled
  character(len=256) :: parameter_file
  namelist /nonradial_block/ enabled, SDIV, r_ratio, surrogate

  enabled = .false.
  SDIV = 201
  r_ratio = 1._wp
  call get_command_argument(1, parameter_file)
  open(unit=parameter_unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) stop 1
  read(parameter_unit, nml=nonradial_block, iostat=ios)
  close(parameter_unit)
  if (ios /= 0) stop 1

  active_theory = THEORY_GR
  solver_type = 'uniform'
  eos_file = 'neutral_N1_K100'
  MDIV = 41
  shooting = SHOOT_FIX1_HC
  run_mode = MODE_DEFAULT
  run_task = OneModel
  angular_collocation = COLLOCATION_LEG
  if (enabled) non_radial_modes = .true.

  call initialize_theory()
  e_center_default = 2.0e15_wp
  call loadEos
  call make_grid
  call GridTrig
  call initialize_starting_model()
  stop 1
end program test_nonradial_block
