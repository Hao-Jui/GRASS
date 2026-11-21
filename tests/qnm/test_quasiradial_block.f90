program test_quasiradial_block
  use para_mod, only: wp, initialize_theory, active_theory, THEORY_GR, solver_type, eos_file, &
    SDIV, MDIV, r_ratio, e_center_default, shooting, SHOOT_FIX1_HC, run_mode, MODE_DEFAULT, &
    run_task, OneModel, angular_collocation, COLLOCATION_LEG, quasi_radial_modes
  use eos_mod, only: loadEos
  use grid_mod, only: make_grid, GridTrig
  use starting_model_mod, only: initialize_starting_model
  implicit none

  active_theory = THEORY_GR
  solver_type = 'uniform'
  eos_file = 'neutral_N1_K100'
  SDIV = 201
  MDIV = 21
  r_ratio = 1._wp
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
