program test_st_uniform
  use eos_mod, only: loadEos
  use grid_mod, only: make_grid, GridTrig
  use para_mod, only: wp, initialize_theory, &
                      active_theory, THEORY_ST, &
                      solver_type, &
                      SDIV, MDIV, &
                      shooting, SHOOT_2D, &
                      run_mode, MODE_DEFAULT, &
                      run_task, OneModel, &
                      angular_collocation, COLLOCATION_LEG, &
                      eos_file, &
                      B_goal, mphi_goal, r_ratio, &
                      s_gp, s_pwr
  use starting_model_mod, only: initialize_starting_model
  implicit none

  ! -- Config overrides -------------------------------------------------------
  ! Rotating, moderately scalarized model: coupling above the onset (B~20-30)
  ! keeps the star close to its GR mass while the scalar field is O(0.5).
  active_theory      = THEORY_ST
  solver_type        = "uniform"
  eos_file           = "MPA1"
  SDIV               = 401
  MDIV               = 41
  shooting           = SHOOT_2D
  run_mode           = MODE_DEFAULT
  run_task           = OneModel
  angular_collocation = COLLOCATION_LEG
  B_goal             = 30.0_wp
  mphi_goal          = 0.2_wp
  r_ratio            = 0.7_wp

  ! -- Initialization sequence (mirrors src/main.f90) -------------------------
  call initialize_theory()
  call loadEos
  call make_grid
  call GridTrig
  call initialize_starting_model()

  ! initialize_starting_model calls stop "One model solved!" on success.
  ! Reaching here means an unexpected return — treat as failure.
  error stop "test_st_uniform: solver returned without stopping"
end program test_st_uniform
