program test_st_uniform
  use analysis_mod, only: mass_radius
  use eos_mod, only: loadEos
  use grid_mod, only: make_grid, GridTrig
  use para_mod, only: wp, initialize_theory, &
                      active_theory, THEORY_ST, &
                      solver_type, &
                      SDIV, MDIV, &
                      shooting, SHOOT_2D, &
                      run_mode, MODE_DEFAULT, &
                      run_task, shoot, &
                      angular_collocation, COLLOCATION_LEG, &
                      eos_file, &
                      B_goal, mphi_goal, r_ratio, &
                      sphi, mass_s, mass_0
  use starting_model_mod, only: initialize_starting_model
  implicit none
  real(wp) :: t0, t1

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
  run_task           = shoot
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

  ! On the solved metric, put a mask edge at node 16 and a second enabled run before the scalar peak.
  sphi = 0.0_wp
  sphi(17,:) = 1.0e-4_wp
  sphi(121,:) = 2.0e-4_wp
  call cpu_time(t0)
  call mass_radius
  call cpu_time(t1)
  if (.not. (mass_s > 0.0_wp .and. mass_s < 0.01_wp*mass_0)) error stop 'test_st_uniform: scalar mask cutoff'
  write(*,'(A,ES18.9,A,F8.4)') 'Scalar mask mass fraction ', mass_s/mass_0, ' CPU seconds ', t1-t0
end program test_st_uniform
