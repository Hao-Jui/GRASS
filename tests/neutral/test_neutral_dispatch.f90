program test_neutral_dispatch
  use precision_mod, only: wp
  use para_mod, only: FIX2, neutral_m, shooting, SHOOT_2D, SHOOT_FIX2_RP, SHOOT_FIX1_HC, &
    solver_type, active_theory, THEORY_GR, model_family, MODEL_NS, SDIV, MDIV,neutral_reference_file, &
    initialize_theory, eos_file, run_task, shoot, run_mode, MODE_DEFAULT, &
    FIX1, M_goal, r_ratio, neutral_equilibrium_tol, neutral_j_max, neutral_k_max
  use eos_mod, only: loadEos
  use grid_mod, only: make_grid, GridTrig
  use shoot_mod, only: shoot_v2
  use spin_derivatives_mod, only: deriv_m_field
  use neutral_constraint_mod, only: neutral_request_status,reset_neutral_reference
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  implicit none
  character(len=32) :: choice
  real(wp) :: f(1,1), df(1,1)

  call get_command_argument(1,choice)
  FIX2 = 'neutral'
  neutral_m = 2
  active_theory = THEORY_GR
  model_family = MODEL_NS
  solver_type = 'uniform'
  shooting = SHOOT_2D
  select case (trim(choice))
  case ('2d')
    if (neutral_request_status()/=NEUTRAL_OK) error stop 'neutral 2D request refused'
    stop
  case ('rp')
    shooting = SHOOT_FIX2_RP
    if (neutral_request_status()/=NEUTRAL_BAD_INPUT) error stop 'neutral fixed-H request accepted'
    stop
  case ('m0-trials')
    neutral_m = 0; eos_file = 'neutral_N1_K100'; neutral_j_max = 7; neutral_k_max = 5
    if (neutral_request_status()/=NEUTRAL_OK) error stop 'm=0 trial sizes within the solver limit refused'
    neutral_k_max = 16
    if (neutral_request_status()/=NEUTRAL_BAD_INPUT) error stop 'm=0 trial sizes beyond the solver limit accepted'
    neutral_m = 2
    if (neutral_request_status()/=NEUTRAL_BAD_INPUT) error stop 'm=2 trial sizes beyond the solver limit accepted'
    neutral_k_max = 15
    if (neutral_request_status()/=NEUTRAL_OK) error stop 'm=2 trial sizes within the solver limit refused'
    stop
  case ('reference', 'reference-m0')
    if (choice == 'reference-m0') then
      neutral_m = 0; neutral_j_max = 0; neutral_k_max = 0
    end if
    call get_command_argument(2,neutral_reference_file)
    call reset_neutral_reference()
    stop
  case ('rotation')
    solver_type = 'const_j'
  case ('hc', 'hc-baseline')
    shooting = SHOOT_FIX1_HC
    FIX1 = 'M_goal'; M_goal = 1.8_wp; r_ratio = 0.7_wp
    eos_file = 'MPA1'; SDIV = 201; MDIV = 41
    run_task = shoot; run_mode = MODE_DEFAULT
    ! Deliberately unusable neutral options must have no effect on 1D shooting.
    neutral_m = 0
    neutral_reference_file = 'missing-neutral-reference'
    neutral_equilibrium_tol = 0.1_wp
    if (trim(choice) == 'hc-baseline') FIX2 = 'chi_goal'
    call initialize_theory()
    call loadEos
    call make_grid
    call GridTrig
    call shoot_v2
    write(*,'(A)') 'test_neutral_dispatch: background shooting completed'
    stop
  case ('derivative')
    SDIV = 1; MDIV = 1
    f = 1._wp
    call deriv_m_field(f,df)
    error stop 'deriv_m_field unexpectedly accepted MDIV=1'
  case default
    error stop 'unknown dispatch test case'
  end select
  ! No EOS, grid or field allocation: refusal must precede equilibrium work.
  call shoot_v2
  error stop 'neutral shooting unexpectedly returned'
end program test_neutral_dispatch
