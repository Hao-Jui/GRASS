program test_neutral_dispatch
  use precision_mod, only: wp
  use para_mod, only: FIX2, neutral_m, shooting, SHOOT_2D, SHOOT_FIX2_RP, SHOOT_FIX1_HC, &
    solver_type, active_theory, THEORY_GR, model_family, MODEL_NS, SDIV, MDIV,neutral_reference_file
  use shoot_mod, only: shoot_v2
  use spin_derivatives_mod, only: deriv_m_field
  use neutral_constraint_mod, only: neutral_request_status,reset_neutral_reference
  use neutral_result_mod, only: NEUTRAL_OK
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
    if (neutral_request_status()/=NEUTRAL_OK) error stop 'neutral fixed-H request refused'
    stop
  case ('m0')
    neutral_m = 0
  case ('reference')
    call get_command_argument(2,neutral_reference_file)
    call reset_neutral_reference()
    stop
  case ('rotation')
    solver_type = 'const_j'
  case ('hc')
    shooting = SHOOT_FIX1_HC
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
