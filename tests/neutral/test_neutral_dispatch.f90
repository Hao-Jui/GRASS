program test_neutral_dispatch
  use precision_mod, only: wp
  use para_mod, only: FIX2, neutral_m, shooting, SHOOT_2D, SHOOT_FIX2_RP, SHOOT_FIX1_HC, &
    solver_type, active_theory, THEORY_GR, model_family, MODEL_NS, SDIV, MDIV,neutral_reference_file, &
    initialize_theory, eos_file, run_task, shoot, run_mode, MODE_DEFAULT, &
    FIX1, M_goal, r_ratio, neutral_equilibrium_tol, neutral_j_max, neutral_k_max, MRbuild, chi_goal, &
    C, KSCALE, e_center, p_center, h_center, Omega_e, A_diff, lambda1, lambda2, uryu_p, uryu_q, &
    e_center_default, J_goal, ang_mom, accuracy, angular_collocation, COLLOCATION_LEG, neutral_mode_file, &
    quasi_radial_modes, non_radial_modes
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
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
  case ('neutral-j-fix2', 'neutral-j-1d')
    FIX1 = 'neutral'; FIX2 = 'J_goal'
    if (choice == 'neutral-j-fix2') FIX2 = 'chi_goal'
    if (choice == 'neutral-j-1d') shooting = SHOOT_FIX2_RP
  case ('neutral-j')
    FIX1 = 'neutral'; FIX2 = 'J_goal'; J_goal = 1._wp
    neutral_m = 0; neutral_j_max = 3; neutral_k_max = 1
    neutral_equilibrium_tol = 1.e-12_wp
    neutral_mode_file = 'Res/neutral_j_mode.dat'
    eos_file = 'neutral_N1_K100'; SDIV = 101; MDIV = 17
    e_center_default = 2.50e15_wp; r_ratio = 0.86_wp
    angular_collocation = COLLOCATION_LEG
    run_task = shoot; run_mode = MODE_DEFAULT
    quasi_radial_modes = .false.; non_radial_modes = .false.
    call initialize_theory()
    call loadEos
    call make_grid
    call GridTrig
    call shoot_v2
    if (.not. (abs(J_goal/ang_mom-1._wp) <= accuracy)) error stop 'neutral fixed-J shoot missed its J target'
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
  case ('hc', 'hc-baseline', 'near-sphere', 'shoot-from-sphere', 'shoot-stall', 'shoot-nonfinite', 'no-omega')
    shooting = SHOOT_FIX1_HC
    FIX1 = 'M_goal'; M_goal = 1.8_wp; r_ratio = 0.7_wp
    eos_file = 'MPA1'; SDIV = 201; MDIV = 41
    run_task = shoot; run_mode = MODE_DEFAULT
    ! Deliberately unusable neutral options must have no effect on 1D shooting.
    neutral_m = 0
    neutral_reference_file = 'missing-neutral-reference'
    neutral_equilibrium_tol = 0.1_wp
    if (trim(choice) /= 'hc') FIX2 = 'chi_goal'
    ! MRbuild skips the SACRA export and the restart file, which these cases do not read.
    if (index(choice, 'hc') /= 1) run_task = MRbuild
    select case (trim(choice))
    case ('near-sphere')
      SDIV = 401 ! the grid on which a warm start without the settled-field condition was 8 % off
    case ('shoot-from-sphere')
      shooting = SHOOT_FIX2_RP; r_ratio = 1._wp; chi_goal = 0.01_wp ! axis ratio about 0.9999
    case ('shoot-stall')
      shooting = SHOOT_2D; r_ratio = 0.7_wp; chi_goal = -0.01_wp ! unreachable
    case ('shoot-nonfinite')
      shooting = SHOOT_2D; r_ratio = 0.95_wp; chi_goal = 0._wp ! relative residual is undefined
    case ('no-omega')
      SDIV = 101; r_ratio = 1.01_wp ! prolate: no iterate has a real Omega
    end select
    call initialize_theory()
    call loadEos
    call make_grid
    call GridTrig
    if (trim(choice) == 'near-sphere') then
      call check_near_sphere()
      stop
    end if
    call shoot_v2
    if (trim(choice) == 'shoot-from-sphere') then
      if (.not. abs(1._wp-r_ratio-1.e-4_wp) <= 5.e-5_wp) error stop 'shooting from the sphere missed axis ratio 0.9999'
    end if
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
contains
  ! Omega is proportional to sqrt(1-r_ratio) near the sphere, so axis ratio 0.9999 must continue the cold model
  ! just outside the former cutoff window (1e-3), from a cold and from a warm start, for every rotation law.
  subroutine check_near_sphere()
    real(wp), parameter :: DELTA = 1.e-4_wp, DELTA_OUTSIDE = 1.001e-3_wp, WARM_AXIS = 0.7_wp, BAR = 1.e-2_wp
    character(len=*), parameter :: LAWS(3) = [character(len=7) :: 'uniform', 'const_j', 'uryu']
    real(wp) :: expected, gap
    integer :: law, start_kind

    A_diff = 0.5_wp; lambda1 = 1.5_wp; lambda2 = 0.3_wp; uryu_p = 1; uryu_q = 3
    e_center = 0.8e15_wp*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
    do law = 1, size(LAWS)
      solver_type = trim(LAWS(law))
      r_ratio = 1._wp-DELTA_OUTSIDE
      call sphere
      call rotation_solver
      if (.not. Omega_e > 0._wp) error stop 'near-sphere: no rotation outside the former cutoff'
      expected = Omega_e*sqrt(DELTA/DELTA_OUTSIDE)
      do start_kind = 1, 2
        call sphere
        if (start_kind == 2) then
          r_ratio = WARM_AXIS
          call rotation_solver
        end if
        r_ratio = 1._wp-DELTA
        call rotation_solver
        gap = Omega_e/expected-1._wp
        write(*,'(A,1X,A,I2,ES12.4)') 'NEAR_SPHERE', LAWS(law), start_kind, gap
        if (.not. abs(gap) <= BAR) error stop 'near-sphere: Omega at axis ratio 0.9999 leaves the sphere limit'
      end do
    end do
    write(*,'(A)') 'near_sphere: 6 starts passed'
  end subroutine check_near_sphere
end program test_neutral_dispatch
