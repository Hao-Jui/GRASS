program test_m0_tangent
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, &
    neutral_equilibrium_tol, n_of_relaxation_steps, rho, gama, alpha, ww, enthalpy, omg, initialize_theory
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver, evaluate_axisymmetric_equilibrium_residual
  use spin_workspace_mod, only: target_rho
  use JFNK_mod, only: apply_jacobian_fd, pack_relaxation_fields, unpack_relaxation_fields, &
    relaxation_vector_size
  use test_utils, only: assert_true, max_or_nan, test_summary
  implicit none
  integer, parameter :: CENTRAL_ENTHALPY = 1, AXIS_RATIO_PARAMETER = 2
  character(len=4), parameter :: BLOCK_NAME(4) = ['rho ', 'gama', 'alph', 'ww  ']
  real(wp) :: central_energy = 0.8e15_wp, axis_ratio = 0.7_wp, fd_eps = 1.e-8_wp, dp_fraction = 1.e-3_wp
  real(wp) :: tangent_bar = 1.e-6_wp, marginal_factor = 10._wp, fixed_point_factor = 10._wp
  real(wp) :: discriminator_factor = 100._wp
  logical :: central_difference = .false.
  character(len=128) :: equation_of_state = 'MPA1'
  character(len=256) :: parameter_file
  real(wp), allocatable :: x_static(:), x_rotating(:), v(:), jv(:), fx(:), x_probe(:)
  real(wp) :: defect, wrong_defect
  integer :: unit, ios, nb, n_state, n_residual, status
  namelist /m0_tangent/ SDIV, MDIV, central_energy, axis_ratio, equation_of_state, neutral_equilibrium_tol, &
    fd_eps, central_difference, dp_fraction, tangent_bar, marginal_factor, fixed_point_factor, discriminator_factor

  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_m0_tangent: missing parameter file'
  read(unit, nml=m0_tangent, iostat=ios); close(unit)
  if (ios /= 0) error stop 'test_m0_tangent: invalid parameters'

  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = equation_of_state
  call initialize_theory()
  timing = .false.
  ! The neutral convergence route settles the fields, not only r_e, to neutral_equilibrium_tol.
  shooting = SHOOT_2D; FIX2 = 'neutral'
  call loadEos
  e_center = central_energy*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  call make_grid
  call GridTrig
  nb = SDIV*MDIV
  n_state = relaxation_vector_size(6)+1
  n_residual = relaxation_vector_size(4)
  allocate(x_static(n_state), x_rotating(n_state), v(n_state), x_probe(n_state), jv(n_residual), fx(n_residual))
  write(*,'(A,2I6,5ES12.4,L2)') 'TANGENT_INPUT SDIV MDIV e_c axis tol fd_eps dp/p central: ', SDIV, MDIV, &
    central_energy, axis_ratio, neutral_equilibrium_tol, fd_eps, dp_fraction, central_difference

  r_ratio = 1._wp
  call sphere
  call solve_equilibrium(x_static)
  call check_fixed_point('nonrotating', x_static)
  call check_tangent('nonrotating central enthalpy', x_static, CENTRAL_ENTHALPY, defect)

  call assert_true('state unchanged by the residual', residual_leaves_state(x_static))
  v = 0._wp
  v(5*nb+1:6*nb) = 1.e-3_wp
  call evaluate_axisymmetric_equilibrium_residual(x_static, fx)
  call apply_jacobian_fd(x_static, fx, v, evaluate_axisymmetric_equilibrium_residual, fd_eps, jv, status, &
    central=central_difference)
  write(*,'(A,I0)') 'TANGENT_SPHERICAL_OMEGA status: ', status
  call assert_true('spherical background refuses an angular-velocity direction', &
    status == 3 .and. all(ieee_is_nan(jv)))
  x_probe = x_static + v
  call evaluate_axisymmetric_equilibrium_residual(x_probe, fx)
  call assert_true('spherical background refuses a rotating state', all(ieee_is_nan(fx)))

  r_ratio = axis_ratio
  call solve_equilibrium(x_rotating)
  call check_fixed_point('rotating', x_rotating)
  call check_tangent('rotating central enthalpy', x_rotating, CENTRAL_ENTHALPY, defect)
  call check_tangent('rotating axis ratio', x_rotating, AXIS_RATIO_PARAMETER, defect, wrong_defect)
  call assert_true('frozen angular velocity misses the tangent by the discriminator factor', &
    wrong_defect >= discriminator_factor*tangent_bar)

  call evaluate_axisymmetric_equilibrium_residual(x_rotating, fx)
  v = 0._wp
  call apply_jacobian_fd(x_rotating, fx, v, evaluate_axisymmetric_equilibrium_residual, fd_eps, jv, status, &
    central=central_difference)
  call assert_true('zero direction gives exactly zero', status == 0 .and. all(jv == 0._wp))
  v = 1._wp
  call apply_jacobian_fd(x_rotating, fx, v, evaluate_axisymmetric_equilibrium_residual, 1.e-17_wp, jv, status, &
    central=central_difference)
  write(*,'(A,I0)') 'TANGENT_TINY_STEP status: ', status
  call assert_true('step below round-off refused', status == 2 .and. all(ieee_is_nan(jv)))
  v(7) = ieee_value(1._wp, ieee_quiet_nan)
  call apply_jacobian_fd(x_rotating, fx, v, evaluate_axisymmetric_equilibrium_residual, fd_eps, jv, status, &
    central=central_difference)
  call assert_true('NaN direction refused', status == 1 .and. all(ieee_is_nan(jv)))
  x_probe = x_rotating
  x_probe(n_state) = 0._wp
  call evaluate_axisymmetric_equilibrium_residual(x_probe, fx)
  call assert_true('non-positive r_e refused', all(ieee_is_nan(fx)))
  call test_summary('m0_tangent')

contains

  subroutine pack_state(x)
    real(wp), intent(out) :: x(:)
    real(wp), allocatable :: fields(:,:,:)
    allocate(fields(SDIV,MDIV,6))
    fields(:,:,1) = rho; fields(:,:,2) = gama; fields(:,:,3) = alpha
    fields(:,:,4) = ww; fields(:,:,5) = enthalpy; fields(:,:,6) = omg
    call pack_relaxation_fields(fields, x(1:n_state-1))
    x(n_state) = r_e
  end subroutine pack_state

  subroutine load_state(x)
    real(wp), intent(in) :: x(:)
    real(wp), allocatable :: fields(:,:,:)
    allocate(fields(SDIV,MDIV,6))
    call unpack_relaxation_fields(x(1:n_state-1), fields)
    rho = fields(:,:,1); gama = fields(:,:,2); alpha = fields(:,:,3)
    ww = fields(:,:,4); enthalpy = fields(:,:,5); omg = fields(:,:,6)
    r_e = x(n_state)
  end subroutine load_state

  subroutine solve_equilibrium(x)
    real(wp), intent(out) :: x(:)
    integer :: steps
    steps = n_of_relaxation_steps
    call rotation_solver
    call pack_state(x)
    write(*,'(A,2ES24.15,I6)') 'TANGENT_EQUILIBRIUM h_c axis iterations: ', h_center, r_ratio, &
      n_of_relaxation_steps-steps
  end subroutine solve_equilibrium

  real(wp) function rms(a)
    real(wp), intent(in) :: a(:)
    rms = sqrt(sum(a**2)/real(size(a), wp))
  end function rms

  subroutine check_fixed_point(label, x)
    character(len=*), intent(in) :: label
    real(wp), intent(in) :: x(:)
    real(wp) :: relative(4)
    integer :: k
    call evaluate_axisymmetric_equilibrium_residual(x, fx)
    do k = 1, 4
      relative(k) = rms(fx((k-1)*nb+1:k*nb))/max(rms(x((k-1)*nb+1:k*nb)), tiny(1._wp))
    end do
    write(*,'(A,A,A,5ES12.4)') 'TANGENT_FIXED_POINT ', label, &
      ' rms rho gama alpha ww, packed max: ', relative, maxval(abs(fx))/maxval(abs(x))
    call assert_true('fixed point in the solver norm: '//label, &
      max_or_nan([relative(1), relative(2), relative(4)]) <= fixed_point_factor*neutral_equilibrium_tol)
  end subroutine check_fixed_point

  subroutine set_parameter(parameter, value)
    integer, intent(in) :: parameter
    real(wp), intent(in) :: value
    if (parameter == CENTRAL_ENTHALPY) then
      h_center = value
    else
      r_ratio = value
    end if
  end subroutine set_parameter

  subroutine check_tangent(label, x, parameter, defect, wrong_defect)
    character(len=*), intent(in) :: label
    real(wp), intent(in) :: x(:)
    integer, intent(in) :: parameter
    real(wp), intent(out) :: defect
    real(wp), intent(out), optional :: wrong_defect
    real(wp), allocatable :: x_plus(:), x_minus(:), f_base(:), f_plus(:), f_minus(:), dr_dp(:), d(:)
    real(wp) :: p0, dp, block_defect(4)
    integer :: k
    allocate(x_plus(n_state), x_minus(n_state), f_base(n_residual), f_plus(n_residual), f_minus(n_residual))
    allocate(dr_dp(n_residual), d(n_residual))
    p0 = merge(h_center, r_ratio, parameter == CENTRAL_ENTHALPY)
    dp = dp_fraction*p0
    call set_parameter(parameter, p0+dp); call load_state(x); call solve_equilibrium(x_plus)
    call evaluate_axisymmetric_equilibrium_residual(x, f_plus)
    call set_parameter(parameter, p0-dp); call load_state(x); call solve_equilibrium(x_minus)
    call evaluate_axisymmetric_equilibrium_residual(x, f_minus)
    call set_parameter(parameter, p0); call load_state(x)
    call evaluate_axisymmetric_equilibrium_residual(x, f_base)
    dr_dp = (f_plus-f_minus)/(2._wp*dp)
    call assert_true('parameter derivative at fixed x is exactly zero: '//label, &
      all(dr_dp == 0._wp) .and. all(f_plus == f_base))
    v = (x_plus-x_minus)/(2._wp*dp)
    call apply_jacobian_fd(x, f_base, v, evaluate_axisymmetric_equilibrium_residual, fd_eps, jv, status, &
      central=central_difference)
    call assert_true('tangent accepted: '//label, status == 0)
    d = jv+dr_dp
    do k = 1, 4
      block_defect(k) = maxval(abs(d((k-1)*nb+1:k*nb)))/maxval(abs(v))
    end do
    defect = max_or_nan([abs(d)])/maxval(abs(v))
    write(*,'(A,A,A,6ES12.4)') 'TANGENT_DEFECT ', label, ' dp, D_rel, per block rho gama alpha ww: ', &
      dp, defect, block_defect
    if (defect > tangent_bar .and. defect <= marginal_factor*tangent_bar) &
      write(*,'(A,A)') 'TANGENT_MARGINAL_PASS ', label
    call assert_true('tangent defect within the bar or its marginal band: '//label, &
      defect <= marginal_factor*tangent_bar)
    if (present(wrong_defect)) then
      v(5*nb+1:6*nb) = 0._wp
      call apply_jacobian_fd(x, f_base, v, evaluate_axisymmetric_equilibrium_residual, fd_eps, jv, status, &
        central=central_difference)
      wrong_defect = max_or_nan([abs(jv+dr_dp)])/maxval(abs((x_plus-x_minus)/(2._wp*dp)))
      write(*,'(A,A,A,ES12.4)') 'TANGENT_FROZEN_OMEGA ', label, ' D_rel: ', wrong_defect
    end if
  end subroutine check_tangent

  logical function residual_leaves_state(x)
    real(wp), intent(in) :: x(:)
    real(wp), allocatable :: before(:), after(:)
    logical :: workspace_before
    allocate(before(n_state), after(n_state))
    call load_state(x)
    call pack_state(before)
    workspace_before = allocated(target_rho)
    call evaluate_axisymmetric_equilibrium_residual(x, fx)
    call pack_state(after)
    residual_leaves_state = all(before == after) .and. (workspace_before .eqv. allocated(target_rho))
  end function residual_leaves_state

end program test_m0_tangent
