! uses the Newton-Raphson method (exact Jacobian via finite difference) 
! to get started and then switches to the more computationally efficient 
! Broyden's method (Jacobian updated algebraically) for subsequent steps, 
! which is common when function evaluation is expensive.
module shoot_solver_2d_mod
  use precision_mod, only: wp
  use lapack_interfaces_mod, only: dgesv
  implicit none
  real(wp), parameter :: R_EPS = 1.e-8_wp
  real(wp), parameter :: R_MIN_RATIO = 0.35_wp
  real(wp), parameter :: MAX_STEP = 0.5_wp
  real(wp), parameter :: REP_MAP_SCALE = 6._wp

  type, public :: newton_state
    logical :: has_jacobian = .false.
    logical :: has_prev     = .false.
    real(wp), allocatable :: J(:,:)
    real(wp), allocatable :: x_prev(:)
    real(wp), allocatable :: F_prev(:)
  end type newton_state

  abstract interface
    subroutine evaluation_function(hc, rep, F, rho0, ee, er, valid, surface_root)
      import :: wp
      real(wp), intent(in)  :: hc, rep
      real(wp), intent(out) :: F(2), rho0, ee, er
      logical, intent(out), optional :: valid
      real(wp), intent(out), optional :: surface_root
    end subroutine evaluation_function
  end interface

contains
  subroutine init_newton_state(state, n_dim)
    type(newton_state), intent(inout) :: state
    integer, intent(in) :: n_dim
    if (allocated(state%J)) deallocate(state%J, state%x_prev, state%F_prev)
    allocate(state%J(n_dim, n_dim), state%x_prev(n_dim), state%F_prev(n_dim))
    call reset_newton_state(state)
  end subroutine init_newton_state

  subroutine reset_newton_state(state)
    type(newton_state), intent(inout) :: state
    if (.not. allocated(state%J)) return
    state%has_jacobian = .false.
    state%has_prev     = .false.
    state%J            = 0._wp
    state%x_prev       = 0._wp
    state%F_prev       = 0._wp
  end subroutine reset_newton_state

  subroutine to_solver_coords(hc, rep, x)
    real(wp), intent(in)  :: hc, rep
    real(wp), intent(out) :: x(2)
    real(wp) :: rep_clip

    rep_clip = min(max(rep, r_eps), 1._wp - r_eps)
    x(1) = log(max(hc, 1.e-12_wp))
    x(2) = log( (1._wp - rep_clip) / ( rep_clip - r_min_ratio ) ) / rep_map_scale
  end subroutine to_solver_coords

  subroutine from_solver_coords(x, hc, rep)
    real(wp), intent(in)  :: x(2)
    real(wp), intent(out) :: hc, rep
    real(wp) :: exp_arg

    hc = exp(x(1))
    exp_arg = exp( rep_map_scale * x(2) )
    rep = ( exp_arg * r_min_ratio + 1._wp ) / ( exp_arg + 1._wp )
  end subroutine from_solver_coords

  subroutine clamp_step(delta)
    real(wp), intent(inout) :: delta(:)
    ! Only clamp the physical variables, not the path parameter
    integer :: n_clamp
    n_clamp = min(size(delta), 2)
    delta(1:n_clamp) = max(-max_step, min(delta(1:n_clamp), max_step))
  end subroutine clamp_step

  logical function solve_linear(J, rhs, delta)
    real(wp), intent(in)  :: J(:,:), rhs(:)
    real(wp), intent(out) :: delta(:)
    integer :: n, info
    real(wp) :: a, b, c, d, det

    n = size(rhs)
    ! Fast path for the fixed 2x2 systems we solve in the shooting method
    if (n == 2 .and. size(J, 1) == 2 .and. size(J, 2) == 2) then
      a = J(1,1); b = J(1,2)
      c = J(2,1); d = J(2,2)
      det = a * d - b * c
      if (abs(det) < 1.e-24_wp) then
        solve_linear = .false.
        return
      end if
      delta(1) = ( rhs(1) * d - b * rhs(2) ) / det
      delta(2) = ( a * rhs(2) - c * rhs(1) ) / det
      solve_linear = .true.
      return
    end if

    ! Generic fallback keeps allocation on the stack to avoid heap churn
    block
      real(wp) :: J_copy(size(J,1), size(J,2))
      integer :: ipiv(max(1, size(rhs)))
      J_copy = J
      delta = rhs
      call dgesv(n, 1, J_copy, n, ipiv, delta, n, info)
      solve_linear = (info == 0)
    end block
  end function solve_linear

  subroutine broyden_update(state, x, F)
    type(newton_state), intent(inout) :: state
    real(wp), intent(in) :: x(2), F(2)
    real(wp) :: dx(2), dF(2), denom, Jdx(2)

    if (.not. state%has_prev) return
    if (.not. state%has_jacobian) return

    dx = x - state%x_prev
    denom = dot_product(dx, dx)
    if (denom <= 1.e-16_wp) return

    dF  = F - state%F_prev
    Jdx = matmul(state%J, dx)

    state%J = state%J + matmul(reshape(dF - Jdx, (/2,1/)), reshape(dx, (/1,2/))) / denom
  end subroutine broyden_update

  subroutine commit_state(state, x, F)
    type(newton_state), intent(inout) :: state
    real(wp), intent(in) :: x(:), F(:)

    state%x_prev = x
    state%F_prev = F
    state%has_prev = .true.
  end subroutine commit_state

  subroutine line_search(x_current, F_current, delta_x, evaluate_func, final_delta, J_est, success, &
                         F_accepted, rho0_accepted, ee_accepted, er_accepted)
    ! Armijo backtracking on phi = 0.5*|F|^2; uses Jacobian estimate when supplied for slope
    procedure(evaluation_function) :: evaluate_func
    real(wp), intent(in)    :: x_current(2), F_current(2), delta_x(2)
    real(wp), intent(out), optional :: final_delta(2)
    real(wp), intent(in), optional :: J_est(2,2)
    logical, intent(out), optional :: success
    real(wp), intent(out), optional :: F_accepted(2), rho0_accepted, ee_accepted, er_accepted
    
    integer, parameter :: max_iter = 10
    real(wp), parameter :: TAU = 0.5_wp
    real(wp), parameter :: C1 = 1.e-4_wp
    real(wp)             :: alpha
    real(wp)             :: x_trial(2), F_trial(2), hc_trial, rep_trial
    real(wp)             :: rho0_tmp, ee_tmp, er_tmp, surface_root
    real(wp)             :: phi_old, phi_new, slope0
    integer             :: i
    logical             :: ok, valid

    alpha = 1._wp
    phi_old = 0.5_wp * dot_product(F_current, F_current)
    ok = .false.

    if (present(J_est)) then
      slope0 = dot_product(F_current, matmul(J_est, delta_x))
    else
      slope0 = -phi_old * 2._wp ! Fallback to a steep descent assumption
    end if
    if (slope0 > -1.e-12_wp) slope0 = -phi_old * 2._wp

    do i = 1, max_iter
      x_trial = x_current + alpha * delta_x
      call from_solver_coords(x_trial, hc_trial, rep_trial)
      call evaluate_func(hc_trial, rep_trial, F_trial, rho0_tmp, ee_tmp, er_tmp, valid, surface_root)

      if (valid) then
        phi_new = 0.5_wp * dot_product(F_trial, F_trial)
        if (phi_new <= phi_old + c1 * alpha * slope0) then
          ok = .true.
          if (present(F_accepted)) F_accepted = F_trial
          if (present(rho0_accepted)) rho0_accepted = rho0_tmp
          if (present(ee_accepted)) ee_accepted = ee_tmp
          if (present(er_accepted)) er_accepted = er_tmp
          exit
        end if
        write(*,'(A,4ES24.15)') 'Line search rejected (residual), alpha, h_c, r_ratio, error: ', &
          alpha, hc_trial, rep_trial, er_tmp
      else
        write(*,'(A,4ES24.15)') 'Line search rejected (surface), alpha, h_c, r_ratio, root: ', &
          alpha, hc_trial, rep_trial, surface_root
      end if
      alpha = alpha * tau
    end do
    if (present(final_delta)) final_delta = alpha * delta_x
    if (present(success)) success = ok
  end subroutine line_search
end module shoot_solver_2d_mod

module shoot_solver_2d_helpers_mod
  use analysis_mod, only: mass_radius
  use precision_mod, only: wp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use eos_mod, only: n0_at_h, e_at_h
  use para_mod, only: r_ratio, h_center, Mass, MSUN, M_goal, Mass_0, Mb_goal, &
                      J_goal, ang_mom, chi, chi_goal, Omega_c, omc_goal, &
                      Omega_K, C, kappa, Omega_e, FIX1, FIX2
  use shoot_solver_2d_mod, only: newton_state, from_solver_coords
  use rotation_solver_mod,  only: rotation_solver
  use neutral_constraint_mod, only: evaluate_neutral_constraint, coarse_neutral
  implicit none
contains
  subroutine evaluate_solution(hc, rep, F, rho0, ee, er, valid, surface_root)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use cell_green_mod, only: ray_first_integral, ray_roots
    use neutral_constraint_mod, only: shoot_target_residual
    use para_mod, only: SDIV, DS, s_e, r_e
    use rotation_solver_mod, only: neutral_route_active
    real(wp), intent(in)  :: hc, rep
    real(wp), intent(out) :: F(2), rho0, ee, er
    logical, intent(out), optional :: valid
    real(wp), intent(out), optional :: surface_root
    real(wp) :: deviA, deviB
    logical :: surface_valid, neutral_active

    r_ratio  = rep
    h_center = hc

    call rotation_solver
    surface_valid = .true.
    if (present(surface_root)) surface_root = ieee_value(0._wp, ieee_quiet_nan)
    if (trim(FIX2) == 'kepler') then
      block
        real(wp) :: raw_h(SDIV), root
        integer :: last
        type(ray_roots) :: roots

        call ray_first_integral(1, .false., r_e, raw_h, last, roots=roots)
        root = roots%root_s(1)
        surface_valid = .false.
        if (ieee_is_finite(root)) surface_valid = abs(root-s_e) <= DS
        if (present(surface_root)) surface_root = root
      end block
    end if
    if (present(valid)) valid = surface_valid
    if (surface_valid) call mass_radius

    rho0 = n0_at_h(h_center)
    ee   = e_at_h (h_center)

    neutral_active = neutral_route_active()
    if (neutral_active) then
      ! Keep the companion in row 1 and the neutral residual in row 2 for either spelling.
      deviA = shoot_target_residual()
      call evaluate_neutral_constraint(deviB)
    else
      select case (trim(FIX1))
      case ('M_goal', 'Mb_goal')
        deviA = shoot_target_residual(FIX1)
      case default
        error stop "evaluate_solution: unknown FIX1"
      end select

      select case (trim(FIX2))
      case ('J_goal')
        deviB = shoot_target_residual(FIX2)
      case ('chi_goal')
        deviB = chi / chi_goal - 1._wp
      case ('omc_goal')
        deviB = Omega_c / omc_goal - 1._wp
      case default
        deviB = (Omega_K / (C/sqrt(kappa))) / Omega_e - 1._wp
      end select
    end if

    F(1) = deviA
    F(2) = deviB
    er   = abs(deviA) + abs(deviB)

    if (.not. surface_valid) return
    if (neutral_active .and. coarse_neutral .and. ieee_is_finite(deviA) .and. .not. ieee_is_finite(deviB)) return
    if (.not. ieee_is_finite(deviA) .or. .not. ieee_is_finite(deviB) .or. .not. ieee_is_finite(er)) then
      write(*,*) "evaluate_solution: non-finite residual detected"
      write(*,*) "  FIX1 =", trim(FIX1), " FIX2 =", trim(FIX2)
      write(*,*) "  hc =", hc, " rep =", rep
      write(*,*) "  deviA =", deviA, " deviB =", deviB, " er =", er
      write(*,*) "  Mass =", Mass, " Mass_0 =", Mass_0, " ang_mom =", ang_mom
      write(*,*) "  chi =", chi, " Omega_c =", Omega_c, " Omega_e =", Omega_e, " Omega_K =", Omega_K
      write(*,*) "  goals: M =", M_goal, " Mb =", Mb_goal, " J =", J_goal, " chi =", chi_goal, " omc =", omc_goal
      error stop "evaluate_solution: non-finite residual"
    end if
  end subroutine evaluate_solution

  subroutine build_jacobian(state, x, F, hc, rep, rho0, ee, er, reuse_base)
    type(newton_state), intent(inout) :: state
    real(wp), intent(in)    :: x(2)
    real(wp), intent(inout) :: F(2)
    real(wp), intent(inout) :: hc, rep
    real(wp), intent(inout) :: rho0, ee, er
    logical, intent(in), optional :: reuse_base
    real(wp) :: delta(2), xp(2), Fp(2), rho_tmp, ee_tmp, er_tmp
    real(wp) :: hc_p, rep_p, displacement, surface_root
    logical :: kepler, valid
    integer :: i

    kepler = trim(FIX2) == 'kepler'
    delta = max(abs(x), 1._wp) * epsilon(x(1))**(1._wp/3._wp)
    do i = 1, 2
      xp = x
      xp(i) = xp(i) + delta(i)
      call from_solver_coords(xp, hc_p, rep_p)
      if (kepler) then
        displacement = delta(i)
        call evaluate_solution(hc_p, rep_p, Fp, rho_tmp, ee_tmp, er_tmp, valid, surface_root)
        if (.not. valid) then
          write(*,'(A,I0,A,ES24.15)') 'Kepler Jacobian probe rejected, column ', i, ', root: ', surface_root
          displacement = -delta(i)
          xp(i) = x(i) + displacement
          call from_solver_coords(xp, hc_p, rep_p)
          call evaluate_solution(hc_p, rep_p, Fp, rho_tmp, ee_tmp, er_tmp, valid, surface_root)
          if (.not. valid) then
            write(*,'(A,I0,A,ES24.15)') 'Kepler opposite Jacobian probe rejected, column ', i, ', root: ', surface_root
            exit
          end if
        end if
        if (.not. ieee_is_finite(er_tmp)) exit
        state%J(:,i) = (Fp - F) / displacement
      else
        call evaluate_solution(hc_p, rep_p, Fp, rho_tmp, ee_tmp, er_tmp)
        if (.not. ieee_is_finite(er_tmp)) exit
        state%J(:,i) = (Fp - F) / delta(i)
      end if
    enddo

    state%has_jacobian = i > 2
    state%has_prev     = .false.

    call from_solver_coords(x, hc, rep)
    ! Caller can skip recomputing the base residual if it was just evaluated
    if (present(reuse_base)) then
      if (reuse_base) return
    end if
    if (kepler) then
      hc_p = hc; rep_p = rep
      call evaluate_solution(hc_p, rep_p, F, rho0, ee, er, valid, surface_root)
      if (.not. valid) then
        write(*,'(A,ES24.15)') 'Kepler Jacobian base rejected, root: ', surface_root
        state%has_jacobian = .false.
      end if
    else
      call evaluate_solution(hc, rep, F, rho0, ee, er)
    end if
  end subroutine build_jacobian

end module shoot_solver_2d_helpers_mod
