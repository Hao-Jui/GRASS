! 1D shooting for FIX2 via r_ratio: Newton in x = logit(r_ratio),
! with finite-difference Jacobian, Broyden updates, and Armijo
! backtracking.  Targets chi_goal, J_goal or Mb_goal while h_center is fixed.

module shoot_solver_1d_r_ratio_mod
  use precision_mod, only: wp
  use shoot_solver_1d_types_mod, only: newton_state_1d
  implicit none
  real(wp), parameter :: RR_CAP = 0.5_wp

contains
  pure function fix2_residual(fix2, ang_mom, chi, j_goal, chi_goal, mb, mb_goal) result(residual)
    character(*), intent(in) :: fix2
    real(wp), intent(in) :: ang_mom, chi, j_goal, chi_goal
    real(wp), intent(in), optional :: mb, mb_goal ! baryon mass in M_sun and its target, for Mb_goal
    real(wp) :: residual

    select case (trim(fix2))
    case ('J_goal')
      residual = j_goal / ang_mom - 1._wp
    case ('chi_goal')
      residual = chi / chi_goal - 1._wp
    case ('Mb_goal')
      if (.not. (present(mb) .and. present(mb_goal))) error stop "fix2_residual: Mb_goal needs the baryon mass"
      residual = mb / mb_goal - 1._wp
    case default
      error stop "fix2_residual: unknown FIX2"
    end select
  end function fix2_residual

  subroutine to_solver_coord_rp(rr, x)
    real(wp), intent(in)  :: rr
    real(wp), intent(out) :: x
    real(wp) :: rc
    ! A spherical start has no finite logit, so it starts from 0.999; rotating models are not clamped from above.
    rc = max(1.e-3_wp, merge(rr, 1._wp - 1.e-3_wp, rr < 1._wp))
    x  = log(rc / (1._wp - rc))
  end subroutine to_solver_coord_rp

  subroutine from_solver_coord_rp(x, rr)
    real(wp), intent(in)  :: x
    real(wp), intent(out) :: rr
    rr = 1._wp / (1._wp + exp(-x))
  end subroutine from_solver_coord_rp

  subroutine clamp_step_rp(delta, er)
    real(wp), intent(inout) :: delta
    real(wp), intent(in)    :: er
    real(wp) :: cap
    cap = min(RR_CAP, 0.1_wp + 0.4_wp * max(0._wp, 1._wp - er))
    delta = max(-cap, min(delta, cap))
  end subroutine clamp_step_rp

  subroutine line_search_rp(x_current, F_current, delta_x, hc, evaluate_func, final_delta, J_est, success)
    use shoot_solver_1d_types_mod, only: evaluation_function_1d
    real(wp), intent(in)    :: x_current, F_current, delta_x, hc
    real(wp), intent(out)   :: final_delta
    procedure(evaluation_function_1d) :: evaluate_func
    real(wp), intent(in), optional :: J_est
    logical, intent(out), optional :: success

    integer, parameter :: max_iter = 15
    real(wp), parameter :: TAU = 0.5_wp, C1 = 1.e-4
    real(wp) :: alpha, x_trial, F_trial, rr_trial, rho0_tmp, ee_tmp
    real(wp) :: rr_base, phi_old, phi_new, slope0
    integer :: i
    logical :: ok

    alpha = 1._wp
    final_delta = delta_x
    phi_old = 0.5_wp * F_current**2
    ok = .false.
    call from_solver_coord_rp(x_current, rr_base)

    if (abs(delta_x) < 1.e-12_wp) then
      final_delta = delta_x
      if (present(success)) success = .true.
      return
    end if

    if (present(J_est)) then
      slope0 = F_current * J_est * delta_x
    else
      slope0 = -abs(F_current * delta_x)
    end if
    if (slope0 >= 0._wp) slope0 = -abs(F_current * delta_x)

    do i = 1, max_iter
      x_trial = x_current + alpha * delta_x
      call from_solver_coord_rp(x_trial, rr_trial)
      call evaluate_func(rr_trial, hc, F_trial, rho0_tmp, ee_tmp)

      phi_new = 0.5_wp * F_trial**2
      if (phi_new <= phi_old + c1 * alpha * slope0) then
        ok = .true.
        exit
      end if
      alpha = alpha * tau
    end do

    final_delta = alpha * delta_x
    call evaluate_func(rr_base, hc, F_trial, rho0_tmp, ee_tmp)
    if (present(success)) success = ok
  end subroutine line_search_rp

end module shoot_solver_1d_r_ratio_mod

module shoot_solver_1d_r_ratio_helpers_mod
  use precision_mod, only: wp
  use analysis_mod, only: mass_radius
  use eos_mod, only: n0_at_h, e_at_h
  use para_mod, only: wp, h_center, r_ratio, ang_mom, chi, J_goal, chi_goal, FIX2, mass_0, MSUN, Mb_goal
  use shoot_solver_1d_types_mod, only: newton_state_1d, evaluation_function_1d
  use shoot_solver_1d_r_ratio_mod, only: fix2_residual, from_solver_coord_rp, to_solver_coord_rp
  use rotation_solver_mod, only: rotation_solver
  implicit none
contains
  subroutine evaluate_solution_rp(rr, hc, F, rho0, ee)
    real(wp), intent(in)  :: rr, hc
    real(wp), intent(out) :: F, rho0, ee

    r_ratio  = rr
    h_center = hc

    call rotation_solver
    call mass_radius

    rho0 = n0_at_h(h_center)
    ee   = e_at_h (h_center)

    F = fix2_residual(FIX2, ang_mom, chi, J_goal, chi_goal, mass_0/MSUN, Mb_goal)
  end subroutine evaluate_solution_rp

  subroutine build_jacobian_rp(state, x, F, rr, hc, rho0, ee, reuse_base)
    type(newton_state_1d), intent(inout) :: state
    real(wp), intent(in)    :: x
    real(wp), intent(inout) :: F
    real(wp), intent(inout) :: rr
    real(wp), intent(in)    :: hc
    real(wp), intent(out)   :: rho0, ee
    logical, intent(in), optional :: reuse_base
    real(wp), parameter :: RR_MIN = 1.e-3_wp, RR_MAX = 1._wp - 1.e-3_wp, RR_FD_STEP = 2.e-3_wp
    real(wp) :: xm, xp, Fm, Fp, rho_tmp, ee_tmp, rr_m, rr_p

    rr = max(rr_min, min(rr, rr_max))
    rr_m = max(rr_min, rr - rr_fd_step)
    rr_p = min(rr_max, rr + rr_fd_step)

    if (rr_m < rr .and. rr_p > rr) then
      call to_solver_coord_rp(rr_m, xm)
      call to_solver_coord_rp(rr_p, xp)
      call evaluate_solution_rp(rr_m, hc, Fm, rho_tmp, ee_tmp)
      call evaluate_solution_rp(rr_p, hc, Fp, rho_tmp, ee_tmp)
      state%J = (Fp - Fm) / (xp - xm)
    else if (rr_p > rr) then
      call to_solver_coord_rp(rr_p, xp)
      call evaluate_solution_rp(rr_p, hc, Fp, rho_tmp, ee_tmp)
      state%J = (Fp - F) / (xp - x)
    else
      call to_solver_coord_rp(rr_m, xm)
      call evaluate_solution_rp(rr_m, hc, Fm, rho_tmp, ee_tmp)
      state%J = (F - Fm) / (x - xm)
    end if

    state%has_jacobian = .true.
    state%has_prev     = .false.

    call from_solver_coord_rp(x, rr)
    if (.not. (present(reuse_base) .and. reuse_base)) then
      call evaluate_solution_rp(rr, hc, F, rho0, ee)
    end if
  end subroutine build_jacobian_rp

end module shoot_solver_1d_r_ratio_helpers_mod
