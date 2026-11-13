module neutral_constraint_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_BAD_INPUT, NEUTRAL_M0_DEFERRED, NEUTRAL_NOT_READY
  implicit none
  private
  public :: neutral_request_status, require_neutral_solver, evaluate_neutral_constraint

contains

  integer function neutral_request_status() result(status)
    use para_mod, only: neutral_m, active_theory, THEORY_GR, model_family, MODEL_NS, &
      solver_type, shooting, SHOOT_2D, SHOOT_FIX2_RP

    status = NEUTRAL_M0_DEFERRED
    if (neutral_m == 0) return
    status = NEUTRAL_BAD_INPUT
    if (neutral_m < 2 .or. neutral_m > 5) return
    if (active_theory /= THEORY_GR .or. model_family /= MODEL_NS) return
    if (trim(solver_type) /= 'uniform') return
    if (shooting /= SHOOT_2D .and. shooting /= SHOOT_FIX2_RP) return
    ! Trial/projection kernels do not yet supply a verified metric BVP.
    status = NEUTRAL_NOT_READY
  end function neutral_request_status

  subroutine require_neutral_solver()
    use, intrinsic :: iso_fortran_env, only: error_unit
    integer :: status

    status = neutral_request_status()
    select case (status)
    case (NEUTRAL_M0_DEFERRED)
      write(error_unit,'(A)') 'neutral: m=0 implementation is deferred'
    case (NEUTRAL_NOT_READY)
      write(error_unit,'(A)') 'neutral: Einstein-fluid metric BVP is not implemented'
    case default
      write(error_unit,'(A)') 'neutral: requires GR, uniform NS, m=2..5 and SHOOT_2D or SHOOT_FIX2_RP'
    end select
    error stop 'Neutral constraint unavailable'
  end subroutine require_neutral_solver

  subroutine evaluate_neutral_constraint(residual)
    real(wp), intent(out) :: residual

    residual = ieee_value(0._wp,ieee_quiet_nan)
    call require_neutral_solver()
  end subroutine evaluate_neutral_constraint
end module neutral_constraint_mod
