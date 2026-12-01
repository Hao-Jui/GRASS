module neutral_result_mod
  use precision_mod, only: wp
  implicit none
  private
  integer, parameter, public :: NEUTRAL_OK = 0, NEUTRAL_BAD_INPUT = 1, &
    NEUTRAL_M0_DEFERRED = 2, NEUTRAL_NOT_READY = 3, NEUTRAL_LINEAR_FAILURE = 4, &
    NEUTRAL_BRANCH_LOST = 5, NEUTRAL_DEGENERATE = 6, NEUTRAL_COMPLEX_BRANCH = 7
  public :: projected_mode, smooth_eos_table

  type projected_mode
    integer :: status = NEUTRAL_NOT_READY
    real(wp) :: residual = huge(1._wp)
    real(wp) :: null_residual = huge(1._wp)
    real(wp) :: singular_ratio = huge(1._wp)
    real(wp) :: overlap = 0._wp
    real(wp), allocatable :: coefficients(:), delta_U(:)
    real(wp), allocatable :: candidate_values(:), candidate_overlaps(:)
  end type projected_mode

contains

  ! The m=0 solvers differentiate and project through c_s^2 and lose accuracy on a loaded table
  ! whose dp/de changes by more than 10 % between adjacent intervals (a piecewise polytrope;
  ! records/neutral/m0_rotating_realistic_diagnosis.md). Callers warn, they do not refuse.
  logical function smooth_eos_table()
    use para_mod, only: log_e, log_p
    use eos_mod, only: stiffness_jump
    smooth_eos_table = .false.
    if (allocated(log_e)) smooth_eos_table = stiffness_jump(exp(log_e), exp(log_p)) <= 0.1_wp
  end function smooth_eos_table
end module neutral_result_mod
