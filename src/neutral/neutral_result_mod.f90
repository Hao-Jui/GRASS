module neutral_result_mod
  use precision_mod, only: wp
  implicit none
  private
  integer, parameter, public :: NEUTRAL_OK = 0, NEUTRAL_BAD_INPUT = 1, &
    NEUTRAL_M0_DEFERRED = 2, NEUTRAL_NOT_READY = 3, NEUTRAL_LINEAR_FAILURE = 4, &
    NEUTRAL_BRANCH_LOST = 5, NEUTRAL_DEGENERATE = 6, NEUTRAL_COMPLEX_BRANCH = 7
  public :: projected_mode, polytrope_table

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

  logical function polytrope_table()
    use para_mod, only: eos_file
    polytrope_table = eos_file(1:min(9, len(eos_file))) == 'neutral_N'
  end function polytrope_table
end module neutral_result_mod
