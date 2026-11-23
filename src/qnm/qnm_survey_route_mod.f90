module qnm_survey_route_mod
  use para_mod, only: wp, pi, KAPPA, C, SURROGATE_RATIONAL, SURROGATE_LOEWNER
  implicit none
  private
  public :: qnm_survey_route
  real(wp), parameter, public :: quasiradial_omega_per_hz = 2._wp*pi*sqrt(KAPPA)/C

contains

  logical function qnm_survey_route(choice, loewner) result(valid)
    integer, intent(in) :: choice
    logical, intent(out) :: loewner

    valid = choice == SURROGATE_RATIONAL .or. choice == SURROGATE_LOEWNER
    loewner = choice == SURROGATE_LOEWNER
    if (.not. valid) write(*,'(A,I0)') 'QNM_SURROGATE invalid choice ', choice
  end function qnm_survey_route
end module qnm_survey_route_mod
