module qnm_survey_route_mod
  use para_mod, only: wp, pi, KAPPA, C, SURROGATE_RATIONAL, SURROGATE_LOEWNER
  implicit none
  private
  public :: qnm_survey_route
  real(wp), parameter, public :: quasiradial_omega_per_hz = 2._wp*pi*sqrt(KAPPA)/C

  integer, parameter, public :: displacement_spherical_trials(2,2) = reshape([8, 0, 5, 0], [2, 2])
  integer, parameter, public :: displacement_rotating_trials(2,3) = reshape([5, 2, 5, 3, 7, 2], [2, 3])
  integer, parameter, public :: dirac_rotating_trials(2,2) = reshape([8, 2, 8, 1], [2, 2])

  integer, parameter, public :: potential_truncation_set(2) = [8, 1]
  integer, parameter, public :: potential_nested_set(2) = [6, 1]
  integer, parameter, public :: potential_spherical_trials(2,2) = &
    reshape([potential_truncation_set, potential_nested_set], [2, 2])
  integer, parameter, public :: potential_rotating_trials(2,3) = &
    reshape([potential_truncation_set, potential_nested_set, 8, 2], [2, 3])

contains

  logical function qnm_survey_route(choice, loewner) result(valid)
    integer, intent(in) :: choice
    logical, intent(out) :: loewner

    valid = choice == SURROGATE_RATIONAL .or. choice == SURROGATE_LOEWNER
    loewner = choice == SURROGATE_LOEWNER
    if (.not. valid) write(*,'(A,I0)') 'QNM_SURROGATE invalid choice ', choice
  end function qnm_survey_route
end module qnm_survey_route_mod
