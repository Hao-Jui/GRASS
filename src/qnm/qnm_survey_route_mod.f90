module qnm_survey_route_mod
  use para_mod, only: SURROGATE_RATIONAL, SURROGATE_LOEWNER
  implicit none
  private
  public :: qnm_survey_route

contains

  logical function qnm_survey_route(choice, loewner) result(valid)
    integer, intent(in) :: choice
    logical, intent(out) :: loewner

    valid = .true.
    loewner = choice == SURROGATE_LOEWNER
    select case (choice)
    case (SURROGATE_RATIONAL)
      write(*,'(A)') 'QNM_SURROGATE rational'
    case (SURROGATE_LOEWNER)
      write(*,'(A)') 'QNM_SURROGATE Loewner'
    case default
      write(*,'(A,I0)') 'QNM_SURROGATE invalid choice ', choice
      valid = .false.
    end select
  end function qnm_survey_route
end module qnm_survey_route_mod
