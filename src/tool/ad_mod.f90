module ad_mod
  use precision_mod, only: wp
  implicit none
  private
  public :: dual, dual_const, dual_var

  ! Value and directional derivative carried across interpolation interfaces.
  type :: dual
    real(wp) :: val
    real(wp) :: der
  end type dual

contains

  pure function dual_const(x) result(d)
    real(wp), intent(in) :: x
    type(dual) :: d
    d%val = x
    d%der = 0._wp
  end function dual_const

  pure function dual_var(x) result(d)
    real(wp), intent(in) :: x
    type(dual) :: d
    d%val = x
    d%der = 1._wp
  end function dual_var
end module ad_mod
