module d02pcf_test_rhs
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use precision_mod, only: wp
  implicit none
  integer :: calls = 0
  integer, parameter :: CALL_LIMIT = 20000000
  real(wp) :: wall = huge(1._wp)
contains
  subroutine count_call()
    calls = calls + 1
    if (calls > CALL_LIMIT) error stop "test_d02pcf: integrator does not terminate"
  end subroutine count_call

  subroutine decay(t, y, dy)
    real(wp), intent(in) :: t, y(:)
    real(wp), intent(out) :: dy(:)
    call count_call()
    dy = -y + 0._wp * t
  end subroutine decay

  ! Fine up to the wall, NaN beyond it, in the last component only.
  subroutine nan_beyond_wall(t, y, dy)
    real(wp), intent(in) :: t, y(:)
    real(wp), intent(out) :: dy(:)
    call count_call()
    dy = 1._wp + 0._wp * y
    if (t > wall) dy(size(dy)) = ieee_value(t, ieee_quiet_nan)
  end subroutine nan_beyond_wall

  subroutine infinite_beyond_wall(t, y, dy)
    real(wp), intent(in) :: t, y(:)
    real(wp), intent(out) :: dy(:)
    call count_call()
    dy = 1._wp + 0._wp * y
    if (t > wall) dy = ieee_value(t, ieee_positive_inf)
  end subroutine infinite_beyond_wall

  ! Defined only near the exact solution: a step that is too large has NaN stages, a smaller one does not.
  subroutine narrow_domain(t, y, dy)
    real(wp), intent(in) :: t, y(:)
    real(wp), intent(out) :: dy(:)
    call count_call()
    dy = -y
    if (abs(y(1) - exp(-t)) > 0.02_wp) dy = ieee_value(t, ieee_quiet_nan)
  end subroutine narrow_domain

  ! NaN only at the evaluation that follows the last accepted step.
  subroutine nan_after_last_step(t, y, dy)
    real(wp), intent(in) :: t, y(:)
    real(wp), intent(out) :: dy(:)
    call count_call()
    dy = 1._wp + 0._wp * (y + t)
    if (calls >= 7) dy = ieee_value(t, ieee_quiet_nan)
  end subroutine nan_after_last_step
end module d02pcf_test_rhs

program test_d02pcf
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
  use precision_mod, only: wp
  use nag_compat_mod, only: d02pcf, nag_ode_rhs
  use d02pcf_test_rhs
  use test_utils
  implicit none
  real(wp) :: nan, inf, y(2), t
  integer :: flag, steps

  nan = ieee_value(1._wp, ieee_quiet_nan); inf = ieee_value(1._wp, ieee_positive_inf)

  call integrate(decay, 1._wp, 0._wp, 5._wp)
  call assert_true('finite forward: success', flag == 2)
  ! assert_rel_near passes a NaN, so values are compared through assert_true
  call assert_true('finite forward: exp(-5)', abs(y(1)/exp(-5._wp) - 1._wp) < 1.e-6_wp)
  call integrate(decay, exp(-5._wp), 5._wp, 0._wp)
  call assert_true('finite backward: success', flag == 2)
  call assert_true('finite backward: 1', abs(y(1) - 1._wp) < 1.e-6_wp)
  call integrate(decay, 1._wp, 2._wp, 2._wp)
  call assert_true('zero interval: success', flag == 2 .and. steps == 0)

  call integrate(narrow_domain, 1._wp, 0._wp, 10._wp)
  call assert_true('NaN trial stage is retried: success', flag == 2)
  call assert_true('NaN trial stage is retried: exp(-10)', abs(y(1)/exp(-10._wp) - 1._wp) < 1.e-3_wp)

  wall = 0.5_wp
  call integrate(nan_beyond_wall, 0._wp, 0._wp, 1._wp)
  call assert_true('NaN stage: refused', flag == 6)
  call assert_true('NaN stage: last good state kept', t <= wall .and. all(ieee_is_finite(y)))
  call integrate(infinite_beyond_wall, 0._wp, 0._wp, 1._wp)
  call assert_true('infinite stage: refused', flag == 6 .and. all(ieee_is_finite(y)))
  wall = -1._wp
  call integrate(nan_beyond_wall, 0._wp, 0._wp, 1._wp)
  call assert_true('NaN first slope: refused', flag == 6 .and. all(ieee_is_finite(y)))
  call integrate(nan_beyond_wall, 0._wp, 0._wp, 0._wp)
  call assert_true('zero interval, NaN slope: refused', flag == 6)
  call integrate(nan_beyond_wall, 0._wp, 0._wp, 1.e300_wp)
  call assert_true('NaN slope over a huge interval: refused', flag == 6)
  wall = 1.e6_wp + 0.5_wp
  call integrate(nan_beyond_wall, 0._wp, 1.e6_wp, 1.e6_wp + 1._wp)
  call assert_true('NaN where the step is below the spacing of t: refused', flag /= 2)
  call integrate(nan_after_last_step, 0._wp, 0._wp, 1.e-6_wp)
  call assert_true('NaN slope at tout: refused', flag == 6)

  call integrate(decay, nan, 0._wp, 1._wp)
  call assert_true('NaN y: bad input', flag == 8 .and. steps == 0)
  call integrate(decay, inf, 0._wp, 1._wp)
  call assert_true('infinite y: bad input', flag == 8)
  call integrate(decay, 1._wp, nan, 1._wp)
  call assert_true('NaN t: bad input', flag == 8 .and. steps == 0)
  call integrate(decay, 1._wp, 0._wp, nan)
  call assert_true('NaN tout: bad input', flag == 8)
  call integrate(decay, 1._wp, 0._wp, inf)
  call assert_true('infinite tout: bad input', flag == 8)
  call integrate(decay, 1._wp, -inf, 0._wp)
  call assert_true('infinite t: bad input', flag == 8)
  call integrate(decay, 1._wp, -huge(1._wp), huge(1._wp))
  call assert_true('interval that overflows: bad input', flag == 8)

  call test_summary('d02pcf')
contains
  subroutine integrate(f, y0, t0, t1)
    procedure(nag_ode_rhs) :: f
    real(wp), intent(in) :: y0, t0, t1
    real(wp) :: yp(2), relerr, abserr

    calls = 0
    y = y0; t = t0; yp = 0._wp; flag = 1; steps = -1
    relerr = 1.e-9_wp; abserr = 1.e-12_wp
    call d02pcf(f, 2, y, yp, t, t1, relerr, abserr, flag, steps, .false.)
  end subroutine integrate
end program test_d02pcf
