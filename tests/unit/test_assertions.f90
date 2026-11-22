! Checks the assertion helpers themselves, so it keeps its own count and does not judge through them.
program test_assertions
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use, intrinsic :: iso_fortran_env, only: int64
  use precision_mod, only: wp
  use test_utils, only: assert_near, assert_rel_near, max_or_nan, n_fail
  implicit none
  real(wp) :: nan, inf
  integer :: n_right = 0, n_wrong = 0

  nan = ieee_value(1._wp, ieee_quiet_nan); inf = ieee_value(1._wp, ieee_positive_inf)

  call both('NaN actual',                   1._wp,          nan,    1.e-9_wp, .false.)
  call both('NaN expected',                   nan,        1._wp,    1.e-9_wp, .false.)
  call both('NaN against NaN',                nan,          nan,    1.e-9_wp, .false.)
  call both('NaN tolerance',                1._wp,        1._wp,         nan, .false.)
  call both('NaN actual, zero expected',    0._wp,          nan,    1.e-9_wp, .false.)
  call both('infinite actual',              1._wp,          inf,    1.e-9_wp, .false.)
  call both('infinite expected',              inf,        1._wp,    1.e-9_wp, .false.)
  call both('equal infinities',               inf,          inf,    1.e-9_wp, .false.)
  call both('opposite infinities',           -inf,          inf,    1.e-9_wp, .false.)
  call both('infinite tolerance',           1._wp,        2._wp,         inf, .false.)
  call both('outside the tolerance',        1._wp,      1.01_wp,    1.e-3_wp, .false.)
  call both('negative tolerance',           1._wp,        1._wp,   -1.e-9_wp, .false.)
  call both('equal, zero tolerance',        1._wp,        1._wp,       0._wp, .true.)
  call both('inside the tolerance',        -1._wp,   -1.0001_wp,    1.e-3_wp, .true.)
  call both('on the tolerance',             1._wp,       1.5_wp,      0.5_wp, .true.)
  call both('zero expected, small actual',  0._wp,    1.e-12_wp,    1.e-9_wp, .true.)
  call both('both zero',                    0._wp,        0._wp,       0._wp, .true.)

  ! max_or_nan of a bad list fails an upper bar and a lower bar alike.
  call unjudgeable('NaN first',  [nan, 1._wp, 2._wp])
  call unjudgeable('NaN inside', [1._wp, nan, 2._wp])
  call unjudgeable('NaN last',   [1._wp, 2._wp, nan])
  call unjudgeable('only NaN',   [nan, nan])
  call unjudgeable('NaN after an accumulator', [0._wp, nan])
  call unjudgeable('infinity',   [1._wp, inf])
  call unjudgeable('negative infinity', [1._wp, -inf])
  call unjudgeable('nothing to judge', [real(wp) ::])
  call same_as_maxval('three values',    [1._wp, 3._wp, 2._wp])
  call same_as_maxval('negative values', [-3._wp, -1._wp, -2._wp])
  call same_as_maxval('one value',       [0.25_wp])
  call same_as_maxval('largest double',  [0._wp, huge(1._wp)])

  write(*,'(A,I0,A,I0,A)') '  assertions: ', n_right, ' passed, ', n_wrong, ' failed'
  if (n_wrong > 0) error stop 'Assertion helpers are broken'
contains
  subroutine both(case, expected, actual, tol, passes)
    character(*), intent(in) :: case
    real(wp), intent(in) :: expected, actual, tol
    logical, intent(in) :: passes
    integer :: failures

    failures = n_fail
    call assert_near('deliberate: '//case, expected, actual, tol)
    call judge('assert_near, '//case, (n_fail == failures) .eqv. passes)
    failures = n_fail
    call assert_rel_near('deliberate: '//case, expected, actual, tol)
    call judge('assert_rel_near, '//case, (n_fail == failures) .eqv. passes)
  end subroutine both

  subroutine unjudgeable(case, values)
    character(*), intent(in) :: case
    real(wp), intent(in) :: values(:)
    real(wp) :: worst

    worst = max_or_nan(values)
    call judge('max_or_nan below a bar, '//case, .not. (worst <= 10._wp))
    call judge('max_or_nan above a bar, '//case, .not. (worst > 0.5_wp))
  end subroutine unjudgeable

  subroutine same_as_maxval(case, values)
    character(*), intent(in) :: case
    real(wp), intent(in) :: values(:)

    call judge('max_or_nan value, '//case, transfer(max_or_nan(values), 0_int64) == transfer(maxval(values), 0_int64))
  end subroutine same_as_maxval

  subroutine judge(case, right)
    character(*), intent(in) :: case
    logical, intent(in) :: right

    if (right) then
      n_right = n_right + 1
    else
      n_wrong = n_wrong + 1
      write(*,'(A,A)') '  WRONG: ', case
    end if
  end subroutine judge
end program test_assertions
