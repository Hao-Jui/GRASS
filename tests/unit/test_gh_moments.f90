program test_gh_moments
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_nan
  use precision_mod, only: wp
  use gh_moments_mod, only: compute_gh_moments
  implicit none
  integer, parameter :: n = 1601
  real(wp) :: s(n), rho(n,3), omega(n,3), gamma(n,3)
  real(wp) :: moments(3), spread(3), coefficients(7), expected(7)
  real(wp) :: re, mass, m, a, chi, radius, nan, inf
  real(wp), parameter :: stellar(7) = [1._wp, .5_wp, 2._wp, -3._wp, -.2_wp, .01_wp, -.4_wp]
  real(wp), parameter :: spins(5) = [-.9_wp, -.3_wp, 0._wp, .3_wp, .9_wp]
  integer :: power, radial_power, spin, i, k, nodes, count, status

  nan = ieee_value(0._wp, ieee_quiet_nan)
  inf = ieee_value(0._wp, ieee_positive_inf)
  count = n
  do power = 1, 8
    if (power /= 1 .and. power /= 2 .and. power /= 8) cycle
    radial_power = power
    do spin = 1, size(spins)
      re = 1.9_wp; mass = .73_wp
      m = 1.3_wp; chi = spins(spin); a = m*chi
      expected = [m, m*a, 2._wp*m*a*a/3._wp, -8._wp*m*a**4/35._wp, &
        -(m*m-a*a)/4._wp, 0._wp, -4._wp*m*a**3/15._wp]
      call fixture(expected)
      call require(run() == 0, 'Kerr extraction status')
      call close(moments(1), -m*a*a, 'Kerr M2 including sign')
      call close(moments(2), -m*a*a*a, 'Kerr S3 including stored r_e')
      call close(moments(3), m*a**4, 'Kerr M4 cancellations')
      do k = 1, 7
        call close(coefficients(k), expected(k), 'Kerr coefficient')
      end do
      call require(all(spread < 2.e-10_wp), 'exact polynomial spread')
      re = re*7._wp; mass = mass*7._wp
      call require(run() == 0, 'unit rescaling status')
      call close(moments(1), -m*a*a, 'unit rescaling')
    end do
  end do

  re = 1.9_wp; mass = .73_wp; radial_power = 1
  call fixture(stellar)
  call require(run() == 0, 'general extraction')
  call close(moments(1), -31._wp/15._wp, 'general M2')
  call close(moments(2), -33._wp/50._wp, 'general S3')
  call close(moments(3), 2893._wp/750._wp, 'general M4 including B2')
  do i = 2, n-1
    radius = s(i)/(1._wp-s(i))
    rho(i,2) = rho(i,2)*(1._wp+1._wp/radius**4)
  end do
  status = run()
  call require(status == 0 .and. spread(1) > 1.e-7_wp, 'fit sensitivity detects truncation')
  call require(run(lo=0._wp) == 1, 'invalid inner radius')
  call require(run(hi=20._wp) == 1, 'diagnostic window must exist')
  call require(run(degree=0) == 1, 'degree below boundary')
  call require(run(degree=9) == 1, 'degree above boundary')
  call require(run(degree=1) == 0, 'minimum degree')
  call require(run(degree=8) == 0, 'maximum degree including sensitivity fit')
  radial_power = 0; call require(run() == 1, 'power below boundary')
  radial_power = 9; call require(run() == 1, 'power above boundary')
  radial_power = 1
  mass = 0._wp; call require(run() == 1, 'zero mass')
  mass = -1._wp; call require(run() == 1, 'negative mass')
  mass = inf; call require(run() == 1, 'infinite mass')
  mass = .73_wp; re = nan; call require(run() == 1, 'NaN radius')
  re = 0._wp; call require(run() == 1, 'zero radius')
  re = 1.9_wp
  count = 0; call require(run() == 1, 'empty input')
  count = 1; call require(run() == 2, 'scalar input insufficient')
  count = n
  call require(run(lo=700._wp,hi=1500._wp) == 2, 'sparse outer window')
  s(51) = nan; call require(run() == 1, 'NaN coordinate')
  s(51) = s(50); call require(run() == 1, 'duplicate coordinate')
  s(51) = -1._wp; call require(run() == 1, 'negative coordinate')
  s(51) = 2._wp; call require(run() == 1, 'coordinate above boundary')
  call fixture(stellar)
  rho(1501,1) = inf; call require(run() == 4, 'infinite selected coefficient')
  rho(1501,1) = nan; call require(run() == 4, 'NaN selected coefficient')
  call require(all(ieee_is_nan(moments)) .and. all(ieee_is_nan(spread)) &
    .and. all(ieee_is_nan(coefficients)), 'failure cannot retain old outputs')

  call fixture(stellar)
  count = 10
  do i = 1, 9
    s(i) = .955_wp+(i-1)*epsilon(0._wp)
  end do
  s(10) = .98_wp
  call require(run() == 3, 'rank-deficient fit')
  count = n
  call fixture(stellar)
  status = compute_gh_moments(s, rho(:n-1,:), omega, gamma, 1, re, mass, &
    10._wp, 80._wp, 3, moments, spread, coefficients, nodes)
  call require(status == 1, 'mismatched radial shape')
  status = compute_gh_moments(s, rho, omega(:,:2), gamma, 1, re, mass, &
    10._wp, 80._wp, 3, moments, spread, coefficients, nodes)
  call require(status == 1, 'missing angular coefficients')
  print *, 'PASS: Kerr/Schwarzschild, signs, B2, units, fit sensitivity, invalid inputs, shapes and rank failure'

contains
  subroutine fixture(c)
    real(wp), intent(in) :: c(7)
    real(wp) :: pi, rm, tail, r
    integer :: index
    pi = acos(-1._wp)
    rho = 0._wp; omega = 0._wp; gamma = 0._wp
    do index = 1, n
      s(index) = real(index-1,wp)/(n-1)
      if (index == 1 .or. index == n) cycle
      r = (s(index)/(1._wp-s(index)))**radial_power
      rm = r*re/mass
      tail = 1._wp+.2_wp/r-.15_wp/(r*r)+.07_wp/(r*r*r)
      rho(index,1) = 2._wp*c(1)*tail/rm
      omega(index,2) = 4._wp*c(2)*tail*re/(mass*rm**3)
      rho(index,2) = -2._wp*c(3)*tail/rm**3
      rho(index,3) = -2._wp*c(4)*tail/rm**5
      gamma(index,2) = -pi*c(5)*tail/(2._wp*rm*rm)
      gamma(index,3) = -3._wp*pi*c(6)*tail/(2._wp*rm**4)
      omega(index,3) = 12._wp*c(7)*tail*re/(mass*rm**5)
    end do
  end subroutine fixture

  integer function run(lo, hi, degree) result(code)
    real(wp), intent(in), optional :: lo, hi
    integer, intent(in), optional :: degree
    real(wp) :: lower, upper
    integer :: order
    lower = 10._wp; upper = 80._wp; order = 3
    if (present(lo)) lower = lo
    if (present(hi)) upper = hi
    if (present(degree)) order = degree
    code = compute_gh_moments(s(:count), rho(:count,:), omega(:count,:), gamma(:count,:), &
      radial_power, re, mass, lower, upper, order, moments, spread, coefficients, nodes)
  end function run

  subroutine require(condition, message)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: message
    if (.not. condition) then
      print *, 'FAIL: ', message
      error stop 1
    end if
  end subroutine require

  subroutine close(actual, expected_value, message)
    real(wp), intent(in) :: actual, expected_value
    character(len=*), intent(in) :: message
    call require(abs(actual-expected_value) < 2.e-10_wp*(1._wp+abs(expected_value)), message)
  end subroutine close
end program test_gh_moments
