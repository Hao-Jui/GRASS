program test_neutral_trial_functions
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite
  use precision_mod, only: wp
  use trial_functions_mod, only: make_trial_functions
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_M0_DEFERRED
  use test_utils, only: assert_true, assert_near, test_summary
  implicit none
  real(wp) :: r(3), mu(5), seed, expected
  real(wp), allocatable :: delta_U(:,:,:)
  integer :: m, i, j, status

  r = [0._wp,0.5_wp,1._wp]
  mu = [-1._wp,-0.5_wp,0._wp,0.5_wp,1._wp]
  do m = 2, 5
    call make_trial_functions(m, 1, 1, r, mu, delta_U, status)
    call assert_true('trial status', status == NEUTRAL_OK)
    call assert_true('trial shape', all(shape(delta_U) == [3,5,4]))
    call assert_true('finite trial functions', all(ieee_is_finite(delta_U)))
    do j = 1, 5
      do i = 1, 3
        seed = r(i)**m * (1._wp - mu(j)**2)**(0.5_wp*real(m,wp))
        call assert_near('sectoral seed', seed, delta_U(i,j,1), 1.e-13_wp)
        call assert_near('radial extension', seed*r(i)**2, delta_U(i,j,2), 1.e-13_wp)
        expected = seed*r(i)**2 * real(2*m+1,wp)/2._wp * (real(2*m+3,wp)*mu(j)**2 - 1._wp)
        call assert_near('angular extension', expected, delta_U(i,j,3), 1.e-13_wp)
      end do
    end do
    call assert_true('regular centre', all(delta_U(1,:,:) == 0._wp))
    call assert_true('regular axes', all(delta_U(:,[1,5],:) == 0._wp))
    call assert_true('even equatorial parity', all(delta_U(:,2,:) == delta_U(:,4,:)))
  end do
  call make_trial_functions(2, 0, 0, r(3:3), mu(3:3), delta_U, status)
  call assert_true('scalar grid', status == NEUTRAL_OK .and. size(delta_U) == 1)
  call assert_near('unit equatorial seed', 1._wp, delta_U(1,1,1), 1.e-14_wp)
  call make_trial_functions(0, 0, 0, r, mu, delta_U, status)
  call assert_true('m=0 deferred and stale output cleared', status == NEUTRAL_M0_DEFERRED .and. .not. allocated(delta_U))
  call make_trial_functions(1, 0, 0, r, mu, delta_U, status)
  call assert_true('unsupported branch', status == NEUTRAL_BAD_INPUT)
  call make_trial_functions(2, -1, 0, r, mu, delta_U, status)
  call assert_true('negative trial order', status == NEUTRAL_BAD_INPUT)
  call make_trial_functions(2, huge(1), 0, r, mu, delta_U, status)
  call assert_true('trial count overflow', status == NEUTRAL_BAD_INPUT)
  call make_trial_functions(2, 0, 0, r(:0), mu, delta_U, status)
  call assert_true('empty radial grid', status == NEUTRAL_BAD_INPUT)
  call make_trial_functions(2, 0, 0, r, mu(:0), delta_U, status)
  call assert_true('empty angular grid', status == NEUTRAL_BAD_INPUT)
  r(1) = -1._wp
  call make_trial_functions(2, 0, 0, r, mu, delta_U, status)
  call assert_true('negative radius', status == NEUTRAL_BAD_INPUT)
  r(1) = ieee_value(0._wp,ieee_quiet_nan)
  call make_trial_functions(2, 0, 0, r, mu, delta_U, status)
  call assert_true('NaN radius', status == NEUTRAL_BAD_INPUT)
  r(1) = ieee_value(0._wp,ieee_positive_inf)
  call make_trial_functions(2, 0, 0, r, mu, delta_U, status)
  call assert_true('infinite radius', status == NEUTRAL_BAD_INPUT)
  r(1) = 0._wp
  mu(1) = -1._wp - 1.e-12_wp
  call make_trial_functions(2, 0, 0, r, mu, delta_U, status)
  call assert_true('outside angular domain', status == NEUTRAL_BAD_INPUT)
  call test_summary('test_neutral_trial_functions')
end program test_neutral_trial_functions
