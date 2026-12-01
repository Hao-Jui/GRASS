program test_brent
  use precision_mod, only: wp
  use test_utils
  use brent_mod
  implicit none

  real(wp) :: result_val
  logical :: found
  real(wp), parameter :: tol_root = 1.0e-8_wp
  real(wp), parameter :: tol_assert = 1.0e-6_wp
  real(wp), parameter :: tiny_root = 0.50000012345678901_wp

  ! -----------------------------------------------------------------
  ! Test 1: f(x) = x - 2, root at x = 2.
  ! Initial guess = 3.0; scale_up = 1.2, scale_down = 1.1.
  ! After iter 1: a = 3.6, b = 3.0/1.1 ≈ 2.727 => both positive.
  ! After several iters b shrinks below 2 and a grows above 2, bracketing.
  ! -----------------------------------------------------------------
  call brent_core(3.0_wp, 1.2_wp, 1.1_wp, tol_root, result_val, linear_residual)
  call assert_near("root of x-2", 2.0_wp, result_val, tol_assert)
  call assert_true("root of x-2 is near 2", abs(result_val - 2.0_wp) < tol_assert)

  ! -----------------------------------------------------------------
  ! Test 2: f(x) = x^2 - 9, positive root at x = 3.
  ! Initial guess = 5.0; as b shrinks below 3 and a stays above 3 the
  ! root is bracketed.
  ! -----------------------------------------------------------------
  call brent_core(5.0_wp, 1.1_wp, 1.1_wp, tol_root, result_val, quadratic_residual)
  call assert_near("root of x^2-9", 3.0_wp, result_val, tol_assert)
  call assert_true("root of x^2-9 is near 3", abs(result_val - 3.0_wp) < tol_assert)

  ! -----------------------------------------------------------------
  ! Test 3: f(x) = (x - 0.5)(x - 0.504), guess 0.500625 inside the dip
  ! (the surface search near mass shedding). The first pair a = 0.50563,
  ! b = 0.49567 straddles both roots with equal signs; f(guess) < 0 gives
  ! [b, guess] and the root below the guess, x = 0.5.
  ! -----------------------------------------------------------------
  call brent_core(0.500625_wp, 1.01_wp, 1.01_wp, 1.e-12_wp, result_val, dip_residual)
  call assert_near("root below a guess inside a dip", 0.5_wp, result_val, tol_assert)

  call brent_core(0.502_wp, 1.01_wp, 1.01_wp, 1.e-12_wp, result_val, dip_residual, &
    bracket=[0.499_wp,0.502_wp])
  call assert_near("first root in the supplied bracket", 0.5_wp, result_val, 2.e-12_wp)
  call brent_core(0.502_wp, 1.01_wp, 1.01_wp, 1.e-12_wp, result_val, dip_residual, &
    found=found, bracket=[0.499_wp,0.505_wp])
  call assert_true("equal-sign supplied bracket is refused", .not. found)
  call brent_core(0.502_wp, 1.01_wp, 1.01_wp, 0._wp, result_val, dip_residual, &
    bracket=[0.499_wp,0.5_wp])
  call assert_true("exact zero at the supplied upper bound", result_val == 0.5_wp)

  ! -----------------------------------------------------------------
  ! Tests 4-5: tol = 1e-12 is honoured without relative_tol, for a steep
  ! residual atan(1e9 (x - r)) (the old 1e-8 relative floor gave 7.4e-9) and
  ! for a tiny-scale residual 1e-17 (x - r) (the old |f| < eps exit gave 4.9e-3).
  ! -----------------------------------------------------------------
  call brent_core(0.4999_wp, 1.01_wp, 1.01_wp, 1.e-12_wp, result_val, steep_residual)
  call assert_near("tol 1e-12 on a steep residual", tiny_root, result_val, 2.e-12_wp)
  call brent_core(0.4999_wp, 1.01_wp, 1.01_wp, 1.e-12_wp, result_val, small_residual)
  call assert_near("tol 1e-12 on a 1e-17-scale residual", tiny_root, result_val, 2.e-12_wp)

  call test_summary("brent_mod")

contains

  subroutine linear_residual(x, fx)
    real(wp), intent(in)  :: x
    real(wp), intent(out) :: fx
    fx = x - 2.0_wp
  end subroutine linear_residual

  subroutine quadratic_residual(x, fx)
    real(wp), intent(in)  :: x
    real(wp), intent(out) :: fx
    fx = x**2 - 9.0_wp
  end subroutine quadratic_residual

  subroutine dip_residual(x, fx)
    real(wp), intent(in)  :: x
    real(wp), intent(out) :: fx
    fx = (x - 0.5_wp)*(x - 0.504_wp)
  end subroutine dip_residual

  subroutine steep_residual(x, fx)
    real(wp), intent(in)  :: x
    real(wp), intent(out) :: fx
    fx = atan(1.e9_wp*(x - tiny_root))
  end subroutine steep_residual

  subroutine small_residual(x, fx)
    real(wp), intent(in)  :: x
    real(wp), intent(out) :: fx
    fx = 1.e-17_wp*(x - tiny_root)
  end subroutine small_residual

end program test_brent
