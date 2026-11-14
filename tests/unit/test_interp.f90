program test_interp
  use precision_mod, only: wp
  use test_utils
  use toolkit_mod, only: interp
  implicit none

  integer, parameter :: N = 400
  real(wp) :: xp(N), yp(N), xb, yb, h
  integer :: i
  real(wp), parameter :: tol_jitter = 1.0e-4_wp, tol_uniform = 1.0e-8_wp

  ! -----------------------------------------------------------------
  ! Test 1: TOV-like samples. The first two cells are equal, later cells
  ! alternate 6 and 5 sub-steps, so the grid is not uniform end to end.
  ! Equispaced weights on these nodes are accurate to ~1e-5, not to rounding.
  ! -----------------------------------------------------------------
  h = 3.0_wp / (6.0_wp * real(N, wp))
  xp(1) = 0.0_wp
  do i = 2, N
    xp(i) = xp(i-1) + merge(6.0_wp, merge(5.0_wp, 6.0_wp, mod(i, 2) == 0), i <= 3) * h
  end do
  yp = sin(xp)
  do i = 1, 5
    xb = xp(N) - (real(i, wp) - 0.5_wp) * (xp(N) - xp(N-1))
    call interp(xp, yp, N, xb, yb)
    call assert_near("TOV-like nodes near the surface " // char(48+i), sin(xb), yb, tol_jitter)
  end do

  ! -----------------------------------------------------------------
  ! Test 2: uniform grid that does not start at zero.
  ! -----------------------------------------------------------------
  h = 0.02_wp
  do i = 1, N
    xp(i) = 1.0_wp + real(i - 1, wp) * h
  end do
  yp = sin(5.0_wp * xp)
  do i = 1, 5
    xb = 1.37_wp + real(i, wp) * 1.3_wp
    call interp(xp, yp, N, xb, yb)
    call assert_near("offset uniform grid " // char(48+i), sin(5.0_wp * xb), yb, tol_uniform)
  end do

  ! -----------------------------------------------------------------
  ! Test 3: uniform grid from zero (the s-grid layout).
  ! -----------------------------------------------------------------
  do i = 1, N
    xp(i) = real(i - 1, wp) * h
  end do
  yp = sin(5.0_wp * xp)
  do i = 1, 5
    xb = 0.37_wp + real(i, wp) * 1.3_wp
    call interp(xp, yp, N, xb, yb)
    call assert_near("uniform grid from zero " // char(48+i), sin(5.0_wp * xb), yb, tol_uniform)
  end do

  call test_summary("interp")
end program test_interp
