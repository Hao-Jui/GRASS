program test_interp
  use precision_mod, only: wp
  use test_utils
  use toolkit_mod, only: interp, interp_dual, interp_pt_dual, radial_interp_stencil, prepare_radial_stencil, complex_radial_value, &
    cell_cubic_maximum
  use ad_mod, only: dual, dual_var
  implicit none

  integer, parameter :: N = 400
  integer, parameter :: n_polynomial = 17
  real(wp) :: xp(N), yp(N), xb, yb, h
  integer :: i
  real(wp), parameter :: tol_jitter = 1.0e-4_wp, tol_uniform = 1.0e-8_wp
  real(wp), parameter :: tol_polynomial = 64._wp*epsilon(1._wp)
  real(wp) :: nodes(n_polynomial)
  complex(wp) :: samples(2,n_polynomial), interpolated
  type(radial_interp_stencil) :: stencil
  type(dual) :: slope, nearby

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

  ! -----------------------------------------------------------------
  ! Test 4: derivative of the interpolant exactly on a node (uniform grid of test 3).
  ! -----------------------------------------------------------------
  call interp_dual(xp, yp, N, dual_var(xp(200)), slope)
  call assert_near("dual value on a node", yp(200), slope%val, 0._wp)
  call assert_near("dual slope on a node", 5.0_wp*cos(5.0_wp*xp(200)), slope%der, tol_uniform)
  call interp_dual(xp, yp, N, dual_var(xp(200)+1.0e-9_wp), nearby)
  call assert_near("dual slope beside a node", 5.0_wp*cos(5.0_wp*(xp(200)+1.0e-9_wp)), nearby%der, tol_uniform)
  call interp(xp, yp, N, 0.373_wp, yb)
  call interp_dual(xp, yp, N, dual_var(0.373_wp), nearby)
  call assert_near("dual value equals interp off the nodes", yb, nearby%val, tol_polynomial)
  call assert_near("dual slope off the nodes", 5.0_wp*cos(5.0_wp*0.373_wp), nearby%der, tol_uniform)
  call interp_pt_dual(xp, yp, N, dual_var(xp(200)), slope)
  call assert_near("point dual slope on a node", 5.0_wp*cos(5.0_wp*xp(200)), slope%der, tol_uniform)

  nodes = [(real(i-1,wp)/32._wp, i = 1, n_polynomial)]
  samples(1,:) = 0._wp
  samples(2,:) = cmplx(nodes**8-nodes**3+2._wp*nodes, nodes**7+3._wp*nodes**2-nodes, wp)
  xb = 25._wp/64._wp
  call prepare_radial_stencil(nodes, n_polynomial, xb, stencil)
  interpolated = complex_radial_value(stencil, samples(2,:))
  call interp(nodes, real(samples(2,:),wp), n_polynomial, xb, yb)
  call assert_near("radial polynomial, scalar", xb**8-xb**3+2._wp*xb, yb, tol_polynomial)
  call assert_near("radial polynomial, strided complex real part", xb**8-xb**3+2._wp*xb, &
    real(interpolated,wp), tol_polynomial)
  call assert_near("radial polynomial, strided complex imaginary part", xb**7+3._wp*xb**2-xb, &
    aimag(interpolated), tol_polynomial)

  ! A cubic's maximum between the nodes is exact (the nodal maximum is 1.4e-5 below it).
  yp(:n_polynomial) = -(nodes-0.2537_wp)**2+0.5_wp*(nodes-0.2537_wp)**3
  call assert_near("cubic maximum between nodes", 0._wp, &
    cell_cubic_maximum(nodes, yp(:n_polynomial), maxloc(yp(:n_polynomial), 1)), tol_polynomial)

  call test_summary("interp")
end program test_interp
