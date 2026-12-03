program test_shoot_fix2_rp
  use precision_mod, only: wp
  use shoot_solver_1d_hc_mod, only: solve_linear_1d
  use shoot_solver_1d_r_ratio_mod, only: fix2_residual
  use test_utils
  implicit none

  real(wp) :: delta, residual
  logical :: solved

  residual = fix2_residual('chi_goal', 2._wp, 0.6_wp, 1.5_wp, 0.5_wp)
  call assert_near('chi residual', 0.2_wp, residual, 1.e-14_wp)
  solved = solve_linear_1d(-1._wp, -residual, delta)
  call assert_true('high chi step solved', solved)
  call assert_true('high chi increases rp', delta > 0._wp)

  residual = fix2_residual('chi_goal', 2._wp, 0.4_wp, 1.5_wp, 0.5_wp)
  solved = solve_linear_1d(-1._wp, -residual, delta)
  call assert_true('low chi step solved', solved)
  call assert_true('low chi decreases rp', delta < 0._wp)
  call assert_near('chi target residual is zero', 0._wp, &
      fix2_residual('chi_goal', 2._wp, 0.5_wp, 1.5_wp, 0.5_wp), 1.e-14_wp)

  residual = fix2_residual('J_goal', 2._wp, 0.6_wp, 1.5_wp, 0.5_wp)
  call assert_near('J residual', -0.25_wp, residual, 1.e-14_wp)
  solved = solve_linear_1d(1._wp, -residual, delta)
  call assert_true('high J step solved', solved)
  call assert_true('high J increases rp', delta > 0._wp)

  residual = fix2_residual('J_goal', 1._wp, 0.6_wp, 1.5_wp, 0.5_wp)
  solved = solve_linear_1d(1._wp, -residual, delta)
  call assert_true('low J step solved', solved)
  call assert_true('low J decreases rp', delta < 0._wp)
  call assert_near('J target residual is zero', 0._wp, &
      fix2_residual('J_goal', 1.5_wp, 0.6_wp, 1.5_wp, 0.5_wp), 1.e-14_wp)

  call assert_near('Mb residual', 0.05_wp, &
      fix2_residual('Mb_goal', 1._wp, 0.6_wp, 1.5_wp, 0.5_wp, 2.1_wp, 2._wp), 1.e-14_wp)

  call test_summary('test_shoot_fix2_rp')
end program test_shoot_fix2_rp
