program test_gh_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use precision_mod, only: wp
  use para_mod, only: sphi, M2, S3, M4, gh_status, gh_nodes
  use gh_moments_mod, only: extract_gh_moments
  implicit none
  real(wp) :: s(1), rho(1,3), omega(1,3), gamma(1,3)
  s = 0._wp
  rho = 0._wp
  omega = 0._wp
  gamma = 0._wp
  allocate(sphi(1,1), source=1.e-20_wp)
  M2 = 1._wp
  S3 = 2._wp
  M4 = 3._wp
  call extract_gh_moments(s,rho,omega,gamma)
  if (gh_status /= 6 .or. gh_nodes /= 0) error stop 'nonzero scalar field accepted as vacuum GR'
  if (.not. all(ieee_is_nan([M2,S3,M4]))) error stop 'stale moments after scalar refusal'
  sphi = 0._wp
  call extract_gh_moments(s,rho,omega,gamma)
  if (gh_status /= 1) error stop 'zero mass accepted'
  if (.not. all(ieee_is_nan([M2,S3,M4]))) error stop 'stale moments after invalid input'
  deallocate(sphi)
  print *, 'PASS: GH binding clears stale values and refuses nonvacuum scalar data'
end program
