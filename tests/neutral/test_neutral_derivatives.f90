program test_neutral_derivatives
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, SMAX, DS, DM, r_ratio, angular_collocation, s_gp, mu, &
    D_mu, D_mu_t, D2_mu, w_mu
  use grid_mod, only: make_grid
  use spin_derivatives_mod, only: deriv_m_sub, deriv_m_field
  use test_utils, only: assert_true, assert_near, test_summary
  implicit none
  real(wp), allocatable :: f(:,:), df(:,:), expected(:,:), legacy(:,:)
  integer :: n, collocation, i, degree

  SDIV = 5
  DS = SMAX/real(SDIV-1,wp)
  do n = 3, 9, 6
    MDIV = n
    DM = 1._wp/real(MDIV-1,wp)
    degree = merge(1,4,n == 3)
    do collocation = 1, 3
      angular_collocation = collocation
      allocate(s_gp(SDIV), mu(MDIV), D_mu(MDIV,MDIV), D_mu_t(MDIV,MDIV), &
        D2_mu(MDIV,MDIV), w_mu(MDIV), source=0._wp)
      call make_grid
      allocate(f(SDIV,MDIV), df(SDIV,MDIV), expected(SDIV,MDIV), legacy(SDIV,MDIV))
      do i = 1, SDIV
        f(i,:) = (1._wp + s_gp(i))*mu**degree
        expected(i,:) = (1._wp + s_gp(i))*real(degree,wp)*mu**(degree-1)
      end do
      r_ratio = 1._wp
      call deriv_m_sub(f,legacy)
      call assert_true('equilibrium spherical shortcut preserved', all(legacy == 0._wp))
      call deriv_m_field(f,df)
      call assert_true('finite perturbation derivative', all(ieee_is_finite(df)))
      call assert_near('nonradial field on spherical star', 0._wp, maxval(abs(df-expected)), 2.e-12_wp)
      r_ratio = 0.7_wp
      call deriv_m_sub(f,legacy)
      call assert_true('rotating equilibrium uses identical stencil', all(legacy == df))
      deallocate(f,df,expected,legacy)
      deallocate(s_gp,mu,D_mu,D_mu_t,D2_mu,w_mu)
    end do
  end do
  call test_summary('test_neutral_derivatives')
end program test_neutral_derivatives
