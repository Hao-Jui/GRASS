program test_neutral_derivatives
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, r_ratio, angular_collocation, s_gp, mu, sound_speed, &
    initialize_theory, allocate_fields, deallocate_fields
  use grid_mod, only: make_grid
  use spin_derivatives_mod, only: deriv_m_sub, deriv_m_field
  use test_utils, only: assert_true, assert_near, max_or_nan, test_summary
  implicit none
  real(wp), allocatable :: f(:,:), df(:,:), expected(:,:), legacy(:,:)
  integer :: n, collocation, i, degree

  SDIV = 5
  do n = 3, 9, 6
    MDIV = n
    degree = merge(1,4,n == 3)
    do collocation = 1, 3
      angular_collocation = collocation
      call initialize_theory()
      call assert_true('sound speed initialized to zero', all(sound_speed == 0._wp))
      sound_speed = 1._wp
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
      call assert_near('nonradial field on spherical star', 0._wp, max_or_nan([abs(df-expected)]), 2.e-12_wp)
      r_ratio = 0.7_wp
      call deriv_m_sub(f,legacy)
      call assert_true('rotating equilibrium uses identical stencil', all(legacy == df))
      deallocate(f,df,expected,legacy)
    end do
  end do
  SDIV = 7
  call allocate_fields()
  call assert_true('sound speed follows resized radial grid', size(sound_speed) == SDIV)
  call assert_true('resized sound speed initialized to zero', all(sound_speed == 0._wp))
  call deallocate_fields()
  call assert_true('sound speed released by cleanup', .not. allocated(sound_speed))
  call deallocate_fields()
  call assert_true('repeated cleanup is safe', .not. allocated(sound_speed))
  call test_summary('test_neutral_derivatives')
end program test_neutral_derivatives
