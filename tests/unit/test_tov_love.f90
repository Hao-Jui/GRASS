program test_tov_love
  ! k2 of the nonrotating N=1 polytrope against wolfram/verify_static_tide_limit.wls
  ! (rows rhoc = 0.128 and 0.01 with K=1; epsilon_bar = rhoc + rhoc**2).
  use precision_mod, only: wp
  use test_utils
  use eos_mod, only: loadEos, p_at_e
  use para_mod, only: initialize_theory, active_theory, THEORY_GR, eos_file, &
                      RDIV, C, KSCALE, e_center, p_center
  use sphere_mod, only: TOV
  implicit none
  ! Density conversion of eos/Polytrope/make_gamma_tab.f90 (solar-mass units).
  real(wp), parameter :: polytrope_density_unit = 1.61930347e-18_wp, K_geo = 100._wp
  real(wp), parameter :: epsilon_bar(2) = [0.144384_wp, 0.0101_wp]
  real(wp), parameter :: compactness_ref(2) = [0.1460687094548638_wp, 1.8932588711522801e-2_wp]
  real(wp), parameter :: k2_ref(2) = [0.0738907404656207_wp, 0.2269636940437633_wp]
  real(wp), dimension(RDIV) :: r_is_gp, lambda_gp, nu_gp, e_d_gp
  real(wp) :: r_is_final, r_final, m_final, k2, surface_correction
  integer :: model, run

  active_theory = THEORY_GR
  eos_file = "neutral_N1_K100"
  call initialize_theory()
  call loadEos
  do model = 1, 2
    e_center = epsilon_bar(model)*C*C*KSCALE/(polytrope_density_unit*K_geo)
    p_center = p_at_e(e_center)
    do run = 1, 2
      call TOV(run, r_is_gp, lambda_gp, nu_gp, e_d_gp, r_is_final, r_final, m_final, k2, &
        surface_correction=surface_correction)
    enddo
    write(*,"(A,2es26.17)") "compactness, k2:", m_final/r_final, k2
    write(*,'(A,ES26.17)') 'TOV surface correction: ',surface_correction
    call assert_rel_near("compactness", compactness_ref(model), m_final/r_final, 1.e-3_wp)
    call assert_rel_near("k2", k2_ref(model), k2, 1.e-3_wp)
  enddo
  call test_summary("tov_love")
end program test_tov_love
