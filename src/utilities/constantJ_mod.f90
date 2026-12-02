module constantJ_mod
  implicit none
contains

! Sequence of fixed angular momentum J_goal: h_center is sampled upward from the
! starting model and r_ratio is shot (SHOOT_FIX2_RP) to J_goal at each sample.
! Row: e_c [g/cm^3], r_ratio, M, M_b [M_sun], J, J_goal/J - 1, Omega_e/2pi [Hz], areal R [km].
subroutine constantJ
  use eos_mod, only: e_at_h
  use para_mod, only: wp, h_center, r_ratio, mass, mass_0, ang_mom, J_goal, &
                      Omega_e, r_circ, KAPPA, MSUN, C, KSCALE, pi, &
                      shooting, SHOOT_FIX2_RP, FIX2
  use shoot_mod, only: shoot_single
  use starting_model_mod, only: initialize_starting_model
  implicit none
  integer, parameter :: MAX_MODELS = 400
  real(wp), parameter :: H_STEP = 1.005_wp
  integer :: it
  real(wp) :: mass_0_prev

  shooting = SHOOT_FIX2_RP; FIX2 = "J_goal"
  call initialize_starting_model()
  r_ratio = min(r_ratio, 0.95_wp)

  mass_0_prev = 0._wp
  do it = 1, MAX_MODELS
    call shoot_single()
    write(*,"(A,I5,8es18.9)") "constJ:", it, e_at_h(h_center)/(C*C*KSCALE), r_ratio, &
      mass/MSUN, mass_0/MSUN, ang_mom, J_goal/ang_mom - 1._wp, &
      Omega_e*(C/sqrt(KAPPA))/(2._wp*pi), r_circ/1.e5_wp
    if (r_circ/1.e5_wp > 3.e1_wp) exit
    if (mass_0 < mass_0_prev) exit ! one model past the maximum baryon mass
    mass_0_prev = mass_0
    h_center = h_center * H_STEP
  end do
end subroutine constantJ

end module constantJ_mod
