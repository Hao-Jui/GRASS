module constantJ_mod
  implicit none
contains

! Sequence of fixed angular momentum J_goal: a two-parameter shoot (SHOOT_2D) finds the
! start model with J_goal and mass max(M_START, sqrt(J_goal/CHI_START)), i.e. spin parameter
! J/M^2 <= CHI_START, so that it exists for every J_goal; from it h_center is sampled upward and r_ratio is
! shot (SHOOT_FIX2_RP) to J_goal at each sample. J_goal = 0 is the static sequence: the start model
! is shot in h_center alone and every sample is solved at r_ratio = 1.
! Row: e_c [g/cm^3], r_ratio, M, M_b [M_sun], J, J_goal/J - 1 (J itself when J_goal = 0), Omega_e/2pi [Hz], areal R [km].
subroutine constantJ
  use eos_mod, only: e_at_h
  use para_mod, only: wp, h_center, r_ratio, mass, mass_0, ang_mom, J_goal, &
                      Omega_e, r_circ, KAPPA, MSUN, C, KSCALE, pi, &
                      shooting, SHOOT_FIX1_HC, SHOOT_FIX2_RP, SHOOT_2D, FIX1, FIX2, M_goal
  use analysis_mod, only: solution_properties
  use rotation_solver_mod, only: rotation_solver
  use shoot_mod, only: shoot_single, shoot_v2
  use starting_model_mod, only: initialize_starting_model
  implicit none
  integer, parameter :: MAX_MODELS = 1000
  real(wp), parameter :: H_STEP = 1.005_wp, M_START = 0.8_wp, CHI_START = 0.5_wp
  real(wp), parameter :: PAST_MAXIMUM = 0.997_wp ! the sweep ends this far below the maximum baryon mass
  integer :: it
  real(wp) :: mass_0_max, j_miss
  logical :: static

  static = J_goal == 0._wp
  FIX1 = "M_goal"; M_goal = max(M_START, sqrt(J_goal/CHI_START)); FIX2 = "J_goal"
  if (static) then
    shooting = SHOOT_FIX1_HC
    call initialize_starting_model()
    r_ratio = 1._wp
    call shoot_single()
  else
    shooting = SHOOT_2D
    call shoot_v2 ! allocates the two-parameter Newton state
  end if
  shooting = SHOOT_FIX2_RP

  mass_0_max = 0._wp
  do it = 1, MAX_MODELS
    if (static) then
      call rotation_solver; call solution_properties
      j_miss = ang_mom
    else
      call shoot_single()
      j_miss = J_goal/ang_mom - 1._wp
    end if
    write(*,"(A,I5,8es18.9)") "constJ:", it, e_at_h(h_center)/(C*C*KSCALE), r_ratio, &
      mass/MSUN, mass_0/MSUN, ang_mom, j_miss, &
      Omega_e*(C/sqrt(KAPPA))/(2._wp*pi), r_circ/1.e5_wp
    if (r_circ/1.e5_wp > 3.e1_wp) exit
    mass_0_max = max(mass_0_max, mass_0)
    if (mass_0 < PAST_MAXIMUM*mass_0_max) exit
    h_center = h_center * H_STEP
  end do
end subroutine constantJ

end module constantJ_mod
