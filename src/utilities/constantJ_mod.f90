module constantJ_mod
  use para_mod, only: wp
  implicit none
contains

! The row of the model in memory; miss is the residual of the fixed quantity.
function sequence_row(miss) result(row)
  use eos_mod, only: e_at_h
  use para_mod, only: h_center, r_ratio, mass, mass_0, ang_mom, Omega_e, r_circ, KAPPA, MSUN, C, KSCALE, pi
  real(wp), intent(in) :: miss
  real(wp) :: row(8)

  row = [e_at_h(h_center)/(C*C*KSCALE), r_ratio, mass/MSUN, mass_0/MSUN, ang_mom, miss, &
    Omega_e*(C/sqrt(KAPPA))/(2._wp*pi), r_circ/1.e5_wp]
end function sequence_row

! Rows 1:n_first were solved away from the start model and are written in reverse, the rest as solved.
subroutine write_sequence(filename, miss_name, rows, n_first, n_rows)
  character(*), intent(in) :: filename, miss_name
  real(wp), intent(in) :: rows(:,:)
  integer, intent(in) :: n_first, n_rows
  integer :: i, unit

  open(newunit=unit, file=filename, status="replace", action="write")
  write(unit,"(A)") "# e_c [g/cm^3], r_ratio, M [M_sun], M_b [M_sun], J, " // miss_name // &
    ", Omega_e/2pi [Hz], areal R [km]"
  do i = n_first, 1, -1
    write(unit,"(8es18.9)") rows(:,i)
  end do
  do i = n_first+1, n_rows
    write(unit,"(8es18.9)") rows(:,i)
  end do
  close(unit)
end subroutine write_sequence

! Sequence of fixed angular momentum J_goal through the model of mass M_goal. A two-parameter
! shoot (SHOOT_2D) finds that start model; from it h_center is sampled downward, then from the
! same start model upward, and r_ratio is shot (SHOOT_FIX2_RP) to J_goal at each sample.
! J_goal = 0 is the static sequence: the start model is shot in h_center alone and every
! sample is solved at r_ratio = 1.
! The downward leg ends near mass shedding, the upward leg past the maximum baryon mass.
! Row: e_c [g/cm^3], r_ratio, M, M_b [M_sun], J, J_goal/J - 1 (J itself when J_goal = 0),
! Omega_e/2pi [Hz], areal R [km]. Rows are printed as they are solved and written in order of
! increasing e_c to Cont/constant_J.dat.
subroutine constantJ
  use analysis_mod, only: solution_properties
  use para_mod, only: h_center, r_ratio, mass_0, ang_mom, J_goal, &
                      Omega_e, Omega_K, r_circ, KAPPA, C, &
                      shooting, SHOOT_FIX1_HC, SHOOT_FIX2_RP, SHOOT_2D, FIX1, FIX2
  use rotation_solver_mod, only: rotation_solver
  use shoot_mod, only: shoot_single, shoot_v2
  use starting_model_mod, only: initialize_starting_model
  implicit none
  integer, parameter :: MAX_MODELS = 1000
  real(wp), parameter :: H_STEP = 1.025_wp
  real(wp), parameter :: PAST_MAXIMUM = 0.997_wp ! the upward leg ends this far below the maximum baryon mass
  real(wp), parameter :: KEPLER_FRACTION = 0.80_wp ! the downward leg ends above this Omega_e/Omega_K; one more step must still exist
  real(wp), allocatable :: rows(:,:)
  real(wp) :: r_ratio_seed
  integer :: n_rows, n_down
  logical :: static

  static = J_goal == 0._wp
  FIX1 = "M_goal"; FIX2 = "J_goal"
  allocate(rows(8, 2*MAX_MODELS))
  n_rows = 0
  r_ratio_seed = r_ratio
  call start_model()
  call sweep(1._wp/H_STEP)
  n_down = n_rows
  r_ratio = r_ratio_seed ! the same cold start as the first time, not the axis ratio near shedding
  call start_model()
  h_center = h_center * H_STEP ! the start model is already a row of the downward leg
  call sweep(H_STEP)

  call write_sequence("Cont/constant_J.dat", "J miss", rows, n_down, n_rows)

contains

  subroutine start_model()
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
  end subroutine start_model

  subroutine sweep(h_factor)
    real(wp), intent(in) :: h_factor
    integer :: it
    real(wp) :: mass_0_max, j_miss

    mass_0_max = 0._wp
    do it = 1, MAX_MODELS
      if (static) then
        call rotation_solver; call solution_properties
        j_miss = ang_mom
      else
        call shoot_single()
        j_miss = J_goal/ang_mom - 1._wp
      end if
      n_rows = n_rows + 1
      rows(:,n_rows) = sequence_row(j_miss)
      write(*,"(A,I5,8es18.9)") "constJ:", n_rows, rows(:,n_rows)
      if (r_circ/1.e5_wp > 3.e1_wp) exit
      mass_0_max = max(mass_0_max, mass_0)
      if (h_factor > 1._wp .and. mass_0 < PAST_MAXIMUM*mass_0_max) exit
      if (h_factor < 1._wp .and. Omega_e*(C/sqrt(KAPPA)) > KEPLER_FRACTION*Omega_K) exit
      h_center = h_center * h_factor
    end do
  end subroutine sweep
end subroutine constantJ

end module constantJ_mod
