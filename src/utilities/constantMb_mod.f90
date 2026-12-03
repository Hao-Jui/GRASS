module constantMb_mod
  implicit none
contains

! Sequence of fixed baryon mass Mb_goal in order of increasing central density. The start model
! has the panel's r_ratio (h_center shot to Mb_goal, SHOOT_FIX1_HC); from it h_center is
! sampled downward, then from the same start model upward, and r_ratio is shot
! (SHOOT_FIX2_RP) to Mb_goal at each sample. h_center is the parameter because r_ratio and J
! both turn around at the instability point of a supramassive sequence.
! The downward leg ends near mass shedding. The upward leg ends at the static model when the
! next sample would need r_ratio > 1, or past the minimum of J (the turning point at fixed
! baryon mass) when there is no static model.
! Row: e_c [g/cm^3], r_ratio, M, M_b [M_sun], J, M_b/Mb_goal - 1, Omega_e/2pi [Hz],
! areal R [km]. Rows are printed as they are solved and written to Cont/constant_Mb.dat.
subroutine constantMb
  use constantJ_mod, only: sequence_row, write_sequence
  use para_mod, only: wp, h_center, r_ratio, mass_0, ang_mom, Mb_goal, Omega_e, Omega_K, r_circ, &
                      KAPPA, MSUN, C, shooting, SHOOT_FIX1_HC, SHOOT_FIX2_RP, FIX1, FIX2
  use shoot_mod, only: shoot_single
  use starting_model_mod, only: initialize_starting_model
  implicit none
  integer, parameter :: MAX_MODELS = 1000
  real(wp), parameter :: H_STEP = 1.005_wp
  real(wp), parameter :: KEPLER_FRACTION = 0.95_wp ! a leg ends above this Omega_e/Omega_K
  real(wp), parameter :: PAST_MINIMUM = 1.003_wp ! the upward leg ends this far above the minimum J
  real(wp), allocatable :: rows(:,:)
  real(wp) :: r_ratio_seed
  integer :: n_rows, n_down

  FIX1 = "Mb_goal"; FIX2 = "Mb_goal"
  allocate(rows(8, 2*MAX_MODELS))
  n_rows = 0
  r_ratio_seed = r_ratio
  call start_model()
  call sweep(1._wp/H_STEP)
  n_down = n_rows
  if (r_ratio_seed < 1._wp) then ! a static start model is itself the high-density end
    call start_model()
    h_center = h_center * H_STEP ! the start model is already a row of the downward leg
    call sweep(H_STEP)
  end if
  call write_sequence("Cont/constant_Mb.dat", "Mb miss", rows, n_down, n_rows)

contains

  subroutine start_model()
    shooting = SHOOT_FIX1_HC
    r_ratio = r_ratio_seed ! the same cold start each time
    call initialize_starting_model()
    call shoot_single()
    shooting = SHOOT_FIX2_RP
  end subroutine start_model

  subroutine add_row()
    n_rows = n_rows + 1
    rows(:,n_rows) = sequence_row(mass_0/MSUN/Mb_goal - 1._wp)
    write(*,"(A,I5,8es18.9)") "constMb:", n_rows, rows(:,n_rows)
  end subroutine add_row

  subroutine sweep(h_factor)
    real(wp), intent(in) :: h_factor
    integer :: it
    real(wp) :: j_min, r_ratio_prev

    j_min = huge(1._wp)
    r_ratio_prev = r_ratio
    r_ratio = min(r_ratio, 0.99_wp) ! the axis-ratio shoot cannot start on the sphere
    do it = 1, MAX_MODELS
      call shoot_single()
      call add_row()
      if (r_circ/1.e5_wp > 3.e1_wp) exit
      if (Omega_e*(C/sqrt(KAPPA)) > KEPLER_FRACTION*Omega_K) exit
      if (h_factor > 1._wp) then
        j_min = min(j_min, ang_mom)
        if (ang_mom > PAST_MINIMUM*j_min) exit
        ! 1 - r_ratio is linear in h_center near the static model: stop before a sample beyond it.
        if (r_ratio + 1.5_wp*(r_ratio - r_ratio_prev) > 1._wp) then
          shooting = SHOOT_FIX1_HC
          r_ratio = 1._wp
          call shoot_single()
          call add_row()
          exit
        end if
      end if
      r_ratio_prev = r_ratio
      h_center = h_center * h_factor
    end do
  end subroutine sweep
end subroutine constantMb

end module constantMb_mod
