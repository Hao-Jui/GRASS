! Disposable driver of the IL math study (records/qnm/il_math_study.md); not production, not a test.
! il_study <namelist> <mode> [file]   modes: taylor <roots file> | reflect | symmetry
! Background set-up copied from tests/qnm/test_potential_qnm.f90:95-110,644-697.
program il_study
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, &
    neutral_equilibrium_tol, mass_0, initialize_theory, Omega_e, MSUN, FIX1, Mb_goal, SHOOT_FIX1_HC, ACCURACY
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use shoot_mod, only: shoot_single
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use neutral_result_mod, only: NEUTRAL_OK
  use qnm_mode_mod, only: smallest_qnm_eigenvalue
  use potential_qnm_mod, only: potential_qnm_setup, prepare_potential_qnm, evaluate_potential_qnm
  use study_clock_mod, only: study_report, study_skip_jet5
  implicit none
  complex(wp), parameter :: ii = (0._wp, 1._wp)
  integer :: n_mu = 8, j_max = 8, k_max = 1, m_mode = 2
  real(wp) :: background_energy = 2.0e15_wp, baryon_mass_goal = 0._wp, axis = 1._wp
  real(wp) :: frequencies(8) = 0._wp
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file, roots_file
  character(len=16) :: mode
  type(potential_qnm_setup) :: setup
  integer :: unit, ios
  namelist /il_study_input/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, n_mu, &
    j_max, k_max, m_mode, baryon_mass_goal, axis, frequencies

  call get_command_argument(1, parameter_file)
  call get_command_argument(2, mode)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read')
  read(unit, nml=il_study_input); close(unit)
  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = equation_of_state
  call initialize_theory()
  timing = .false.
  shooting = SHOOT_2D; FIX2 = 'neutral'
  call loadEos
  e_center = background_energy*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  call make_grid
  call GridTrig
  r_ratio = 1._wp
  call sphere
  call rotation_solver
  if (baryon_mass_goal > 0._wp) call fix_baryon_mass()
  if (axis < 1._wp) call equilibrium(axis)
  write(*,'(A,A,3I5,F8.4,3ES20.12)') 'STUDY_INPUT eos SDIV MDIV n_mu axis Omega_e r_e Mb: ', trim(equation_of_state), SDIV, &
    MDIV, n_mu, axis, Omega_e, r_e, mass_0/MSUN
  call prepare_potential_qnm(m_mode, SDIV, n_mu, j_max, k_max, setup)
  if (setup%status /= NEUTRAL_OK) error stop 'il_study: setup refused'
  call study_report('setup')
  select case (trim(mode))
  case ('taylor')
    call get_command_argument(3, roots_file)
    call taylor_check()
  case ('reflect')
    call reflect_check()
  case ('symmetry')
    call symmetry_check()
  case ('nested')
    call nested_check()
  case ('jet5')
    call jet5_check()
  case default
    error stop 'il_study: unknown mode'
  end select
  call study_report('end')

contains

  subroutine equilibrium(target)
    real(wp), intent(in) :: target
    real(wp) :: start
    integer :: k, n_steps
    start = r_ratio
    n_steps = max(1, ceiling(abs(start-target)/0.04_wp))
    do k = 1, n_steps
      r_ratio = merge(target, start+(target-start)*real(k, wp)/real(n_steps, wp), k == n_steps)
      if (baryon_mass_goal > 0._wp) then
        call fix_baryon_mass()
      else
        call rotation_solver
      end if
    end do
  end subroutine equilibrium

  subroutine fix_baryon_mass()
    real(wp) :: error
    integer :: pass
    do pass = 1, 3
      shooting = SHOOT_FIX1_HC; FIX1 = 'Mb_goal'; Mb_goal = baryon_mass_goal
      call shoot_single()
      shooting = SHOOT_2D; FIX2 = 'neutral'; output = .false.
      call rotation_solver
      error = mass_0/MSUN/baryon_mass_goal-1._wp
      if (abs(error) <= ACCURACY) return
    end do
    error stop 'il_study: baryon mass goal not reached'
  end subroutine fix_baryon_mass

  real(wp) function gap(a, b)
    complex(wp), intent(in) :: a(:,:), b(:,:)
    gap = sqrt(sum(abs(a-b)**2))/sqrt(sum(abs(b)**2))
  end function gap

  ! Root of the smallest eigenvalue of T(omega) = S1 + dl dS + dl^2/2 d2S (order 2) or S1 + dl dS (order 1),
  ! dl = i (omega - omega1), by Newton with the slope from the left and right vectors.
  subroutine model_root(omega1, S1, dS, d2S, order, root, status)
    complex(wp), intent(in) :: omega1, S1(:,:), dS(:,:), d2S(:,:)
    integer, intent(in) :: order
    complex(wp), intent(out) :: root
    integer, intent(out) :: status
    complex(wp) :: T(setup%nt,setup%nt), dT(setup%nt,setup%nt), mu, dl, slope, step
    complex(wp) :: x(setup%nt), y(setup%nt)
    real(wp) :: isolation
    integer :: it
    root = omega1
    do it = 1, 12
      dl = ii*(root-omega1)
      T = S1+dl*dS; dT = dS
      if (order == 2) then
        T = T+0.5_wp*dl*dl*d2S; dT = dT+dl*d2S
      end if
      call smallest_qnm_eigenvalue(T, setup%gram, mu, x, isolation, status, left_vector=y)
      if (status /= NEUTRAL_OK) return
      slope = ii*dot_product(y, matmul(dT, x))/dot_product(y, matmul(setup%gram, x))
      step = mu/slope
      root = root-step
      if (abs(step) <= 1.e-16_wp*abs(root)) exit
    end do
  end subroutine model_root

  ! Per root: reference by exact-slope Newton to stagnation; then for each offset one evaluation with S, S', S''
  ! at omega1 and the Taylor pencils at the reference against the true pencil there.
  subroutine taylor_check()
    real(wp), parameter :: offsets(5) = [1.e-9_wp, 1.e-8_wp, 1.e-7_wp, 1.e-6_wp, 1.e-4_wp]
    complex(wp), allocatable :: S0(:,:), S1(:,:), dS(:,:), d2S(:,:)
    complex(wp) :: omega, value, slope, step, omega1, dl, root1, root2
    real(wp) :: re, im, best
    integer :: status, it, k, st1, st2, n_lu
    open(newunit=unit, file=trim(roots_file), status='old', action='read')
    do
      read(unit, *, iostat=ios) re, im
      if (ios /= 0) exit
      omega = cmplx(re, im, wp); best = huge(1._wp)
      do it = 1, 6
        call evaluate_potential_qnm(setup, omega, value, status, value_domega=slope)
        if (status /= NEUTRAL_OK) exit
        step = value/slope
        write(*,'(A,I3,5ES25.16)') 'STUDY_POLISH', it, omega, value, abs(step)/abs(omega)
        if (abs(step) >= best) exit
        best = abs(step); omega = omega-step
        if (abs(step) <= 1.e-15_wp*abs(omega)) exit
      end do
      if (status /= NEUTRAL_OK) then
        write(*,'(A,2ES25.16,I4)') 'STUDY_TAYLOR_REFUSED', re, im, status
        cycle
      end if
      call evaluate_potential_qnm(setup, omega, value, status, pencil=S0, pencil_only=.true., factorizations=n_lu)
      write(*,'(A,2ES25.16,I3)') 'STUDY_REFERENCE', omega, n_lu
      do k = 1, size(offsets)
        omega1 = omega*(1._wp+offsets(k)*cmplx(0.8_wp, 0.6_wp, wp))
        if (aimag(omega1) == 0._wp) omega1 = omega1+ii*tiny(1._wp)
        call evaluate_potential_qnm(setup, omega1, value, status, pencil=S1, pencil_dlambda=dS, pencil_dlambda2=d2S, &
          pencil_only=.true.)
        if (status /= NEUTRAL_OK) cycle
        dl = ii*(omega-omega1)
        call model_root(omega1, S1, dS, d2S, 1, root1, st1)
        call model_root(omega1, S1, dS, d2S, 2, root2, st2)
        write(*,'(A,2ES25.16,ES10.2,2ES11.3,2I2,4ES11.3)') 'STUDY_TAYLOR', omega, offsets(k), gap(S1+dl*dS, S0), &
          gap(S1+dl*dS+0.5_wp*dl*dl*d2S, S0), st1, st2, real(root1-omega, wp), aimag(root1-omega), &
          real(root2-omega, wp), aimag(root2-omega)
      end do
    end do
    close(unit)
  end subroutine taylor_check

  ! S_m(omega) against -conj(S_m(-conj omega)) (the reflected survey callback) and against an independent -m setup.
  subroutine reflect_check()
    type(potential_qnm_setup) :: minus
    complex(wp), allocatable :: S(:,:), R(:,:), N(:,:)
    complex(wp) :: omega, value
    integer :: k, status, sr, sn
    call prepare_potential_qnm(-m_mode, SDIV, n_mu, j_max, k_max, minus)
    do k = 1, size(frequencies)
      if (frequencies(k) == 0._wp) cycle
      omega = cmplx(frequencies(k), 1.e-4_wp*frequencies(k), wp)
      call evaluate_potential_qnm(setup, omega, value, status, pencil=S, pencil_only=.true.)
      call evaluate_potential_qnm(setup, -conjg(omega), value, sr, pencil=R, pencil_only=.true.)
      call evaluate_potential_qnm(minus, omega, value, sn, pencil=N, pencil_only=.true.)
      if (status /= NEUTRAL_OK .or. sr /= NEUTRAL_OK .or. sn /= NEUTRAL_OK) then
        write(*,'(A,ES12.4,3I4)') 'STUDY_REFLECT_REFUSED', frequencies(k), status, sr, sn
        cycle
      end if
      write(*,'(A,2ES12.4,A,3ES11.3)') 'STUDY_REFLECT Omega_e, omega', Omega_e, frequencies(k), &
        '  gaps: -conj(S_m(-conj w)) vs S_m(w); S_-m(w) vs S_m(w); S_-m(w) vs -conj(S_m(-conj w))', &
        gap(-conjg(R), S), gap(N, S), gap(N, -conjg(R))
    end do
  end subroutine reflect_check

  ! The pencil of the trial set (j_max-2, k_max) against the matching principal submatrix of the (j_max, k_max) pencil.
  subroutine nested_check()
    type(potential_qnm_setup) :: small
    complex(wp), allocatable :: S(:,:), R(:,:)
    integer, allocatable :: pick(:)
    complex(wp) :: omega, value
    integer :: k, j, status, ss
    call prepare_potential_qnm(m_mode, SDIV, n_mu, j_max-2, k_max, small)
    allocate(pick(0))
    do k = 0, k_max
      pick = [pick, (k*(j_max+1)+j, j = 1, j_max-1)]
    end do
    write(*,'(A,ES11.3)') 'STUDY_NESTED Gram gap ', maxval(abs(small%gram-setup%gram(pick,pick)))/maxval(abs(small%gram))
    do k = 1, size(frequencies)
      if (frequencies(k) == 0._wp) cycle
      omega = cmplx(frequencies(k), 1.e-4_wp*frequencies(k), wp)
      call evaluate_potential_qnm(setup, omega, value, status, pencil=S, pencil_only=.true.)
      call evaluate_potential_qnm(small, omega, value, ss, pencil=R, pencil_only=.true.)
      if (status /= NEUTRAL_OK .or. ss /= NEUTRAL_OK) cycle
      write(*,'(A,ES12.4,A,ES11.3)') 'STUDY_NESTED omega', frequencies(k), '  sub-pencil gap (rel. Frobenius) ', gap(S(pick,pick), R)
    end do
  end subroutine nested_check

  ! Pencil with the mixed-jet products skipped at nodes whose mixed node block is roundoff, against the full assembly.
  subroutine jet5_check()
    complex(wp), allocatable :: S(:,:), R(:,:)
    complex(wp) :: omega, value, mu_full
    integer :: k, status, ss
    do k = 1, size(frequencies)
      if (frequencies(k) == 0._wp) cycle
      omega = cmplx(frequencies(k), 1.e-4_wp*frequencies(k), wp)
      study_skip_jet5 = .false.
      call evaluate_potential_qnm(setup, omega, value, status, pencil=S, pencil_only=.true.)
      call study_report('full')
      study_skip_jet5 = .true.
      call evaluate_potential_qnm(setup, omega, value, ss, pencil=R, pencil_only=.true.)
      call study_report('skip')
      if (status /= NEUTRAL_OK .or. ss /= NEUTRAL_OK) cycle
      write(*,'(A,ES12.4,A,ES11.3)') 'STUDY_JET5_PENCIL omega', frequencies(k), '  gap skip vs full (rel. Frobenius) ', gap(R, S)
    end do
    study_skip_jet5 = .false.
  end subroutine jet5_check

  ! Complex-symmetry of S and Hermitian / symmetric defect of the Cowling pencil D at (near-)real omega.
  subroutine symmetry_check()
    complex(wp), allocatable :: S(:,:), D(:,:)
    complex(wp) :: omega, value
    integer :: k, status, sd
    do k = 1, size(frequencies)
      if (frequencies(k) == 0._wp) cycle
      omega = cmplx(frequencies(k), 0._wp, wp)
      call evaluate_potential_qnm(setup, omega, value, status, pencil=S, pencil_only=.true.)
      call evaluate_potential_qnm(setup, omega, value, sd, cowling=.true., pencil=D, pencil_only=.true.)
      if (status /= NEUTRAL_OK .or. sd /= NEUTRAL_OK) then
        write(*,'(A,ES12.4,2I4)') 'STUDY_SYMMETRY_REFUSED', frequencies(k), status, sd
        cycle
      end if
      write(*,'(A,ES12.4,A,5ES11.3)') 'STUDY_SYMMETRY omega', frequencies(k), &
        '  |S-S^T|, |S-S^H|, |D-D^T|, |D-D^H|, |Im D| (rel. Frobenius)', gap(transpose(S), S), &
        gap(conjg(transpose(S)), S), gap(transpose(D), D), gap(conjg(transpose(D)), D), &
        sqrt(sum(aimag(D)**2))/sqrt(sum(abs(D)**2))
    end do
  end subroutine symmetry_check
end program il_study
