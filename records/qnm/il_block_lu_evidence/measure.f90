! Disposable driver. Background setup adapted from il_math_study_evidence/il_study.f90
! and tests/qnm/test_dirac_qnm.f90. Projection and eigenproblems use GRASS.
program measure
  use iso_fortran_env, only: int64, output_unit
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, disk_present, &
    eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, neutral_equilibrium_tol, mass_0, mass, &
    initialize_theory, Omega_e, MSUN, FIX1, Mb_goal, SHOOT_FIX1_HC, ACCURACY
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use shoot_mod, only: shoot_single
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use spin_workspace_mod, only: dif
  use neutral_result_mod, only: NEUTRAL_OK
  use potential_qnm_mod, only: potential_qnm_setup, prepare_potential_qnm, evaluate_potential_qnm
  use displacement_qnm_mod, only: displacement_qnm_survey_state, prepare_survey_trial, evaluate_displacement_survey_split, &
    displacement_qnm_setup, prepare_displacement_qnm, survey_displacement_background
  use dirac_qnm_mod, only: solve_dirac_qnm
  use miscellaneous_mod, only: quasiradial_omega_per_hz
  use qnm_mode_mod, only: smallest_qnm_eigenvalue
  use observe_mod, only: reset_observer, verify, dirac, wrong, captured_a, captured_b
  use observe_mod, only: census, production_calls, production_lus, production_checks, wall
  implicit none
  character(24) :: case_name
  real(wp) :: energy, axis, goal, condition
  real(wp), allocatable :: gram(:,:)
  type(potential_qnm_setup) :: il
  type(displacement_qnm_survey_state) :: displacement
  type(displacement_qnm_setup) :: dirac_setup
  integer :: status, k
  logical :: is_il
  complex(wp), allocatable :: frequencies(:)
  real(wp), parameter :: sphere_re(3) = [1.2_wp,3.5_wp,10.5_wp], displacement_re(3) = [0.39175_wp,3.8_wp,9.63086_wp]
  complex(wp), parameter :: sphere_omega(3) = cmplx(sphere_re,1.e-4_wp*sphere_re,wp)
  complex(wp), parameter :: rotating_omega(5) = [sphere_omega,(-1.96423_wp,5.40e-3_wp),cmplx(-2._wp,-2._wp*1.e-4_wp,wp)]
  complex(wp), parameter :: displacement_omega(3) = cmplx(displacement_re,1.e-4_wp*displacement_re,wp)

  call get_command_argument(1,case_name)
  SDIV = 401; MDIV = 41; neutral_equilibrium_tol = 1.e-12_wp
  eos_file = 'neutral_N1_K100'; energy = 2.e15_wp
  axis = 1._wp; goal = 0._wp
  is_il = .true.
  select case (trim(case_name))
  case ('known','sphere')
    frequencies = sphere_omega
  case ('mpa1')
    frequencies = rotating_omega
    eos_file = 'MPA1_SR'; energy = 1.e15_wp; axis = 0.88_wp; goal = 2._wp
  case ('displacement','displacement-census')
    frequencies = displacement_omega
    is_il = .false.; axis = 0.8_wp
  case ('dirac','dirac-census')
    is_il = .false.; axis = 0.8_wp; dirac = .true.
  case default
    error stop 'choose known, sphere, mpa1, displacement, dirac or a census'
  end select

  call prepare_background()
  write(*,'(A,1X,A,3I5,6ES24.15)') 'BACKGROUND eos SDIV MDIV n_mu axis e_c Omega r_e M Mb ',trim(eos_file), &
    SDIV,MDIV,8,r_ratio,e_center/(C*C*KSCALE),Omega_e,r_e,mass/MSUN,mass_0/MSUN
  write(*,'(A,ES24.15)') 'EQUILIBRIUM dif ',dif
  if (dif > neutral_equilibrium_tol) error stop 'equilibrium convergence'
  flush(output_unit)

  if (is_il) then
    call prepare_potential_qnm(2,SDIV,8,8,1,il)
    if (il%status /= NEUTRAL_OK .or. il%nt /= 18) error stop 'IL setup'
    gram = il%gram
  else if (dirac) then
    call prepare_displacement_qnm(SDIV,8,8,2,dirac_setup)
    if (dirac_setup%status /= NEUTRAL_OK .or. dirac_setup%nt /= 47) error stop 'Dirac setup'
  else if (trim(case_name) /= 'displacement-census') then
    displacement%n_s = SDIV
    displacement%n_mu = 8
    call prepare_survey_trial(displacement,[5,2],gram,condition,status,trial_slot=1,trial_count=1)
    if (status /= NEUTRAL_OK) error stop 'displacement trial setup'
    call prepare_survey_trial(displacement,[5,2],gram,condition,status,trial_slot=1)
    if (status /= NEUTRAL_OK .or. size(gram,1) /= 32) error stop 'displacement trial selection'
  end if

  if (index(case_name,'-census') > 0) then
    call count_production()
  else if (trim(case_name) == 'known') then
    call check_known(frequencies(1))
  else if (dirac) then
    call measure_dirac()
  else
    do k = 1,size(frequencies)
      wrong = trim(case_name) == 'mpa1' .and. k == 4
      call measure_frequency(frequencies(k))
    end do
  end if
  call reset_observer(0,80)
  print *, 'MEASUREMENT_COMPLETE ',trim(case_name)

contains

  subroutine count_production()
    integer :: grid(2), trials(2), roots(2), code
    integer, allocatable :: nodes(:,:)
    complex(wp), allocatable :: omega(:)
    real(wp) :: started, elapsed
    character(120) :: unavailable

    call reset_observer(0,80)
    census = .true.
    started = wall()
    if (dirac) then
      call solve_dirac_qnm(dirac_setup,omega,nodes,code)
      elapsed = wall()-started
      if (code /= NEUTRAL_OK) error stop 'production Dirac census'
      roots = [count(real(omega,wp) >= 0.3_wp .and. real(omega,wp) < 15000._wp*quasiradial_omega_per_hz),0]
    else
      call survey_displacement_background(15000._wp*quasiradial_omega_per_hz,grid,code,trials,roots,unavailable,omega,nodes)
      elapsed = wall()-started
      if (len_trim(unavailable) /= 0 .or. any(trials /= [5,2])) error stop 'production displacement census'
    end if
    write(*,'(A,6I6,F13.6)') 'CENSUS status/roots/incomplete/LUs/sets/checks/wall ', &
      code,roots,production_lus,production_calls,production_checks,elapsed
  end subroutine

  subroutine prepare_background()
    integer :: i, steps

    active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
    angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
    call initialize_theory()
    timing = .false.; shooting = SHOOT_2D; FIX2 = 'neutral'
    call loadEos
    call make_grid
    call GridTrig
    e_center = energy*C*C*KSCALE
    p_center = p_at_e(e_center)
    h_center = h_at_p(p_center)
    r_ratio = 1._wp
    call sphere
    call rotation_solver
    if (goal > 0._wp) then
      call fix_baryon_mass()
      steps = max(1,ceiling(abs(1._wp-axis)/0.04_wp))
      do i = 1,steps
        r_ratio = merge(axis,1._wp+(axis-1._wp)*real(i,wp)/real(steps,wp),i == steps)
        call fix_baryon_mass()
      end do
    else if (axis < 1._wp) then
      r_ratio = axis
      Omega_e = 0._wp
      call rotation_solver
    end if
  end subroutine

  subroutine fix_baryon_mass()
    integer :: pass

    do pass = 1,3
      shooting = SHOOT_FIX1_HC; FIX1 = 'Mb_goal'; Mb_goal = goal
      call shoot_single()
      shooting = SHOOT_2D; FIX2 = 'neutral'; output = .false.
      call rotation_solver
      if (abs(mass_0/MSUN/goal-1._wp) <= ACCURACY) return
    end do
    error stop 'baryon mass goal'
  end subroutine

  subroutine get_pencil(omega,s,d,d2,code,count_lu,rcond)
    complex(wp), intent(in) :: omega
    complex(wp), allocatable, intent(out) :: s(:,:), d(:,:), d2(:,:)
    integer, intent(out) :: code, count_lu
    real(wp), intent(out) :: rcond
    complex(wp) :: value

    rcond = -1._wp
    if (is_il) then
      call evaluate_potential_qnm(il,omega,value,code,pencil=s,pencil_dlambda=d,pencil_dlambda2=d2, &
        factorizations=count_lu,pencil_only=.true.,rcond=rcond)
    else
      call evaluate_displacement_survey_split(displacement,omega,code,count_lu,pencil=s,pencil_dlambda=d, &
        pencil_dlambda2=d2,skip_rcond=.false.)
    end if
  end subroutine

  subroutine check_known(omega)
    complex(wp), intent(in) :: omega
    complex(wp), allocatable :: a(:,:), a1(:,:), a2(:,:), b(:,:), b1(:,:), b2(:,:)
    integer :: base_code, code, base_lu, lu
    real(wp) :: base_rcond, rcond

    call reset_observer(0,80)
    call get_pencil(omega,a,a1,a2,base_code,base_lu,base_rcond)
    verify = .true.
    call reset_observer(1,80)
    call get_pencil(omega,b,b1,b2,code,lu,rcond)
    verify = .false.
    write(*,'(A,4I6,2ES24.15)') 'KNOWN status/archive+scratch LU/archive+scratch rcond ',base_code,code,base_lu,lu,base_rcond,rcond
    if (base_code /= NEUTRAL_OK .or. code /= NEUTRAL_OK .or. base_lu /= 1 .or. lu /= 1) error stop 'known answer refused'
    write(*,'(A,3L3,3ES24.15)') 'KNOWN bitwise S/dS/d2S and relative gaps ',same_bits(a,b),same_bits(a1,b1),same_bits(a2,b2), &
      pencil_gap(a,b),pencil_gap(a1,b1),pencil_gap(a2,b2)
    if (.not. (same_bits(a,b) .and. same_bits(a1,b1) .and. same_bits(a2,b2))) error stop 'known answer differs'
  end subroutine

  subroutine measure_frequency(omega)
    complex(wp), intent(in) :: omega
    complex(wp), allocatable :: a(:,:), a1(:,:), a2(:,:), b(:,:), b1(:,:), b2(:,:), v(:)
    complex(wp) :: eig3, eig1
    integer :: status3, status1, lu3, lu1, ev3, ev1
    real(wp) :: rcond3, rcond1, isolation3, isolation1

    write(*,'(A,2ES24.15)') 'OMEGA ',omega
    flush(output_unit)
    call reset_observer(1,80)
    call get_pencil(omega,a,a1,a2,status3,lu3,rcond3)
    call reset_observer(2,80)
    call get_pencil(omega,b,b1,b2,status1,lu1,rcond1)
    write(*,'(A,4I6)') 'EVALUATION status3/status1/LU3/LU1 ',status3,status1,lu3,lu1
    if (status3 /= NEUTRAL_OK .or. status1 /= NEUTRAL_OK) return
    allocate(v(size(gram,1)))
    call smallest_qnm_eigenvalue(a,gram,eig3,v,isolation3,ev3)
    call smallest_qnm_eigenvalue(b,gram,eig1,v,isolation1,ev1)
    write(*,'(A,3ES24.15)') 'PENCIL gap S/dS/d2S ',pencil_gap(a,b),pencil_gap(a1,b1),pencil_gap(a2,b2)
    write(*,'(A,2I5,8ES24.15)') 'EIGEN status3/status1 eig3 eig1 abs/relative gap isolation3/isolation1 ',ev3,ev1, &
      eig3,eig1,abs(eig1-eig3),abs(eig1-eig3)/max(abs(eig3),tiny(1._wp)),isolation3,isolation1
  end subroutine

  subroutine measure_dirac()
    real(wp), allocatable :: stiffness(:,:), inertia(:,:)
    complex(wp), allocatable :: omega3(:), omega1(:)
    integer, allocatable :: nodes3(:,:), nodes1(:,:)
    integer :: status3, status1, pick3, pick1
    real(wp) :: eigen3, eigen1, pairnorm

    print *, 'STATIC_DIRAC lambda 0'
    call reset_observer(1,40)
    call solve_dirac_qnm(dirac_setup,omega3,nodes3,status3)
    if (allocated(captured_a)) then
      stiffness = captured_a
      inertia = captured_b
    end if
    call reset_observer(2,40)
    call solve_dirac_qnm(dirac_setup,omega1,nodes1,status1)
    write(*,'(A,2I6)') 'DIRAC status3/status1 ',status3,status1
    if (status3 /= NEUTRAL_OK .or. status1 /= NEUTRAL_OK) return
    if (.not. allocated(stiffness) .or. .not. allocated(captured_a)) error stop 'Dirac projection was not captured'
    pairnorm = max(maxval(abs(stiffness)),maxval(abs(inertia)))
    write(*,'(A,3ES24.15)') 'DIRAC_PENCIL combined/stiffness/inertia gap ', &
      max(maxval(abs(stiffness-captured_a)),maxval(abs(inertia-captured_b)))/pairnorm, &
      maxval(abs(stiffness-captured_a))/maxval(abs(stiffness)),maxval(abs(inertia-captured_b))/maxval(abs(inertia))
    pick3 = minloc(abs(omega3),dim=1); pick1 = minloc(abs(omega1),dim=1)
    eigen3 = real(omega3(pick3)**2,wp); eigen1 = real(omega1(pick1)**2,wp)
    write(*,'(A,4ES24.15,L3)') 'DIRAC_EIGEN eig3/eig1 abs/relative gap all_node_counts_equal ', &
      eigen3,eigen1,abs(eigen3-eigen1),abs(eigen3-eigen1)/max(abs(eigen3),tiny(1._wp)),all(nodes3 == nodes1)
  end subroutine

  logical function same_bits(a,b)
    complex(wp), intent(in) :: a(:,:), b(:,:)
    integer(int64) :: word(1)

    same_bits = all(transfer(a,word,2*size(a)) == transfer(b,word,2*size(b)))
  end function

  real(wp) function pencil_gap(a,b)
    complex(wp), intent(in) :: a(:,:), b(:,:)

    pencil_gap = maxval(abs(b-a))/max(maxval(abs(a)),tiny(1._wp))
  end function
end program
