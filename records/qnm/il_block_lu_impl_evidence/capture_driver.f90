! Disposable driver. Background setup adapted from il_math_study_evidence/il_study.f90
! and tests/qnm/test_dirac_qnm.f90. Projection and eigenproblems use GRASS.
program capture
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
  use potential_qnm_mod, only: potential_qnm_setup, prepare_potential_qnm, evaluate_potential_qnm, &
    potential_frequency_hull
  use displacement_qnm_mod, only: displacement_qnm_survey_state, prepare_survey_trial, evaluate_displacement_survey_split, &
    displacement_qnm_setup, prepare_displacement_qnm, survey_displacement_background
  use dirac_qnm_mod, only: solve_dirac_qnm
  use miscellaneous_mod, only: quasiradial_omega_per_hz
  use qnm_mode_mod, only: smallest_qnm_eigenvalue
  use capture_mod, only: begin_capture, finish_capture, stiffness, inertia, is_dirac, captured_pencil, calls
  implicit none
  character(24) :: case_name, mode_arg
  character(512) :: path, prefix
  real(wp) :: energy, axis, goal, condition, hull(2), rcond
  real(wp), allocatable :: gram(:,:)
  type(potential_qnm_setup) :: il
  type(displacement_qnm_survey_state) :: displacement
  type(displacement_qnm_setup) :: dirac_setup
  integer :: status, k, n_mu, lu, u, node_width
  logical :: is_il, rapid
  complex(wp), allocatable :: frequencies(:), a(:,:), a1(:,:), a2(:,:), roots(:)
  integer, allocatable :: nodes(:,:)
  real(wp), parameter :: sphere_re(3) = [1.2_wp,3.5_wp,10.5_wp], displacement_re(3) = [0.39175_wp,3.8_wp,9.63086_wp]
  complex(wp), parameter :: sphere_omega(3) = cmplx(sphere_re,1.e-4_wp*sphere_re,wp)
  complex(wp), parameter :: rotating_omega(5) = [sphere_omega,(-1.96423_wp,5.40e-3_wp),cmplx(-2._wp,-2._wp*1.e-4_wp,wp)]
  complex(wp), parameter :: displacement_omega(3) = cmplx(displacement_re,1.e-4_wp*displacement_re,wp)

  call get_command_argument(1,case_name)
  call get_command_argument(2,prefix)
  SDIV = 401; MDIV = 41; neutral_equilibrium_tol = 1.e-12_wp
  if (command_argument_count() == 3) then
    call get_command_argument(3,mode_arg)
    read(mode_arg,*) MDIV
  end if
  eos_file = 'neutral_N1_K100'; energy = 2.e15_wp
  axis = 1._wp; goal = 0._wp
  n_mu = 8
  is_il = .true.
  rapid = .false.
  select case (trim(case_name))
  case ('sphere')
    frequencies = sphere_omega
  case ('mpa1')
    frequencies = rotating_omega
    eos_file = 'MPA1_SR'; energy = 1.e15_wp; axis = 0.88_wp; goal = 2._wp
  case ('displacement')
    frequencies = displacement_omega
    is_il = .false.; axis = 0.8_wp
  case ('dirac')
    is_il = .false.; axis = 0.8_wp; is_dirac = .true.
  case ('rapid10','rapid12')
    rapid = .true.
    axis = 0.591875_wp
    select case (trim(case_name))
    case ('rapid10')
      n_mu = 10
      frequencies = [(-0.26641581845337_wp,-7.9647006911566e-8_wp),(0._wp,0._wp)]
    case ('rapid12')
      n_mu = 12
      frequencies = [(-0.27203796528813_wp,-8.564892795451e-8_wp),(0._wp,0._wp)]
    end select
  case default
    error stop 'choose sphere, mpa1, displacement, dirac, rapid10 or rapid12'
  end select

  call prepare_background()
  write(*,'(A,1X,A,3I5,6ES24.15)') 'BACKGROUND eos SDIV MDIV n_mu axis e_c Omega r_e M Mb ',trim(eos_file), &
    SDIV,MDIV,n_mu,r_ratio,e_center/(C*C*KSCALE),Omega_e,r_e,mass/MSUN,mass_0/MSUN
  write(*,'(A,ES24.15)') 'EQUILIBRIUM dif ',dif
  if (dif > neutral_equilibrium_tol) error stop 'equilibrium convergence'
  flush(output_unit)

  if (is_il) then
    call prepare_potential_qnm(2,SDIV,n_mu,8,1,il)
    if (il%status /= NEUTRAL_OK .or. il%nt /= 18) error stop 'IL setup'
    if (rapid) then
      call potential_frequency_hull(il,hull,status)
      if (status /= NEUTRAL_OK) error stop 'rapid hull'
      frequencies(2) = cmplx(hull(2)+0.02_wp,0._wp,wp)
      write(*,'(A,2ES24.15)') 'POLE_HULL ',hull
    end if
  else if (is_dirac) then
    call prepare_displacement_qnm(SDIV,n_mu,8,2,dirac_setup)
    if (dirac_setup%status /= NEUTRAL_OK .or. dirac_setup%nt /= 47) error stop 'Dirac setup'
  else
    displacement%n_s = SDIV
    displacement%n_mu = n_mu
    call prepare_survey_trial(displacement,[5,2],gram,condition,status,trial_slot=1,trial_count=1)
    if (status /= NEUTRAL_OK) error stop 'displacement trial setup'
    call prepare_survey_trial(displacement,[5,2],gram,condition,status,trial_slot=1)
    if (status /= NEUTRAL_OK .or. size(gram,1) /= 32) error stop 'displacement trial selection'
  end if

  node_width = merge(5,10,is_dirac)*n_mu
  if (is_dirac) then
    call begin_capture(trim(prefix)//'1.operator',node_width)
    call solve_dirac_qnm(dirac_setup,roots,nodes,status)
    call finish_capture()
    if (status /= NEUTRAL_OK .or. .not. captured_pencil .or. calls /= 1) error stop 'Dirac spectrum'
    open(newunit=u,file=trim(prefix)//'1.pencil',form='unformatted',access='stream',status='replace')
    write(u) shape(stiffness), stiffness, inertia
    close(u)
    do k = 1,size(roots)
      write(*,'(A,I4,4ES26.17,2I5)') 'DIRAC_EIGEN ',k,roots(k),roots(k)**2,nodes(:,k)
    end do
  else
    do k = 1,size(frequencies)
      write(*,'(A,I3,2ES26.17)') 'OMEGA ',k,frequencies(k)
      flush(output_unit)
      write(path,'(A,I1)') trim(prefix),k
      call begin_capture(trim(path)//'.operator',node_width)
      call get_pencil(frequencies(k),a,a1,a2,status,lu,rcond)
      call finish_capture()
      write(*,'(A,3I4,ES26.17)') 'EVAL status/lu/calls/rcond ',status,lu,calls,rcond
      if (status /= NEUTRAL_OK .or. lu /= 1 .or. calls /= 3) error stop 'pencil evaluation'
      open(newunit=u,file=trim(path)//'.pencil',form='unformatted',access='stream',status='replace')
      write(u) shape(a),a,a1,a2
      close(u)
    end do
  end if
  print *, 'CAPTURE_COMPLETE ',trim(case_name)

contains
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
end program capture
