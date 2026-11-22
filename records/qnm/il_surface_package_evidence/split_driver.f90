program split_driver
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: iso_c_binding, only: c_int, c_double
  use toolkit_mod, only: interp
  use qnm_mode_mod, only: sign_changes
  use trial_functions_mod, only: make_trial_functions
  use para_mod, only: wp, SDIV, MDIV, active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, SHOOT_FIX2_RP, FIX2, run_task, shoot, &
    output, timing, disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, G, KAPPA, KSCALE, &
    neutral_equilibrium_tol, mass, mass_0, mass_p, T_kin, Omega_e, Omega_c, r_circ, initialize_theory, &
    surrogate, SURROGATE_LOEWNER, s_gp, mu, DS, SMAX, gama, rho, alpha, ww, enthalpy, omg
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use spin_workspace_mod, only: dif
  use analysis_mod, only: solution_properties
  use regrid_mod, only: regrid_fields
  use perturbation_grid_mod, only: stationary_grid, prepare_stationary_grid, frozen_background_jets
  use displacement_qnm_mod, only: displacement_qnm_setup, displacement_qnm_result, prepare_displacement_qnm, &
    solve_displacement_qnm, survey_displacement_background
  use potential_qnm_mod, only: potential_qnm_setup, potential_qnm_result, prepare_potential_qnm, &
    solve_potential_qnm, potential_qnm_node_counts, survey_potential_background, potential_qnm_survey_work
  use qnm_mode_mod, only: qnm_survey_result
  use stationary_f_mode_mod, only: physical_mode, solve_stationary_f_mode, static_tide_result, solve_static_tide
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_LINEAR_FAILURE
  implicit none

  interface
    subroutine independent_trial(m, l, j, r, mu, re, jets) bind(C)
      import c_int, c_double
      integer(c_int), value :: m, l, j
      real(c_double), value :: r, mu, re
      real(c_double), intent(out) :: jets(3)
    end subroutine
  end interface

  real(wp), parameter :: density_unit = 1.61930347e-18_wp
  character(len=256) :: parameter_file, snapshot_file
  character(len=12) :: model, stage, variant = 'own'
  integer :: donor_size, receiver_size, n_rays, j_order, k_order, unit, file_status
  real(wp) :: requested_axis = -1._wp
  real(wp) :: axis, central_density, tolerance = 1.e-12_wp, polish_tol = 1.e-12_wp
  real(wp) :: seed_re(2) = 0._wp, seed_im(2) = 0._wp
  real(wp) :: elapsed_cpu, began_cpu, bands(2,2), upper_edge
  integer(int64) :: began_wall, ended_wall, ticks_per_second
  logical :: strict = .true., parts(4) = .true.
  integer :: trial_orders(2) = -1
  namelist /error_split/ model, stage, variant, donor_size, receiver_size, snapshot_file, &
    tolerance, polish_tol, seed_re, seed_im, strict, requested_axis, parts, trial_orders

  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read')
  read(unit, nml=error_split)
  close(unit)
  if (donor_size < 101 .or. receiver_size < 101 .or. donor_size < receiver_size) error stop 'invalid grid sizes'
  if (mod(donor_size-1,receiver_size-1) /= 0) error stop 'grids are not nested'
  if (variant /= 'own' .and. variant /= 'J' .and. variant /= 'C') error stop 'invalid transfer'
  if (variant == 'own' .and. donor_size /= receiver_size) error stop 'native grid size mismatch'

  eos_file = 'neutral_N1_K100'
  axis = 1._wp
  central_density = 2.e15_wp
  n_rays = 8; j_order = 8; k_order = 0
  select case (model)
  case ('n1')
  case ('sly')
    eos_file = 'SLy_SRq'
  case ('il')
    axis = 0.99_wp; n_rays = 6; k_order = 1
  case ('ilsphere')
    n_rays = 8; k_order = 1
  case ('ilmpa')
    eos_file = 'MPA1_SR'; central_density = 1.e15_wp; n_rays = 8; k_order = 1
  case ('ilsly')
    eos_file = 'SLy_SRq'; n_rays = 8; k_order = 1
  case ('tide')
    central_density = 0.144384_wp/(density_unit*100._wp)
    n_rays = 40
  case ('sigma')
    central_density = 0.34_wp/(density_unit*100._wp)
    axis = 0.7084664973_wp; n_rays = 40; j_order = 6; k_order = 3
  case default
    error stop 'invalid model'
  end select

  if (requested_axis > 0._wp) axis = requested_axis
  if (trial_orders(1) >= 0) j_order = trial_orders(1)
  if (trial_orders(2) >= 0) k_order = trial_orders(2)
  SDIV = donor_size; MDIV = 41
  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; timing = .false.; disk_present = .false.
  shooting = SHOOT_2D; FIX2 = 'neutral'
  if (.not. strict) shooting = SHOOT_FIX2_RP
  neutral_equilibrium_tol = tolerance
  surrogate = SURROGATE_LOEWNER
  call initialize_theory()
  call loadEos
  e_center = central_density*C*C*KSCALE
  p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  call make_grid
  call GridTrig

  if (stage == 'eq' .or. stage == 'control') then
    call start_clock()
    r_ratio = 1._wp
    call sphere
    if (model /= 'sigma') call rotation_solver
    if (axis < 1._wp) then
      r_ratio = axis
      call rotation_solver
    end if
    if (model == 'sigma') call solution_properties
    call print_clock('equilibrium')
    if (.not. ieee_is_finite(dif) .or. dif > merge(tolerance,1.e-7_wp,strict)) error stop 'equilibrium not converged'
    if (min(mass,r_e) <= 0._wp) error stop 'invalid equilibrium'
    write(*,'(A,7(1X,ES26.17E3))') 'EQ', dif, mass*G/(C*C*sqrt(KAPPA)), r_circ/sqrt(KAPPA), &
      r_e, Omega_e, h_center, r_ratio
    if (stage == 'eq') then
      open(newunit=unit, file=trim(snapshot_file), status='replace', form='unformatted', access='stream')
      write(unit) SDIV, MDIV, r_e, Omega_e, mass, h_center, r_ratio, s_gp, mu, gama, rho, alpha, ww
      write(unit) Omega_c, mass_0, mass_p, T_kin, r_circ, enthalpy, omg
      close(unit)
      stop
    end if
  else
    call load_snapshot()
  end if

  call start_clock()
  if (variant /= 'own') call transfer_background()
  select case (stage)
  case ('root', 'control', 'form')
    select case (model)
    case ('n1','sly')
      call radial_roots()
    case ('il','ilsphere','ilmpa','ilsly')
      call il_root()
    case ('tide')
      call tide_value()
    case ('sigma')
      call sigma_value()
    end select
  case ('jets')
    call trial_errors()
  case ('polish')
    call il_root()
  case ('survey')
    select case (model)
    case ('n1','sly')
      call radial_survey()
    case ('il', 'ilsphere')
      call il_survey()
    case default
      error stop 'survey unsupported'
    end select
  case default
    error stop 'invalid stage'
  end select

contains

  subroutine start_clock()
    call cpu_time(began_cpu)
    call system_clock(began_wall,ticks_per_second)
  end subroutine start_clock

  subroutine print_clock(label)
    character(len=*), intent(in) :: label
    call system_clock(ended_wall)
    call cpu_time(elapsed_cpu)
    write(*,'(2A,2(1X,F14.6))') 'TIME ', label, real(ended_wall-began_wall,wp)/real(ticks_per_second,wp), &
      elapsed_cpu-began_cpu
  end subroutine print_clock

  subroutine load_snapshot()
    integer :: ns, nm
    real(wp), allocatable :: saved_s(:), saved_mu(:)
    open(newunit=unit, file=trim(snapshot_file), status='old', form='unformatted', access='stream')
    read(unit) ns, nm
    if (ns /= SDIV .or. nm /= MDIV) error stop 'snapshot grid dimensions'
    allocate(saved_s(ns), saved_mu(nm))
    read(unit) r_e, Omega_e, mass, h_center, r_ratio, saved_s, saved_mu, gama, rho, alpha, ww
    read(unit,iostat=file_status) Omega_c, mass_0, mass_p, T_kin, r_circ, enthalpy, omg
    close(unit)
    if (file_status /= 0 .or. r_ratio /= axis) error stop 'snapshot scalars'
    if (any(saved_s /= s_gp) .or. any(saved_mu /= mu)) error stop 'snapshot nodes'
  end subroutine load_snapshot

  subroutine transfer_background()
    type(stationary_grid) :: grid
    real(wp), allocatable :: old_fields(:,:,:), receiving(:,:,:), coarse_s(:), fine_jets(:,:,:,:)
    real(wp), allocatable :: s(:), wm(:), ws(:), identity(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:), &
      Dt0(:,:), Dtt0(:,:), radial_scale(:)
    real(wp) :: coarse_ds
    integer :: stride, i, np, nq, azimuthal, radial_reach, band

    stride = (SDIV-1)/(receiver_size-1)
    coarse_ds = SMAX/real(receiver_size-1,wp)
    coarse_s = [(real(i,wp),i=0,receiver_size-1)]*coarse_ds
    if (any(coarse_s /= s_gp(1::stride))) error stop 'nested node coordinates'
    if (variant == 'J') then
      np = receiver_size; nq = SDIV; azimuthal = 0
      if (model == 'tide') then
        np = 1+7*(receiver_size-1)/10
        nq = 1+7*(SDIV-1)/10
        azimuthal = 2
      end if
      if (model == 'sigma') azimuthal = 2
      call prepare_stationary_grid(azimuthal, nq, n_rays, s, grid, wm, ws, identity, Dr, Drr, Dt, Dtt, &
        Dt0, Dtt0, radial_scale, fine_jets, radial_reach, band, model /= 'sigma')
      frozen_background_jets = fine_jets(:,:,1:1+(np-1)*stride:stride,:)
      if (.not. all(ieee_is_finite(frozen_background_jets))) error stop 'nonfinite donor jets'
    end if

    allocate(old_fields(6,SDIV,MDIV))
    old_fields(1,:,:) = gama; old_fields(2,:,:) = rho
    old_fields(3,:,:) = alpha; old_fields(4,:,:) = ww
    old_fields(5,:,:) = enthalpy; old_fields(6,:,:) = omg
    call regrid_fields(old_fields, s_gp, mu, coarse_s, mu, 2, receiving)
    if (any(receiving /= old_fields(:,1::stride,:))) error stop 'regrid did not preserve nested values'
    SDIV = receiver_size; DS = coarse_ds; s_gp = coarse_s
    gama = receiving(1,:,:); rho = receiving(2,:,:)
    alpha = receiving(3,:,:); ww = receiving(4,:,:)
    enthalpy = receiving(5,:,:); omg = receiving(6,:,:)
    call print_clock('transfer')
    call start_clock()
  end subroutine transfer_background

  subroutine radial_roots()
    type(displacement_qnm_setup) :: setup
    type(displacement_qnm_result) :: result
    complex(wp) :: start(3)
    integer :: mode_index
    call prepare_displacement_qnm(SDIV,n_rays,j_order,k_order,setup)
    if (setup%status /= NEUTRAL_OK) error stop 'displacement preparation failed'
    call print_clock('setup')
    do mode_index = 1, 2
      start = cmplx(seed_re(mode_index),seed_im(mode_index),wp)*[1._wp,1.001_wp,0.999_wp]
      call start_clock()
      call solve_displacement_qnm(setup,start,result,tolerance=polish_tol,stagnation=.true.)
      if (mode_index == 1) then
        call print_clock('F')
      else
        call print_clock('H1')
      end if
      write(*,'(A,5(1X,I5),4(1X,ES26.17E3))') 'RADIAL', mode_index, result%status, result%radial_nodes, &
        result%ray_nodes, result%iterations, result%omega, result%last_step, result%reduced_residual
      if (result%status /= NEUTRAL_OK .or. result%radial_nodes /= mode_index-1) error stop 'unexpected radial mode'
    end do
  end subroutine radial_roots

  subroutine il_root()
    type(potential_qnm_setup) :: setup
    type(potential_qnm_result) :: result
    complex(wp) :: start(3)
    integer :: nodes(2)
    call prepare_potential_qnm(2,SDIV,n_rays,j_order,k_order,setup,coefficient_form=stage == 'form')
    if (setup%status /= NEUTRAL_OK) error stop 'IL preparation failed'
    if (allocated(setup%surface_first)) write(*,'(A,3I6,ES24.15)') 'SURFACE_SUPPORT', setup%surface_first(1)+7, &
      setup%surface_last(1)-6, SDIV, setup%x(SDIV+1,1)
    call print_clock('setup')
    call start_clock()
    start = cmplx(seed_re(1),seed_im(1),wp)*[1._wp,1.001_wp,0.999_wp]
    call solve_potential_qnm(setup,start,result,tolerance=polish_tol,stagnation=.true.)
    nodes = -1
    if (result%status == NEUTRAL_OK) call potential_qnm_node_counts(setup,result%coefficients,nodes)
    call print_clock('fmode')
    write(*,'(A,4(1X,I5),4(1X,ES26.17E3))') 'IL', result%status, nodes, result%iterations, result%omega, &
      result%last_step, result%reduced_residual
    if (result%status /= NEUTRAL_OK .or. result%margin <= 0._wp) error stop 'unexpected IL root'
    if (stage == 'polish') then
      call analytic_counts(setup, result%coefficients)
    else if (any(nodes /= 0)) then
      error stop 'unexpected IL nodes'
    end if
  end subroutine il_root

  subroutine tide_value()
    type(static_tide_result) :: result
    integer :: out, matches(2)
    out = 1+7*(SDIV-1)/10
    matches = [1+6*(SDIV-1)/10,1+13*(SDIV-1)/20]
    call solve_static_tide(out,matches,.false.,result)
    if (result%status == NEUTRAL_LINEAR_FAILURE) call solve_static_tide(out,matches,.false.,result,equation_pair=2)
    call print_clock('k2')
    write(*,'(A,3(1X,I5),5(1X,ES26.17E3),2A)') 'TIDE', result%status, result%equation_pair, result%factorizations, &
      result%k2, result%band_residual, result%rcond, result%y_surface, ' ', trim(result%message)
    if (result%status /= NEUTRAL_OK .or. .not. all(ieee_is_finite(result%k2))) error stop 'static tide failed'
  end subroutine tide_value

  subroutine sigma_value()
    type(physical_mode) :: result
    real(wp) :: reference_coefficients(0)
    call solve_stationary_f_mode(2,j_order,k_order,reference_coefficients,0.3_wp,result)
    call print_clock('sigma')
    write(*,'(A,2(1X,I5),4(1X,ES26.17E3),2A)') 'SIGMA', result%status, result%factorizations, &
      result%mode%residual, result%mode%null_residual, result%metric_residual, result%normalization_residual, &
      ' ', trim(result%message)
    if (result%status /= NEUTRAL_OK .or. .not. ieee_is_finite(result%mode%residual)) error stop 'stationary solve failed'
  end subroutine sigma_value

  subroutine radial_survey()
    complex(wp), allocatable :: roots(:)
    integer, allocatable :: nodes(:,:)
    integer :: grid(2), trials(2), counts(2), status, i
    character(len=120) :: unavailable
    upper_edge = 15000._wp*2._wp*acos(-1._wp)*sqrt(KAPPA)/C
    call survey_displacement_background(upper_edge,grid,status,trials,counts,unavailable,roots,nodes)
    call print_clock('survey')
    write(*,'(A,6(1X,I5),1X,ES26.17E3,2A)') 'SURVEY', 0, status, counts, trials, upper_edge, ' ',trim(unavailable)
    if (.not. allocated(roots)) return
    do i = 1, size(roots)
      write(*,'(A,3(1X,I5),2(1X,ES26.17E3))') 'SURVEY_ROOT', 0, nodes(:,i), roots(i)
    end do
  end subroutine radial_survey

  subroutine il_survey()
    type(qnm_survey_result) :: results(2)
    type(potential_qnm_survey_work) :: work(2)
    integer :: branch, m, roots, incomplete, i
    call survey_potential_background(2,11.5_wp,results,bands,work,n_mu=n_rays,n_s=SDIV)
    call print_clock('survey')
    do branch = 1, 2
      m = merge(2,-2,branch == 1)
      roots = 0; incomplete = 0
      if (allocated(results(branch)%roots)) roots = size(results(branch)%roots)
      if (allocated(results(branch)%incomplete_windows)) incomplete = size(results(branch)%incomplete_windows,2)
      write(*,'(A,6(1X,I5),2(1X,ES26.17E3))') 'SURVEY', m, results(branch)%status, roots, incomplete, &
        results(branch)%selected_set, bands(:,branch)
      do i = 1, roots
        write(*,'(A,3(1X,I5),2(1X,ES26.17E3))') 'SURVEY_ROOT', m, results(branch)%node_counts(:,i), &
          results(branch)%roots(i)
      end do
    end do
  end subroutine il_survey

  subroutine analytic_counts(setup, coefficients)
    type(potential_qnm_setup), intent(in) :: setup
    complex(wp), intent(in) :: coefficients(:)
    complex(wp), allocatable :: profile(:)
    real(wp), allocatable :: values(:,:,:)
    real(wp) :: amplitude
    integer :: rays(2), ray, i, j, n, status
    n = size(setup%quad_trials,2)
    rays = [maxloc(setup%grid%mu,dim=1), minloc(setup%grid%mu,dim=1)]
    do ray = 1, 2
      j = rays(ray)
      call make_trial_functions(2,j_order,k_order,setup%x(:n,j)/(1._wp-setup%x(:n,j)),setup%grid%mu(j:j),values,status)
      if (status /= NEUTRAL_OK) error stop 'count basis'
      profile = matmul(pack_ray(values(:,1,:),setup%quad_fluid(:,j)),coefficients)
      i = maxloc(abs(profile),dim=1)
      amplitude = abs(profile(i))
      write(*,'(A,3(1X,I5),1X,ES25.16)') 'QUAD_COUNT', ray, size(profile), &
        sign_changes(real(profile*conjg(profile(i))/amplitude,wp)/amplitude), amplitude
    end do
  end subroutine analytic_counts

  function pack_ray(values, wet) result(packed)
    real(wp), intent(in) :: values(:,:)
    logical, intent(in) :: wet(:)
    real(wp) :: packed(count(wet),size(values,2))
    integer :: k
    do k = 1, size(values,2)
      packed(:,k) = pack(values(:,k),wet)
    end do
  end function pack_ray

  subroutine trial_errors()
    type(potential_qnm_setup) :: setup
    real(wp), allocatable :: exact_grid(:,:)
    real(wp) :: qnorm(3), qerr(3), gnorm(3), gerr(3), inerr(3), pterr(3), expected(3), approximate(3), x
    integer :: i, j, l, col, a
    call prepare_potential_qnm(2,SDIV,n_rays,j_order,k_order,setup,coefficient_form=.false.)
    if (setup%status /= NEUTRAL_OK) error stop 'IL preparation failed'
    allocate(exact_grid(3,SDIV))
    do l = 2, 4, 2
      col = (j_order+1)*(1+(l-2)/2)
      qnorm = 0._wp; qerr = 0._wp; gnorm = 0._wp; gerr = 0._wp; inerr = 0._wp; pterr = 0._wp
      do j = 1, n_rays
        do i = 1, SDIV
          call independent_trial(2,l,j_order,min(setup%grid%r(i)/r_e,4._wp),setup%grid%mu(j),r_e,exact_grid(:,i))
          if (.not. setup%fluid(i,j)) cycle
          gnorm = max(gnorm,abs(exact_grid(:,i)))
          gerr = max(gerr,abs(exact_grid(:,i)-setup%trial_jets(1:3,i,j,col)))
        end do
        do i = 1, SDIV
          x = setup%x(i,j)
          call independent_trial(2,l,j_order,x/(1._wp-x),setup%grid%mu(j),r_e,expected)
          approximate = setup%quad_trials(:,i,j,col)
          qnorm = max(qnorm,abs(expected))
          qerr = max(qerr,abs(expected-approximate))
          where (abs(expected)>tiny(1._wp)) pterr = max(pterr,abs(expected-approximate)/abs(expected))
          do a = 1, 3
            call interp(setup%grid%s,exact_grid(a,:),SDIV,x,approximate(a))
          end do
          inerr = max(inerr,abs(expected-approximate))
        end do
      end do
      write(*,'(A,2(1X,I5),12(1X,ES24.15E3))') 'TRIAL_ERROR', SDIV, l, qerr/qnorm, gerr/gnorm, inerr/qnorm, pterr
    end do
  end subroutine trial_errors

end program split_driver
