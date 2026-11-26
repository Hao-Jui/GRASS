program physical_f_mode_driver
  use para_mod
  use eos_mod, only: loadEos,e_at_h
  use grid_mod, only: make_grid, GridTrig
  use starting_model_mod, only: initialize_starting_model
  use stationary_f_mode_mod, only: physical_mode,solve_stationary_f_mode,write_stationary_f_mode
  use neutral_result_mod, only: NEUTRAL_OK
  use shoot_mod, only: shoot_v2
  use neutral_constraint_mod, only: last_neutral_mode, accept_stationary_candidate
  use rotation_solver_mod, only: rotation_solver
  use analysis_mod, only: solution_properties
  implicit none
  type(physical_mode) :: result
  integer :: j_max=3,k_max=1,m_mode=3,unit,ios,equilibrium_repeats=0,i
  real(wp), allocatable :: previous_metric(:,:,:)
  real(wp) :: epsilon_bar=0.34_wp,axis_ratio=0.65_wp,K_code,unit_scale,empty_reference(0),N_poly=1._wp,K_geo=100._wp
  real(wp) :: expected_tw=-1._wp,expected_omega=-1._wp,benchmark_tol=0.015_wp
  real(wp) :: reference_coefficients(8)=0._wp
  ! Density conversion of eos/Polytrope/make_gamma_tab.f90 (solar-mass units).
  real(wp), parameter :: polytrope_density_unit=1.61930347e-18_wp
  character(len=256) :: parameter_file,mode_file='/private/tmp/grass-fmode-candidate.dat'
  character(len=256) :: snapshot, reference_file=''
  character(len=128) :: polytrope_file='neutral_N1_K100'
  character(len=12) :: snapshot_action
  logical :: do_shoot=.false.
  real(wp) :: target_mass=0._wp
  namelist /f_mode_test/ SDIV,MDIV,j_max,k_max,m_mode,epsilon_bar,axis_ratio,mode_file,reference_coefficients,do_shoot,target_mass, &
    reference_file,N_poly,K_geo,polytrope_file,expected_tw,expected_omega,benchmark_tol,equilibrium_repeats,neutral_conservation_tol, &
    neutral_point_tol

  call get_command_argument(1,parameter_file)
  open(newunit=unit,file=trim(parameter_file),status='old',action='read',iostat=ios)
  if (ios/=0) error stop 'physical_f_mode_driver: missing parameter file'
  read(unit,nml=f_mode_test,iostat=ios); close(unit)
  if (ios/=0) error stop 'physical_f_mode_driver: invalid parameters'
  call get_command_argument(2,snapshot_action)
  call get_command_argument(3,snapshot)
  if (len_trim(snapshot_action)>0 .and. len_trim(snapshot)==0) error stop "missing stationary candidate snapshot"
  if (snapshot_action=="--replay") then
    call candidate_snapshot(.false.)
    neutral_mode_file=mode_file
    write(*,"(A,4ES26.17)") "REPLAY_GUARD_VALUES ",result%continuity_residual,result%point_shift, &
      neutral_conservation_tol,neutral_point_tol
    call accept_stationary_candidate(result)
    stop
  end if
  if (snapshot_action/="" .and. snapshot_action/="--capture") error stop "invalid stationary candidate snapshot action"
  if (do_shoot .and. target_mass<=0._wp) error stop 'physical_f_mode_driver: neutral shooting requires a positive target_mass'
  active_theory=THEORY_GR; model_family=MODEL_NS; solver_type='uniform'
  if (N_poly<=0._wp .or. K_geo<=0._wp) error stop 'physical_f_mode_driver: invalid polytrope'
  eos_file=polytrope_file
  angular_collocation=COLLOCATION_LEG; run_mode=MODE_DEFAULT; run_task=shoot; shooting=SHOOT_FIX2_RP
  unit_scale=C*C*KSCALE/polytrope_density_unit; K_code=K_geo/unit_scale**(1._wp/N_poly)
  e_center_default=epsilon_bar/K_code**N_poly/(C*C*KSCALE); r_ratio=axis_ratio
  call initialize_theory()
  call loadEos
  call make_grid
  call GridTrig
  if (do_shoot) then
    FIX2='neutral'; neutral_m=m_mode
    neutral_j_max=j_max; neutral_k_max=k_max; neutral_mode_file=mode_file
    neutral_reference_file=reference_file
    if (target_mass>0._wp) then
      shooting=SHOOT_2D; FIX1='M_goal'; M_goal=target_mass
    end if
    call shoot_v2
    result=last_neutral_mode
  else
    call initialize_starting_model()
  do i=0,equilibrium_repeats
  if (any(reference_coefficients/=0._wp)) then
    call solve_stationary_f_mode(m_mode,j_max,k_max,reference_coefficients,0.3_wp,result)
  else
    call solve_stationary_f_mode(m_mode,j_max,k_max,empty_reference,0.3_wp,result)
  end if
  if (equilibrium_repeats>0) then
    write(*,'(A,I3,ES24.15)') 'FIXED_COORDINATES ',i,result%mode%residual
    if (i==equilibrium_repeats) exit
    if (.not. allocated(previous_metric)) allocate(previous_metric(4,SDIV,MDIV))
    previous_metric(1,:,:)=gama; previous_metric(2,:,:)=rho
    previous_metric(3,:,:)=alpha; previous_metric(4,:,:)=ww
    output=.false.; call rotation_solver; call solution_properties
    write(*,'(A,4ES24.15)') 'METRIC_RELATIVE_UPDATES ', &
      maxval(abs(gama-previous_metric(1,:,:)))/maxval(abs(gama)), &
      maxval(abs(rho-previous_metric(2,:,:)))/maxval(abs(rho)), &
      maxval(abs(alpha-previous_metric(3,:,:)))/maxval(abs(alpha)), &
      maxval(abs(ww-previous_metric(4,:,:)))/maxval(abs(ww))
  end if
  end do
  end if
  write(*,'(A,I0,1X,A)') 'PHYSICAL_STATUS ',result%status,trim(result%message)
  if (result%status/=NEUTRAL_OK) error stop 'physical f-mode candidate failed'
  ! Every comparison with a NaN is false, so these judgements are negated: a NaN fails, or switches its benchmark on.
  if (.not. (result%normalization_residual<=1.e-8_wp)) error stop 'physical_f_mode_driver: velocity normalization'
  write(*,'(A,9ES24.15)') 'PHYSICAL_RESULT ',e_at_h(h_center)*K_code**N_poly,r_ratio,Omega_e*K_code**(N_poly/2._wp), &
    result%kinetic_binding,result%mode%residual,result%mode%null_residual,result%metric_residual, &
    result%continuity_residual,result%surface_residual
  write(*,'(A,2ES24.15)') 'PHYSICAL_LOCAL normalization, Euler: ',result%normalization_residual,result%euler_residual
  write(*,'(A,16ES14.5)') 'EINSTEIN_DEFECT ',result%einstein_defect
  write(*,'(A,*(ES18.9,1X))') 'COEFFICIENTS ',result%mode%coefficients
  write(*,'(A,*(ES18.9,1X))') 'CANDIDATE_VALUES ',result%mode%candidate_values
  write(*,'(A,*(ES18.9,1X))') 'CANDIDATE_OVERLAPS ',result%mode%candidate_overlaps
  if (result%factorizations/=1) error stop 'physical_f_mode_driver: fixed-background factorization count'
  if (.not. (expected_tw<=0._wp)) then
    if (.not. (abs(result%kinetic_binding/expected_tw-1._wp)<=benchmark_tol)) &
      error stop 'physical_f_mode_driver: T/|W| benchmark'
  end if
  if (.not. (expected_omega<=0._wp)) then
    if (.not. (abs(Omega_e*K_code**(N_poly/2._wp)/expected_omega-1._wp)<=benchmark_tol)) &
      error stop 'physical_f_mode_driver: Omega benchmark'
  end if
  call write_stationary_f_mode(result,trim(mode_file))
  if (snapshot_action=="--capture") call candidate_snapshot(.true.)

contains

  subroutine candidate_snapshot(capture)
    logical, intent(in) :: capture
    integer :: file_unit, file_status, nr, nang, ncoef

    ! Store the writer inputs as unformatted data to preserve the converged candidate's bits.
    if (capture) then
      open(newunit=file_unit,file=trim(snapshot),status='replace',access='stream',form='unformatted',action='write')
      write(file_unit) size(result%r),size(result%mu),size(result%mode%coefficients)
      write(file_unit) result%status,result%eos_name,result%m_mode,result%n_s,result%n_mu,result%j_max,result%k_max, &
        result%hc,result%rep,result%Omega,result%model_mass,result%model_baryon_mass,result%kinetic_binding, &
        result%mode%residual,result%mode%null_residual,result%metric_residual,result%normalization_residual, &
        result%continuity_residual,result%surface_residual,result%mode%overlap,result%euler_residual, &
        result%point_trials,result%point_residuals,result%point_shift,result%einstein_defect,result%surface_density_fraction
      write(file_unit) result%r,result%mu,result%mode%coefficients,result%support,result%delta_U,result%h,result%Lhat, &
        result%delta_ur,result%delta_utheta,result%delta_uphi
    else
      open(newunit=file_unit,file=trim(snapshot),status='old',access='stream',form='unformatted',action='read')
      read(file_unit,iostat=file_status) nr,nang,ncoef
      if (file_status/=0) error stop 'invalid stationary candidate snapshot header'
      if (nr/=SDIV .or. nang/=MDIV-1 .or. ncoef/=(j_max+1)*(k_max+1)) error stop 'unexpected stationary candidate shape'
      allocate(result%r(nr),result%mu(nang),result%mode%coefficients(ncoef),result%support(nr,nang), &
        result%delta_U(nr,nang),result%h(nr,nang),result%Lhat(nr,nang),result%delta_ur(nr,nang), &
        result%delta_utheta(nr,nang),result%delta_uphi(nr,nang))
      read(file_unit) result%status,result%eos_name,result%m_mode,result%n_s,result%n_mu,result%j_max,result%k_max, &
        result%hc,result%rep,result%Omega,result%model_mass,result%model_baryon_mass,result%kinetic_binding, &
        result%mode%residual,result%mode%null_residual,result%metric_residual,result%normalization_residual, &
        result%continuity_residual,result%surface_residual,result%mode%overlap,result%euler_residual, &
        result%point_trials,result%point_residuals,result%point_shift,result%einstein_defect,result%surface_density_fraction
      read(file_unit) result%r,result%mu,result%mode%coefficients,result%support,result%delta_U,result%h,result%Lhat, &
        result%delta_ur,result%delta_utheta,result%delta_uphi
    end if
    close(file_unit)
  end subroutine candidate_snapshot

end program physical_f_mode_driver
