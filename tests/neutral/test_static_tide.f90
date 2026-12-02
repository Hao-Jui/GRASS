program test_static_tide
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod
  use eos_mod, only: loadEos, p_at_e, h_at_p, p_at_e_dual
  use ad_mod, only: dual, dual_var
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere, k2_from_surface_y
  use rotation_solver_mod, only: rotation_solver
  use spin_workspace_mod, only: radial_quad_weights, angular_quad_weights
  use analysis_mod, only: moment_inertia
  use stationary_f_mode_mod, only: static_tide_result, solve_static_tide, match_static_tide_exterior, static_tide_exterior_pair
  use axisymmetric_neutral_mod, only: axisymmetric_mode, solve_axisymmetric_neutral
  use perturbation_grid_mod, only: perturbation_radial_nodes
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use toolkit_mod, only: interp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE
  use test_utils
  implicit none
  real(wp), parameter :: density_unit = 1.61930347e-18_wp
  real(wp) :: epsilon_bar = 0.144384_wp, k2_ref = 0.0738907404656207_wp, y_ref = 0.8659280276021700_wp
  real(wp) :: i_ref = 39.753395_wp
  real(wp) :: y_tied_ref = 0.8134693704969433_wp
  type(static_tide_result) :: tide, tied, invalid
  type(axisymmetric_mode) :: axisymmetric
  type(dual) :: dp
  real(wp) :: error(3), tov_k2, tov_y, moi(2), t0, t1, matched, cc, yy, nan, saved_surface_s
  integer :: resolution, n_res, grids(3), i_out, i_match(2), status, i, b
  real(wp) :: nested_y(141,3), nested_r(141), y_minus(3), y_plus(3), vacuum_defect(3)
  logical :: diagnose, independent_fields, refined, refused
  character(len=32) :: argument

  grids = [201,401,801]; n_res = 2
  call get_command_argument(1,argument)
  ! The low-compactness fixture uses a second point on the same TOV sequence.
  if (trim(argument) == 'low-compactness') then
    epsilon_bar = 0.0636_wp; k2_ref = 0.129053956689404406_wp
    y_ref = 0.5787317745679741796_wp; y_tied_ref = 0.564024001150000144_wp
    i_ref = 32.865610_wp
    call get_command_argument(2,argument)
    if (command_argument_count() > 2 .or. (command_argument_count() == 2 .and. trim(argument) /= '801')) &
      error stop 'test_static_tide: expected low-compactness with optional 801'
  else if (command_argument_count() > 1) then
    error stop 'test_static_tide: expected at most one argument'
  end if
  diagnose = trim(argument) == 'diagnose'
  independent_fields = trim(argument) == 'six-field'
  if (independent_fields) then
    grids(1) = 401; n_res = 1
  end if
  ! Equilibrium on 1601 nodes, perturbations on 401: the frozen-donor setting of records/qnm/background_error_split.md.
  refined = trim(argument) == 'refined'
  refused = trim(argument) == 'refinement-refused'
  if (refined) then
    grids(1) = 1601; n_res = 1; background_refinement = 4
  end if
  if (refused) then
    grids(1) = 201; n_res = 1
  end if
  if (trim(argument) == '801') n_res = 3
  if (diagnose) n_res = 3
  if (len_trim(argument) > 0 .and. trim(argument) /= '801' .and. .not. diagnose .and. .not. independent_fields .and. &
    .not. refined .and. .not. refused) &
    error stop 'test_static_tide: invalid finest grid'
  nan = ieee_value(0._wp,ieee_quiet_nan)
  call match_static_tide_exterior(0._wp,1._wp,1._wp,2._wp,matched,status)
  call assert_true('zero mass refused',status == NEUTRAL_BAD_INPUT)
  call match_static_tide_exterior(1._wp,2._wp,3._wp,2._wp,matched,status)
  call assert_true('horizon refused',status == NEUTRAL_BAD_INPUT)
  call match_static_tide_exterior(1._wp,7._wp,6._wp,2._wp,matched,status)
  call assert_true('interior matching refused',status == NEUTRAL_BAD_INPUT)
  call match_static_tide_exterior(1._wp,7._wp,8._wp,nan,matched,status)
  call assert_true('NaN matching refused',status == NEUTRAL_BAD_INPUT)
  do i = 1, 3
    cc = 0.10_wp+0.025_wp*i
    yy = 0.5_wp+0.25_wp*i
    call match_static_tide_exterior(cc,1._wp,1._wp,yy,matched,status)
    call assert_true('surface match finite',status == NEUTRAL_OK .and. ieee_is_finite(matched))
    call assert_rel_near('surface match equals shared closed form',k2_from_surface_y(cc,yy),matched,1.e-8_wp)
  end do
  do resolution = 1, n_res
    call cpu_time(t0)
    SDIV = grids(resolution); MDIV = 41
    if (allocated(radial_quad_weights)) then
      write(*,'(A,2I6)') 'STATIC_RESET_QUADRATURE old new sizes: ',size(radial_quad_weights),SDIV
      deallocate(radial_quad_weights)
    end if
    if (allocated(angular_quad_weights)) deallocate(angular_quad_weights)
    active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
    angular_collocation = COLLOCATION_LEG; shooting = SHOOT_FIX2_RP
    run_task = shoot; output = .false.; timing = .false.; disk_present = .false.
    eos_file = 'neutral_N1_K100'; r_ratio = 1._wp
    if (refined) then
      shooting = SHOOT_2D; FIX2 = 'neutral'; neutral_equilibrium_tol = 1.e-12_wp
    end if
    call initialize_theory()
    call loadEos
    e_center = epsilon_bar*C*C*KSCALE/(density_unit*100._wp)
    p_center = p_at_e(e_center); h_center = h_at_p(p_center)
    call make_grid
    call GridTrig
    call sphere(tov_k2,tov_y)
    call rotation_solver
    call assert_true('GR spherical static input',active_theory == THEORY_GR .and. r_ratio == 1._wp .and. &
      Omega_e == 0._wp .and. all(ww == 0._wp) .and. MDIV-1 == 40)
    call assert_rel_near('fixed central density',epsilon_bar,e_center*density_unit*100._wp/(C*C*KSCALE),1.e-14_wp)
    i_out = 1+7*(perturbation_radial_nodes()-1)/10
    i_match = [1+6*(perturbation_radial_nodes()-1)/10,1+13*(perturbation_radial_nodes()-1)/20]
    if (refused) background_refinement = 0
    write(*,'(A,7I6,2ES24.15)') 'STATIC_INPUT GR Omega=0 m=2 fields=h,K; SDIV MDIV rays out match pair: ', &
      SDIV,MDIV,MDIV-1,i_out,i_match,1,epsilon_bar,r_ratio
    write(*,'(A,2ES24.15)') 'STATIC_TOV k2 y: ',tov_k2,tov_y
    if (independent_fields) then
      call solve_static_tide(i_out,i_match,.false.,tide,full_model=.true.)
    else
      call solve_static_tide(i_out,i_match,.false.,tide)
    end if
    write(*,'(A,I0,ES24.15)') 'STATIC_BAND status rcond: ',tide%status,tide%rcond
    if (tide%status == NEUTRAL_LINEAR_FAILURE .and. .not. independent_fields) then
      call solve_static_tide(i_out,i_match,.false.,tide,equation_pair=2)
      write(*,'(A,I0,ES24.15)') 'STATIC_ALTERNATIVE status rcond: ',tide%status,tide%rcond
    end if
    if (tide%status /= NEUTRAL_OK) error stop 'static tide solve failed'
    call assert_true('finite tidal results',all(ieee_is_finite(tide%k2)) .and. ieee_is_finite(tide%y_surface))
    write(*,'(A,I5,5ES24.15)') 'STATIC_RESULT SDIV C k2(2) y relative_error: ', &
      SDIV,tide%compactness,tide%k2,tide%y_surface,tide%k2(1)/k2_ref-1._wp
    write(*,'(A,3ES24.15)') 'STATIC_PROFILE h K band_residual: ',tide%angular_deviation,tide%band_residual
    do b = 1, 4
      write(*,'(A,I1,4ES24.15)') 'STATIC_EINSTEIN_RMS row ',b,tide%einstein_rms(b,:)
    end do
    if (independent_fields) then
      write(*,'(A,ES24.15)') 'STATIC_RADIAL_CONSTRAINT ', &
        maxval(abs(tide%radial_metric+tide%h))/maxval(abs(tide%h))
      call assert_rel_near('six-field static known answer',k2_ref,tide%k2(1),1.e-3_wp)
      call test_summary('static_tide')
      stop
    end if
    if (refined) then
      call assert_rel_near('refined k2 equals the frozen 1601 donor value',0.07389074322886020_wp,tide%k2(1),1.e-10_wp)
      call solve_axisymmetric_neutral(1,1,1.e-6_wp,1.e-8_wp,[real(wp)::],0.7_wp,axisymmetric)
      call assert_true('m=0 neutral refused with refinement',axisymmetric%status == NEUTRAL_BAD_INPUT .and. &
        index(axisymmetric%message,'background_refinement') > 0)
      call test_summary('static_tide')
      stop
    end if
    if (diagnose) then
      call diagnose_static_tide(tide,i_match(2),resolution)
      cycle
    end if
    call solve_static_tide(i_out,i_match,.true.,tied)
    if (tied%status /= NEUTRAL_OK) error stop 'tied static solve failed'
    write(*,'(A,I5,3ES24.15)') 'STATIC_TIED SDIV y k2(2): ',SDIV,tied%y_surface,tied%k2
    error(resolution) = abs(tide%k2(1)/k2_ref-1._wp)
    if (resolution > 1) write(*,'(A,ES24.15)') 'STATIC_OBSERVED_ORDER ', &
      log(error(resolution-1)/error(resolution))/log(2._wp)
    call cpu_time(t1)
    write(*,'(A,F12.6)') 'STATIC_CPU_SECONDS ',t1-t0
    if (resolution /= n_res) cycle
    call assert_rel_near('G1 k2',k2_ref,tide%k2(1),1.e-3_wp)
    call assert_rel_near('G2 exact surface y',y_ref,tide%y_surface,3.e-3_wp)
    call assert_rel_near('G2 tied surface y',y_tied_ref,tied%y_surface,3.e-3_wp)
    call assert_rel_near('G3 matching radius',tide%k2(1),tide%k2(2),3.e-4_wp)
    do i = 1, SDIV
      sound_speed(i) = 0._wp
      if (energy(i,1) > 0._wp) then
        dp = p_at_e_dual(dual_var(energy(i,1)))
        sound_speed(i) = dp%der
      end if
    end do
    moi = moment_inertia()
    call assert_rel_near('slow-rotation I against TOV and Hartle',i_ref*(density_unit/RHO_UNI)**1.5_wp, &
      moi(1),3.e-4_wp)
    call assert_rel_near('moment_inertia surface y',y_ref,moi(2),3.e-4_wp)
    write(*,'(A,2ES24.15)') 'STATIC_MOMENT_INERTIA y relative_error: ',moi(2),moi(2)/y_ref-1._wp
    call solve_static_tide(0,i_match,.false.,invalid)
    call assert_true('invalid outer node refused',invalid%status == NEUTRAL_BAD_INPUT)
    call solve_static_tide(i_out,[2,i_out],.false.,invalid)
    call assert_true('invalid matching nodes refused',invalid%status == NEUTRAL_BAD_INPUT)
    i = (SDIV+1)/2
    saved_surface_s = s_gp(i); s_gp(i) = s_gp(i)+0.25_wp*DS
    call solve_static_tide(i_out,i_match,.false.,invalid)
    call assert_true('nonuniform grid refused with message',invalid%status == NEUTRAL_BAD_INPUT .and. &
      index(invalid%message,'Green representation') > 0)
    s_gp(i) = saved_surface_s
    Omega_e = 1._wp
    call solve_static_tide(i_out,i_match,.false.,invalid)
    call assert_true('rotation refused',invalid%status == NEUTRAL_BAD_INPUT)
    Omega_e = 0._wp
  end do
  if (diagnose) then
    write(*,'(A)') '# NESTED index s R_over_Rstar y201 y401 y801 delta201_401 delta401_801'
    do i = 1, 141
      write(*,'(A,I5,7ES24.15)') 'NESTED ',i,real(i-1,wp)*SMAX/200._wp,nested_r(i),nested_y(i,:), &
        nested_y(i,1)-nested_y(i,2),nested_y(i,2)-nested_y(i,3)
    end do
    write(*,'(A,3ES24.15)') 'LOCAL_Y_MINUS ',y_minus
    write(*,'(A,3ES24.15)') 'LOCAL_Y_PLUS ',y_plus
    write(*,'(A,3ES24.15)') 'LOCAL_VACUUM_MAX ',vacuum_defect
    stop
  end if
  call test_summary('static_tide')
contains
  subroutine diagnose_static_tide(result,match_index,level)
    type(static_tide_result), intent(in) :: result
    integer, intent(in) :: match_index, level
    real(wp) :: values(2), derivatives(2), coefficients(2), z, yy, exact_h, exact_y, defect, fit_k2
    real(wp), allocatable :: dhds(:), d2hds2(:), dads(:), d2ads2(:), interior_y(:)
    integer :: j, ni, stride, fit_status

    j = match_index
    z = result%areal_r(j)/result%stellar_mass; yy = result%y(j)
    call static_tide_exterior_pair(result%stellar_mass,result%areal_r(j),values,derivatives)
    call match_static_tide_exterior(result%stellar_mass,result%radius,result%areal_r(j),yy,fit_k2,fit_status, &
      response_ratio=coefficients(2))
    if (fit_status /= NEUTRAL_OK) error stop 'static tide diagnostic fit failed'
    coefficients(1) = result%h(j,1)/(values(1)+coefficients(2)*values(2))
    coefficients(2) = coefficients(2)*coefficients(1)
    vacuum_defect(level) = 0._wp
    write(*,'(A)') '# VACUUM SDIV index s R_over_Rstar relative_h_defect y_numeric y_exact'
    do j = 2, size(result%r)
      if (result%r(j) <= r_e) cycle
      call static_tide_exterior_pair(result%stellar_mass,result%areal_r(j),values,derivatives)
      exact_h = dot_product(coefficients,values)
      exact_y = result%areal_r(j)/result%stellar_mass*dot_product(coefficients,derivatives)/exact_h
      defect = result%h(j,1)/exact_h-1._wp
      vacuum_defect(level) = max(vacuum_defect(level),abs(defect))
      write(*,'(A,2I6,6ES24.15)') 'VACUUM ',SDIV,j,result%s(j),result%areal_r(j)/result%radius, &
        defect,result%y(j),exact_y,result%y(j)-exact_y
    end do
    call static_tide_exterior_pair(result%stellar_mass,result%radius,values,derivatives)
    y_plus(level) = result%radius/result%stellar_mass*dot_product(coefficients,derivatives)/dot_product(coefficients,values)
    ni = count(result%r < r_e)
    allocate(dhds(ni),d2hds2(ni),dads(ni),d2ads2(ni),interior_y(ni))
    call deriv_s_and_ss_1d(result%h(:ni,1),dhds,d2hds2)
    call deriv_s_and_ss_1d(alpha(:ni,1),dads,d2ads2)
    interior_y = 2._wp
    do j = 2, ni
      z = result%s(j)*(1._wp-result%s(j))
      interior_y(j) = z*dhds(j)/result%h(j,1)/(1._wp+z*dads(j))
    end do
    call interp(result%s(:ni),interior_y,ni,0.5_wp,y_minus(level))
    write(*,'(A,I5,I6,8ES24.15)') 'LOCAL_SURFACE SDIV inner_node subcell y_reported y_minus y_plus jump minus_ref plus_ref C: ', &
      SDIV,ni,(0.5_wp-result%s(ni))/DS,result%y_surface,y_minus(level),y_plus(level), &
      y_plus(level)-y_minus(level),y_minus(level)-y_ref,y_plus(level)-y_ref,result%compactness
    stride = 2**(level-1)
    nested_y(:,level) = result%y(1:size(result%r):stride)
    nested_y(1,level) = 2._wp
    if (level == 1) nested_r = result%areal_r(1:size(result%r):stride)/result%radius
  end subroutine diagnose_static_tide
end program test_static_tide
