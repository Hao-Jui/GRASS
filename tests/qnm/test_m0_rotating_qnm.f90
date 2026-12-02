program test_m0_rotating_qnm
  ! Uniformly rotating m = 0 quasi-radial F mode on the displacement closure (records/qnm/m0_rotating_qnm.md),
  ! N=1 K=100 polytrope at e_c = 2.0e15, CI grid, full trial set (j_max, k_max): nonrotating limit of the F root
  ! (axis ratios 1 - delta continued from the axis-1 root, linear delta -> 0 extrapolant of Re(omega)^2 against the
  ! axis-1 root), row defects and radiation at the largest delta, refusals. Branch identity by the overlap of
  ! (sqrt(E c_s^2) b, sqrt(kappa-tilde) Omega-hat_0) with weight beta between neighbouring roots.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, THEORY_ST, model_family, MODEL_NS, solver_type, &
    angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, timing, &
    disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, Omega_e, &
    neutral_equilibrium_tol, initialize_theory, rho, gama, alpha, ww, enthalpy, omg, T_kin, mass_p, mass
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use axisymmetric_fluid_rows_mod, only: local_maps, prepare_local_maps
  use qnm_tensor_grid_mod, only: helicity_frame_jets, helicity_field_jets, helicity_tt_amplitude, &
    qnm_unknown_index, outgoing_factor
  use displacement_qnm_mod, only: displacement_qnm_setup, displacement_qnm_result, prepare_displacement_qnm, &
    evaluate_displacement_qnm, solve_displacement_qnm, displacement_point, displacement_grid_point, &
    displacement_projection, prepare_displacement_projection, displacement_quadrature_point, &
    accumulate_displacement_cowling, displacement_projection_column, displacement_tt_width
  use stationary_metric_mod, only: stationary_point
  use trial_functions_mod, only: trial_family_norms
  use test_utils, only: assert_true, max_or_nan, test_summary, inverse_matrix
  implicit none
  integer, parameter :: N_DELTAS = 3
  integer :: n_mu = 6, j_max = 5, k_max = 3
  real(wp) :: background_energy = 2.0e15_wp, start_omega = 0.7256_wp, axis_deltas(N_DELTAS) = [1.e-2_wp, 5.e-3_wp, &
    2.e-3_wp], limit_bar = 2.3e-3_wp, residual_bar = 1.e-8_wp, local_bar = 1.e-8_wp, overlap_bar = 0.9_wp
  real(wp) :: im_floor = 5.6e-6_wp
  ! Metric operator held as A0 + lambda A1 + lambda^2 A2 (prepare_displacement_qnm coefficient_form).
  logical :: coefficient_form = .false.
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  type(displacement_qnm_setup) :: setup
  type(displacement_qnm_result) :: result
  real(wp), allocatable :: rho0(:,:), gama0(:,:), alpha0(:,:), ww0(:,:), enthalpy0(:,:), omg0(:,:)
  real(wp) :: sigma2(0:N_DELTAS), extrapolant, line, r_e0, h_center0, nan, overlap, t0, t1
  complex(wp) :: omega_previous, omega_rotating
  complex(wp), allocatable :: previous(:)
  integer :: unit, ios, k
  namelist /m0_rotating_qnm/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, n_mu, &
    j_max, k_max, start_omega, axis_deltas, limit_bar, residual_bar, local_bar, overlap_bar, im_floor, coefficient_form

  nan = ieee_value(1._wp, ieee_quiet_nan)
  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_m0_rotating_qnm: missing parameter file'
  read(unit, nml=m0_rotating_qnm, iostat=ios); close(unit)
  if (ios /= 0) error stop 'test_m0_rotating_qnm: invalid parameters'
  if (any(axis_deltas <= 0._wp) .or. axis_deltas(1) <= axis_deltas(2) .or. axis_deltas(2) <= axis_deltas(3)) &
    error stop 'test_m0_rotating_qnm: axis_deltas must decrease'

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
  rho0 = rho; gama0 = gama; alpha0 = alpha; ww0 = ww; enthalpy0 = enthalpy; omg0 = omg
  r_e0 = r_e; h_center0 = h_center
  write(*,'(A,A,3I5,2I4)') 'RQNM_INPUT eos SDIV MDIV n_mu j_max k_max: ', trim(equation_of_state), SDIV, MDIV, &
    n_mu, j_max, k_max

  ! Axis 1: the F root from the stage-3b radial root, full trial set.
  call cpu_time(t0)
  call background(0._wp)
  call prepare()
  call root_at(cmplx(start_omega, 0._wp, wp))
  call assert_true('axis-1 F root converged', result%status == NEUTRAL_OK)
  call assert_true('axis-1 F root: no sign change of xi^r on any ray', result%ray_nodes == 0)
  sigma2(0) = real(result%omega, wp)**2
  omega_previous = result%omega
  previous = matmul(setup%transform, result%coefficients)

  ! Check 1: axis ratios 1 - delta from the smallest delta, each started at the previous root.
  do k = N_DELTAS, 1, -1
    call background(axis_deltas(k))
    call prepare()
    call root_at(omega_previous)
    call assert_true('rotating F root converged', result%status == NEUTRAL_OK)
    overlap = mode_overlap(result%coefficients, previous)
    write(*,'(A,ES11.3,A,ES22.13,A,ES12.4)') 'RQNM_CHECK1 delta ', axis_deltas(k), '  Re(omega)^2 ', &
      real(result%omega, wp)**2, '  overlap with the previous root ', overlap
    call assert_true('branch continued (overlap with the previous root)', overlap >= overlap_bar)
    call assert_true('rotating F root: no sign change of xi^r on any ray', result%ray_nodes == 0)
    sigma2(k) = real(result%omega, wp)**2
    omega_previous = result%omega
    previous = matmul(setup%transform, result%coefficients)
  end do
  omega_rotating = result%omega
  extrapolant = sigma2(N_DELTAS)-axis_deltas(N_DELTAS)*(sigma2(N_DELTAS-1)-sigma2(N_DELTAS))/ &
    (axis_deltas(N_DELTAS-1)-axis_deltas(N_DELTAS))
  line = sigma2(N_DELTAS)+(axis_deltas(2)-axis_deltas(N_DELTAS))*(sigma2(1)-sigma2(N_DELTAS))/ &
    (axis_deltas(1)-axis_deltas(N_DELTAS))
  write(*,'(A,ES22.13,A,ES22.13,A,ES12.4,A,ES12.4)') 'RQNM_CHECK1 axis-1 Re(omega)^2 ', sigma2(0), &
    '  linear extrapolant ', extrapolant, '  relative gap ', abs(extrapolant-sigma2(0))/sigma2(0), &
    '  middle point off the line (relative) ', (sigma2(2)-line)/sigma2(0)
  call assert_true('linear delta -> 0 extrapolant within the bar of the axis-1 root', &
    abs(extrapolant-sigma2(0)) <= limit_bar*sigma2(0))

  ! Checks 4-5 at the largest delta: row defects and radiation.
  write(*,'(A,2ES11.3,A,ES11.3)') 'RQNM_CHECK4 rows 3, 4 after the local solve (term-scaled) ', result%local_rows, &
    '  global baryon ratio ', result%baryon_ratio
  call assert_true('rows 3 and 4 hold pointwise', max_or_nan(result%local_rows) <= local_bar)
  call check_charge_projection()
  call overflowing_rows()
  call assert_true('reduced-system residual', result%reduced_residual <= residual_bar)
  call radiation()
  call family_shares()
  call cpu_time(t1)
  write(*,'(A,F9.1)') 'RQNM_COST cpu s (backgrounds, setups, roots): ', t1-t0

  ! Check 8: refusals.
  call refusals()
  call test_summary('m0_rotating_qnm')

contains

  ! Axis ratio 1 - delta at the central enthalpy of the axis-1 model, from the axis-1 state.
  subroutine background(delta)
    real(wp), intent(in) :: delta
    rho = rho0; gama = gama0; alpha = alpha0; ww = ww0; enthalpy = enthalpy0; omg = omg0
    r_e = r_e0; h_center = h_center0
    r_ratio = 1._wp-delta
    if (delta > 0._wp) call rotation_solver
    write(*,'(A,F9.5,A,ES14.6,A,ES12.4)') 'RQNM_BACKGROUND axis ratio ', r_ratio, '  Omega_e ', Omega_e, &
      '  T/|W| ', T_kin/abs(mass_p-mass+T_kin)
  end subroutine background

  subroutine prepare()
    integer :: ray
    call prepare_displacement_qnm(SDIV, n_mu, j_max, k_max, setup, coefficient_form=coefficient_form)
    write(*,'(A,I4,A,ES11.3)') 'RQNM_SETUP trials ', setup%nt, '  Gram condition ', setup%gram_condition
    if (setup%status == NEUTRAL_OK) write(*,'(A,*(I5))') 'RQNM_SURFACE cut indices ', &
      (count(setup%grid%s < setup%x(size(setup%x,1),ray)), ray = 1, n_mu)
    if (coefficient_form) write(*,'(A,ES11.3,A,L2)') 'RQNM_SETUP coefficient form degree guard gap ', &
      setup%coefficient_gap, '  held ', setup%coefficient_form
    call assert_true('setup accepted', setup%status == NEUTRAL_OK)
  end subroutine prepare

  subroutine root_at(start, incoming)
    complex(wp), intent(in) :: start
    logical, intent(in), optional :: incoming
    call solve_displacement_qnm(setup, start*[1._wp, 1._wp+1.e-3_wp, 1._wp-1.e-3_wp], result, &
      incoming_phase=incoming)
    write(*,'(A,2ES22.13,A,I3,A,I2)') 'RQNM_ROOT omega ', result%omega, '  iterations ', result%iterations, &
      '  status ', result%status
    write(*,'(A,ES11.3,A,ES11.3,A,ES11.3,A,ES11.3)') 'RQNM_RESIDUAL reduced ', result%reduced_residual, '  band ', &
      result%band_residual, '  rcond ', result%rcond, '  isolation |mu2/mu1| ', result%isolation
    write(*,'(A,2ES11.3,A,ES11.3,A,ES11.3,A,2I3)') 'RQNM_DEFECTS Euler rows 5:6 interior, band ', &
      result%euler_interior, result%euler_band, '  Lorenz ratio ', result%lorenz_ratio, '  TT ratio ', &
      result%tt_ratio, '  xi^r sign changes (equatorial ray, all rays) ', result%radial_nodes, result%ray_nodes
  end subroutine root_at

  ! Overlap on (sqrt(E c_s^2) b, sqrt(kappa-tilde) Omega-hat_0) with weight beta on the setup's quadrature, the
  ! neutral solver's selector measure (axisymmetric_neutral_mod.f90:285-286, :294); b and Omega-hat_0 from the
  ! displacement part of rows 3, 4, 7 and the local inverse. a is on the setup's basis, b on the trials of
  ! make_trial_functions (transform^-1 b on the setup's basis), as the previous axis left it.
  real(wp) function mode_overlap(a, b)
    complex(wp), intent(in) :: a(:), b(:)
    complex(wp) :: cross, cx(3,2), samples(2,2), xi(4,2), b_setup(size(b))
    real(wp) :: norms(2)
    integer :: i, j, v
    cross = 0._wp; norms = 0._wp
    b_setup = matmul(inverse_matrix(setup%transform), b)
    do j = 1, setup%grid%n_mu
      do i = 1, size(setup%weight,1)
        associate(maps => setup%quad_maps(i,j))
          xi(:,1) = matmul(setup%quad_xi(:,i,j,:), a)
          xi(:,2) = matmul(setup%quad_xi(:,i,j,:), b_setup)
          do v = 1, 2
            cx(:,v) = matmul(maps%displacement, xi(:,v))
            samples(1,v) = sqrt(maps%energy*maps%cs2)*(-cx(1,v)/maps%n)
            samples(2,v) = -sqrt(maps%kappa_tilde)*dot_product(maps%inverse(3,:), cx(:,v))
            norms(v) = norms(v)+setup%weight(i,j)*sum(abs(samples(:,v))**2)
          end do
          cross = cross+setup%weight(i,j)*sum(samples(:,1)*conjg(samples(:,2)))
        end associate
      end do
    end do
    mode_overlap = abs(cross)/sqrt(max(norms(1)*norms(2), tiny(1._wp)))
  end function mode_overlap

  ! Angular family shares (trial_family_norms) on the axis-0.99 setup, vectors given by their trial coefficients:
  ! the l = 0 or l = 2 trials alone classify as their family; on e_p + s e_q (p in l = 0, q in l = 2, trial Gram
  ! ratio rho = G_pp/G_qq > 1, s^2 = sqrt(rho)) the l = 0 share is rho/(rho+sqrt(rho)) > 1/2, while shares of the
  ! raw trial coefficients pick l = 2 (wrong variant).
  subroutine family_shares()
    real(wp) :: shares(0:k_max), diagonal(setup%nt), identity(setup%nt,setup%nt), rho
    complex(wp) :: trial(setup%nt)
    integer :: i, p, q, n_j

    n_j = j_max+1
    do i = 1, setup%nt
      diagonal(i) = dot_product(setup%inverse(:,i), matmul(setup%gram, setup%inverse(:,i)))
    end do
    trial = 0._wp
    trial(1:n_j) = 1._wp
    shares = shares_of(trial)
    write(*,'(A,*(ES11.3))') 'RQNM_SHARES l = 0 trials ', shares
    call assert_true('l = 0 trials alone classify l = 0', maxloc(shares, dim=1) == 1 .and. shares(0) >= 1._wp-1.e-10_wp)
    trial = 0._wp
    trial(n_j+1:2*n_j) = 1._wp
    trial((k_max+1)*n_j+1:(k_max+2)*n_j) = 1._wp
    trial((2*k_max+1)*n_j+1) = 1._wp
    shares = shares_of(trial)
    write(*,'(A,*(ES11.3))') 'RQNM_SHARES l = 2 trials ', shares
    call assert_true('l = 2 trials alone classify l = 2', maxloc(shares, dim=1) == 2 .and. shares(1) >= 1._wp-1.e-10_wp)
    p = maxloc(diagonal(1:n_j), dim=1)
    q = n_j+minloc(diagonal(n_j+1:2*n_j), dim=1)
    rho = diagonal(p)/diagonal(q)
    trial = 0._wp
    trial(p) = 1._wp
    trial(q) = rho**0.25_wp
    shares = shares_of(trial)
    write(*,'(A,2I4,ES11.3,A,*(ES11.3))') 'RQNM_SHARES mixed p, q, rho ', p, q, rho, '  shares ', shares
    call assert_true('mixed vector: l = 0 share is the trial Gram ratio', rho > 1.1_wp .and. &
      maxloc(shares, dim=1) == 1 .and. abs(shares(0)-rho/(rho+sqrt(rho))) <= 1.e-6_wp)
    ! Wrong variant: identity transform, inverse and Gram turn the family norms into raw coefficient norms.
    identity = 0._wp
    do i = 1, setup%nt
      identity(i,i) = 1._wp
    end do
    shares = trial_family_norms(j_max, k_max, .true., identity, identity, identity, trial)
    call assert_true('mixed vector: raw trial coefficients (wrong variant) classify l = 2', &
      maxloc(shares, dim=1) == 2)
  end subroutine family_shares

  function shares_of(trial) result(shares)
    complex(wp), intent(in) :: trial(:)
    real(wp) :: shares(0:k_max)
    shares = trial_family_norms(j_max, k_max, .true., setup%transform, setup%inverse, setup%gram, &
      matmul(setup%inverse, trial))
    shares = shares/sum(shares)
  end function shares_of

  ! Im omega / Re omega of the rotating root; decay (Im omega > 0) is barred only above three times the
  ! nonrotating floor at this grid (im_floor); the incoming phase must give the other sign.
  subroutine radiation()
    real(wp) :: ratio
    ratio = aimag(omega_rotating)/real(omega_rotating, wp)
    block
      type(displacement_qnm_setup) :: tt_setup
      type(displacement_projection) :: projection
      complex(wp), parameter :: ii = (0._wp, 1._wp)
      real(wp), parameter :: tt_bar = 1.e-10_wp, row_scale = 1.e-180_wp, transport_bar = 3.e-8_wp
      complex(wp), allocatable :: x(:), response(:), pencil(:,:), pencil_dlambda(:,:), u_jets(:,:,:,:)
      complex(wp) :: omega_r, unused, amplitude(4,4), tt(3,3), anchor
      real(wp) :: width, full_width, phase_width, power, slope, gap, refused, transported, wrong, wrong_r, fresh
      integer :: status, control, i, j, node, row, order, omitted, factors

      call prepare_displacement_qnm(SDIV, n_mu, j_max, k_max, tt_setup, coefficient_form=.true.)
      call assert_true('TT coefficient setup accepted', tt_setup%status == NEUTRAL_OK)
      call prepare_displacement_projection(tt_setup, projection, status)
      call assert_true('TT projection accepted', status == NEUTRAL_OK)
      if (tt_setup%status /= NEUTRAL_OK .or. status /= NEUTRAL_OK .or. .not. allocated(result%coefficients)) &
        error stop 'TT check requires a rotating root and its projection'
      x = result%coefficients
      omega_r = cmplx(real(omega_rotating, wp), 0._wp, wp)

      do control = 1, 2
        if (control == 2) then
          ! Scale a fluid row and its source together so only the planted, zero-weight trial overflows in the solve.
          omitted = minloc(abs(x), dim=1)
          x(omitted) = 0._wp
          j = 1
          i = count(tt_setup%fluid(:,j))/2
          node = i+(j-1)*tt_setup%grid%n_s
          row = qnm_unknown_index(n_mu, tt_setup%powers, 1, i, j)
          do order = 0, 2
            tt_setup%vacuum_terms(1,order)%diagonal(1:600:10,node) = &
              row_scale*tt_setup%vacuum_terms(1,order)%diagonal(1:600:10,node)
          end do
          tt_setup%kernel_matter(1,:,i,j) = row_scale*tt_setup%kernel_matter(1,:,i,j)
          projection%rhs0(row,:) = row_scale*projection%rhs0(row,:)
          projection%rhs1(row,:) = row_scale*projection%rhs1(row,:)
          projection%rhs0(row,omitted) = 1.e180_wp*outgoing_factor(tt_setup%grid%s(i), tt_setup%grid%r_e, &
            tt_setup%mass, ii*omega_r)
        end if

        call displacement_tt_width(tt_setup, omega_rotating, x, width, projection=projection)
        call evaluate_displacement_qnm(tt_setup, omega_r, unused, status, metric=response, pencil=pencil, &
          pencil_dlambda=pencil_dlambda, pencil_only=.true., skip_rcond=.true., skip_residual=.true., &
          projection=projection, metric_coefficients=x, factorizations=factors)
        full_width = nan
        if (status == NEUTRAL_OK) then
          slope = real(dot_product(x, matmul(ii*pencil_dlambda, x)), wp)
          call helicity_field_jets(tt_setup%grid, tt_setup%powers, response, u_jets, &
            radial_reach=tt_setup%grid%radial_reach, jet_count=2)
          power = 0._wp
          do j = 1, n_mu
            call helicity_tt_amplitude(u_jets(1,tt_setup%grid%n_s,j,:), tt_setup%grid%mu(j), amplitude, tt)
            power = power+tt_setup%grid%wm(j)*sum(abs(tt)**2)
          end do
          full_width = -(real(omega_r,wp)*tt_setup%grid%r_e**2/16._wp)*power/slope
        end if
        if (control == 2) then
          write(*,'(A,2ES25.16,4I6)') 'RQNM_TT_OMITTED width directional, full; status, LU count, trial, row ', &
            width, full_width, status, factors, omitted, row
          exit
        end if
        gap = huge(1._wp)
        if (ieee_is_finite(full_width) .and. full_width /= 0._wp) gap = abs(width-full_width)/abs(full_width)
        write(*,'(A,4ES25.16)') 'RQNM_TT width directional, full, relative gap, bar ', width, full_width, gap, tt_bar
        call assert_true('directional TT width agrees with the full pencil', gap <= tt_bar)
        call displacement_tt_width(tt_setup, omega_rotating, ii*x, phase_width, projection=projection)
        call assert_true('TT width invariant under x to i x', abs(phase_width-width) <= tt_bar*abs(width))
        call displacement_tt_width(tt_setup, omega_rotating, 0._wp*x, refused, projection=projection)
        call assert_true('TT refuses zero slope', ieee_is_nan(refused))
        call displacement_tt_width(tt_setup, cmplx(0._wp, aimag(omega_rotating), wp), x, refused, projection=projection)
        call assert_true('TT refuses an imaginary-axis root', ieee_is_nan(refused))
        x(1) = cmplx(nan, 0._wp, wp)
        call displacement_tt_width(tt_setup, omega_rotating, x, refused, projection=projection)
        call assert_true('TT refuses a non-finite coefficient', ieee_is_nan(refused))
        x(1) = result%coefficients(1)
        ! Transport from the factor held at a damped, offset anchor (records/qnm/tt_transport_test.md): dl has both
        ! parts, so the wrong shift conj(dl), reached through omega' = 2 Re anchor - omega_r, moves the width.
        anchor = omega_rotating+cmplx(3.e-6_wp, 3.e-6_wp, wp)
        call evaluate_displacement_qnm(tt_setup, anchor, unused, status, pencil=pencil, pencil_only=.true., &
          skip_rcond=.true., skip_residual=.true., projection=projection)
        call displacement_tt_width(tt_setup, omega_r, x, transported, projection=projection, anchor=anchor)
        wrong_r = 2._wp*real(anchor, wp)-real(omega_r, wp)
        call displacement_tt_width(tt_setup, cmplx(wrong_r, 0._wp, wp), x, wrong, projection=projection, anchor=anchor)
        wrong = wrong*real(omega_r, wp)/wrong_r
        write(*,'(A,4ES12.4)') 'RQNM_TT_TRANSPORT |dl|, relative gap, conj(dl) gap, bar ', abs(omega_r-anchor), &
          abs(transported-width)/abs(width), abs(wrong-width)/abs(width), transport_bar
        call assert_true('transported TT width within the bar', abs(transported-width) <= transport_bar*abs(width))
        call assert_true('conj(dl) transport misses the bar', abs(wrong-width) > transport_bar*abs(width))
        call displacement_tt_width(tt_setup, omega_r, x, refused, projection=projection, anchor=anchor+(1.e-4_wp, 0._wp))
        call assert_true('transport refuses |dl| above the guard', ieee_is_nan(refused))
        call displacement_tt_width(tt_setup, omega_rotating, x, fresh, projection=projection)
        call assert_true('fallback fresh TT width bitwise', fresh == width)
        call displacement_tt_width(tt_setup, omega_r, x, refused, projection=projection, anchor=anchor)
        call assert_true('transport refuses a factor no longer held', ieee_is_nan(refused))
      end do
    end block
    call root_at(omega_rotating, incoming=.true.)
    write(*,'(A,ES12.4,A,ES12.4,A,ES12.4,A,I2)') 'RQNM_CHECK5 Im omega/Re omega outgoing ', ratio, &
      '  incoming ', aimag(result%omega)/real(result%omega, wp), '  3x floor ', 3._wp*im_floor, &
      '  incoming status ', result%status
    if (abs(ratio) > 3._wp*im_floor) then
      call assert_true('radiation: decay above the floor', ratio > 0._wp)
    else
      write(*,'(A)') 'RQNM_CHECK5 below three times the nonrotating floor: sign reported, not barred'
    end if
  end subroutine radiation

  subroutine check_charge_projection()
    type(displacement_projection) :: projection
    type(stationary_point) :: point, refused
    type(local_maps) :: original, gamma_maps
    complex(wp), parameter :: zero = (0._wp,0._wp), one = (1._wp,0._wp), no_h(4,4) = zero
    real(wp), parameter :: no_xi(4) = 0._wp, bar = 1.e-13_wp
    complex(wp) :: d0(setup%nt,setup%nt), column(setup%nt), reference(setup%nt), h(4,4), frame(6,4,4,10)
    complex(wp) :: energy, domega, momentum(2), hu(4), huu, driven_b
    real(wp) :: b(setup%nt), dj(setup%nt), z(setup%nt), scale(setup%nt), gap(setup%nt), defects(3), radius, weight, w, c, jc
    integer :: i, j, k, mode, status, native_status
    logical :: matches

    j = 1
    i = minloc(abs(setup%x(:size(setup%weight,1),j)/(1._wp-setup%x(:size(setup%weight,1),j)) &
      -0.7_wp*setup%x(size(setup%x,1),j)/(1._wp-setup%x(size(setup%x,1),j))), dim=1)
    call displacement_quadrature_point(setup, i, j, point, radius)
    original = setup%quad_maps(i,j)
    weight = setup%weight(i,j)
    call prepare_local_maps(point, log(original%h), gamma_maps, status, adiabatic_index=5._wp/3._wp)
    call assert_true('charge projection fixture', status == NEUTRAL_OK .and. Omega_e > 0._wp .and. weight > 0._wp)
    if (status /= NEUTRAL_OK) return
    call helicity_frame_jets(radius, setup%grid%mu(j), frame)
    do mode = 1, 3
      setup%fixed_rotation = mode == 2
      if (mode == 3) setup%quad_maps(i,j) = gamma_maps
      w = merge(-weight, weight, mode == 3)
      setup%weight(i,j) = w
      associate(maps => setup%quad_maps(i,j))
        c = -maps%fluid(3,1)/maps%h
        jc = maps%j*c
        d0 = zero
        call accumulate_displacement_cowling(setup, i, j, point, b, dj, d0, status)
        call assert_true('charge projection Cowling status', status == NEUTRAL_OK)
        z = dj-jc*b
        defects = 0._wp
        matches = .true.
        do k = 1, setup%nt
          call displacement_point(point, maps, zero, setup%quad_xi(:,i,j,k), no_h, status, energy=energy, &
            delta_omega=domega, fixed_rotation=setup%fixed_rotation)
          call assert_true('charge projection native D0 status', status == NEUTRAL_OK)
          reference = w*(b*(energy+maps%j*domega)+dj*domega)
          scale = abs(w)*(abs(maps%energy*c*b*b(k))+abs(z*domega))
          gap = abs(d0(:,k)-reference)/max(scale,tiny(1._wp))
          matches = matches .and. all(gap <= bar)
          defects(1) = max(defects(1), maxval(gap))
        end do
        call prepare_displacement_projection(setup, projection, status)
        call assert_true('charge projection preparation status', status == NEUTRAL_OK)
        if (status /= NEUTRAL_OK) exit
        do k = 1, 10
          h = frame(1,:,:,k)
          hu = matmul(h,point%u)
          huu = sum(point%u*hu)
          driven_b = -0.5_wp*(huu+sum(point%gi*h))
          call displacement_point(point, maps, zero, no_xi, h, status, energy=energy, delta_omega=domega, &
            fixed_rotation=setup%fixed_rotation)
          call assert_true('charge projection native C0 status', status == NEUTRAL_OK)
          reference = w*(b*(energy+maps%j*domega)+dj*domega)
          scale = abs(w)*(abs(maps%energy*c*b*driven_b)+abs(z*domega)+0.5_wp*abs(maps%energy*b*huu))
          gap = abs(projection%c0(:,k,i,j)-reference)/max(scale,tiny(1._wp))
          matches = matches .and. all(gap <= bar)
          defects(2) = max(defects(2), maxval(gap))
          call displacement_point(point, maps, one, no_xi, h, status, momentum=momentum, &
            fixed_rotation=setup%fixed_rotation)
          call assert_true('charge projection native C1 status', status == NEUTRAL_OK)
          reference = w*(setup%quad_xi(1,i,j,:)*momentum(1)+setup%quad_xi(2,i,j,:)*momentum(2))
          scale = abs(w)*(abs(setup%quad_xi(1,i,j,:)*momentum(1))+abs(setup%quad_xi(2,i,j,:)*momentum(2)))
          gap = abs(projection%c1(:,k,i,j)-reference)/max(scale,tiny(1._wp))
          matches = matches .and. all(gap <= bar)
          defects(3) = max(defects(3), maxval(gap))
        end do
      end associate
      write(*,'(A,I2,3ES12.4)') 'CHARGE_PROJECTION D0 C0 C1 ', mode, defects
      call assert_true('charge projection term-scaled defects', matches)
    end do

    setup%quad_maps(i,j) = original
    setup%fixed_rotation = .false.
    setup%weight(i,j) = 0._wp
    refused = point
    refused%g(1,1) = abs(point%g(1,1))+1._wp
    call displacement_point(refused, original, one, no_xi, no_h, native_status, momentum=momentum)
    call displacement_projection_column(setup, i, j, refused, one, no_xi, no_h, b, dj, column, status)
    call assert_true('charge projection refuses non-timelike point', status == NEUTRAL_BAD_INPUT .and. status == native_status)

    h = sum(frame(1,:,:,:),dim=3)
    call displacement_point(point, original, one, no_xi, h, native_status, momentum=momentum)
    call displacement_projection_column(setup, i, j, point, one, no_xi, h, b, dj, column, status)
    call assert_true('charge projection valid zero weight', status == NEUTRAL_OK .and. status == native_status .and. all(column == zero))
    h(1,1) = cmplx(nan,0._wp,wp)
    call displacement_point(point, original, one, no_xi, h, native_status, momentum=momentum)
    call displacement_projection_column(setup, i, j, point, one, no_xi, h, b, dj, column, status)
    call assert_true('charge projection refuses NaN at zero weight', status == NEUTRAL_BAD_INPUT .and. status == native_status)
    setup%weight(i,j) = weight
  end subroutine check_charge_projection

  ! A node whose row 4 overflows after the local solve must leave local_rows non-finite. The inputs stay finite, so
  ! the node is not refused: its trial carries only the eigenvector's unit component and its local inverse sends
  ! row 3 = 2 to delta Omega = 0.95 huge. Cowling, where the grid nodes feed only the Euler and row diagnostics.
  subroutine overflowing_rows()
    type(displacement_qnm_setup) :: planted
    type(stationary_point) :: point
    complex(wp), allocatable :: coefficients(:)
    complex(wp), parameter :: no_h(4,4) = (0._wp, 0._wp)
    complex(wp) :: value
    real(wp) :: rows(2), defects(2), xi(4)
    integer :: i, j, peak, status
    planted = setup
    call evaluate_displacement_qnm(planted, omega_rotating, value, status, cowling=.true., coefficients=coefficients)
    call assert_true('Cowling eigenvector at the rotating root', status == NEUTRAL_OK)
    if (status /= NEUTRAL_OK) return
    peak = maxloc(abs(coefficients), dim=1)
    j = 1
    i = count(planted%fluid(:,j))/2
    xi = [2._wp/planted%maps(i,j)%displacement(1,1), 0._wp, 0._wp, 0._wp]
    planted%xi(:,i,j,:) = 0._wp
    planted%xi(:,i,j,peak) = xi
    planted%maps(i,j)%inverse = 0._wp
    planted%maps(i,j)%inverse(3,1) = -0.475_wp*huge(1._wp)
    call displacement_grid_point(planted, i, j, point)
    call displacement_point(point, planted%maps(i,j), (0._wp, 1._wp)*omega_rotating, &
      xi*real(coefficients(peak), wp), no_h, status, row_defects=defects)
    call assert_true('planted node: unit component, status OK, row 4 overflows', planted%fluid(i,j) .and. &
      abs(coefficients(peak)-1._wp) <= 4._wp*epsilon(1._wp) .and. status == NEUTRAL_OK .and. &
      .not. all(ieee_is_finite(defects)))
    call evaluate_displacement_qnm(planted, omega_rotating, value, status, cowling=.true., local_rows=rows)
    write(*,'(A,2I5,2(A,2ES11.3),A,I0)') 'RQNM_OVERFLOW node', i, j, '  row defects ', defects, '  local_rows ', &
      rows, '  status ', status
    call assert_true('an overflowing node leaves local_rows non-finite', status == NEUTRAL_OK .and. &
      .not. all(ieee_is_finite(rows)))
  end subroutine overflowing_rows

  ! lambda = 0, differential rotation, non-GR theory, non-finite background, the l-sector subset with rotation and
  ! a rotating Omega on an unflattened background, each refused without a finite value.
  subroutine refusals()
    type(displacement_qnm_setup) :: refused
    complex(wp) :: value
    real(wp) :: saved
    integer :: status
    call evaluate_displacement_qnm(setup, (0._wp, 0._wp), value, status)
    call refusal('lambda = 0', status, value)
    solver_type = 'const_j'
    call prepare_displacement_qnm(SDIV, n_mu, j_max, k_max, refused)
    solver_type = 'uniform'
    call evaluate_displacement_qnm(refused, omega_rotating, value, status)
    call refusal('differential rotation law', status, value)
    active_theory = THEORY_ST
    call prepare_displacement_qnm(SDIV, n_mu, j_max, k_max, refused)
    active_theory = THEORY_GR
    call evaluate_displacement_qnm(refused, omega_rotating, value, status)
    call refusal('scalar-tensor theory', status, value)
    saved = enthalpy(5,5)
    enthalpy(5,5) = nan
    call prepare_displacement_qnm(SDIV, n_mu, j_max, k_max, refused)
    enthalpy(5,5) = saved
    call evaluate_displacement_qnm(refused, omega_rotating, value, status)
    call refusal('non-finite background', status, value)
    call prepare_displacement_qnm(SDIV, n_mu, j_max, k_max, refused, exclude_monopole=.true.)
    call evaluate_displacement_qnm(refused, omega_rotating, value, status)
    call refusal('l-sector subset with rotation', status, value)
    saved = r_ratio
    r_ratio = 1._wp
    call prepare_displacement_qnm(SDIV, n_mu, j_max, k_max, refused)
    r_ratio = saved
    call evaluate_displacement_qnm(refused, omega_rotating, value, status)
    call refusal('rotation on an unflattened background', status, value)
  end subroutine refusals

  subroutine refusal(label, status, value)
    character(len=*), intent(in) :: label
    integer, intent(in) :: status
    complex(wp), intent(in) :: value
    write(*,'(A,A,A,I0)') 'RQNM_REFUSAL ', label, ' status: ', status
    call assert_true('refused without a finite result: '//label, status /= NEUTRAL_OK .and. &
      .not. (ieee_is_finite(real(value, wp)) .and. ieee_is_finite(aimag(value))))
  end subroutine refusal
end program test_m0_rotating_qnm
