program test_qnm_tensor_grid
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, SMAX, DS, DM, r_e, allocate_fields
  use grid_mod, only: make_grid
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry
  use perturbation_grid_mod, only: stationary_grid, prepare_stationary_grid, angular_derivative_matrices, &
    solve_band_system
  use qnm_tensor_grid_mod, only: qnm_grid, prepare_qnm_grid, helicity_powers, helicity_frame_jets, &
    helicity_components, qnm_node_block, qnm_unknown_index, assemble_qnm_metric_band, assemble_qnm_field_band, &
    HELICITY_Z_INDICES, classify_qnm_root
  use lapack_interfaces_mod, only: dgbmv
  use test_utils, only: assert_true, max_or_nan, test_summary, save_vacuum_green_state
  implicit none
  complex(wp), parameter :: ii = (0._wp, 1._wp)
  ! Generic damped frequency of the flat gates, the strongly damped G-INC one and the centre
  ! discriminator (r_e = 1).
  complex(wp), parameter :: omega_main = (0.9_wp, 0.1_wp), omega_damped = (0.9_wp, 1.0_wp)
  complex(wp), parameter :: omega_fast = (2.7_wp, 0.3_wp)
  integer, parameter :: OUTGOING = 1, INCOMING = 2, REGULAR = 3
  integer, parameter :: ROWS_FAR = 1, ROWS_CENTRE = 2, ROWS_WHOLE = 3, ROWS_OUTER = 4
  integer, parameter :: THETA_ORDER(6) = [0, 0, 1, 0, 1, 2]
  integer, parameter :: RESOLUTIONS(3) = [201, 401, 801]
  real(wp), parameter :: angular_bar = 1.e-11_wp, identity_bar = 1.e-13_wp, wrong_bar = 1.e-3_wp
  character(len=16) :: mode
  real(wp) :: e_out(3,0:2), e_in(3,0:2), e_centre(3,0:2), rho_extrapolated(3), rho_reduced(3)
  real(wp) :: wrong(2), wrong_centre(2), e_wide, rcond, solve_error
  real(wp) :: local_residual, global(3,3,0:2), local(3,3,0:2), wide_global(3), wide_local(3)
  real(wp) :: worst_cancellation, node_profile(12), node2_floor(3,0:3), e_centre_fast(3)
  integer :: n_levels, level, m, worst_node, worst_local_node

  call get_command_argument(1, mode)
  n_levels = 2
  if (trim(mode) == 'ladder') n_levels = 3
  call check_series()
  call check_angular()
  call check_parity()
  call check_evenness()
  do level = 1, n_levels
    do m = 0, 2
      call flat_case(RESOLUTIONS(level), 4, m, omega_main, global(:,level,m), local(:,level,m))
      e_out(level,m) = global(1,level,m); e_in(level,m) = global(2,level,m); e_centre(level,m) = global(3,level,m)
      node2_floor(level,m) = node_profile(2)
    end do
    ! Centre discriminator: a frequency whose node-2 truncation exceeds the rounding floor at 201, 401.
    call flat_case(RESOLUTIONS(level), 4, 2, omega_fast, wide_global, wide_local)
    e_centre_fast(level) = wide_global(3); node2_floor(level,3) = node_profile(2)
    call outer_rows(RESOLUTIONS(level), rho_extrapolated(level), rho_reduced(level))
  end do
  ! G-CENTRE (re-registered): the node-2 rows carry a rounding floor of the reduced rows, growing like
  ! 1/r_2^2 (about x4 per radial doubling) and like 1/rho^2 of the angular node nearest the axis; it is
  ! not truncation (fullgr_qnm_lane2.md). Bars: 201 -> 401 decrease at both frequencies; at 801 the
  ! node-2 floor stays below 1e-8 (1601 points would exceed it).
  call assert_true('G-CENTRE decreases 201 to 401 at omega r_e = 2.7+0.3i', e_centre_fast(2) < e_centre_fast(1))
  if (n_levels == 3) then
    write(*,'(A,4ES12.4)') 'G-CENTRE node-2 floor at 801, m = 0, 1, 2 and the fast frequency ', node2_floor(3,:)
    call assert_true('G-CENTRE node-2 floor at 801', max_or_nan(node2_floor(3,:)) <= 1.e-8_wp)
  end if
  do m = 0, 2
    write(*,'(A,I0,A,2F7.2)') 'slopes m ', m, ' E_out ', log(e_out(1:n_levels-1,m)/e_out(2:n_levels,m))/log(2._wp)
    write(*,'(A,I0,A,2F7.2)') 'slopes m ', m, ' E_centre ', &
      log(e_centre(1:n_levels-1,m)/e_centre(2:n_levels,m))/log(2._wp)
    call assert_true('G-FLAT decreases 201 to 401', e_out(2,m) < e_out(1,m))
    call assert_true('G-CENTRE decreases 201 to 401 at omega r_e = 0.9+0.1i', e_centre(2,m) < e_centre(1,m))
    ! The window-normalised E is set by the singular inner edge, where both phases agree; the incoming
    ! tail is measured against the local field size (fullgr_qnm_lane2.md).
    call assert_true('WV2 incoming solution misses (local measure)', local(2,2,m) >= 1.e3_wp*local(1,2,m))
    if (n_levels == 3) call assert_true('G-FLAT strictly decreasing 201, 401, 801', e_out(3,m) < e_out(2,m))
  end do
  ! Pre-registered outer-row branch: the extrapolation row replaces a reduced row with rho > 1e-6.
  call assert_true('outer row branch', rho_reduced(2) > 1.e-6_wp .and. rho_extrapolated(2) <= 1.e-6_wp)
  ! WV3: q -> q+2 on C_++ (centre unknown removed). Its far rows cannot see it: the change of representation
  ! adds c P_8(mu), and P_8 and L_0 P_8 = -72 P_8 vanish at the Gauss nodes. WV3b: q -> q+2 on h_tt.
  do level = 1, 2
    call axis_power_case(RESOLUTIONS(level), 9, wrong(level), wrong_centre(level))
  end do
  call assert_true('WV3 centre rows miss', wrong_centre(2) >= 1.e3_wp*e_centre(2,2) .and. &
    wrong_centre(1)/wrong_centre(2) < 2._wp)
  do level = 1, 2
    call axis_power_case(RESOLUTIONS(level), 1, wrong(level), wrong_centre(level))
  end do
  call assert_true('WV3b axis power misses (local measure)', wrong(2) >= 1.e3_wp*local(1,2,2) .and. &
    wrong(1)/wrong(2) < 2._wp)
  ! 201 x 3 keeps the CTest row near 0.3 GB of live memory (201 x 4 and the rcond pair: ladder).
  call solve_case(201, 3, omega_main, rcond, solve_error)
  if (n_levels == 3) then
    call flat_case(401, 8, 2, omega_main, wide_global, wide_local)
    e_wide = wide_global(1)
    write(*,'(A,2ES12.4)') 'G-FLAT n_mu 8 vs 4 at 401: ', e_wide, e_out(2,2)
    call assert_true('angular resolution independence', abs(e_wide-e_out(2,2)) <= 0.1_wp*e_out(2,2))
    call solve_case(401, 8, omega_main, rcond, solve_error)
    call damped_case(201)
    call damped_case(401)
    call solve_case(201, 4, omega_main, rcond, solve_error)
    call solve_case(201, 4, omega_damped, rcond, solve_error)
  end if
  call classifier_overflow()
  call check_vacuum_terms()
  call test_summary('qnm_tensor_grid')

contains

  subroutine setup_flat(n_s, n_mu, grid)
    integer, intent(in) :: n_s, n_mu
    type(qnm_grid), intent(out) :: grid

    SDIV = n_s; MDIV = 5
    DS = SMAX/(real(SDIV, wp)-1._wp); DM = 1._wp/(real(MDIV, wp)-1._wp)
    call allocate_fields()
    call make_grid
    r_e = 1._wp
    call save_vacuum_green_state()
    call prepare_qnm_grid(n_s, n_mu, grid)
  end subroutine setup_flat

  ! exp(-lambda r_*) overflows on the outer nodes at Im omega = 4 (r_* to 195): those nodes make the Lorenz
  ! ratio non-finite, they do not drop out of its maxima. At omega_main the ratio stays finite.
  subroutine classifier_overflow()
    complex(wp), parameter :: omega_overflow = (0.9_wp, 4._wp)
    type(qnm_grid) :: grid
    complex(wp), allocatable :: solution(:)
    real(wp) :: lorenz(2), tt
    integer :: powers(2,10), status(2), i

    call setup_flat(201, 4, grid)
    call helicity_powers(2, 1, powers)
    solution = [(cmplx(sin(0.011_wp*i), cos(0.007_wp*i), wp), &
      i = 1, qnm_unknown_index(4, powers, 10, 201, 4))]
    call classify_qnm_root(grid, powers, ii*omega_main, 2, 0._wp, solution, lorenz(1), tt, status(1))
    call classify_qnm_root(grid, powers, ii*omega_overflow, 2, 0._wp, solution, lorenz(2), tt, status(2))
    write(*,'(A,2I3,2ES12.4)') 'CLASSIFIER finite, overflowing: status, Lorenz ratio ', status, lorenz
    call assert_true('classifier ratio finite without overflow', status(1) == NEUTRAL_OK .and. ieee_is_finite(lorenz(1)))
    call assert_true('classifier ratio non-finite with overflowing nodes', .not. ieee_is_finite(lorenz(2)))
  end subroutine classifier_overflow

  subroutine check_vacuum_terms()
    use para_mod, only: active_theory, THEORY_GR, model_family, MODEL_NS, solver_type, angular_collocation, &
      COLLOCATION_LEG, run_task, shoot, output, disk_present, eos_file, initialize_theory, timing, &
      shooting, SHOOT_2D, FIX2, e_center, p_center, h_center, enthalpy_min, C, G, KAPPA, KSCALE, r_ratio, mass, &
      neutral_equilibrium_tol
    use eos_mod, only: loadEos, p_at_e, h_at_p
    use grid_mod, only: GridTrig
    use sphere_mod, only: sphere
    use rotation_solver_mod, only: rotation_solver
    use perturbation_grid_mod, only: block_row, uniform_background_enthalpy
    use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows
    use qnm_tensor_grid_mod, only: vacuum_node_terms, quadratic_block_value, metric_jets_from_units
    complex(wp), parameter :: lambda = (0.17_wp, -0.62_wp)
    integer, parameter :: reflected(10) = [1, 2, 3, 4, 6, 5, 8, 7, 10, 9]
    real(wp), parameter :: reflection(10) = [1._wp, -1._wp, 1._wp, 1._wp, -1._wp, -1._wp, 1._wp, 1._wp, 1._wp, 1._wp]
    type(qnm_grid) :: grid
    type(stationary_point) :: geometry
    type(block_row), allocatable :: terms(:,:), blocks(:)
    complex(wp) :: unit_rows(10,10,6), units(6,10,10,6), jet(6,10), sample(6,10), jets(6,10)
    complex(wp) :: direct(10), action(10), rows(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4), gradient(4,4,4)
    real(wp) :: mass_length, random_values(6,10,2), error, gap
    integer, allocatable :: seed(:)
    integer :: m_mode, sign, i, j, node, status, seed_size, nodes(3)
    logical :: wet

    SDIV = 201; MDIV = 41; neutral_equilibrium_tol = 1.e-12_wp
    active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
    angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
    eos_file = 'MPA1'
    call initialize_theory()
    timing = .false.; shooting = SHOOT_2D; FIX2 = 'neutral'
    call loadEos
    e_center = 1.e15_wp*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
    call make_grid
    call GridTrig
    r_ratio = 1._wp
    call sphere
    call rotation_solver
    r_ratio = 0.99_wp
    call rotation_solver
    mass_length = mass*G/(C*C*sqrt(KAPPA))
    call prepare_qnm_grid(SDIV, 6, grid)
    nodes = [41, 2, grid%n_s-1]; j = 3
    i = nodes(1)
    wet = uniform_background_enthalpy(grid%r(i), grid%mu(j), grid%potentials(:,1,i,j)) > enthalpy_min
    wet = wet .and. grid%potentials(4,1,i,j) /= 0._wp
    call random_seed(size=seed_size)
    seed = [(9187+17*i, i = 1, seed_size)]
    call random_seed(put=seed)
    call random_number(random_values)
    jet = cmplx(2._wp*random_values(:,:,1)-1._wp, 2._wp*random_values(:,:,2)-1._wp, wp)

    error = 0._wp
    modes: do m_mode = -2, 2, 2
      call vacuum_node_terms(grid, mass_length, m_mode, terms, gap, status)
      if (status /= NEUTRAL_OK) exit modes
      do sign = 1, -1, -2
        if (sign*m_mode < 0) cycle
        call quadratic_block_value(terms, sign*lambda, blocks)
        sample = jet
        ! Reversing t and phi maps the incoming carrier to the outgoing one at (-lambda,-m).
        if (sign < 0) sample = jet(:,reflected)*spread(reflection,1,6)
        do node = 1, size(nodes)
          i = nodes(node)
          call prepare_point_geometry(grid%r(i), grid%mu(j), grid%potentials(:,:,i,j), geometry)
          call qnm_node_block(geometry, grid%s(i), grid%r_e, mass_length, lambda, sign*m_mode, unit_rows, status, &
            unit_jets=units, incoming_phase=sign < 0, skip_rows=.true.)
          if (status /= NEUTRAL_OK) exit modes
          jets = metric_jets_from_units(units, jet)
          call evaluate_qnm_metric_rows(geometry, lambda, sign*m_mode, jets, rows, ricci, lorenz, lorenz_gradient, &
            gradient, status)
          if (status /= NEUTRAL_OK) exit modes
          call helicity_components(grid%r(i), grid%mu(j), rows, direct)
          action = matmul(reshape(blocks(1)%diagonal(:,i+(j-1)*grid%n_s), [10,60]), reshape(transpose(sample), [60]))
          if (sign < 0) action = reflection*action(reflected)
          error = max_or_nan([error, max_or_nan(abs(action-direct))/max_or_nan(abs(direct))])
        end do
      end do
    end do modes
    write(*,'(A,ES12.4)') 'VACUUM_TERMS held-out action gap ', error
    call assert_true('vacuum coefficients reproduce the direct curvature action', wet .and. status == NEUTRAL_OK .and. &
      error <= identity_bar)
  end subroutine check_vacuum_terms

  ! Flat background, h = 2 grad grad chi with chi = exp(lambda t) R(omega r) Y_2m: E of the outgoing
  ! (r > r_e/4), incoming (WV2, r > r_e/4) and regular (r < r_e/4 and centre rows) vectors.
  subroutine flat_case(n_s, n_mu, m_mode, omega, global, local)
    integer, intent(in) :: n_s, n_mu, m_mode
    complex(wp), intent(in) :: omega
    real(wp), intent(out) :: global(3), local(3)
    type(qnm_grid) :: grid
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    integer :: powers(2,10), band, status, kinds(3), windows(3), nodes(2,3), c
    real(wp) :: cancel(3)

    call setup_flat(n_s, n_mu, grid)
    call helicity_powers(m_mode, merge(-1, 1, m_mode == 1), powers)
    call assemble_qnm_metric_band(grid, ii*omega, m_mode, 0._wp, powers, matrix, row_scale, band, status)
    call assert_true('flat assembly', status == NEUTRAL_OK)
    kinds = [OUTGOING, INCOMING, REGULAR]; windows = [ROWS_FAR, ROWS_FAR, ROWS_CENTRE]
    do c = 1, 3
      global(c) = window_residual(grid, powers, matrix, row_scale, band, exact_vector(grid, powers, m_mode, &
        omega, kinds(c)), ii*omega, windows(c))
      local(c) = local_residual; nodes(:,c) = [worst_node, worst_local_node]; cancel(c) = worst_cancellation
      if (c == 3) write(*,'(A,12ES10.2)') '  centre local residual, nodes 1-12 ', node_profile
    end do
    write(*,'(A,I0,A,I0,A,I0,A,3ES12.4,A,3ES12.4,A,6I5)') 'G-FLAT m ', m_mode, ' n_s ', n_s, ' n_mu ', n_mu, &
      ' E out, in(WV2), centre ', global, '  local ', local, '  worst nodes ', nodes
    write(*,'(A,3ES12.4)') '  cancellation ratio of the worst rows ', cancel
  end subroutine flat_case

  ! Row-scaled residual of the outgoing vector on the outer node: sixth-difference row and reduced rows.
  subroutine outer_rows(n_s, extrapolated, reduced)
    integer, intent(in) :: n_s
    real(wp), intent(out) :: extrapolated, reduced
    type(qnm_grid) :: grid
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    complex(wp), allocatable :: x(:)
    integer :: powers(2,10), band, status

    call setup_flat(n_s, 4, grid)
    call helicity_powers(2, 1, powers)
    x = exact_vector(grid, powers, 2, omega_main, OUTGOING)
    call assemble_qnm_metric_band(grid, ii*omega_main, 2, 0._wp, powers, matrix, row_scale, band, status)
    extrapolated = window_residual(grid, powers, matrix, row_scale, band, x, ii*omega_main, ROWS_OUTER)
    call assemble_qnm_metric_band(grid, ii*omega_main, 2, 0._wp, powers, matrix, row_scale, band, status, &
      reduced_outer_rows=.true.)
    call assert_true('reduced outer rows finite', status == NEUTRAL_OK)
    reduced = window_residual(grid, powers, matrix, row_scale, band, x, ii*omega_main, ROWS_OUTER)
    write(*,'(A,I0,A,2ES12.4,A,ES12.4)') 'ROWS_OUTER n_s ', n_s, ' rho_last sixth-difference, reduced ', &
      extrapolated, reduced, '  reduced rows E_out ', &
      window_residual(grid, powers, matrix, row_scale, band, x, ii*omega_main, ROWS_FAR)
  end subroutine outer_rows

  ! WV3: axis exponent q -> q+2 on C_++ for m = 2 (its centre unknown removed).
  subroutine axis_power_case(n_s, component, far, centre)
    integer, intent(in) :: n_s, component
    real(wp), intent(out) :: far, centre
    real(wp) :: e_global
    type(qnm_grid) :: grid
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    integer :: powers(2,10), band, status

    call setup_flat(n_s, 4, grid)
    call helicity_powers(2, 1, powers)
    powers(1,component) = powers(1,component)+2
    call assemble_qnm_metric_band(grid, ii*omega_main, 2, 0._wp, powers, matrix, row_scale, band, status)
    e_global = window_residual(grid, powers, matrix, row_scale, band, exact_vector(grid, powers, 2, omega_main, &
      OUTGOING), ii*omega_main, ROWS_FAR)
    far = local_residual
    centre = window_residual(grid, powers, matrix, row_scale, band, exact_vector(grid, powers, 2, omega_main, &
      REGULAR), ii*omega_main, ROWS_CENTRE)
    write(*,'(A,I0,A,I0,A,3ES12.4)') 'WV3 component ', component, ' n_s ', n_s, ' E_out, local E_out, E_centre ', &
      e_global, far, centre
  end subroutine axis_power_case

  ! G-SOLVE: rhs = A x_regular through solve_band_system unchanged.
  subroutine solve_case(n_s, n_mu, omega, rcond, error)
    integer, intent(in) :: n_s, n_mu
    complex(wp), intent(in) :: omega
    real(wp), intent(out) :: rcond, error
    type(qnm_grid) :: grid
    real(wp), allocatable :: matrix(:,:), row_scale(:), rhs(:,:), expected(:)
    complex(wp), allocatable :: x(:)
    real(wp) :: residual
    integer :: powers(2,10), band, status, factorizations, n

    call setup_flat(n_s, n_mu, grid)
    call helicity_powers(2, 1, powers)
    call assemble_qnm_metric_band(grid, ii*omega, 2, 0._wp, powers, matrix, row_scale, band, status)
    x = exact_vector(grid, powers, 2, omega, REGULAR)
    n = size(x)
    allocate(expected(2*n), rhs(2*n,1))
    rhs = 0._wp
    expected(1::2) = real(x, wp); expected(2::2) = aimag(x)
    call dgbmv('N', 2*n, 2*n, band, band, 1._wp, matrix, 2*band+1, expected, 1, 0._wp, rhs(:,1), 1)
    call solve_band_system(matrix, row_scale, band, rhs, residual, status, factorizations, rcond)
    error = max_or_nan([abs(rhs(:,1)-expected)])/maxval(abs(expected))
    write(*,'(A,I0,A,I0,A,2F6.2,A,I0,3ES12.4)') 'G-SOLVE n_s ', n_s, ' n_mu ', n_mu, ' omega ', omega, &
      ' status residual rcond error ', status, residual, rcond, error
    if (abs(omega-omega_main) > 0._wp) return
    call assert_true('G-SOLVE status', status == NEUTRAL_OK)
    call assert_true('G-SOLVE residual', residual <= 1.e-12_wp)
    call assert_true('G-SOLVE recovers the manufactured vector', error <= 1.e-8_wp)
  end subroutine solve_case

  ! G-INC (report only): strongly damped omega, regular (incoming-tailed) vector over the whole grid.
  subroutine damped_case(n_s)
    integer, intent(in) :: n_s
    type(qnm_grid) :: grid
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    complex(wp) :: lambda
    integer :: powers(2,10), band, status

    call setup_flat(n_s, 4, grid)
    call helicity_powers(2, 1, powers)
    lambda = ii*omega_damped
    call assemble_qnm_metric_band(grid, lambda, 2, 0._wp, powers, matrix, row_scale, band, status)
    write(*,'(A,I0,A,3ES12.4)') 'G-INC n_s ', n_s, ' E_regular(whole) E_out(far) E_in(far) ', &
      window_residual(grid, powers, matrix, row_scale, band, exact_vector(grid, powers, 2, omega_damped, &
      REGULAR), lambda, ROWS_WHOLE), &
      window_residual(grid, powers, matrix, row_scale, band, exact_vector(grid, powers, 2, omega_damped, &
      OUTGOING), lambda, ROWS_FAR), &
      window_residual(grid, powers, matrix, row_scale, band, exact_vector(grid, powers, 2, omega_damped, &
      INCOMING), lambda, ROWS_FAR)
  end subroutine damped_case

  ! E = max |A x| over the window's rows / (|lambda|^2 max |x| over its unknowns); ROWS_OUTER: row-scaled
  ! residual of the outer-node rows over max |x| on the last seven nodes. Also sets local_residual (each
  ! row over |lambda|^2 max |x| within the radial reach of its node) and the nodes of both maxima.
  real(wp) function window_residual(grid, powers, matrix, row_scale, band, x, lambda, window) result(e)
    type(qnm_grid), intent(in) :: grid
    integer, intent(in) :: powers(2,10), band, window
    real(wp), intent(in) :: matrix(:,:), row_scale(:)
    complex(wp), intent(in) :: x(:), lambda
    real(wp), allocatable :: xr(:), y(:), node_size(:)
    integer, allocatable :: node(:)
    logical, allocatable :: inside(:)
    real(wp) :: worst, size_x, residual, local
    integer :: n, c, k, i, j

    n = size(x)
    allocate(xr(2*n), y(2*n), node(n), inside(n))
    y = 0._wp
    xr(1::2) = real(x, wp); xr(2::2) = aimag(x)
    call dgbmv('N', 2*n, 2*n, band, band, 1._wp, matrix, 2*band+1, xr, 1, 0._wp, y, 1)
    call assert_true('finite residual vector', all(ieee_is_finite(y)))
    node = 0
    do i = 1, grid%n_s
      do j = 1, grid%n_mu
        do k = 1, 10
          c = qnm_unknown_index(grid%n_mu, powers, k, i, j)
          if (c > 0) node(c) = i
        end do
      end do
    end do
    do c = 1, n
      select case (window)
      case (ROWS_FAR)
        inside(c) = node(c) >= 2
        if (inside(c)) inside(c) = grid%r(node(c)) > 0.25_wp*grid%r_e
      case (ROWS_CENTRE)
        inside(c) = node(c) == 1
        if (.not. inside(c)) inside(c) = grid%r(node(c)) < 0.25_wp*grid%r_e
      case (ROWS_WHOLE)
        inside(c) = .true.
      case default
        inside(c) = node(c) >= grid%n_s-6
      end select
    end do
    size_x = max_or_nan(pack(abs(x), inside))
    allocate(node_size(grid%n_s))
    node_size = 0._wp
    do c = 1, n
      node_size(node(c)) = max_or_nan([node_size(node(c)), abs(x(c))])
    end do
    worst = 0._wp; local_residual = 0._wp; worst_node = 0; worst_local_node = 0; node_profile = 0._wp
    do c = 1, n
      if (.not. inside(c)) cycle
      residual = abs(cmplx(y(2*c-1), y(2*c), wp))
      if (window == ROWS_OUTER) then
        if (node(c) == grid%n_s) worst = max_or_nan([worst, residual/row_scale(2*c-1)])
        cycle
      end if
      if (residual > worst) worst_node = node(c)
      worst = max_or_nan([worst, residual])
      i = node(c)
      local = max_or_nan(node_size(max(1, i-grid%radial_reach):min(grid%n_s, i+grid%radial_reach)))
      ! Rows whose whole stencil underflowed to zero (incoming tail far out) have no local scale.
      if (local < 1.e-200_wp) cycle
      local = residual/(abs(lambda)**2*local)
      if (local > local_residual) then
        worst_local_node = i
        worst_cancellation = residual/(row_magnitude(matrix, band, xr, 2*c-1)+row_magnitude(matrix, band, xr, 2*c))
      end if
      local_residual = max_or_nan([local_residual, local])
      if (i <= 12) node_profile(i) = max_or_nan([node_profile(i), local])
    end do
    e = worst/size_x
    if (window /= ROWS_OUTER) e = e/abs(lambda)**2
  end function window_residual

  ! sum |A_rc| |x_c| of one real row: the size of the terms that cancel in it.
  real(wp) function row_magnitude(matrix, band, xr, row)
    real(wp), intent(in) :: matrix(:,:), xr(:)
    integer, intent(in) :: band, row
    integer :: col

    row_magnitude = 0._wp
    do col = max(1, row-band), min(size(xr), row+band)
      row_magnitude = row_magnitude+abs(matrix(band+1+row-col,col))*abs(xr(col))
    end do
  end function row_magnitude

  function exact_vector(grid, powers, m_mode, omega, kind) result(x)
    type(qnm_grid), intent(in) :: grid
    integer, intent(in) :: powers(2,10), m_mode, kind
    complex(wp), intent(in) :: omega
    complex(wp), allocatable :: x(:)
    complex(wp) :: u(10)
    integer :: i, j, k, c

    allocate(x(qnm_unknown_index(grid%n_mu, powers, 10, grid%n_s, grid%n_mu)))
    x = 0._wp
    do i = 1, grid%n_s
      do j = 1, grid%n_mu
        if (i == 1 .and. (kind /= REGULAR .or. j > 1)) cycle
        if (i == 1) then
          call exact_coefficients(kind, m_mode, omega, 0._wp, grid%mu(1), 0._wp, u)
        else
          call exact_coefficients(kind, m_mode, omega, grid%r(i), grid%mu(j), grid%s(i), u)
        end if
        do k = 1, 10
          c = qnm_unknown_index(grid%n_mu, powers, k, i, j)
          if (c > 0) x(c) = u(k)
        end do
      end do
    end do
  end function exact_vector

  ! u = C/chi, chi = (1-s) exp(-i omega r), of the helicity coefficients of h = 2 grad grad chi_m (flat,
  ! Cartesian); outgoing h_2^(2), incoming h_2^(1), regular j_2 = (h_2^(1)+h_2^(2))/2. No exponential of
  ! the far radius is formed: the phases cancel analytically.
  subroutine exact_coefficients(kind, m_mode, omega, r, mu, s, u)
    integer, intent(in) :: kind, m_mode
    complex(wp), intent(in) :: omega
    real(wp), intent(in) :: r, mu, s
    complex(wp), intent(out) :: u(10)
    complex(wp) :: f(4), c_in(10), c_out(10)

    select case (kind)
    case (OUTGOING)
      call closed_radial(-1._wp, omega, r, f)
      u = coefficients(f, ii*omega, m_mode, r, mu)/(1._wp-s)
    case (INCOMING)
      call closed_radial(1._wp, omega, r, f)
      u = exp(2._wp*ii*omega*r)*coefficients(f, ii*omega, m_mode, r, mu)/(1._wp-s)
    case default
      if (abs(omega*r) <= 2._wp) then
        call series_radial(omega, r, f)
        u = exp(ii*omega*r)*coefficients(f, ii*omega, m_mode, r, mu)/(1._wp-s)
      else
        call closed_radial(1._wp, omega, r, f)
        c_in = coefficients(f, ii*omega, m_mode, r, mu)
        call closed_radial(-1._wp, omega, r, f)
        c_out = coefficients(f, ii*omega, m_mode, r, mu)
        u = 0.5_wp*ii*(exp(2._wp*ii*omega*r)*c_in-c_out)/(1._wp-s)
      end if
    end select
  end subroutine exact_coefficients

  ! F = exp(-sigma i omega r) R/r^2 for R = exp(sigma i x) p(x), p = (1+3 i sigma/x-3/x^2)/x, x = omega r:
  ! f = (F, F', F'/r, F'') without the phase.
  subroutine closed_radial(sigma, omega, r, f)
    real(wp), intent(in) :: sigma, r
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: f(4)
    complex(wp) :: c(3), g, g1, g2
    integer :: n

    c = [(1._wp, 0._wp), 3._wp*ii*sigma, (-3._wp, 0._wp)]
    g = 0._wp; g1 = 0._wp; g2 = 0._wp
    do n = 1, 3
      g = g+c(n)*omega**(-n)*r**(-(n+2))
      g1 = g1-(n+2)*c(n)*omega**(-n)*r**(-(n+3))
      g2 = g2+(n+2)*(n+3)*c(n)*omega**(-n)*r**(-(n+4))
    end do
    f(1) = g
    f(2) = g1+sigma*ii*omega*g
    f(3) = f(2)/r
    f(4) = g2+2._wp*sigma*ii*omega*g1-omega**2*g
  end subroutine closed_radial

  ! F = j_2(omega r)/r^2 = sum a_k r^(2k), a_0 = omega^2/15, valid for signed r and r = 0.
  subroutine series_radial(omega, r, f)
    complex(wp), intent(in) :: omega
    real(wp), intent(in) :: r
    complex(wp), intent(out) :: f(4)
    complex(wp) :: a
    real(wp) :: power
    integer :: k

    a = omega**2/15._wp
    f = 0._wp
    f(1) = a
    power = 1._wp
    do k = 1, 40
      a = -a*omega**2/real(2*k*(2*k+5), wp)
      f(3) = f(3)+2*k*a*power
      f(4) = f(4)+2*k*(2*k-1)*a*power
      power = power*r*r
      f(1) = f(1)+a*power
    end do
    f(2) = f(3)*r
  end subroutine series_radial

  ! Helicity coefficients (fullgr_boundary_3.md:19-26) of h = 2 grad grad (exp(lambda t) F(r) P_m) at
  ! (x, y, z) = r (sin theta, 0, cos theta); P_m = 2z^2-x^2-y^2, z(x+iy), (x+iy)^2 for m = 0, 1, 2.
  function coefficients(f, lambda, m_mode, r, mu) result(c)
    complex(wp), intent(in) :: f(4), lambda
    integer, intent(in) :: m_mode
    real(wp), intent(in) :: r, mu
    complex(wp) :: c(10), p, dp(3), ddp(3,3), h(4,4)
    real(wp) :: n(3), xx, zz
    integer :: a, b

    n = [sqrt(1._wp-mu*mu), 0._wp, mu]
    xx = r*n(1); zz = r*n(3)
    ddp = 0._wp
    select case (m_mode)
    case (0)
      p = 2._wp*zz*zz-xx*xx; dp = [-2._wp*xx, 0._wp, 4._wp*zz]
      ddp(1,1) = -2._wp; ddp(2,2) = -2._wp; ddp(3,3) = 4._wp
    case (1)
      p = zz*xx; dp = [cmplx(zz, 0._wp, wp), ii*zz, cmplx(xx, 0._wp, wp)]
      ddp(1,3) = 1._wp; ddp(3,1) = 1._wp; ddp(2,3) = ii; ddp(3,2) = ii
    case default
      p = xx*xx; dp = [cmplx(2._wp*xx, 0._wp, wp), 2._wp*ii*xx, (0._wp, 0._wp)]
      ddp(1,1) = 2._wp; ddp(1,2) = 2._wp*ii; ddp(2,1) = 2._wp*ii; ddp(2,2) = -2._wp
    end select
    h(1,1) = lambda**2*f(1)*p
    do a = 1, 3
      h(1,a+1) = lambda*(f(2)*n(a)*p+f(1)*dp(a))
      h(a+1,1) = h(1,a+1)
      do b = 1, 3
        h(a+1,b+1) = f(4)*n(a)*n(b)*p+f(3)*(merge(1._wp, 0._wp, a == b)-n(a)*n(b))*p+ &
          f(2)*(n(a)*dp(b)+n(b)*dp(a))+f(1)*ddp(a,b)
      end do
    end do
    h = 2._wp*h
    c = [h(1,1), h(1,4), h(4,4), 0.25_wp*(h(2,2)+h(3,3)), 0.5_wp*(h(1,2)-ii*h(1,3)), 0.5_wp*(h(1,2)+ii*h(1,3)), &
      0.5_wp*(h(4,2)-ii*h(4,3)), 0.5_wp*(h(4,2)+ii*h(4,3)), 0.25_wp*(h(2,2)-h(3,3)-2._wp*ii*h(2,3)), &
      0.25_wp*(h(2,2)-h(3,3)+2._wp*ii*h(2,3))]
  end function coefficients

  ! Harness: series and closed form of j_2 agree where both are evaluated (|omega r| = 2).
  subroutine check_series()
    complex(wp) :: f_series(4), f_in(4), f_out(4), closed(4)
    real(wp) :: r

    r = 2._wp/abs(omega_main)
    call series_radial(omega_main, r, f_series)
    call closed_radial(1._wp, omega_main, r, f_in)
    call closed_radial(-1._wp, omega_main, r, f_out)
    closed = 0.5_wp*ii*(exp(ii*omega_main*r)*f_in-exp(-ii*omega_main*r)*f_out)
    write(*,'(A,ES12.4)') 'series vs closed j_2 jets at |omega r| = 2: ', &
      maxval(abs(f_series-closed))/maxval(abs(closed))
    call assert_true('j_2 series matches closed form', max_or_nan([abs(f_series-closed)]) <= 1.e-12_wp*maxval(abs(closed)))
  end subroutine check_series

  ! G-ANG0: (q,p) matrices exact on sin^q mu^p G(mu^2), G of degree n_mu-1; (m,0) equals the grid's.
  subroutine check_angular()
    integer, parameter :: mixed_n_s = 21, mixed_n_mu = 4
    type(qnm_grid) :: grid
    type(stationary_grid) :: plain
    real(wp), allocatable :: Dt0(:,:), Dtt0(:,:), Dt(:,:), Dtt(:,:), f(:), exact1(:), exact2(:)
    real(wp), allocatable :: s(:), wm(:), ws(:), identity(:,:), Dr(:,:), Drr(:,:), Dtr(:,:), Dttr(:,:), scale(:)
    real(wp), allocatable :: pot(:,:,:,:), Dt0r(:,:), Dtt0r(:,:)
    complex(wp) :: matter(10,10,6,mixed_n_s,mixed_n_mu)
    real(wp), allocatable :: full(:,:), masked(:,:), row_scale(:)
    real(wp) :: sn, mu, z, g, g1, g2, a, gap(2), worst, wrong_gap
    real(wp) :: mixed_gap, matrix_scale
    integer :: sizes(2), is, n_mu, q, p, j, n, reach, band, m, powers(2,10), status
    logical :: mixed_nodes(mixed_n_s,mixed_n_mu), full_ok, masked_ok, wrong_ok

    sizes = [4, 8]
    worst = 0._wp
    do is = 1, 2
      n_mu = sizes(is)
      call setup_flat(21, n_mu, grid)
      allocate(Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu), Dt(n_mu,n_mu), Dtt(n_mu,n_mu), f(n_mu), exact1(n_mu), exact2(n_mu))
      do q = 0, 4
        do p = 0, 1
          do j = 1, n_mu
            mu = grid%mu(j); sn = sqrt(1._wp-mu*mu); z = mu*mu
            g = 0._wp; g1 = 0._wp; g2 = 0._wp
            do n = 0, n_mu-1
              g = g+(-0.7_wp)**n/(n+1)*z**n
              if (n >= 1) g1 = g1+n*(-0.7_wp)**n/(n+1)*z**(n-1)
              if (n >= 2) g2 = g2+n*(n-1)*(-0.7_wp)**n/(n+1)*z**(n-2)
            end do
            a = q*mu/sn-p*sn/mu
            f(j) = sn**q*mu**p*g
            exact1(j) = f(j)*a+sn**q*mu**p*g1*(-2._wp*mu*sn)
            exact2(j) = f(j)*(a*a-q/sn**2-p/mu**2)+2._wp*sn**q*mu**p*a*g1*(-2._wp*mu*sn)+ &
              sn**q*mu**p*(g2*4._wp*mu*mu*sn*sn+g1*2._wp*(sn*sn-mu*mu))
          end do
          call angular_derivative_matrices(grid, q, p, Dt0, Dtt0, Dt, Dtt)
          gap = [max_or_nan([abs(matmul(Dt, f)-exact1)])/maxval(abs(exact1)), &
            max_or_nan([abs(matmul(Dtt, f)-exact2)])/maxval(abs(exact2))]
          worst = max_or_nan([worst, gap])
          if (p == 1 .and. q == 2) then
            call angular_derivative_matrices(grid, q, 0, Dt0, Dtt0, Dt, Dtt)
            wrong_gap = max_or_nan([abs(matmul(Dtt, f)-exact2)])/maxval(abs(exact2))
            call assert_true('G-ANG0 swapped parity misses', wrong_gap > wrong_bar)
          end if
        end do
      end do
      do m = 0, 2, 2
        if (allocated(plain%r)) deallocate(plain%r, plain%mu)
        call prepare_stationary_grid(m, 21, n_mu, s, plain, wm, ws, identity, Dr, Drr, Dtr, Dttr, Dt0r, Dtt0r, &
          scale, pot, reach, band)
        call angular_derivative_matrices(grid, m, 0, Dt0, Dtt0, Dt, Dtt)
        call assert_true('G-ANG0 (m,0) equals the grid matrices bitwise', all(Dt == Dtr) .and. all(Dtt == Dttr) &
          .and. all(Dt0 == Dt0r) .and. all(Dtt0 == Dtt0r))
      end do
      write(*,'(A,I0,A,ES12.4,A,ES12.4)') 'G-ANG0 n_mu ', n_mu, ' worst gap ', worst, ' swapped parity ', wrong_gap
      deallocate(Dt0, Dtt0, Dt, Dtt, f, exact1, exact2)
    end do
    call assert_true('G-ANG0 exact on polynomials', worst <= angular_bar)

    call setup_flat(mixed_n_s, mixed_n_mu, grid)
    call helicity_powers(2, 1, powers)
    matter = 0._wp
    ! Synthetic first moments on two rays with different surface receiving intervals.
    matter(1,1,5,9:10,2) = (0.25_wp, 0.5_wp)
    matter(1,1,5,10:11,3) = (0.5_wp, -0.25_wp)
    mixed_nodes = .false.
    mixed_nodes(9:10,2) = .true.
    mixed_nodes(10:11,3) = .true.
    call assemble_qnm_field_band(grid, ii*omega_main, 2, 0._wp, powers, full, row_scale, band, status, matter_block=matter)
    full_ok = status == NEUTRAL_OK
    call assemble_qnm_field_band(grid, ii*omega_main, 2, 0._wp, powers, masked, row_scale, band, status, &
      matter_block=matter, mixed_nodes=mixed_nodes)
    masked_ok = status == NEUTRAL_OK
    mixed_gap = huge(1._wp)
    wrong_gap = 0._wp
    matrix_scale = 0._wp
    if (full_ok) matrix_scale = maxval(abs(full))
    if (masked_ok .and. matrix_scale > 0._wp) mixed_gap = maxval(abs(masked-full))/matrix_scale
    mixed_nodes = .false.
    call assemble_qnm_field_band(grid, ii*omega_main, 2, 0._wp, powers, masked, row_scale, band, status, &
      matter_block=matter, mixed_nodes=mixed_nodes)
    wrong_ok = status == NEUTRAL_OK
    if (wrong_ok .and. matrix_scale > 0._wp) wrong_gap = maxval(abs(masked-full))/matrix_scale
    write(*,'(A,2ES24.15)') 'mixed stencil band gaps (surface mask, empty mask) ', mixed_gap, wrong_gap
    call assert_true('mixed stencil retains the surface band', full_ok .and. masked_ok .and. mixed_gap <= identity_bar)
    call assert_true('mixed stencil loses the surface band with an empty mask', wrong_ok .and. wrong_gap > 1.e-9_wp)
    call assemble_qnm_field_band(grid, ii*omega_main, 2, 0._wp, powers, masked, row_scale, band, status, &
      matter_block=matter, mixed_nodes=mixed_nodes(:mixed_n_s-1,:))
    call assert_true('mixed stencil rejects a mask of the wrong shape', status == NEUTRAL_BAD_INPUT)
  end subroutine check_angular

  ! G-PAR2 on the node block of a nonflat even background: (a) predicted-odd entries exactly zero at
  ! mu = 0; (b) mirror identity at mu = +-0.43; (c) the row decomposition inverts the frame.
  subroutine check_parity()
    type(stationary_point) :: point
    complex(wp) :: block(10,10,6), mirrored(10,10,6), frame(6,4,4,10), components(10)
    real(wp) :: q(4,6), sigma(10), wrong_sigma(10), predicted, gap, inverse_gap, r, s
    integer :: modes(3), im, k, kk, t, nonzero, wrong_nonzero, status

    modes = [0, 2, 3]
    r = 1.1_wp; s = r/(r+1._wp)
    sigma = real((-1)**HELICITY_Z_INDICES, wp)
    wrong_sigma = sigma; wrong_sigma(2) = -wrong_sigma(2)
    do im = 1, 3
      call sample_potentials(r, 0._wp, q)
      call prepare_point_geometry(r, 0._wp, q, point)
      call qnm_node_block(point, s, 1._wp, 0.05_wp, (0.17_wp, -0.62_wp), modes(im), block, status)
      call assert_true('G-PAR2 node block', status == NEUTRAL_OK)
      nonzero = 0; wrong_nonzero = 0
      do t = 1, 6
        do k = 1, 10
          do kk = 1, 10
            if (block(kk,k,t) == 0._wp) cycle
            if (sigma(kk)*sigma(k)*(-1)**THETA_ORDER(t) < 0._wp) nonzero = nonzero+1
            if (wrong_sigma(kk)*wrong_sigma(k)*(-1)**THETA_ORDER(t) < 0._wp) wrong_nonzero = wrong_nonzero+1
          end do
        end do
      end do
      call sample_potentials(r, 0.43_wp, q)
      call prepare_point_geometry(r, 0.43_wp, q, point)
      call qnm_node_block(point, s, 1._wp, 0.05_wp, (0.17_wp, -0.62_wp), modes(im), block, status)
      q(:,3) = -q(:,3); q(:,5) = -q(:,5)
      call prepare_point_geometry(r, -0.43_wp, q, point)
      call qnm_node_block(point, s, 1._wp, 0.05_wp, (0.17_wp, -0.62_wp), modes(im), mirrored, status)
      gap = 0._wp
      do t = 1, 6
        do k = 1, 10
          do kk = 1, 10
            predicted = sigma(kk)*sigma(k)*(-1)**THETA_ORDER(t)
            gap = max_or_nan([gap, abs(mirrored(kk,k,t)-predicted*block(kk,k,t))])
          end do
        end do
      end do
      gap = gap/maxval(abs(block))
      write(*,'(A,I0,A,I0,A,ES12.4,A,I0)') 'G-PAR2 m ', modes(im), ' odd nonzeros at mu=0 ', nonzero, &
        ' mirror gap ', gap, ' wrong-prediction nonzeros ', wrong_nonzero
      call assert_true('G-PAR2 exact zeros at the equator', nonzero == 0)
      call assert_true('G-PAR2 mirror identity', gap <= identity_bar)
      call assert_true('G-PAR2 wrong prediction fails', wrong_nonzero > 0)
    end do
    call helicity_frame_jets(r, 0.43_wp, frame)
    inverse_gap = 0._wp
    do k = 1, 10
      call helicity_components(r, 0.43_wp, frame(1,:,:,k), components)
      components(k) = components(k)-1._wp
      inverse_gap = max_or_nan([inverse_gap, abs(components)])
    end do
    write(*,'(A,ES12.4)') 'G-PAR2 frame inverse gap ', inverse_gap
    call assert_true('G-PAR2 rows decompose like the unknowns', inverse_gap <= identity_bar)
  end subroutine check_parity

  ! Centre: C_k/r^(q+p) of the regular solution is even in r (sector tables of m = 0, 1, 2).
  subroutine check_evenness()
    complex(wp) :: f(4), plus(10), minus(10)
    integer :: powers(2,10), m_mode, k
    real(wp) :: r, gap

    r = 0.05_wp; gap = 0._wp
    do m_mode = 0, 2
      call helicity_powers(m_mode, merge(-1, 1, m_mode == 1), powers)
      call series_radial(omega_main, r, f)
      plus = coefficients(f, ii*omega_main, m_mode, r, 0.6_wp)
      call series_radial(omega_main, -r, f)
      minus = coefficients(f, ii*omega_main, m_mode, -r, 0.6_wp)
      do k = 1, 10
        gap = max_or_nan([gap, abs(minus(k)/(-r)**sum(powers(:,k))-plus(k)/r**sum(powers(:,k)))/ &
          maxval(abs(plus/r**sum(powers, dim=1)))])
      end do
    end do
    write(*,'(A,ES12.4)') 'G-CENTRE evenness of C/r^(q+p) at +-r ', gap
    call assert_true('G-CENTRE evenness', gap <= identity_bar)
  end subroutine check_evenness

  subroutine sample_potentials(rr, x, q)
    real(wp), intent(in) :: rr, x
    real(wp), intent(out) :: q(4,6)
    real(wp), parameter :: aa(4) = [0.02_wp, -0.01_wp, 0.01_wp, 0.002_wp]
    real(wp), parameter :: bb(4) = [0.005_wp, 0.003_wp, 0.004_wp, 0.0008_wp]
    real(wp) :: sn

    sn = sqrt(1._wp-x*x)
    q(:,1) = rr**2*(aa+bb*x*x); q(4,1) = q(4,1)+0.01_wp
    q(:,2) = 2._wp*rr*(aa+bb*x*x); q(:,3) = -2._wp*bb*rr**2*x*sn
    q(:,4) = 2._wp*(aa+bb*x*x); q(:,5) = -4._wp*bb*rr*x*sn
    q(:,6) = 2._wp*bb*rr**2*(1._wp-2._wp*x*x)
  end subroutine sample_potentials
end program test_qnm_tensor_grid
