program test_m0_radial_qnm
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, THEORY_ST, model_family, MODEL_NS, &
    solver_type, angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, &
    timing, disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, MSUN, &
    s_gp, S_E, n_PT, neutral_equilibrium_tol, rho, gama, alpha, ww, enthalpy, omg, initialize_theory
  use eos_mod, only: loadEos, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use JFNK_mod, only: pack_relaxation_fields, relaxation_vector_size
  use lapack_interfaces_mod, only: dgesv
  use cheb_mod, only: cheb_std_base
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use neutral_result_mod, only: NEUTRAL_OK, projected_mode
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry
  use axisymmetric_fluid_rows_mod, only: potential_variation_metric
  use radial_neutral_mod, only: solve_radial_neutral, prepare_radial_node
  use radial_qnm_mod, only: assemble_radial_qnm_pencil, solve_radial_qnm
  use test_utils, only: assert_true, test_summary
  implicit none
  real(wp) :: model_energy(2) = [0.89164e15_wp, 2.0e15_wp], reference_sigma2(2,2) = 0._wp
  real(wp) :: frequency_bar = 1.e-3_wp, root_energy = 2.590575e15_wp, root_bar = 1.e-4_wp, fit_step = 1.e-3_wp
  real(wp) :: overlap_bar = 1.e-3_wp, defect_bar = 1.e-6_wp, fd_eps = 1.e-6_wp, wrong_index = 5._wp/3._wp
  real(wp) :: wrong_factor = 100._wp, jet_step = 1.e-4_wp, jet_bar = 1.e-6_wp, resolution_bar = 0.1_wp
  integer :: n_fit = 5
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  real(wp), allocatable :: x(:), x_root(:), values(:), vectors(:,:), xi(:,:), fit_e(:), fit_s2(:)
  real(wp), allocatable :: a0(:,:), a2(:,:), weights(:), eulerian(:,:), psi(:), v(:), xi_2b(:), roughness(:)
  integer, allocatable :: nodes(:)
  real(wp) :: coeffs(0:2), t0, t1, odd, sigma2(2), gap, e_fit_root, slope, R_d, mid
  integer :: unit, ios, nb, n_state, nf, n, k, status, j, i_f, i_h1
  type(projected_mode) :: mode
  namelist /m0_radial_qnm/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, model_energy, &
    reference_sigma2, frequency_bar, root_energy, root_bar, fit_step, n_fit, overlap_bar, defect_bar, fd_eps, &
    wrong_index, wrong_factor, jet_step, jet_bar, resolution_bar

  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_m0_radial_qnm: missing parameter file'
  read(unit, nml=m0_radial_qnm, iostat=ios); close(unit)
  if (ios /= 0) error stop 'test_m0_radial_qnm: invalid parameters'

  call check_second_jets()

  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = equation_of_state
  call initialize_theory()
  timing = .false.
  shooting = SHOOT_2D; FIX2 = 'neutral'
  call loadEos
  call set_energy(model_energy(1))
  call make_grid
  call GridTrig
  nb = SDIV*MDIV
  n_state = relaxation_vector_size(6)+1
  nf = count(s_gp <= S_E)
  n = 2*SDIV+3*nf
  allocate(x(n_state), x_root(n_state), v(n), xi_2b(nf))
  write(*,'(A,A,2I6,I5,I7,ES11.3)') 'QNM_INPUT eos SDIV MDIV fluid unknowns tol: ', trim(equation_of_state), SDIV, &
    MDIV, nf, n, neutral_equilibrium_tol
  r_ratio = 1._wp
  call sphere

  ! Check 1: F and H1 against the reference integrator at two stable models.
  do k = 1, 2
    call converge(model_energy(k), x)
    call cpu_time(t0)
    call solve_radial_qnm(x, values, vectors, xi, nodes, status, odd, roughness=roughness)
    call cpu_time(t1)
    call assert_true('radial QNM solve accepted', status == NEUTRAL_OK)
    write(*,'(A,ES11.3,A,I6,A,ES10.2,A,F8.2)') 'QNM_COST e_c ', model_energy(k), ' real eigenvalues ', size(values), &
      ' odd part ', odd, ' cpu s ', t1-t0
    call assert_true('odd powers of s vanish (sigma^2 real)', odd <= 64._wp*epsilon(1._wp))
    call identify(i_f, i_h1)
    call assert_true('F (0 nodes) and H1 (1 node) found', i_f > 0 .and. i_h1 > 0)
    if (i_f == 0 .or. i_h1 == 0) cycle
    sigma2 = [values(i_f), values(i_h1)]
    call report_spurious(model_energy(k), i_f, i_h1)
    do j = 1, 2
      gap = abs(sqrt(sigma2(j))-sqrt(reference_sigma2(j,k)))/sqrt(reference_sigma2(j,k))
      write(*,'(A,ES11.3,A,I2,A,2ES22.13,A,ES11.3)') 'QNM_FREQUENCY e_c ', model_energy(k), ' mode ', j-1, &
        ' sigma^2, reference: ', sigma2(j), reference_sigma2(j,k), ' relative sigma gap: ', gap
      call assert_true('sigma of the F/H1 mode matches the integrator', gap <= frequency_bar)
    end do
    call report_implied(x, vectors(:,i_f), values(i_f))
  end do

  ! Check 2: root of sigma_F^2(e_c) by a quadratic fit around the step-2b root.
  allocate(fit_e(n_fit), fit_s2(n_fit))
  do j = 1, n_fit
    fit_e(j) = root_energy*(1._wp+fit_step*real(j-(n_fit+1)/2, wp))
    call converge(fit_e(j), x)
    if (j == (n_fit+1)/2) x_root = x
    call solve_radial_qnm(x, values, vectors, xi, nodes, status, roughness=roughness)
    call identify(i_f, i_h1)
    fit_s2(j) = ieee_value(1._wp, ieee_quiet_nan)
    if (i_f > 0) fit_s2(j) = values(i_f)
    write(*,'(A,ES20.12,A,ES22.13)') 'QNM_ROOT_POINT e_c ', fit_e(j), ' sigma_F^2: ', fit_s2(j)
  end do
  call cheb_std_base(2, n_fit, fit_e, fit_s2, fit_e(1), fit_e(n_fit), coeffs)
  ! Root of c0 + c1 t + c2 (2 t^2 - 1) nearest t = 0, t mapped from [fit_e(1), fit_e(n_fit)].
  mid = 2._wp*(coeffs(0)-coeffs(2))/(-coeffs(1)-sign(1._wp, coeffs(1))*sqrt(coeffs(1)**2-8._wp*coeffs(2)* &
    (coeffs(0)-coeffs(2))))
  e_fit_root = 0.5_wp*(fit_e(1)+fit_e(n_fit))+0.5_wp*(fit_e(n_fit)-fit_e(1))*mid
  slope = (coeffs(1)+4._wp*coeffs(2)*mid)/(0.5_wp*(fit_e(n_fit)-fit_e(1)))
  write(*,'(A,2ES20.12,A,ES11.3)') 'QNM_NEUTRAL e_c root sigma_F^2, step-2b root: ', e_fit_root, root_energy, &
    ' relative: ', (e_fit_root-root_energy)/root_energy
  write(*,'(A,2ES12.4,A,ES12.4)') '  sigma_F^2 at the outer fit points: ', fit_s2(1), fit_s2(n_fit), &
    '  d sigma_F^2/d e_c [per g/cm^3]: ', slope
  call assert_true('sigma_F^2 changes sign across the fit points', fit_s2(1)*fit_s2(n_fit) < 0._wp)
  call assert_true('root of sigma_F^2 at the step-2b neutral root', abs(e_fit_root-root_energy) <= root_bar*root_energy)

  ! Checks 3 and 4 at the step-2b root background: displacement from the s = 0 baryon rows.
  x = x_root
  call load_state(x)
  call solve_radial_neutral(x, fd_eps, R_d, psi, status, eulerian=eulerian)
  call assert_true('step-2b solve accepted at the root background', status == NEUTRAL_OK)
  call assemble_radial_qnm_pencil(x, a0, a2, status, weights=weights)
  call two_b_vector()
  call check_defects()
  call solve_radial_qnm(x, values, vectors, xi, nodes, status, reference=xi_2b, min_overlap=0.5_wp, mode=mode, &
    roughness=roughness)
  call identify(i_f, i_h1)
  write(*,'(A,ES22.13,A,ES12.4,A,2I4)') 'QNM_IDENTITY overlap-selected sigma^2 ', mode%residual, &
    ' 1-|overlap| ', 1._wp-mode%overlap, ' nodes F, H1: ', nodes(max(i_f,1)), nodes(max(i_h1,1))
  call assert_true('overlap selection succeeded', status == NEUTRAL_OK)
  call assert_true('overlap-selected mode is the 0-node F', i_f > 0 .and. mode%residual == values(max(i_f,1)))
  call assert_true('F displacement equals the step-2b displacement', 1._wp-mode%overlap <= overlap_bar)
  call assert_true('node counts F = 0, H1 = 1', i_f > 0 .and. i_h1 > 0)

  ! Check 7: perturbation index 5/3 moves sigma_F^2 by more than wrong_factor root bars at the root.
  call solve_radial_qnm(x, values, vectors, xi, nodes, status, adiabatic_index=wrong_index, roughness=roughness)
  call identify(i_f, i_h1)
  gap = ieee_value(1._wp, ieee_quiet_nan)
  if (i_f > 0) gap = values(i_f)
  write(*,'(A,ES22.13,A,ES12.4)') 'QNM_WRONG_VARIANT Gamma1 = 5/3 sigma_F^2 at the root: ', gap, &
    '  threshold: ', wrong_factor*root_bar*abs(slope)*root_energy
  call assert_true('constant-index variant fails the root', abs(gap) > wrong_factor*root_bar*abs(slope)*root_energy)

  ! Check 8: refusals.
  call refusal('rotating axis ratio', rotating=.true.)
  call refusal('angular velocity', omega=.true.)
  call refusal('scalar-tensor theory', theory=.true.)
  call refusal('non-finite state', finite=.true.)
  call refusal('phase transition', transition=.true.)
  call refusal('non-polytrope table', table=.true.)
  call refusal('adiabatic index 1', index=.true.)
  call test_summary('m0_radial_qnm')

contains

  subroutine set_energy(energy_cgs)
    real(wp), intent(in) :: energy_cgs
    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  end subroutine set_energy

  subroutine converge(energy_cgs, y)
    real(wp), intent(in) :: energy_cgs
    real(wp), intent(out) :: y(:)
    call set_energy(energy_cgs)
    call rotation_solver
    call pack_state(y)
  end subroutine converge

  subroutine pack_state(y)
    real(wp), intent(out) :: y(:)
    real(wp), allocatable :: fields(:,:,:)
    allocate(fields(SDIV,MDIV,6))
    fields(:,:,1) = rho; fields(:,:,2) = gama; fields(:,:,3) = alpha
    fields(:,:,4) = ww; fields(:,:,5) = enthalpy; fields(:,:,6) = omg
    call pack_relaxation_fields(fields, y(1:n_state-1))
    y(n_state) = r_e
  end subroutine pack_state

  subroutine load_state(y)
    use JFNK_mod, only: unpack_relaxation_fields
    real(wp), intent(in) :: y(:)
    real(wp), allocatable :: fields(:,:,:)
    allocate(fields(SDIV,MDIV,6))
    call unpack_relaxation_fields(y(1:n_state-1), fields)
    rho = fields(:,:,1); gama = fields(:,:,2); alpha = fields(:,:,3)
    ww = fields(:,:,4); enthalpy = fields(:,:,5); omg = fields(:,:,6)
    r_e = y(n_state); h_center = y(4*nb+1)
  end subroutine load_state

  ! Physical candidates have a displacement resolved by the grid (roughness <= resolution_bar);
  ! F = lowest candidate whose displacement has no sign change, H1 = lowest with one.
  subroutine identify(i_f, i_h1)
    integer, intent(out) :: i_f, i_h1
    integer :: i
    i_f = 0; i_h1 = 0
    do i = 1, size(values)
      if (roughness(i) > resolution_bar) cycle
      if (nodes(i) == 0 .and. i_f == 0) i_f = i
      if (nodes(i) == 1 .and. i_h1 == 0) i_h1 = i
    end do
  end subroutine identify

  ! Real eigenvalues below sigma_H1^2 other than F, each with its rejection reason.
  subroutine report_spurious(energy_cgs, i_f, i_h1)
    real(wp), intent(in) :: energy_cgs
    integer, intent(in) :: i_f, i_h1
    integer :: i, count_rejected
    count_rejected = 0
    do i = 1, i_h1-1
      if (i == i_f) cycle
      count_rejected = count_rejected+1
      if (roughness(i) > resolution_bar) then
        write(*,'(A,ES11.3,A,ES22.13,A,I5,A,ES10.2)') 'QNM_REJECTED e_c ', energy_cgs, ' sigma^2 ', values(i), &
          ' nodes ', nodes(i), ' reason: unresolved displacement, roughness ', roughness(i)
      else
        write(*,'(A,ES11.3,A,ES22.13,A,I5,A,ES10.2)') 'QNM_REJECTED e_c ', energy_cgs, ' sigma^2 ', values(i), &
          ' nodes ', nodes(i), ' reason: displacement sign changes /= 0, 1; roughness ', roughness(i)
      end if
    end do
    write(*,'(A,ES11.3,A,I5)') 'QNM_REJECTED e_c ', energy_cgs, ' count below sigma_H1^2: ', count_rejected
  end subroutine report_spurious

  ! Unbarred: the implied Q^t_r and Q^theta_theta rows on the F eigenvector, term-relative per node.
  subroutine report_implied(y, mode_vector, s2)
    real(wp), intent(in) :: y(:), mode_vector(:), s2
    real(wp), allocatable :: implied(:,:,:), b0(:,:), b2(:,:)
    real(wp) :: tr(2), th(2)
    integer :: st
    call assemble_radial_qnm_pencil(y, b0, b2, st, implied=implied)
    tr = [term_relative(implied(2:nf-4,:,1), mode_vector), term_relative(implied(2:SDIV-1,:,1), mode_vector)]
    th = [term_relative(implied(2:nf-4,:,2)-s2*implied(2:nf-4,:,3), mode_vector), &
      term_relative(implied(2:SDIV-1,:,2)-s2*implied(2:SDIV-1,:,3), mode_vector)]
    write(*,'(A,2ES12.4,A,2ES12.4)') 'QNM_IMPLIED_ROWS on F, nodes 2..surface-4 / 2..SDIV-1: Q^t_r ', tr, &
      '  Q^theta_theta ', th
  end subroutine report_implied

  ! max over rows of |row . y| / max_j |row_j y_j| (rows whose terms all vanish are skipped).
  real(wp) function term_relative(rows, y)
    real(wp), intent(in) :: rows(:,:), y(:)
    real(wp) :: terms
    integer :: i
    term_relative = 0._wp
    do i = 1, size(rows,1)
      terms = maxval(abs(rows(i,:)*y))
      if (terms <= tiny(1._wp)) cycle
      term_relative = max(term_relative, abs(dot_product(rows(i,:), y))/terms)
    end do
  end function term_relative

  ! The step-2b Eulerian solution in the pencil's unknowns; xi^r solves the baryon rows below the surface
  ! and the surface Delta h row (the surface baryon row, the global baryon number, is checked instead).
  subroutine two_b_vector()
    type(stationary_point) :: point
    real(wp), allocatable :: slope_b(:,:), curvature_b(:,:), block(:,:), rhs(:,:)
    real(wp) :: background(3,3), cs2, dn_dH, dH_dr, ds_dr, d2s_dr2, ut, root_g
    integer :: i, st, info
    integer, allocatable :: pivots(:), rows_xi(:)
    allocate(slope_b(SDIV,3), curvature_b(SDIV,3), block(nf,nf), rhs(nf,1), pivots(nf), rows_xi(nf))
    do i = 1, 3
      call deriv_s_and_ss_1d(x((i-1)*nb+1:(i-1)*nb+SDIV), slope_b(:,i), curvature_b(:,i))
    end do
    v = 0._wp
    v(1:SDIV) = 0.5_wp*(eulerian(:,1)+eulerian(:,2))
    v(SDIV+1:2*SDIV) = eulerian(:,3)
    do i = 1, nf
      call prepare_radial_node(x, i, slope_b, curvature_b, point, background, cs2, dn_dH, dH_dr, ds_dr, d2s_dr2, &
        ut, root_g, st)
      v(2*SDIV+nf+i) = background(2,1)*eulerian(i,4)
      v(2*SDIV+2*nf+i) = dn_dH*eulerian(i,4)
    end do
    rows_xi = [(2*SDIV+i, i = 1, nf-1), 2*SDIV+2*nf]
    block = a0(rows_xi,2*SDIV+1:2*SDIV+nf)
    rhs(:,1) = -matmul(a0(rows_xi,:), v)
    call dgesv(nf, 1, block, nf, pivots, rhs, nf, info)
    call assert_true('baryon rows determine the step-2b displacement', info == 0)
    v(2*SDIV+1:2*SDIV+nf) = rhs(:,1)
    xi_2b = rhs(:,1)
    write(*,'(A,ES12.4,A,ES12.4)') 'QNM_2B isotropy defect max|dgamma-drho-2dalpha|/max|dalpha|: ', &
      maxval(abs(eulerian(:,2)-eulerian(:,1)-2._wp*eulerian(:,3)))/maxval(abs(eulerian(:,3))), '  R_d [Msun]: ', R_d/MSUN
  end subroutine two_b_vector

  ! Check 4: rows at s = 0 on the step-2b solution, term-relative.
  subroutine check_defects()
    real(wp) :: euler, eos, euler_edge, surface, mass, q_rr(3), q_tt(3)
    euler = term_relative(a0(2*SDIV+nf+2:2*SDIV+2*nf-4,:), v)
    eos = term_relative(a0(2*SDIV+2*nf+2:2*SDIV+3*nf-4,:), v)
    euler_edge = term_relative(a0(2*SDIV+2*nf-3:2*SDIV+2*nf-1,:), v)
    surface = term_relative(a0(2*SDIV+3*nf:2*SDIV+3*nf,:), v)
    mass = term_relative(a0(2*SDIV+nf:2*SDIV+nf,:), v)
    q_rr = [term_relative(a0(2:nf-4,:), v), term_relative(a0(nf-3:nf+3,:), v), term_relative(a0(nf+4:SDIV-1,:), v)]
    q_tt = [term_relative(a0(SDIV+2:SDIV+nf-4,:), v), term_relative(a0(SDIV+nf-3:SDIV+nf+3,:), v), &
      term_relative(a0(SDIV+nf+4:2*SDIV-1,:), v)]
    write(*,'(A,2ES12.4,A,3ES12.4)') 'QNM_ZERO_FREQUENCY fluid rows (Euler, EOS) nodes 2..surface-4: ', euler, eos, &
      '  Euler surface-3..-1, surface EOS limit, global baryon number: ', euler_edge, surface, mass
    write(*,'(A,3ES12.4)') 'QNM_ZERO_FREQUENCY Einstein Q^r_r interior / surface +-3 / exterior: ', q_rr
    write(*,'(A,3ES12.4)') 'QNM_ZERO_FREQUENCY Einstein Q^t_t interior / surface +-3 / exterior: ', q_tt
    call assert_true('s = 0 fluid rows hold on the step-2b solution', max(euler, eos) <= defect_bar)
  end subroutine check_defects

  subroutine refusal(label, rotating, omega, theory, finite, transition, table, index)
    character(len=*), intent(in) :: label
    logical, intent(in), optional :: rotating, omega, theory, finite, transition, table, index
    real(wp), allocatable :: probe(:)
    probe = x_root
    if (present(omega)) probe(5*nb+1:6*nb) = 1.e-3_wp
    if (present(finite)) probe(1) = ieee_value(1._wp, ieee_quiet_nan)
    if (present(theory)) active_theory = THEORY_ST
    if (present(transition)) n_PT = 1
    if (present(rotating)) r_ratio = 0.9_wp
    if (present(table)) eos_file = 'MPA1'
    if (present(index)) then
      call solve_radial_qnm(probe, values, vectors, xi, nodes, status, adiabatic_index=1._wp)
    else
      call solve_radial_qnm(probe, values, vectors, xi, nodes, status)
    end if
    r_ratio = 1._wp; active_theory = THEORY_GR; n_PT = 0; eos_file = equation_of_state
    write(*,'(A,A,A,I0)') 'QNM_REFUSAL ', label, ' status: ', status
    call assert_true('refused without output: '//label, status /= NEUTRAL_OK .and. size(values) == 0)
  end subroutine refusal

  ! Second jets of potential_variation_metric against centred differences of its first jets, on an
  ! analytic rotating background (all four potentials varying in r and theta).
  subroutine check_second_jets()
    type(stationary_point) :: point
    complex(wp) :: h(4,4), dh(4,4,4), ddh(4,4,4,4), hp(4,4), dhp(4,4,4), hm(4,4), dhm(4,4,4)
    complex(wp) :: reference(4,4,3)
    real(wp) :: dpot(4,3), second(4,3), r0, theta0, error
    r0 = 0.6_wp; theta0 = 1.1_wp
    call point_at(r0, theta0, point, dpot, second)
    call potential_variation_metric(point, dpot, h, dh, second, ddh)
    call point_at(r0+jet_step, theta0, point, dpot, second)
    call potential_variation_metric(point, dpot, hp, dhp)
    call point_at(r0-jet_step, theta0, point, dpot, second)
    call potential_variation_metric(point, dpot, hm, dhm)
    reference(:,:,1) = (dhp(:,:,2)-dhm(:,:,2))/(2._wp*jet_step)
    reference(:,:,2) = (dhp(:,:,3)-dhm(:,:,3))/(2._wp*jet_step)
    call point_at(r0, theta0+jet_step, point, dpot, second)
    call potential_variation_metric(point, dpot, hp, dhp)
    call point_at(r0, theta0-jet_step, point, dpot, second)
    call potential_variation_metric(point, dpot, hm, dhm)
    reference(:,:,3) = (dhp(:,:,3)-dhm(:,:,3))/(2._wp*jet_step)
    error = max(maxval(abs(ddh(:,:,2,2)-reference(:,:,1))), maxval(abs(ddh(:,:,2,3)-reference(:,:,2))), &
      maxval(abs(ddh(:,:,3,2)-reference(:,:,2))), maxval(abs(ddh(:,:,3,3)-reference(:,:,3))))/maxval(abs(ddh))
    write(*,'(A,ES12.4)') 'QNM_SECOND_JETS relative gap to centred differences of the first jets: ', error
    call assert_true('second jets of the potential variation metric', error <= jet_bar)
  end subroutine check_second_jets

  ! Analytic potentials (gamma, rho, tau, omega) = A + B r^2 g(theta) and variations B' r^3 g(theta).
  subroutine point_at(r, theta, point, dpot, second)
    real(wp), intent(in) :: r, theta
    type(stationary_point), intent(out) :: point
    real(wp), intent(out) :: dpot(4,3), second(4,3)
    real(wp) :: potentials(4,6), g(3), dg(3), ddg(3), a(4), b(4), beta(4)
    integer :: shape_index(4), k
    a = [0.0_wp, -0.2_wp, 0.0_wp, 0.0_wp]; b = [0.1_wp, 0.05_wp, 0.03_wp, 0.02_wp]
    beta = [0.07_wp, -0.04_wp, 0.05_wp, 0.03_wp]; shape_index = [1, 2, 3, 2]
    g = [1._wp, cos(theta), sin(theta)]; dg = [0._wp, -sin(theta), cos(theta)]; ddg = [0._wp, -cos(theta), -sin(theta)]
    do k = 1, 4
      potentials(k,:) = [a(k)+b(k)*r**2*g(shape_index(k)), 2._wp*b(k)*r*g(shape_index(k)), b(k)*r**2*dg(shape_index(k)), &
        2._wp*b(k)*g(shape_index(k)), 2._wp*b(k)*r*dg(shape_index(k)), b(k)*r**2*ddg(shape_index(k))]
      dpot(k,:) = [beta(k)*r**3*g(shape_index(k)), 3._wp*beta(k)*r**2*g(shape_index(k)), beta(k)*r**3*dg(shape_index(k))]
      second(k,:) = [6._wp*beta(k)*r*g(shape_index(k)), 3._wp*beta(k)*r**2*dg(shape_index(k)), beta(k)*r**3*ddg(shape_index(k))]
    end do
    call prepare_point_geometry(r, cos(theta), potentials, point)
  end subroutine point_at

end program test_m0_radial_qnm
