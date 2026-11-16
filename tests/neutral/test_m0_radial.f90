program test_m0_radial
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, active_theory, THEORY_GR, THEORY_ST, model_family, MODEL_NS, &
    solver_type, angular_collocation, COLLOCATION_LEG, shooting, SHOOT_2D, FIX2, run_task, shoot, output, &
    timing, disk_present, eos_file, r_ratio, r_e, h_center, e_center, p_center, C, KSCALE, MSUN, MB, &
    KAPPA, G, PI, e_surface, s_gp, S_E, n_PT, neutral_equilibrium_tol, rho, gama, alpha, ww, enthalpy, &
    omg, energy, mass, mass_0, initialize_theory
  use eos_mod, only: loadEos, p_at_e, h_at_p, pe_at_h, n0_at_e
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver, evaluate_axisymmetric_equilibrium_residual
  use JFNK_mod, only: apply_jacobian_fd, pack_relaxation_fields, unpack_relaxation_fields, &
    relaxation_vector_size
  use toolkit_mod, only: integrate_profiles
  use lapack_interfaces_mod, only: dgesvd
  use brent_mod, only: brent_core
  use cheb_mod, only: cheb_std_base
  use neutral_result_mod, only: NEUTRAL_OK
  use radial_neutral_mod, only: solve_radial_neutral, radial_baryon_compatibility
  use test_utils, only: assert_true, test_summary
  implicit none
  real(wp) :: background_energy(3) = [2.0e15_wp, 2.6e15_wp, 3.2e15_wp]
  real(wp) :: fd_eps = 1.e-6_wp, dp_fraction = 1.e-5_wp, dp_check = 1.e-4_wp
  real(wp) :: kernel_bar = 1.e-5_wp, overlap_bar = 1.e-5_wp, baryon_bar = 1.e-4_wp, root_bar = 1.e-4_wp
  real(wp) :: fit_step = 2.e-3_wp, root_tol = 1.e-9_wp
  integer :: n_fit = 7
  character(len=128) :: equation_of_state = 'neutral_N1_K100'
  character(len=256) :: parameter_file
  real(wp), allocatable :: x(:,:), tangent(:), psi(:), rows(:,:), eulerian(:,:), q(:), x_probe(:), x_seed(:)
  real(wp), allocatable :: fx(:), jv(:), euler_row(:), fit_h(:), fit_mb(:), fit_m(:), psi_static(:)
  real(wp) :: R_d(3), solver_slope(3,2), trunc_slope(3,2), mass_slope(3), injection(3), scale, gap
  real(wp) :: R_wrong, h_root, h_mb, h_m, e_root, e_mb, e_m, coeffs(0:2), t0, t1
  integer :: unit, ios, nb, n_state, n_fluid, n, k, status, j
  namelist /m0_radial/ SDIV, MDIV, equation_of_state, neutral_equilibrium_tol, background_energy, fd_eps, &
    dp_fraction, dp_check, kernel_bar, overlap_bar, baryon_bar, root_bar, fit_step, n_fit, root_tol

  call get_command_argument(1, parameter_file)
  open(newunit=unit, file=trim(parameter_file), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'test_m0_radial: missing parameter file'
  read(unit, nml=m0_radial, iostat=ios); close(unit)
  if (ios /= 0) error stop 'test_m0_radial: invalid parameters'

  active_theory = THEORY_GR; model_family = MODEL_NS; solver_type = 'uniform'
  angular_collocation = COLLOCATION_LEG; run_task = shoot; output = .false.; disk_present = .false.
  eos_file = equation_of_state
  call initialize_theory()
  timing = .false.
  shooting = SHOOT_2D; FIX2 = 'neutral'
  call loadEos
  call set_energy(background_energy(1))
  call make_grid
  call GridTrig
  nb = SDIV*MDIV
  n_state = relaxation_vector_size(6)+1
  n_fluid = count(s_gp <= S_E)
  n = 3*SDIV+n_fluid
  allocate(x(n_state,3), tangent(n_state), x_probe(n_state), x_seed(n_state), fx(4*nb), jv(4*nb))
  allocate(euler_row(SDIV), q(n))
  write(*,'(A,A,2I6,I5,4ES11.3)') 'RADIAL_INPUT eos SDIV MDIV fluid tol fd_eps dp/p dp_check: ', &
    trim(equation_of_state), SDIV, MDIV, n_fluid, neutral_equilibrium_tol, fd_eps, dp_fraction, dp_check

  r_ratio = 1._wp
  call sphere
  do k = 1, 3
    call set_energy(background_energy(k))
    call rotation_solver
    call pack_state(x(:,k))
    if (k == 1) then
      call family_slopes(x(:,k), dp_fraction, solver_slope(k,1), trunc_slope(k,1), mass_slope(k), tangent)
    else
      call family_slopes(x(:,k), dp_fraction, solver_slope(k,1), trunc_slope(k,1), mass_slope(k))
    end if
    call family_slopes(x(:,k), dp_check, solver_slope(k,2), trunc_slope(k,2), mass_slope(k))
    injection(k) = exp(x(4*nb+1,k)+0.5_wp*(x(1,k)+x(nb+1,k)))
    call load_state(x(:,k))
  end do
  ! Check 1: kernel of the metric + Euler rows and its overlap with the family tangent.
  call load_state(x(:,1))
  call cpu_time(t0)
  call solve_radial_neutral(x(:,1), fd_eps, R_d(1), psi, status, equilibrium_rows=rows, eulerian=eulerian)
  call cpu_time(t1)
  call assert_true('radial solve accepted', status == NEUTRAL_OK)
  write(*,'(A,I0,A,F8.2)') 'RADIAL_COST unknowns ', n, ', cpu s per R_d: ', t1-t0
  call check_kernel(rows, tangent)
  psi_static = psi
  call evaluate_axisymmetric_equilibrium_residual(x(:,1), fx)
  call apply_jacobian_fd(x(:,1), fx, tangent, evaluate_axisymmetric_equilibrium_residual, fd_eps, jv, status, &
    central=.true.)
  write(*,'(A,ES12.4)') 'RADIAL_TANGENT_DEFECT nonrotating family D_rel: ', maxval(abs(jv))/maxval(abs(tangent))
  call radial_baryon_compatibility(x(:,1), eulerian, gap, status, euler_row)
  write(*,'(A,ES12.4,A,ES12.4)') 'RADIAL_EULER_ROW max|d_r delta E| r_e/(E |U|), nodes 2..surface-4: ', &
    maxval(abs(euler_row(2:n_fluid-4)))*x(n_state,1)/(injection(1)*abs(psi(3*SDIV+1)+0.5_wp*(psi(1)+psi(SDIV+1)))), &
    '  last four nodes: ', maxval(abs(euler_row(n_fluid-3:n_fluid)))*x(n_state,1)/ &
    (injection(1)*abs(psi(3*SDIV+1)+0.5_wp*(psi(1)+psi(SDIV+1))))

  ! Check 2: R_d against centred differences of the solver baryon mass; first-law table (check 4).
  do k = 2, 3
    call load_state(x(:,k))
    call solve_radial_neutral(x(:,k), fd_eps, R_d(k), psi, status)
  end do
  scale = maxval(abs(trunc_slope(:,1)))
  do k = 1, 3
    write(*,'(A,ES11.3,A,4ES17.9)') 'RADIAL_BARYON e_c ', background_energy(k), &
      ' R_d, solver dM_b/dh (1e-5, 1e-4), [0,s_e] dM_b/dh (1e-5) [Msun]: ', R_d(k)/MSUN, &
      solver_slope(k,:)/MSUN, trunc_slope(k,1)/MSUN
    write(*,'(A,4ES12.4)') '  gaps vs solver (1e-5, 1e-4), vs [0,s_e] (1e-5, 1e-4): ', &
      baryon_gap(R_d(k), solver_slope(k,1), k), baryon_gap(R_d(k), solver_slope(k,2), k), &
      baryon_gap(R_d(k), trunc_slope(k,1), k), baryon_gap(R_d(k), trunc_slope(k,2), k)
    write(*,'(A,2ES12.4)') '  reference dp agreement solver, [0,s_e]: ', &
      abs(solver_slope(k,1)-solver_slope(k,2))/scale, abs(trunc_slope(k,1)-trunc_slope(k,2))/scale
    write(*,'(A,3ES17.9,ES12.4)') 'RADIAL_FIRST_LAW dM/dh, E dM_b/dh, E, gap: ', mass_slope(k)/MSUN, &
      injection(k)*solver_slope(k,1)/MSUN, injection(k), &
      abs(mass_slope(k)-injection(k)*solver_slope(k,1))/abs(mass_slope(k))
    call assert_true('R_d matches dM_b/dh of the surface-truncated baryon integral', &
      baryon_gap(R_d(k), trunc_slope(k,1), k) <= baryon_bar .and. &
      baryon_gap(R_d(k), trunc_slope(k,2), k) <= baryon_bar)
  end do
  call assert_true('R_d changes sign across the backgrounds', R_d(1) > 0._wp .and. R_d(3) < 0._wp)
  do j = 1, 3
    eulerian(:,j) = psi_static((j-1)*SDIV+1:j*SDIV)
  end do
  eulerian(:,4) = 0._wp
  eulerian(1:n_fluid-1,4) = psi_static(3*SDIV+1:n-1)
  call radial_baryon_compatibility(x(:,1), eulerian, R_wrong, status)
  write(*,'(A,ES17.9,A,ES12.4)') 'RADIAL_FIXED_S_VARIANT R [Msun]: ', R_wrong/MSUN, ' gap: ', &
    baryon_gap(R_wrong, trunc_slope(1,1), 1)
  call assert_true('fixed-s perturbation in the fluid rows misses the baryon bar', &
    baryon_gap(R_wrong, trunc_slope(1,1), 1) > baryon_bar)

  ! Check 3: root of R_d versus the maxima of M and M_b from the solver sequence.
  allocate(fit_h(n_fit), fit_mb(n_fit), fit_m(n_fit))
  x_seed = x(:,2)
  do j = 1, n_fit
    fit_h(j) = x(4*nb+1,2)*(1._wp+fit_step*real(j-(n_fit+1)/2, wp))
    call load_state(x_seed); h_center = fit_h(j); call rotation_solver
    fit_mb(j) = mass_0; fit_m(j) = mass
  end do
  h_mb = vertex(fit_mb)
  h_m = vertex(fit_m)
  call brent_core(h_mb, 1.01_wp, 1.01_wp, root_tol, h_root, radial_residual)
  e_root = central_energy(h_root); e_mb = central_energy(h_mb); e_m = central_energy(h_m)
  write(*,'(A,3ES20.12)') 'RADIAL_NEUTRAL e_c root R_d, max M_b, max M [g/cm^3]: ', e_root, e_mb, e_m
  write(*,'(A,3ES12.4)') '  relative: root-M_b, root-M, M_b-M: ', (e_root-e_mb)/e_mb, (e_root-e_m)/e_m, &
    (e_mb-e_m)/e_m
  call assert_true('root of R_d at the baryon-mass maximum', abs(e_root-e_mb) <= root_bar*e_mb)

  ! Check 6: refusals give NaN.
  call refusal('rotating axis ratio', x(:,1), rotating=.true.)
  call refusal('angular velocity', x(:,1), omega=.true.)
  call refusal('scalar-tensor theory', x(:,1), theory=.true.)
  x_probe = x(:,1); x_probe(1) = ieee_value(1._wp, ieee_quiet_nan)
  call refusal('non-finite state', x_probe)
  x_probe = x(:,1); x_probe(4*nb+n_fluid) = x_probe(4*nb+n_fluid)+1.e-3_wp
  call refusal('surface enthalpy off s_e', x_probe)
  call refusal('phase transition', x(:,1), transition=.true.)
  q = 0._wp
  call refusal('zero normalisation', x(:,1), normalization=q)
  q(1) = ieee_value(1._wp, ieee_quiet_nan)
  call refusal('non-finite normalisation', x(:,1), normalization=q)
  q = rows(1,:)
  call refusal('normalisation in the row space (singular border)', x(:,1), normalization=q)
  eulerian(1,1) = ieee_value(1._wp, ieee_quiet_nan)
  call radial_baryon_compatibility(x(:,1), eulerian, gap, status)
  call assert_true('non-finite perturbation refused by the baryon row', status /= NEUTRAL_OK .and. ieee_is_nan(gap))
  call test_summary('m0_radial')

contains

  subroutine set_energy(energy_cgs)
    real(wp), intent(in) :: energy_cgs
    e_center = energy_cgs*C*C*KSCALE; p_center = p_at_e(e_center); h_center = h_at_p(p_center)
  end subroutine set_energy

  real(wp) function central_energy(h)
    real(wp), intent(in) :: h
    real(wp) :: p, e
    call pe_at_h(h, p, e)
    central_energy = e/(C*C*KSCALE)
  end function central_energy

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
    real(wp), intent(in) :: y(:)
    real(wp), allocatable :: fields(:,:,:)
    allocate(fields(SDIV,MDIV,6))
    call unpack_relaxation_fields(y(1:n_state-1), fields)
    rho = fields(:,:,1); gama = fields(:,:,2); alpha = fields(:,:,3)
    ww = fields(:,:,4); enthalpy = fields(:,:,5); omg = fields(:,:,6)
    r_e = y(n_state); h_center = y(4*nb+1)
  end subroutine load_state

  ! Baryon mass of the solver state with the analysis_mod.f90:92 integrand (column 1), integrated
  ! with integrate_profiles over the fluid nodes only (mass_radius integrates across the surface).
  real(wp) function truncated_baryon_mass()
    real(wp) :: f(n_fluid,1), result(1), n0
    integer :: s
    do s = 1, n_fluid
      n0 = 0._wp
      if (energy(s,1) > e_surface) n0 = n0_at_e(energy(s,1))*MB*KSCALE*C**2
      f(s,1) = exp(2._wp*alpha(s,1)+0.5_wp*(gama(s,1)-rho(s,1)))*n0*(s_gp(s)/(1._wp-s_gp(s)))**2/ &
        (1._wp-s_gp(s))**2
    end do
    call integrate_profiles(s_gp(1:n_fluid), f, result)
    truncated_baryon_mass = result(1)*4._wp*PI*sqrt(KAPPA)*C**2*r_e**3/G
  end function truncated_baryon_mass

  ! Centred h_center differences of the solver M_b, of the truncated M_b and of M; the packed tangent.
  subroutine family_slopes(y, fraction, solver, truncated, gravitational, family_tangent)
    real(wp), intent(in) :: y(:), fraction
    real(wp), intent(out) :: solver, truncated, gravitational
    real(wp), intent(out), optional :: family_tangent(:)
    real(wp) :: h0, dh, plus(3), minus(3)
    real(wp), allocatable :: y_plus(:), y_minus(:)
    allocate(y_plus(n_state), y_minus(n_state))
    h0 = y(4*nb+1); dh = fraction*h0
    call load_state(y); h_center = h0+dh; call rotation_solver; call pack_state(y_plus)
    plus = [mass_0, truncated_baryon_mass(), mass]
    call load_state(y); h_center = h0-dh; call rotation_solver; call pack_state(y_minus)
    minus = [mass_0, truncated_baryon_mass(), mass]
    call load_state(y)
    solver = (plus(1)-minus(1))/(2._wp*dh)
    truncated = (plus(2)-minus(2))/(2._wp*dh)
    gravitational = (plus(3)-minus(3))/(2._wp*dh)
    if (present(family_tangent)) family_tangent = (y_plus-y_minus)/(2._wp*dh)
  end subroutine family_slopes

  ! Relative gap away from the maximum (backgrounds 1, 3), absolute gap over the sequence scale near it.
  real(wp) function baryon_gap(value, reference, k)
    real(wp), intent(in) :: value, reference
    integer, intent(in) :: k
    if (k == 2) then
      baryon_gap = abs(value-reference)/maxval(abs(trunc_slope(:,1)))
    else
      baryon_gap = abs(value-reference)/abs(reference)
    end if
  end function baryon_gap

  subroutine check_kernel(a, family_tangent)
    real(wp), intent(in) :: a(:,:), family_tangent(:)
    real(wp), allocatable :: work(:), sigma(:), vt(:,:), copy(:,:), radial(:)
    real(wp) :: unused(1,1), overlap
    integer :: m, info, j
    m = size(a,1)
    allocate(sigma(m), vt(n,n), copy(m,n), radial(n), work(1))
    copy = a
    call dgesvd('N', 'A', m, n, copy, m, sigma, unused, 1, vt, n, work, -1, info)
    j = int(work(1)); deallocate(work); allocate(work(j))
    call dgesvd('N', 'A', m, n, copy, m, sigma, unused, 1, vt, n, work, size(work), info)
    call assert_true('equilibrium-row SVD converged', info == 0)
    do j = 1, 3
      radial((j-1)*SDIV+1:j*SDIV) = family_tangent((j-1)*nb+1:(j-1)*nb+SDIV)
    end do
    radial(3*SDIV+1:n-1) = family_tangent(4*nb+1:4*nb+n_fluid-1)
    radial(n) = family_tangent(n_state)/x(n_state,1)
    overlap = abs(dot_product(vt(n,:), radial))/(norm2(vt(n,:))*norm2(radial))
    write(*,'(A,4ES12.4)') 'RADIAL_KERNEL sigma_1, lowest three / sigma_1: ', sigma(1), sigma(m)/sigma(1), &
      sigma(m-1)/sigma(1), sigma(m-2)/sigma(1)
    write(*,'(A,2ES12.4,A,ES12.4)') 'RADIAL_KERNEL 1-|overlap|, sine of the angle to the family tangent: ', &
      1._wp-overlap, norm2(radial-dot_product(vt(n,:), radial)*vt(n,:))/norm2(radial), &
      ', family surface delta_s H: ', family_tangent(4*nb+n_fluid)
    call assert_true('metric + Euler rows have a one-dimensional kernel', sigma(m) >= kernel_bar*sigma(1))
    call assert_true('kernel is the equilibrium-family tangent', 1._wp-overlap <= overlap_bar)
    deallocate(copy, work); allocate(copy(m,m), work(1))
    copy = a(:,1:m)
    call dgesvd('N', 'N', m, m, copy, m, sigma, unused, 1, unused, 1, work, -1, info)
    j = int(work(1)); deallocate(work); allocate(work(j))
    call dgesvd('N', 'N', m, m, copy, m, sigma, unused, 1, unused, 1, work, size(work), info)
    write(*,'(A,ES12.4)') 'RADIAL_KERNEL without the r_e column sigma_min/sigma_max: ', sigma(m)/sigma(1)
    call assert_true('without the r_e unknown no kernel vector exists', info == 0 .and. sigma(m) >= kernel_bar*sigma(1))
  end subroutine check_kernel

  real(wp) function vertex(values)
    real(wp), intent(in) :: values(:)
    real(wp) :: lo, hi
    lo = fit_h(1); hi = fit_h(n_fit)
    call cheb_std_base(2, n_fit, fit_h, values, lo, hi, coeffs)
    vertex = 0.5_wp*(lo+hi)+0.5_wp*(hi-lo)*(-coeffs(1)/(4._wp*coeffs(2)))
  end function vertex

  subroutine radial_residual(h, value)
    real(wp), intent(in) :: h
    real(wp), intent(out) :: value
    real(wp), allocatable :: unused(:)
    call load_state(x_seed); h_center = h; call rotation_solver; call pack_state(x_probe)
    call solve_radial_neutral(x_probe, fd_eps, value, unused, status)
    value = value/MSUN
    write(*,'(A,2ES22.13)') 'RADIAL_ROOT_STEP h_c, R_d [Msun]: ', h, value
  end subroutine radial_residual

  subroutine refusal(label, y, rotating, omega, theory, transition, normalization)
    character(len=*), intent(in) :: label
    real(wp), intent(in) :: y(:)
    logical, intent(in), optional :: rotating, omega, theory, transition
    real(wp), intent(in), optional :: normalization(:)
    real(wp), allocatable :: unused(:)
    real(wp) :: value
    x_probe = y
    if (present(omega)) x_probe(5*nb+1:6*nb) = 1.e-3_wp
    if (present(theory)) active_theory = THEORY_ST
    if (present(transition)) n_PT = 1
    if (present(rotating)) r_ratio = 0.9_wp
    call solve_radial_neutral(x_probe, fd_eps, value, unused, status, normalization)
    r_ratio = 1._wp; active_theory = THEORY_GR; n_PT = 0
    write(*,'(A,A,A,I0)') 'RADIAL_REFUSAL ', label, ' status: ', status
    call assert_true('refused with NaN: '//label, status /= NEUTRAL_OK .and. ieee_is_nan(value) .and. &
      all(ieee_is_nan(unused)))
  end subroutine refusal

end program test_m0_radial
