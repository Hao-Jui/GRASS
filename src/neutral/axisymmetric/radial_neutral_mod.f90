module radial_neutral_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, DS, S_E, s_gp, s_pwr, r_ratio, Omega_e, active_theory, THEORY_GR, &
    n_PT, enthalpy_min, MB, KSCALE, C, KAPPA, G, PI, background_refinement
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE
  use ad_mod, only: dual, dual_var
  use eos_mod, only: pe_at_h, p_at_e_dual, n0_at_e
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use toolkit_mod, only: integrate_profiles
  use lapack_interfaces_mod, only: dgesv
  use JFNK_mod, only: apply_jacobian_fd, relaxation_vector_size
  use spin_workspace_mod, only: target_rho, allocate_workspace, deallocate_workspace
  use rotation_solver_mod, only: evaluate_axisymmetric_equilibrium_residual
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry, circular_velocity
  use axisymmetric_fluid_rows_mod, only: evaluate_axisymmetric_fluid_rows, potential_variation_metric
  implicit none
  private
  public :: solve_radial_neutral, radial_baryon_compatibility, radial_background, prepare_radial_node

  ! Surface enthalpy offset allowed on the surface node, relative to h_center - enthalpy_min.
  real(wp), parameter :: SURFACE_TOL = 1.e-6_wp
  ! Potential order of prepare_point_geometry for the stored rho, gama, alpha blocks.
  integer, parameter :: TO_POTENTIAL(3) = [2, 1, 3]

contains

  ! Radial m=0 neutral residual of a nonrotating GR background x (the packed frozen-state vector
  ! [rho, gama, alpha, ww, enthalpy, omg | r_e]). Unknowns psi = [delta_s rho, gama, alpha on all
  ! nodes, delta_s H on the fluid nodes below the surface, delta r_e/r_e]; delta_s H is pinned to
  ! zero on the surface node, so the material surface stays on s_e. Rows A: column 1 of the rho,
  ! gama and alpha rows of the central-difference tangent of the frozen-state map, then the
  ! integrated Euler rows U_i = U_1, U = delta H + (delta gama + delta rho)/2. At Omega = 0 these
  ! equal d_r delta E = 0 exactly; the derivative row would mix stencils across the clamp kink of
  ! the stored enthalpy (spin_updates_mod.f90:320). [A; q^T] psi = e_n, q = central delta H unless
  ! normalization is given; R_d is the baryon compatibility of psi at fixed s plus the relabelling
  ! term 3 (delta r_e/r_e) M_b, i.e. dM_b/dh_center in mass_0 units. The Eulerian profiles are not
  ! used for R_d: mapping through grid slopes breaks the relabelling identity across an unresolved
  ! stiffness jump of a tabulated EOS (records/neutral/m0_realistic_diagnosis.md). eulerian returns
  ! the Eulerian profiles [rho, gama, alpha, H] of psi. Refusals return NaN.
  subroutine solve_radial_neutral(x, fd_eps, R_d, psi, status, normalization, equilibrium_rows, eulerian)
    real(wp), intent(in) :: x(:), fd_eps
    real(wp), intent(out) :: R_d
    real(wp), allocatable, intent(out) :: psi(:)
    integer, intent(out) :: status
    real(wp), intent(in), optional :: normalization(:)
    real(wp), allocatable, intent(out), optional :: equilibrium_rows(:,:)
    real(wp), allocatable, intent(out), optional :: eulerian(:,:)
    real(wp), allocatable :: a(:,:), v(:), jv(:), fx(:), delta(:,:), slope(:,:), curvature(:)
    real(wp) :: baryon_mass
    integer, allocatable :: pivots(:)
    integer :: nb, n_fluid, n, k, i, b, node, info, tangent_status
    logical :: own_workspace

    nb = SDIV*MDIV
    n_fluid = count(s_gp <= S_E)
    n = 3*SDIV+n_fluid
    allocate(psi(n))
    psi = ieee_value(1._wp, ieee_quiet_nan)
    R_d = psi(1)
    status = NEUTRAL_BAD_INPUT
    ! The tangent of the frozen-state map exists on the equilibrium grid only.
    if (background_refinement /= 1) return
    if (.not. radial_background(x, n_fluid)) return
    if (.not. ieee_is_finite(fd_eps) .or. fd_eps <= 0._wp) return
    if (present(normalization)) then
      if (size(normalization) /= n) return
      if (.not. all(ieee_is_finite(normalization)) .or. all(normalization == 0._wp)) return
    end if

    allocate(a(n,n), v(size(x)), jv(4*nb), fx(4*nb), pivots(n))
    a = 0._wp
    own_workspace = .not. allocated(target_rho)
    if (own_workspace) call allocate_workspace
    call evaluate_axisymmetric_equilibrium_residual(x, fx)
    do k = 1, n
      v = 0._wp
      if (k <= 3*SDIV) then
        b = (k-1)/SDIV+1
        node = k-(b-1)*SDIV
        v((b-1)*nb+node:b*nb:SDIV) = 1._wp
      else if (k < n) then
        node = k-3*SDIV
        v(4*nb+node:5*nb:SDIV) = 1._wp
      else
        v(size(x)) = x(size(x))
      end if
      call apply_jacobian_fd(x, fx, v, evaluate_axisymmetric_equilibrium_residual, fd_eps, jv, &
        tangent_status, central=.true.)
      if (tangent_status /= 0) then
        status = NEUTRAL_LINEAR_FAILURE
        if (own_workspace) call deallocate_workspace
        return
      end if
      do b = 1, 3
        a((b-1)*SDIV+1:b*SDIV,k) = jv((b-1)*nb+1:(b-1)*nb+SDIV)
      end do
    end do
    if (own_workspace) call deallocate_workspace
    do i = 2, n_fluid
      k = 3*SDIV+i-1
      if (i < n_fluid) a(k,3*SDIV+i) = 1._wp
      a(k,i) = 0.5_wp; a(k,SDIV+i) = 0.5_wp
      a(k,3*SDIV+1) = -1._wp; a(k,1) = a(k,1)-0.5_wp; a(k,SDIV+1) = a(k,SDIV+1)-0.5_wp
    end do
    if (present(equilibrium_rows)) equilibrium_rows = a(1:n-1,:)
    if (present(normalization)) then
      a(n,:) = normalization
    else
      a(n,3*SDIV+1) = 1._wp
    end if
    psi = 0._wp
    psi(n) = 1._wp
    call dgesv(n, 1, a, n, pivots, psi, n, info)
    if (info /= 0 .or. .not. all(ieee_is_finite(psi))) then
      psi = ieee_value(1._wp, ieee_quiet_nan)
      status = NEUTRAL_LINEAR_FAILURE
      return
    end if

    ! Eulerian map at fixed physical radius: delta_E q = delta_s q - s(1-s) d_s q delta r_e/r_e;
    ! inside the star d_s H = -d_s(gama+rho)/2 (solver Bernoulli, spin_updates_mod.f90:288).
    allocate(delta(SDIV,4), slope(SDIV,3), curvature(SDIV))
    do b = 1, 3
      call deriv_s_and_ss_1d(x((b-1)*nb+1:(b-1)*nb+SDIV), slope(:,b), curvature)
      delta(:,b) = psi((b-1)*SDIV+1:b*SDIV)-s_gp*(1._wp-s_gp)*slope(:,b)*psi(n)
    end do
    delta(:,4) = 0._wp
    delta(1:n_fluid-1,4) = psi(3*SDIV+1:n-1)
    delta(1:n_fluid,4) = delta(1:n_fluid,4)+0.5_wp*s_gp(1:n_fluid)*(1._wp-s_gp(1:n_fluid))* &
      (slope(1:n_fluid,1)+slope(1:n_fluid,2))*psi(n)
    if (present(eulerian)) eulerian = delta
    do b = 1, 3
      delta(:,b) = psi((b-1)*SDIV+1:b*SDIV)
    end do
    delta(:,4) = 0._wp
    delta(1:n_fluid-1,4) = psi(3*SDIV+1:n-1)
    call radial_baryon_compatibility(x, delta, R_d, status, baryon_mass=baryon_mass)
    R_d = R_d+3._wp*psi(n)*baryon_mass
  end subroutine solve_radial_neutral

  ! Baryon compatibility of an Eulerian radial perturbation delta(SDIV, [rho, gama, alpha, H]) of
  ! the background x: R_d = 4 pi int_0^R delta beta dr = -4 pi (beta xi^r)(R), beta = n u^t
  ! sqrt(-g), with delta beta from row 3 of the axisymmetric fluid rows at zero displacement and
  ! delta n = n delta H/c_s^2 (row 7), in mass_0 units (analysis_mod.f90:141). The quadrature runs
  ! over the fluid nodes and ends on the surface node, evaluated with the one-sided EOS limit:
  ! delta beta jumps to zero outside the star. euler_row(i) returns row 5 (d_r delta E);
  ! baryon_ratio(i) returns delta beta/beta on the fluid nodes 2..surface (NaN elsewhere);
  ! baryon_mass returns 4 pi int_0^R beta dr of x with the same nodes and rule (analysis_mod's
  ! mass integral reads the global fields, not x).
  subroutine radial_baryon_compatibility(x, delta, R_d, status, euler_row, baryon_ratio, baryon_mass)
    real(wp), intent(in) :: x(:), delta(:,:)
    real(wp), intent(out) :: R_d
    integer, intent(out) :: status
    real(wp), intent(out), optional :: euler_row(:), baryon_ratio(:), baryon_mass
    type(stationary_point) :: point
    real(wp), allocatable :: slope(:,:), curvature(:,:), delta_slope(:,:), unused(:), integrand(:,:)
    real(wp) :: delta_potentials(4,3), background(3,3), result(2)
    real(wp) :: ds_dr, d2s_dr2, ut, root_g, n0, cs2, dn_dH, h, dH_dr
    complex(wp) :: hm(4,4), dhm(4,4,4), fluid(7,3), rows(7)
    integer :: nb, n_fluid, i, b, row_status

    R_d = ieee_value(1._wp, ieee_quiet_nan)
    status = NEUTRAL_BAD_INPUT
    if (present(euler_row)) euler_row = R_d
    if (present(baryon_ratio)) baryon_ratio = R_d
    if (present(baryon_mass)) baryon_mass = R_d
    if (.not. radial_background(x, n_fluid)) return
    if (size(delta,1) /= SDIV .or. size(delta,2) /= 4) return
    if (.not. all(ieee_is_finite(delta))) return
    nb = SDIV*MDIV
    allocate(slope(SDIV,3), curvature(SDIV,3), delta_slope(SDIV,4), unused(SDIV), integrand(n_fluid,2))
    do b = 1, 3
      call deriv_s_and_ss_1d(x((b-1)*nb+1:(b-1)*nb+SDIV), slope(:,b), curvature(:,b))
      call deriv_s_and_ss_1d(delta(:,b), delta_slope(:,b), unused)
    end do
    delta_slope(:,4) = 0._wp
    call deriv_s_and_ss_1d(delta(1:n_fluid,4), delta_slope(1:n_fluid,4), unused(1:n_fluid))
    integrand = 0._wp
    do i = 2, n_fluid
      call prepare_radial_node(x, i, slope, curvature, point, background, cs2, dn_dH, dH_dr, ds_dr, d2s_dr2, &
        ut, root_g, row_status)
      if (row_status /= NEUTRAL_OK) return
      n0 = background(1,1)
      h = background(2,1)
      delta_potentials = 0._wp
      do b = 1, 3
        delta_potentials(TO_POTENTIAL(b),1) = delta(i,b)
        delta_potentials(TO_POTENTIAL(b),2) = delta_slope(i,b)*ds_dr
      end do
      call potential_variation_metric(point, delta_potentials, hm, dhm)
      fluid = 0._wp
      fluid(6,1) = dn_dH*delta(i,4)
      fluid(7,1) = h*delta(i,4)
      fluid(7,2) = h*(dH_dr*delta(i,4)+delta_slope(i,4)*ds_dr)
      call evaluate_axisymmetric_fluid_rows(point, background, cs2, (0._wp, 0._wp), hm, dhm, fluid, &
        rows, row_status)
      if (row_status /= NEUTRAL_OK) return
      integrand(i,1) = real(rows(3), wp)*ut*root_g/ds_dr
      integrand(i,2) = n0*ut*root_g/ds_dr
      if (present(euler_row)) euler_row(i) = real(rows(5), wp)
      if (present(baryon_ratio)) then
        if (n0 > 0._wp) baryon_ratio(i) = real(rows(3), wp)/n0
      end if
    end do
    call integrate_profiles(s_gp(1:n_fluid), integrand, result)
    R_d = 4._wp*PI*sqrt(KAPPA)*C**2/G*result(1)
    if (present(baryon_mass)) baryon_mass = 4._wp*PI*sqrt(KAPPA)*C**2/G*result(2)
    status = NEUTRAL_OK
  end subroutine radial_baryon_compatibility

  ! Node i of the radial background x at mu = 0: geometry from the stored rho, gama, alpha with radial
  ! jets from slope, curvature (d/ds, d2/ds2 of the column-1 profiles), the EOS at the stored log
  ! enthalpy (clamped to the surface) and the fluid-row background(3,3) (n, specific enthalpy,
  ! Omega = 0, with their r derivatives); ut = u^t, root_g = sqrt(-g); energy and pressure return e, p.
  subroutine prepare_radial_node(x, i, slope, curvature, point, background, cs2, dn_dH, dH_dr, ds_dr, d2s_dr2, &
      ut, root_g, status, energy, pressure)
    real(wp), intent(in) :: x(:), slope(:,:), curvature(:,:)
    integer, intent(in) :: i
    type(stationary_point), intent(inout) :: point
    real(wp), intent(out) :: background(3,3), cs2, dn_dH, dH_dr, ds_dr, d2s_dr2, ut, root_g
    integer, intent(out) :: status
    real(wp), intent(out), optional :: energy, pressure
    type(dual) :: pressure_dual
    real(wp) :: potentials(4,6), s, r, norm_u, u(4), uc(4), grad_log_ut(4), log_h, pres, ep, n0, h
    integer :: nb, b

    status = NEUTRAL_BAD_INPUT
    nb = SDIV*MDIV
    s = s_gp(i)
    r = x(size(x))*s/(1._wp-s)
    ds_dr = (1._wp-s)**2/x(size(x))
    d2s_dr2 = -2._wp*(1._wp-s)**3/x(size(x))**2
    potentials = 0._wp
    do b = 1, 3
      potentials(TO_POTENTIAL(b),1) = x((b-1)*nb+i)
      potentials(TO_POTENTIAL(b),2) = slope(i,b)*ds_dr
      potentials(TO_POTENTIAL(b),4) = curvature(i,b)*ds_dr**2+slope(i,b)*d2s_dr2
    end do
    call prepare_point_geometry(r, 0._wp, potentials, point)
    call circular_velocity(point%g, point%dg, 0._wp, norm_u, u, uc, grad_log_ut)
    if (norm_u <= 0._wp) return
    ut = u(1)
    root_g = sqrt(-(point%g(1,1)*point%g(4,4)-point%g(1,4)**2)*point%g(2,2)*point%g(3,3))
    log_h = max(x(4*nb+i), enthalpy_min)
    call pe_at_h(log_h, pres, ep, number_response=dn_dH)
    pressure_dual = p_at_e_dual(dual_var(ep))
    cs2 = pressure_dual%der
    n0 = n0_at_e(ep)*MB*KSCALE*C**2
    if (.not. all(ieee_is_finite([cs2,n0,dn_dH])) .or. cs2 < 0._wp) return
    dn_dH = dn_dH*MB*KSCALE*C**2
    h = exp(log_h)
    dH_dr = -0.5_wp*(slope(i,1)+slope(i,2))*ds_dr
    background = 0._wp
    background(1,:) = [n0, dn_dH*dH_dr, 0._wp]
    background(2,:) = [h, h*dH_dr, 0._wp]
    if (present(energy)) energy = ep
    if (present(pressure)) pressure = pres
    status = NEUTRAL_OK
  end subroutine prepare_radial_node

  ! Radial background: GR, spherical, no rotation or dragging, no phase transition, the surface on
  ! the last node below s_e with its enthalpy at the minimum. Returns the number of fluid nodes.
  logical function radial_background(x, n_fluid)
    real(wp), intent(in) :: x(:)
    integer, intent(out) :: n_fluid
    integer :: nb

    radial_background = .false.
    nb = SDIV*MDIV
    n_fluid = count(s_gp <= S_E)
    if (size(x) /= relaxation_vector_size(6)+1) return
    if (active_theory /= THEORY_GR .or. n_PT /= 0 .or. s_pwr /= 1) return
    if (abs(r_ratio-1._wp) >= epsilon(r_ratio) .or. Omega_e /= 0._wp) return
    if (.not. all(ieee_is_finite(x))) return
    if (x(size(x)) <= 0._wp .or. any(x(3*nb+1:4*nb) /= 0._wp) .or. any(x(5*nb+1:6*nb) /= 0._wp)) return
    if (n_fluid < 5 .or. abs(s_gp(n_fluid)-S_E) > 1.e-4_wp*DS) return
    if (x(4*nb+1) <= enthalpy_min) return
    if (abs(x(4*nb+n_fluid)-enthalpy_min) > SURFACE_TOL*(x(4*nb+1)-enthalpy_min)) return
    radial_background = .true.
  end function radial_background
end module radial_neutral_mod
