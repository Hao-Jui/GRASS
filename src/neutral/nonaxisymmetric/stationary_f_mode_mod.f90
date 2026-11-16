module stationary_f_mode_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: projected_mode, NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE
  use stationary_metric_mod, only: stationary_point, prepare_stationary_point, stationary_response
  use spectral_hub_mod, only: gauss_legendre, barycentric_diff_matrices
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use regrid_mod, only: regrid_fields
  use toolkit_mod, only: integrate_profiles
  use trial_functions_mod, only: make_trial_functions
  use energy_projection_mod, only: project_energy_conservation
  use f_mode_continuation_mod, only: find_projected_mode
  use lapack_interfaces_mod, only: dgbtrf, dgbtrs, dgbmv, dgbcon
  implicit none
  private
  public :: physical_mode, solve_stationary_f_mode, write_stationary_f_mode, &
    static_tide_result, solve_static_tide, match_static_tide_exterior, static_tide_exterior_pair, &
    field_jets, solve_band_system, prepare_stationary_grid, surface_fitted_quadrature, &
    stationary_grid, angular_derivative_matrices

  type stationary_grid
    real(wp), allocatable :: r(:), mu(:)
  end type stationary_grid

  type, extends(stationary_grid) :: static_tide_result
    integer :: status = NEUTRAL_BAD_INPUT, equation_pair = 1, factorizations = 0
    character(len=128) :: message = 'Invalid static tide request'
    real(wp) :: k2(2) = huge(1._wp), y_surface = huge(1._wp), compactness = huge(1._wp)
    real(wp) :: band_residual = huge(1._wp), rcond = 0._wp, angular_deviation(2) = huge(1._wp)
    real(wp) :: einstein_rms(4,4) = huge(1._wp)
    real(wp) :: stellar_mass, radius
    real(wp), allocatable :: s(:), areal_r(:), y(:)
    real(wp), allocatable :: h(:,:), K(:,:)
    real(wp), allocatable :: radial_metric(:,:)
  end type static_tide_result

  type, extends(stationary_grid) :: physical_mode
    integer :: status = NEUTRAL_BAD_INPUT
    character(len=128) :: message = 'Invalid stationary f-mode request'
    character(len=128) :: eos_name = ''
    type(projected_mode) :: mode
    real(wp) :: metric_residual = huge(1._wp), normalization_residual = huge(1._wp)
    real(wp) :: einstein_defect(4,4) = huge(1._wp), continuity_residual = huge(1._wp)
    real(wp) :: surface_residual = huge(1._wp)
    real(wp) :: euler_residual = huge(1._wp)
    real(wp) :: point_residuals(2) = huge(1._wp), point_shift = huge(1._wp)
    integer :: point_trials(2) = -1
    real(wp) :: surface_density_fraction = huge(1._wp)
    real(wp) :: hc, rep, Omega, model_mass, model_baryon_mass, kinetic_binding
    integer :: m_mode, n_s, n_mu, j_max, k_max, factorizations = 0
    real(wp), allocatable :: delta_U(:,:), h(:,:), Lhat(:,:)
    real(wp), allocatable :: delta_ur(:,:), delta_utheta(:,:), delta_uphi(:,:), support(:,:)
  end type physical_mode

contains

  subroutine solve_stationary_f_mode(m_mode, j_max, k_max, reference_coefficients, min_overlap, result)
    use para_mod, only: SDIV, MDIV, s_pwr, s_gp, background_mu => mu, r_e, Omega_e, &
      gama, rho, alpha, ww, h_center, r_ratio, enthalpy_min, mass, mass_0, T_kin, mass_p, eos_file, &
      neutral_surface_density_tol, n_PT
    use eos_mod, only: pe_at_h, p_at_e_dual
    use ad_mod, only: dual, dual_var
    integer, intent(in) :: m_mode, j_max, k_max
    real(wp), intent(in) :: reference_coefficients(:), min_overlap
    type(physical_mode), intent(out) :: result
    type(stationary_point), allocatable :: points(:,:)
    type(dual) :: p_dual
    real(wp), allocatable :: s(:), gx(:), gw(:), wm(:), ws(:), identity(:,:), Dr(:,:), Drr(:,:)
    real(wp), allocatable :: Dz(:,:), Dzz(:,:), Dt(:,:), Dtt(:,:), Dt0(:,:), Dtt0(:,:)
    real(wp), allocatable :: old_fields(:,:,:), background(:,:,:), potentials(:,:,:,:), jets(:,:,:)
    real(wp), allocatable :: trial(:,:,:), trial_jets(:,:,:,:), h_trial(:,:,:), L_trial(:,:,:)
    real(wp), allocatable :: matrix(:,:), factors(:,:), rhs(:,:), row_scale(:), jet_map(:), radial_scale(:)
    real(wp), allocatable :: e(:,:), p(:,:), cs2(:,:), ut(:,:), uphi(:,:), volume(:,:), rootg(:,:)
    real(wp), allocatable :: vr(:,:), vtheta(:,:), vphi(:,:), huu(:,:), trace_h(:,:), U(:,:)
    real(wp), allocatable :: hc_jets(:,:,:), L_jets(:,:,:)
    real(wp), allocatable :: norm_error(:,:)
    real(wp) :: q(4,6), hj(6), lj(6), uj(3), coefficient(2,2,6), zero(6), hh, tt
    real(wp) :: sn, norm_u, log_h, theta_factor, estimated_bytes, projected_surface
    real(wp) :: ep_surface, p_surface, ep_center, p_center, value, rhs_norm, response
    real(wp) :: eq_sum(4,4), eq_norm(4,4), gscale(4)
    complex(wp) :: equations(4,4), velocity(4)
    integer, allocatable :: piv(:)
    integer :: i, j, k, b, c, ii, jj, row, col, idx, n, nt, np, status, info, field, term, band
    integer :: radial_reach, n_s, n_mu

    n_s = SDIV
    n_mu = MDIV-1
    result%m_mode = m_mode
    result%n_s = n_s
    result%n_mu = n_mu
    result%j_max = j_max
    result%k_max = k_max
    result%eos_name = eos_file
    if (m_mode < 2 .or. m_mode > 5 .or. .not. ieee_is_finite(min_overlap)) return
    if (min_overlap <= 0._wp .or. min_overlap > 1._wp) return
    if (.not. all(ieee_is_finite(reference_coefficients))) return
    if (n_s < 9 .or. n_mu < 2 .or. s_pwr /= 1) return
    if (r_e <= 0._wp .or. Omega_e <= 0._wp) return
    if (min(j_max, k_max) < 0 .or. max(j_max, k_max) > 16) return
    result%message = 'Surface density discontinuities and phase transitions require interface terms'
    if (n_PT > 0) return
    call pe_at_h(enthalpy_min, p_surface, ep_surface)
    call pe_at_h(h_center, p_center, ep_center)
    if (ep_center <= 0._wp) return
    result%surface_density_fraction = ep_surface/ep_center
    if (result%surface_density_fraction > neutral_surface_density_tol) return
    n = 2*(n_s-2)*n_mu
    np = n_s*n_mu
    nt = (j_max+1)*(k_max+1)
    if (size(reference_coefficients) /= 0 .and. size(reference_coefficients) /= nt) return
    band = 12*n_mu
    estimated_bytes = 8._wp*n*(5*band+2)+6000._wp*np+256._wp*np*nt+24._wp*real(n_s,wp)**2
    result%message = 'Stationary metric workspace exceeds 8 GiB'
    if (estimated_bytes > 8._wp*1024._wp**3) return
    allocate(result%support(n_s,n_mu))
    call prepare_stationary_grid(m_mode, n_s, n_mu, s, result, wm, ws, identity, &
      Dr, Drr, Dt, Dtt, Dt0, Dtt0, radial_scale, potentials, radial_reach, band)
    estimated_bytes = 8._wp*n*(5*band+2)+6000._wp*np+256._wp*np*nt+24._wp*real(n_s,wp)**2
    if (estimated_bytes > 8._wp*1024._wp**3) return
    allocate(points(n_s,n_mu), e(n_s,n_mu), p(n_s,n_mu), cs2(n_s,n_mu), &
      ut(n_s,n_mu), uphi(n_s,n_mu), volume(n_s,n_mu), rootg(n_s,n_mu))
    e = 0._wp; p = 0._wp; cs2 = 0._wp; ut = 1._wp; uphi = 0._wp; volume = 0._wp
    rootg = 0._wp; zero = 0._wp; result%support = 0._wp
    result%message = 'Invalid fluid or metric background'
    do j = 1, n_mu
      sn = sqrt(1._wp-result%mu(j)**2)
      do i = 2, n_s-1
        response = 0._wp
        q = potentials(:,:,i,j)
        norm_u = exp(q(1,1)+q(2,1))-result%r(i)**2*sn**2*exp(q(1,1)-q(2,1))*(Omega_e-q(4,1))**2
        ! Uniform-rotation first integral preserves the oblate surface and EOS support.
        if (result%r(i) <= r_e .and. norm_u > 0._wp) then
          log_h = uniform_background_enthalpy(result%r(i), result%mu(j), q(:,1))
          if (log_h > enthalpy_min) then
            call pe_at_h(log_h, p(i,j), e(i,j), density_response=response)
            p_dual = p_at_e_dual(dual_var(e(i,j)))
            cs2(i,j) = p_dual%der
            result%support(i,j) = log_h
          end if
        end if
        call prepare_stationary_point(result%r(i), result%mu(j), q, Omega_e, m_mode, e(i,j), p(i,j), &
          cs2(i,j), points(i,j), status, density_response=response)
        if (status /= NEUTRAL_OK) then
          result%status = status
          return
        end if
        if (e(i,j) > 0._wp) then
          ut(i,j) = points(i,j)%u(1)
          uphi(i,j) = points(i,j)%u(4)
        end if
        rootg(i,j) = exp(q(1,1)+2._wp*q(3,1))*result%r(i)**2*sn
        volume(i,j) = 2._wp*acos(-1._wp)*rootg(i,j)/sn/radial_scale(i)*ws(i)*wm(j)
      end do
    end do
    call make_trial_functions(m_mode, j_max, k_max, result%r/r_e, result%mu, trial, status)
    if (status /= NEUTRAL_OK) return
    allocate(trial_jets(6,n_s,n_mu,nt))
    do k = 1, nt
      call field_jets(trial(:,:,k), Dr, Drr, Dt, Dtt, jets)
      trial_jets(:,:,:,k) = jets
    end do
    call solve_stationary_metric(points, m_mode, identity, Dr, Drr, Dt, Dtt, radial_reach, &
      trial_jets, 0, 0._wp*result%mu, rhs, result%metric_residual, status, result%factorizations)
    if (status /= NEUTRAL_OK) then
      result%status = status
      result%message = 'Singular fixed-background metric operator'
      return
    end if
    allocate(h_trial(n_s,n_mu,nt), L_trial(n_s,n_mu,nt), vr(np,nt), vtheta(np,nt), vphi(np,nt), &
      huu(np,nt), trace_h(np,nt), U(np,nt))
    h_trial = 0._wp; L_trial = 0._wp
    vr = 0._wp; vtheta = 0._wp; vphi = 0._wp; huu = 0._wp; trace_h = 0._wp
    do k = 1, nt
      do j = 1, n_mu
        do i = 2, n_s-1
          idx = 2*((i-2)*n_mu+j-1)
          h_trial(i,j,k) = rhs(idx+1,k)
          L_trial(i,j,k) = rhs(idx+2,k)
        end do
      end do
      call field_jets(h_trial(:,:,k), Dr, Drr, Dt, Dtt, hc_jets)
      call field_jets(L_trial(:,:,k), Dr, Drr, Dt, Dtt, L_jets)
      U(:,k) = reshape(trial(:,:,k), [np])
      do j = 1, n_mu
        do i = 2, n_s-1
          idx = i+(j-1)*n_s
          call stationary_response(points(i,j), m_mode, trial_jets(1:3,i,j,k), hc_jets(:,i,j), L_jets(:,i,j), &
            equations, velocity, huu(idx,k), trace_h(idx,k), status)
          if (status /= NEUTRAL_OK) return
          vr(idx,k) = aimag(velocity(2))
          vtheta(idx,k) = aimag(velocity(3))
          vphi(idx,k) = real(velocity(4),wp)
        end do
      end do
    end do
    ! Integrate to the actual surface. E/cs² need not vanish there (N=1),
    ! so zero-padding a global quadrature loses first-order surface terms.
    call project_stationary_trials(m_mode, k_max, s, result%mu, wm, potentials, trial_jets, h_trial, L_trial, &
      Dr, Drr, Dt, Dtt, reference_coefficients, min_overlap, result%mode, projected_surface, &
      result%continuity_residual, result%euler_residual)
    result%status = result%mode%status
    result%message = 'Physical-field continuation failed'
    if (result%status /= NEUTRAL_OK) return
    allocate(result%delta_U(n_s,n_mu), result%h(n_s,n_mu), result%Lhat(n_s,n_mu), &
      result%delta_ur(n_s,n_mu), result%delta_utheta(n_s,n_mu), result%delta_uphi(n_s,n_mu))
    result%delta_U = reshape(matmul(U, result%mode%coefficients), [n_s,n_mu])
    result%h = 0._wp
    result%Lhat = 0._wp
    do k = 1, nt
      result%h = result%h+result%mode%coefficients(k)*h_trial(:,:,k)
      result%Lhat = result%Lhat+result%mode%coefficients(k)*L_trial(:,:,k)
    end do
    result%delta_ur = reshape(matmul(vr, result%mode%coefficients), [n_s,n_mu])
    result%delta_utheta = reshape(matmul(vtheta, result%mode%coefficients), [n_s,n_mu])
    result%delta_uphi = reshape(matmul(vphi, result%mode%coefficients), [n_s,n_mu])
    call field_jets(result%h, Dr, Drr, Dt, Dtt, hc_jets)
    call field_jets(result%Lhat, Dr, Drr, Dt, Dtt, L_jets)
    call field_jets(result%delta_U, Dr, Drr, Dt, Dtt, jets)
    allocate(norm_error(n_s,n_mu))
    norm_error = 0._wp
    eq_sum = 0._wp
    eq_norm = 0._wp
    do j = 1, n_mu
      do i = 2, n_s-1
        call stationary_response(points(i,j), m_mode, jets(1:3,i,j), hc_jets(:,i,j), L_jets(:,i,j), &
          equations, velocity, hh, tt, status)
        if (status /= NEUTRAL_OK) return
        gscale = sqrt(abs([points(i,j)%g(1,1), points(i,j)%g(2,2), points(i,j)%g(3,3), points(i,j)%g(4,4)]))
        do b = 1, 4
          do c = 1, 4
            eq_sum(b,c) = eq_sum(b,c)+volume(i,j)*abs(equations(b,c)/(gscale(b)*gscale(c)))**2
            eq_norm(b,c) = eq_norm(b,c)+volume(i,j)*(abs(result%h(i,j))/r_e**2+ &
              8._wp*acos(-1._wp)*(e(i,j)+p(i,j))*abs(result%delta_U(i,j)))**2
          end do
        end do
        if (e(i,j) <= 0._wp) cycle
        norm_error(i,j) = abs(sum(points(i,j)%uc*velocity)+0.5_wp*hh)
      end do
    end do
    result%einstein_defect = sqrt(eq_sum/max(eq_norm, tiny(1._wp)))
    result%normalization_residual = sqrt(sum((e+p)*volume*norm_error**2)/ &
      max(sum((sqrt((e+p)*volume)*result%delta_U)**2), tiny(1._wp)))
    result%surface_residual = projected_surface
    result%hc = h_center
    result%rep = r_ratio
    result%Omega = Omega_e
    result%model_mass = mass
    result%model_baryon_mass = mass_0
    result%kinetic_binding = T_kin/abs(mass_p-mass+T_kin)
    result%status = NEUTRAL_LINEAR_FAILURE
    result%message = 'Nonfinite physical field or equation residual'
    if (.not. all(ieee_is_finite([result%metric_residual, result%normalization_residual, &
      result%continuity_residual, result%surface_residual, result%euler_residual]))) return
    if (.not. all(ieee_is_finite(result%einstein_defect))) return
    result%message = 'SF gauge73+88 two-field candidate; identify branch by benchmark and continuation'
    result%status = NEUTRAL_OK
  end subroutine solve_stationary_f_mode

  subroutine project_stationary_trials(m_mode, k_max, s, mu, wm, potentials, trial_jets, h_trial, L_trial, &
      Dr, Drr, Dt, Dtt, reference_coefficients, min_overlap, mode, surface_residual, continuity_residual, &
      euler_residual)
    use para_mod, only: r_e, Omega_e
    use toolkit_mod, only: interp
    integer, intent(in) :: m_mode, k_max
    real(wp), intent(in) :: s(:), mu(:), wm(:), potentials(:,:,:,:), trial_jets(:,:,:,:)
    real(wp), intent(in) :: h_trial(:,:,:), L_trial(:,:,:)
    real(wp), intent(in) :: Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:), reference_coefficients(:), min_overlap
    type(projected_mode), intent(out) :: mode
    real(wp), intent(out) :: surface_residual, continuity_residual, euler_residual
    type(stationary_point) :: point
    real(wp), allocatable :: h_jets(:,:,:,:), L_jets(:,:,:,:), jets(:,:,:), &
      ee(:), pp(:), cs2(:), ut(:), uphi(:), volume(:), U(:,:), Ur(:,:), Utheta(:,:), &
      vr(:,:), vtheta(:,:), vphi(:,:), huu(:,:), trace_h(:,:), energy_matrix(:,:), gram(:,:), &
      weight(:), reference(:), surface_values(:,:), surface_U(:,:), surface_H(:,:), surface_X(:,:), &
      surface_trials(:,:,:), surface_rows(:,:), &
      equation_r(:,:), equation_theta(:,:), equation_phi(:,:), &
      combined_r(:), combined_theta(:), combined_phi(:)
    real(wp), allocatable :: nodes(:,:), node_jets(:,:,:,:), node_e(:,:), node_p(:,:), node_cs2(:,:), &
      node_volume(:,:), node_response(:,:)
    real(wp) :: q(4,6), hj(6), lj(6), uj(6), x, rr, hh, tt, sn
    real(wp) :: ep, pres, c2, local_euler
    complex(wp) :: equations(4,4), velocity(4)
    complex(wp) :: velocity_gradient(4,2)
    integer :: ns, nm, nt, np, i, j, k, b, idx, status

    ns = size(s)
    nm = size(mu)
    nt = size(h_trial,3)
    np = ns*nm
    allocate(h_jets(6,ns,nm,nt), L_jets(6,ns,nm,nt), &
      ee(np), pp(np), cs2(np), ut(np), uphi(np), volume(np), U(np,nt), Ur(np,nt), Utheta(np,nt), &
      vr(np,nt), vtheta(np,nt), vphi(np,nt), huu(np,nt), trace_h(np,nt), surface_values(nt,nm), &
      surface_U(nt,nm), surface_H(nt,nm), surface_X(nt,nm), equation_r(np,nt), equation_theta(np,nt), &
      equation_phi(np,nt))
    euler_residual = 0._wp
    do k = 1, nt
      call field_jets(h_trial(:,:,k), Dr, Drr, Dt, Dtt, jets)
      h_jets(:,:,:,k) = jets
      call field_jets(L_trial(:,:,k), Dr, Drr, Dt, Dtt, jets)
      L_jets(:,:,:,k) = jets
    end do
    call surface_fitted_quadrature(s, mu, wm, potentials, nodes, node_jets, node_e, node_p, node_cs2, node_volume, &
      density_response=node_response)
    do j = 1, nm
      sn = sqrt(1._wp-mu(j)**2)
      do i = 1, ns+1
        x = nodes(i,j)
        rr = r_e*x/(1._wp-x)
        q = node_jets(:,:,i,j)
        idx = min(i, ns)+(j-1)*ns
        ep = node_e(i,j)
        pres = node_p(i,j)
        c2 = node_cs2(i,j)
        call prepare_stationary_point(rr, mu(j), q, Omega_e, m_mode, ep, pres, c2, point, status, &
          surface=i == ns+1, density_response=node_response(i,j))
        mode%status = status
        if (status /= NEUTRAL_OK) return
        if (i <= ns) then
          ee(idx) = ep
          pp(idx) = pres
          cs2(idx) = c2
          ut(idx) = point%u(1)
          uphi(idx) = point%u(4)
          volume(idx) = node_volume(i,j)
        end if
        do k = 1, nt
          do b = 1, 6
            call interp(s, h_jets(b,:,j,k), ns, x, hj(b))
            call interp(s, L_jets(b,:,j,k), ns, x, lj(b))
          end do
          do b = 1, 6
            call interp(s, trial_jets(b,:,j,k), ns, x, uj(b))
          end do
          call stationary_response(point, m_mode, uj(1:3), hj, lj, equations, velocity, hh, tt, status, &
            uj(4:6), velocity_gradient, local_euler)
          mode%status = status
          if (status /= NEUTRAL_OK) return
          if (i <= ns) then
            U(idx,k) = uj(1)
            Ur(idx,k) = uj(2)
            Utheta(idx,k) = uj(3)
            vr(idx,k) = aimag(velocity(2))
            vtheta(idx,k) = aimag(velocity(3))
            vphi(idx,k) = real(velocity(4),wp)
            huu(idx,k) = hh
            trace_h(idx,k) = tt
            ! cs² times the local baryon equation is regular at a cold surface.
            equation_r(idx,k) = c2*aimag(velocity_gradient(2,1))+aimag(velocity(2))* &
              (c2*(q(1,2)+2._wp*q(3,2)+2._wp/rr)+point%grad_log_ut(2))
            equation_theta(idx,k) = c2*aimag(velocity_gradient(3,2))+aimag(velocity(3))* &
              (c2*(q(1,3)+2._wp*q(3,3)+mu(j)/sn)+point%grad_log_ut(3))
            equation_phi(idx,k) = m_mode*(c2*real(velocity(4),wp)+point%u(4)*(uj(1)+0.5_wp*hh+0.5_wp*c2*tt))
            euler_residual = max(euler_residual, local_euler)
          else
            surface_U(k,j) = uj(1)
            surface_H(k,j) = 0.5_wp*hh
            surface_X(k,j) = (aimag(velocity(2))*point%grad_log_ut(2)+ &
              aimag(velocity(3))*point%grad_log_ut(3))/point%sigma_ut
            surface_values(k,j) = surface_U(k,j)+surface_H(k,j)+surface_X(k,j)
          end if
        end do
      end do
    end do
    call project_energy_conservation(m_mode, Omega_e, ee, pp, cs2, ut, uphi, volume, U, Ur, Utheta, &
      vr, vtheta, vphi, huu, trace_h, energy_matrix, gram, status)
    mode%status = status
    if (status /= NEUTRAL_OK) return
    ! The surface is outside the Gauss volume nodes. Impose Delta ln h = 0
    ! as Galerkin rows against the angular trial factors, including the Gamma=2 limit.
    call make_trial_functions(m_mode, 0, k_max, [1._wp], mu, surface_trials, status)
    mode%status = status
    if (status /= NEUTRAL_OK) return
    surface_rows = matmul(transpose(spread(wm, 2, k_max+1)*surface_trials(1,:,:)), transpose(surface_values))
    weight = (ee+pp)*volume
    reference = U(:,1)
    if (size(reference_coefficients) == nt) reference = matmul(U, reference_coefficients)
    call find_projected_mode(energy_matrix, gram, U, weight, reference, min_overlap, mode, surface_rows)
    if (mode%status /= NEUTRAL_OK) return
    ! Reported only: Delta ln h relative to the scale of its three cancelling terms.
    surface_residual = sqrt(sum(wm*matmul(mode%coefficients, surface_values)**2)/ &
      max(sum(wm*(matmul(mode%coefficients, surface_U)**2+matmul(mode%coefficients, surface_H)**2+ &
      matmul(mode%coefficients, surface_X)**2)), tiny(1._wp)))
    combined_r = matmul(equation_r, mode%coefficients)
    combined_theta = matmul(equation_theta, mode%coefficients)
    combined_phi = matmul(equation_phi, mode%coefficients)
    continuity_residual = sqrt(sum(weight*(combined_r+combined_theta+combined_phi)**2))/ &
      max(sqrt(sum(weight*combined_r**2))+sqrt(sum(weight*combined_theta**2))+ &
      sqrt(sum(weight*combined_phi**2)), tiny(1._wp))
  end subroutine project_stationary_trials

  ! Surface-fitted quadrature of the uniformly rotating fluid: on each ray mu(j) the surface s_*
  ! where the first integral reaches enthalpy_min, Gauss-Legendre nodes x(i,j) = s_* gx(i) for
  ! i <= size(s) and the surface node x(size(s)+1,j) = s_*; interpolated background jets q, EOS state
  ! at the first-integral enthalpy (log_enthalpy, bounded below by the surface) and volume weights
  ! (northern half, azimuth included).
  subroutine surface_fitted_quadrature(s, mu, wm, potentials, x, q, e, p, cs2, volume, log_enthalpy, density_response)
    use para_mod, only: r_e, Omega_e, enthalpy_min
    use toolkit_mod, only: interp
    use brent_mod, only: brent_core
    use eos_mod, only: pe_at_h, p_at_e_dual
    use ad_mod, only: dual, dual_var
    real(wp), intent(in) :: s(:), mu(:), wm(:), potentials(:,:,:,:)
    real(wp), allocatable, intent(out) :: x(:,:), q(:,:,:,:), e(:,:), p(:,:), cs2(:,:), volume(:,:)
    real(wp), allocatable, intent(out), optional :: log_enthalpy(:,:)
    real(wp), allocatable, intent(out), optional :: density_response(:,:)
    type(dual) :: p_dual
    real(wp), allocatable :: gx(:), gw(:)
    real(wp) :: s_surface, rr, log_h, guess
    integer :: ns, nm, i, j, a, b, last_fluid

    ns = size(s)
    nm = size(mu)
    allocate(gx(ns), gw(ns), x(ns+1,nm), q(4,6,ns+1,nm), e(ns+1,nm), p(ns+1,nm), cs2(ns+1,nm), volume(ns,nm))
    if (present(log_enthalpy)) allocate(log_enthalpy(ns+1,nm))
    if (present(density_response)) allocate(density_response(ns+1,nm))
    call gauss_legendre(ns, gx, gw)
    do j = 1, nm
      last_fluid = 1
      do i = 2, ns
        call surface_enthalpy(s(i), log_h)
        if (log_h <= 0._wp) exit
        last_fluid = i
      end do
      guess = 0.5_wp*(s(last_fluid)+s(min(last_fluid+1, ns)))
      call brent_core(guess, 1.01_wp, 1.01_wp, 1.e-12_wp, s_surface, surface_enthalpy)
      do i = 1, ns+1
        x(i,j) = s_surface
        if (i <= ns) x(i,j) = s_surface*gx(i)
        rr = r_e*x(i,j)/(1._wp-x(i,j))
        do a = 1, 4
          do b = 1, 6
            call interp(s, potentials(a,b,:,j), ns, x(i,j), q(a,b,i,j))
          end do
        end do
        log_h = max(enthalpy_min, uniform_background_enthalpy(rr, mu(j), q(:,1,i,j)))
        if (i == ns+1) log_h = enthalpy_min
        if (present(log_enthalpy)) log_enthalpy(i,j) = log_h
        if (present(density_response)) then
          call pe_at_h(log_h, p(i,j), e(i,j), density_response=density_response(i,j))
        else
          call pe_at_h(log_h, p(i,j), e(i,j))
        end if
        p_dual = p_at_e_dual(dual_var(e(i,j)))
        cs2(i,j) = p_dual%der
        if (i <= ns) volume(i,j) = 2._wp*acos(-1._wp)*exp(q(1,1,i,j)+2._wp*q(3,1,i,j))*rr**2* &
          r_e/(1._wp-x(i,j))**2*s_surface*gw(i)*wm(j)
      end do
    end do
  contains
    subroutine surface_enthalpy(x, fx)
      real(wp), intent(in) :: x
      real(wp), intent(out) :: fx
      real(wp) :: v(4), rr, norm_u
      integer :: a

      do a = 1, 4
        call interp(s, potentials(a,1,:,j), ns, x, v(a))
      end do
      rr = r_e*x/(1._wp-x)
      norm_u = exp(v(1)+v(2))-rr**2*(1._wp-mu(j)**2)*exp(v(1)-v(2))*(Omega_e-v(4))**2
      fx = -1._wp
      if (norm_u > 0._wp) fx = uniform_background_enthalpy(rr, mu(j), v)-enthalpy_min
    end subroutine surface_enthalpy
  end subroutine surface_fitted_quadrature

  real(wp) function uniform_background_enthalpy(r, mu, potential) result(h)
    use para_mod, only: h_center, gama, rho, Omega_e
    use spin_updates_mod, only: barotropic_enthalpy
    real(wp), intent(in) :: r, mu, potential(4)
    real(wp) :: velocity_sq

    velocity_sq = (Omega_e-potential(4))**2*r*r*(1._wp-mu*mu)*exp(-2._wp*potential(2))
    h = barotropic_enthalpy(h_center, gama(1,1)+rho(1,1)-potential(1)-potential(2), velocity_sq)
  end function uniform_background_enthalpy

  subroutine prepare_stationary_grid(m_mode, n_s, n_mu, s, result, wm, ws, identity, &
      Dr, Drr, Dt, Dtt, Dt0, Dtt0, radial_scale, potentials, radial_reach, band, static_boundary)
    use para_mod, only: SDIV, MDIV, s_gp, background_mu => mu, r_e, gama, rho, alpha, ww
    integer, intent(in) :: m_mode, n_s, n_mu
    ! Keep the base fused 1-mu**2 evaluation; reusing its rounded square changes mode bytes.
    class(stationary_grid), volatile, intent(inout) :: result
    real(wp), allocatable, intent(out) :: s(:), wm(:), ws(:), identity(:,:)
    real(wp), allocatable, intent(out) :: Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:), Dt0(:,:), Dtt0(:,:)
    real(wp), allocatable, intent(out) :: radial_scale(:), potentials(:,:,:,:)
    integer, intent(out) :: radial_reach, band
    real(wp), allocatable :: gx(:), gw(:), old_fields(:,:,:), background(:,:,:), jets(:,:,:)
    logical, intent(in), optional :: static_boundary
    integer :: i, ii, field, last_i

    allocate(s(n_s), gx(2*n_mu), gw(2*n_mu), wm(n_mu), ws(n_s), identity(n_s,n_s), &
      Dr(n_s,n_s), Drr(n_s,n_s), Dt(n_mu,n_mu), Dtt(n_mu,n_mu), &
      Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu), radial_scale(n_s))
    s = s_gp(:n_s)
    allocate(result%r(n_s), result%mu(n_mu))
    result%r = r_e*s/(1._wp-s)
    call gauss_legendre(2*n_mu, gx, gw)
    result%mu = 2._wp*gx(n_mu+1:)-1._wp
    wm = 2._wp*gw(n_mu+1:)
    call angular_derivative_matrices(result, m_mode, 0, Dt0, Dtt0, Dt, Dtt)
    identity = 0._wp
    do i = 1, n_s
      identity(i,i) = 1._wp
    end do
    call integrate_profiles(s, identity, ws)
    do i = 1, n_s
      call deriv_s_and_ss_1d(identity(:,i), Dr(:,i), Drr(:,i))
    end do
    do i = 1, n_s
      radial_scale(i) = (1._wp-s(i))**2/r_e
      Drr(i,:) = radial_scale(i)**2*Drr(i,:)-2._wp*(1._wp-s(i))**3/r_e**2*Dr(i,:)
      Dr(i,:) = radial_scale(i)*Dr(i,:)
    end do
    radial_reach = 0
    last_i = n_s-1
    if (present(static_boundary)) then
      if (static_boundary) last_i = n_s
    end if
    do ii = 2, last_i
      do i = 2, last_i
        if (Dr(i,ii) /= 0._wp .or. Drr(i,ii) /= 0._wp) radial_reach = max(radial_reach, abs(i-ii))
      end do
    end do
    band = 2*((radial_reach+1)*n_mu-1)+1
    allocate(old_fields(4,SDIV,MDIV))
    old_fields(1,:,:) = gama
    old_fields(2,:,:) = rho
    old_fields(3,:,:) = alpha
    old_fields(4,:,:) = ww
    call regrid_fields(old_fields, s_gp, background_mu, s, result%mu, 2, background)
    deallocate(old_fields)
    allocate(potentials(4,6,n_s,n_mu))
    do field = 1, 4
      call field_jets(background(field,:,:), Dr, Drr, Dt0, Dtt0, jets)
      potentials(field,:,:,:) = jets
    end do
  end subroutine prepare_stationary_grid

  ! theta-derivative matrices on the grid's mu nodes for sin^exponent(theta) mu^parity G(mu^2) (Dt, Dtt)
  ! and for G(mu^2) (Dt0, Dtt0).
  subroutine angular_derivative_matrices(grid, exponent, parity, Dt0, Dtt0, Dt, Dtt)
    ! Volatile (which forbids intent(in)) keeps the base fused 1-mu**2 evaluation; reusing its rounded
    ! square changes mode bytes.
    class(stationary_grid), volatile, intent(inout) :: grid
    integer, intent(in) :: exponent, parity
    real(wp), intent(out) :: Dt0(:,:), Dtt0(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable :: Dz(:,:), Dzz(:,:)
    real(wp) :: sn, theta_factor
    integer :: j, k, n_mu

    if (exponent < 0 .or. parity < 0 .or. parity > 1) error stop 'angular_derivative_matrices: invalid power'
    n_mu = size(grid%mu)
    allocate(Dz(n_mu,n_mu), Dzz(n_mu,n_mu))
    call barycentric_diff_matrices(grid%mu**2, Dz, Dzz)
    do j = 1, n_mu
      sn = sqrt(1._wp-grid%mu(j)**2)
      Dt0(j,:) = -2._wp*sn*grid%mu(j)*Dz(j,:)
      Dtt0(j,:) = 4._wp*sn**2*grid%mu(j)**2*Dzz(j,:)+ &
        (2._wp-4._wp*grid%mu(j)**2)*Dz(j,:)
      Dt(j,:) = Dt0(j,:)
      Dtt(j,:) = Dtt0(j,:)
      if (parity == 1) then
        ! (mu G)' = mu G'-sn G and (mu G)'' = mu G''-2 sn G'-mu G on node values mu G.
        Dt(j,:) = grid%mu(j)*Dt0(j,:)/grid%mu
        Dtt(j,:) = (grid%mu(j)*Dtt0(j,:)-2._wp*sn*Dt0(j,:))/grid%mu
        Dt(j,j) = Dt(j,j)-sn/grid%mu(j)
        Dtt(j,j) = Dtt(j,j)-1._wp
      end if
      Dtt(j,:) = Dtt(j,:)+2._wp*exponent*grid%mu(j)/sn*Dt(j,:)
      Dt(j,j) = Dt(j,j)+exponent*grid%mu(j)/sn
      Dtt(j,j) = Dtt(j,j)+exponent*(exponent-1)*grid%mu(j)**2/sn**2-exponent
      do k = 1, n_mu
        theta_factor = (sn/sqrt(1._wp-grid%mu(k)**2))**exponent
        Dt(j,k) = Dt(j,k)*theta_factor
        Dtt(j,k) = Dtt(j,k)*theta_factor
      end do
    end do
  end subroutine angular_derivative_matrices

  subroutine solve_static_tide(i_out, i_match, tied, result, equation_pair, surface_source_weight, full_model)
    use para_mod, only: SDIV, MDIV, s_pwr, s_gp, r_e, Omega_e, r_ratio, active_theory, THEORY_GR, n_PT, &
      enthalpy_min, mass, G, C, KAPPA
    use eos_mod, only: pe_at_h, p_at_e_dual
    use ad_mod, only: dual, dual_var
    use toolkit_mod, only: interp
    integer, intent(in) :: i_out, i_match(2)
    logical, intent(in) :: tied
    type(static_tide_result), intent(out) :: result
    integer, intent(in), optional :: equation_pair
    real(wp), intent(in), optional :: surface_source_weight
    logical, intent(in), optional :: full_model
    type(stationary_point), allocatable :: points(:,:)
    type(dual) :: p_dual
    real(wp), allocatable :: s(:), wm(:), ws(:), identity(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable :: Dt0(:,:), Dtt0(:,:), radial_scale(:), potentials(:,:,:,:), trial_jets(:,:,:,:)
    real(wp), allocatable :: rhs(:,:), h_jets(:,:,:), K_jets(:,:,:), y(:), areal_r(:)
    real(wp), allocatable :: radial_jets(:,:,:)
    real(wp) :: zero(6), ep, pres, c2, log_h, hh, tt, gscale(4), volume, volume_sum, sn, stellar_mass, radius
    real(wp) :: sum_eq(4,4), amp, factor, estimated_bytes, source_weight, response
    real(wp) :: full_jets(6,6)
    complex(wp) :: equations(4,4), velocity(4)
    integer :: n_s, n_mu, n, nf, kind, pair, radial_reach, band, status, i, j, k, idx, interior_end, surface_node
    logical :: independent_fields

    if (active_theory /= THEORY_GR .or. Omega_e /= 0._wp .or. r_ratio /= 1._wp) return
    if (n_PT /= 0 .or. s_pwr /= 1 .or. r_e <= 0._wp) return
    if (SDIV < 9 .or. MDIV < 3 .or. i_out < 9 .or. i_out >= SDIV) return
    if (any(i_match < 4) .or. any(i_match > i_out-3)) return
    source_weight = 0.5_wp
    independent_fields = .false.
    if (present(full_model)) independent_fields = full_model
    if (independent_fields .and. tied) return
    if (present(surface_source_weight)) source_weight = surface_source_weight
    if (.not. ieee_is_finite(source_weight)) return
    if (source_weight <= 0._wp .or. source_weight > 1._wp) return
    ! Half weight assumes the surface lies on a radial node.
    surface_node = minloc(abs(s_gp(:i_out)-0.5_wp),dim=1)
    if (abs(s_gp(surface_node)-0.5_wp) > 1.e-4_wp*(s_gp(2)-s_gp(1))) then
      result%message = 'Static tide half weight requires the surface on a radial node'
      return
    end if
    pair = 1
    if (present(equation_pair)) pair = equation_pair
    if (pair < 1 .or. pair > 2) return
    result%equation_pair = pair
    n_s = i_out; n_mu = MDIV-1; nf = 2; kind = 1
    if (pair == 2) kind = 3
    if (tied) then
      nf = 1; kind = 2
    end if
    if (independent_fields) then
      nf = 3; kind = 4
    end if
    n = nf*(n_s-2)*n_mu
    if (.not. tied) n = n+n_mu
    band = nf*7*n_mu-1
    estimated_bytes = 8._wp*n*(5*band+2)+7000._wp*n_s*n_mu+24._wp*real(n_s,wp)**2
    if (estimated_bytes > 8._wp*1024._wp**3) return
    call prepare_stationary_grid(2, n_s, n_mu, s, result, wm, ws, identity, &
      Dr, Drr, Dt, Dtt, Dt0, Dtt0, radial_scale, potentials, radial_reach, band, .true.)
    if (any(result%r(i_match) <= r_e) .or. result%r(n_s) <= r_e) return
    allocate(points(n_s,n_mu), trial_jets(6,n_s,n_mu,1), result%h(n_s,n_mu), result%K(n_s,n_mu))
    zero = 0._wp; trial_jets = 0._wp
    do j = 1, n_mu
      do i = 2, n_s
        ep = 0._wp; pres = 0._wp; c2 = 0._wp; response = 0._wp
        if (result%r(i) < r_e) then
          log_h = uniform_background_enthalpy(result%r(i), result%mu(j), potentials(:,1,i,j))
          if (log_h > enthalpy_min) then
            call pe_at_h(log_h, pres, ep, density_response=response)
            p_dual = p_at_e_dual(dual_var(ep))
            c2 = p_dual%der
          end if
        end if
        ! The aligned endpoint carries the shared one-sided fluid response, even at zero density.
        if (abs(s(i)-0.5_wp) < 1.e-4_wp*(s(2)-s(1))) then
          call pe_at_h(enthalpy_min, pres, ep, density_response=response)
          c2 = 0._wp
        end if
        call prepare_stationary_point(result%r(i), result%mu(j), potentials(:,:,i,j), 0._wp, 2, ep, pres, &
          c2, points(i,j), status, static_tide=.true., &
          surface=abs(s(i)-0.5_wp) < 1.e-4_wp*(s(2)-s(1)), density_response=response)
        if (status /= NEUTRAL_OK) then
          result%status = status
          return
        end if
        ! The finite density-response jump has half weight at an aligned surface.
        if (abs(s(i)-0.5_wp) < 1.e-4_wp*(s(2)-s(1))) &
          points(i,j)%density_response_weight = source_weight
      end do
    end do
    call solve_stationary_metric(points, 2, identity, Dr, Drr, Dt, Dtt, radial_reach, trial_jets, kind, &
      1._wp-result%mu**2, rhs, result%band_residual, result%status, result%factorizations, result%rcond)
    if (result%status /= NEUTRAL_OK) return
    result%h = 0._wp; result%K = 0._wp
    result%h(n_s,:) = 1._wp-result%mu**2
    if (independent_fields) then
      allocate(result%radial_metric(n_s,n_mu))
      result%radial_metric = 0._wp
      result%radial_metric(n_s,:) = -result%h(n_s,:)
    end if
    do i = 2, n_s-1
      do j = 1, n_mu
        idx = nf*((i-2)*n_mu+j-1)
        result%h(i,j) = rhs(idx+1,1)
        if (.not. tied) result%K(i,j) = rhs(idx+2,1)
        if (independent_fields) then
          result%K(i,j) = 2._wp*rhs(idx+2,1)
          result%radial_metric(i,j) = rhs(idx+3,1)
        end if
      end do
    end do
    if (tied) then
      result%K = -2._wp*result%h
    else if (independent_fields) then
      result%K(n_s,:) = 2._wp*rhs(3*(n_s-2)*n_mu+1:,1)
    else
      result%K(n_s,:) = rhs(2*(n_s-2)*n_mu+1:,1)
    end if
    call field_jets(result%h, Dr, Drr, Dt, Dtt, h_jets)
    call field_jets(result%K, Dr, Drr, Dt, Dtt, K_jets)
    if (independent_fields) call field_jets(result%radial_metric, Dr, Drr, Dt, Dtt, radial_jets)
    allocate(y(n_s), areal_r(n_s))
    y = 0._wp
    areal_r = result%r*exp(potentials(3,1,:,1))
    do i = 2, n_s
      y(i) = sum(wm*result%r(i)*h_jets(2,i,:)/result%h(i,:)/ &
        (1._wp+result%r(i)*potentials(3,2,i,:)))/sum(wm)
    end do
    ! Extrapolate from interior stencils clear of the surface source. Spacing the
    ! samples by four keeps the extrapolation within one sample interval.
    interior_end = count(result%r < r_e)-4
    if (interior_end < 33) then
      result%status = NEUTRAL_BAD_INPUT
      return
    end if
    call interp(s(1:interior_end:4), y(1:interior_end:4), size(s(1:interior_end:4)), 0.5_wp, result%y_surface)
    call interp(s, areal_r, n_s, 0.5_wp, radius)
    stellar_mass = mass*G/(C*C*sqrt(KAPPA))
    result%compactness = stellar_mass/radius
    result%stellar_mass = stellar_mass; result%radius = radius
    result%s = s; result%areal_r = areal_r; result%y = y
    do k = 1, 2
      i = i_match(k)
      call match_static_tide_exterior(stellar_mass, radius, areal_r(i), y(i), result%k2(k), status)
      if (status /= NEUTRAL_OK) then
        result%status = status
        return
      end if
    end do
    result%angular_deviation = 0._wp
    do i = 2, n_s
      do k = 1, 2
        if (k == 1) then
          amp = sum(wm*result%h(i,:)*(1._wp-result%mu**2))/sum(wm*(1._wp-result%mu**2)**2)
          factor = norm2(sqrt(wm)*(result%h(i,:)-amp*(1._wp-result%mu**2)))/ &
            max(norm2(sqrt(wm)*result%h(i,:)),tiny(1._wp))
        else
          amp = sum(wm*result%K(i,:)*(1._wp-result%mu**2))/sum(wm*(1._wp-result%mu**2)**2)
          factor = norm2(sqrt(wm)*(result%K(i,:)-amp*(1._wp-result%mu**2)))/ &
            max(norm2(sqrt(wm)*result%K(i,:)),tiny(1._wp))
        end if
        result%angular_deviation(k) = max(result%angular_deviation(k),factor)
      end do
    end do
    sum_eq = 0._wp; volume_sum = 0._wp
    do j = 1, n_mu
      sn = sqrt(1._wp-result%mu(j)**2)
      do i = 2, n_s-1
        if (independent_fields) then
          full_jets = 0._wp
          full_jets(:,1) = h_jets(:,i,j); full_jets(:,2) = 0.5_wp*K_jets(:,i,j)
          full_jets(:,3) = radial_jets(:,i,j)
          call stationary_response(points(i,j), 2, zero(1:3), zero, zero, equations, velocity, hh, tt, &
            status, full_fields=full_jets)
        else
          call stationary_response(points(i,j), 2, zero(1:3), h_jets(:,i,j), zero, equations, velocity, hh, tt, &
            status, K_field=K_jets(:,i,j))
        end if
        if (status /= NEUTRAL_OK) then
          result%status = status
          return
        end if
        gscale = sqrt(abs([points(i,j)%g(1,1),points(i,j)%g(2,2),points(i,j)%g(3,3),points(i,j)%g(4,4)]))
        volume = 2._wp*acos(-1._wp)*exp(potentials(1,1,i,j)+2._wp*potentials(3,1,i,j))* &
          result%r(i)**2/radial_scale(i)*ws(i)*wm(j)
        sum_eq = sum_eq+volume*abs(equations/spread(gscale,2,4)/spread(gscale,1,4))**2
        volume_sum = volume_sum+volume
      end do
    end do
    result%einstein_rms = sqrt(sum_eq/volume_sum)
    result%message = 'Static tide solved'
    result%status = NEUTRAL_OK
  end subroutine solve_static_tide

  subroutine match_static_tide_exterior(mass, radius, r_match, y, k2, status, response_ratio)
    real(wp), intent(in) :: mass, radius, r_match, y
    real(wp), intent(out) :: k2
    integer, intent(out) :: status
    real(wp), intent(out), optional :: response_ratio
    real(wp) :: z, values(2), derivatives(2), denominator, ratio

    status = NEUTRAL_BAD_INPUT
    k2 = huge(1._wp)
    if (present(response_ratio)) response_ratio = huge(1._wp)
    if (.not. all(ieee_is_finite([mass,radius,r_match,y]))) return
    if (mass <= 0._wp .or. radius <= 2._wp*mass .or. r_match < radius) return
    z = r_match/mass
    call static_tide_exterior_pair(mass, r_match, values, derivatives)
    denominator = y*values(2)-z*derivatives(2)
    if (abs(denominator) <= tiny(1._wp)) return
    ratio = (z*derivatives(1)-y*values(1))/denominator
    k2 = 4._wp/15._wp*(mass/radius)**5*ratio
    if (.not. ieee_is_finite(k2)) return
    if (present(response_ratio)) response_ratio = ratio
    status = NEUTRAL_OK
  end subroutine match_static_tide_exterior

  pure subroutine static_tide_exterior_pair(mass, radius, values, derivatives)
    real(wp), intent(in) :: mass, radius
    real(wp), intent(out) :: values(2), derivatives(2)
    real(wp) :: x

    x = radius/mass-1._wp
    values(1) = 3._wp*(x*x-1._wp)
    derivatives(1) = 6._wp*x
    values(2) = 1.5_wp*(x*x-1._wp)*log((x+1._wp)/(x-1._wp))-3._wp*x+2._wp*x/(x*x-1._wp)
    derivatives(2) = 3._wp*x*log((x+1._wp)/(x-1._wp))-6._wp-2._wp*(x*x+1._wp)/(x*x-1._wp)**2
  end subroutine static_tide_exterior_pair

  subroutine solve_stationary_metric(points, m_mode, identity, Dr, Drr, Dt, Dtt, radial_reach, &
      trial_jets, response_kind, outer_h, rhs, metric_residual, status, factorizations, rcond)
    type(stationary_point), intent(in) :: points(:,:)
    integer, intent(in) :: m_mode, radial_reach, response_kind
    real(wp), intent(in) :: identity(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:), trial_jets(:,:,:,:)
    real(wp), intent(in) :: outer_h(:)
    real(wp), allocatable, intent(out) :: rhs(:,:)
    real(wp), intent(out) :: metric_residual
    integer, intent(out) :: status, factorizations
    real(wp), intent(out), optional :: rcond
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    integer, allocatable :: indices(:,:,:)
    real(wp), allocatable :: coefficient(:,:,:)
    real(wp) :: hj(6), lj(6), zero(6), jet_map(6), value, hh, tt, uj(3), full_jets(6,6)
    complex(wp) :: equations(4,4), velocity(4)
    integer :: n_s, n_mu, nf, n, nt, band, i, j, k, ii, jj, b, c, field, term, row, col, idx, last_i

    status = NEUTRAL_BAD_INPUT
    factorizations = 0
    metric_residual = huge(1._wp)
    if (present(rcond)) rcond = 0._wp
    n_s = size(points,1); n_mu = size(points,2); nt = size(trial_jets,4)
    nf = 2
    if (response_kind == 2) nf = 1
    if (response_kind == 4) nf = 3
    allocate(coefficient(max(2,nf),max(2,nf),6))
    allocate(indices(nf,n_s,n_mu))
    indices = 0; n = 0
    do i = 2, n_s-1
      do j = 1, n_mu
        do field = 1, nf
          n = n+1
          indices(field,i,j) = n
        end do
      end do
    end do
    if (response_kind == 1 .or. response_kind == 3 .or. response_kind == 4) then
      do j = 1, n_mu
        n = n+1
        indices(2,n_s,j) = n
      end do
    end if
    band = nf*((radial_reach+1)*n_mu-1)+nf-1
    allocate(matrix(2*band+1,n), rhs(n,nt), row_scale(n))
    matrix = 0._wp; rhs = 0._wp; row_scale = 0._wp; zero = 0._wp
    last_i = n_s-1
    if (response_kind == 1 .or. response_kind == 3 .or. response_kind == 4) last_i = n_s
    do j = 1, n_mu
      do i = 2, last_i
        idx = nf*((i-2)*n_mu+j-1)
        coefficient = 0._wp
        do field = 1, nf
          do term = 1, 6
            hj = zero; lj = zero
            if (field == 1) hj(term) = 1._wp
            if (field == 2) lj(term) = 1._wp
            if (response_kind == 4) then
              full_jets = 0._wp
              full_jets(term,field) = 1._wp
              call stationary_response(points(i,j), m_mode, zero(1:3), zero, zero, equations, velocity, hh, tt, status, &
                full_fields=full_jets)
            else if (response_kind == 1 .or. response_kind == 3) then
              call stationary_response(points(i,j), m_mode, zero(1:3), hj, zero, equations, velocity, hh, tt, status, &
                K_field=lj)
            else
              call stationary_response(points(i,j), m_mode, zero(1:3), hj, lj, equations, velocity, hh, tt, status)
            end if
            if (status /= NEUTRAL_OK) return
            if (response_kind == 4) then
              coefficient(:,field,term) = [real(equations(1,1),wp),real(equations(2,3),wp),aimag(equations(3,4))]
            else
              coefficient(:,field,term) = [real(equations(1,1),wp), aimag(equations(1,2))]
            end if
            if (response_kind == 1 .or. response_kind == 3) coefficient(2,field,term) = real(equations(2,3),wp)
            if (response_kind == 3 .and. i < n_s) coefficient(2,field,term) = real(equations(2,2),wp)
          end do
        end do
        do jj = 1, n_mu
          do ii = max(1, i-radial_reach), min(n_s, i+radial_reach)
            if (response_kind == 0 .and. (ii == 1 .or. ii == n_s)) cycle
            jet_map = [identity(i,ii)*merge(1._wp, 0._wp, j == jj), &
              Dr(i,ii)*merge(1._wp, 0._wp, j == jj), identity(i,ii)*Dt(j,jj), &
              Drr(i,ii)*merge(1._wp, 0._wp, j == jj), Dr(i,ii)*Dt(j,jj), identity(i,ii)*Dtt(j,jj)]
            do b = 1, nf
              row = indices(b,i,j)
              if (row == 0) cycle
              do c = 1, nf
                col = indices(c,ii,jj)
                value = sum(coefficient(b,c,:)*jet_map)
                if (col > 0) then
                  matrix(band+1+row-col,col) = value
                  row_scale(row) = max(row_scale(row), abs(value))
                else if (ii == n_s .and. c == 1 .and. response_kind /= 0) then
                  rhs(row,:) = rhs(row,:)-value*outer_h(jj)
                else if (ii == n_s .and. c == 3 .and. response_kind == 4) then
                  rhs(row,:) = rhs(row,:)+value*outer_h(jj)
                end if
              end do
            end do
          end do
        end do
        if (response_kind /= 0) cycle
        do k = 1, nt
          uj = trial_jets(1:3,i,j,k)
          call stationary_response(points(i,j), m_mode, uj, zero, zero, equations, velocity, hh, tt, status)
          if (status /= NEUTRAL_OK) return
          rhs(idx+1,k) = -real(equations(1,1),wp)
          rhs(idx+2,k) = -aimag(equations(1,2))
        end do
      end do
    end do
    call solve_band_system(matrix, row_scale, band, rhs, metric_residual, status, factorizations, rcond, &
      merge(1.e-12_wp, 0._wp, response_kind == 4))
  end subroutine solve_stationary_metric

  subroutine solve_band_system(matrix, row_scale, band, rhs, metric_residual, status, factorizations, rcond, &
      min_rcond)
    real(wp), intent(inout) :: matrix(:,:), rhs(:,:)
    real(wp), intent(in) :: row_scale(:)
    integer, intent(in) :: band
    real(wp), intent(out) :: metric_residual
    integer, intent(out) :: status, factorizations
    real(wp), intent(out), optional :: rcond
    real(wp), intent(in), optional :: min_rcond
    real(wp), allocatable :: factors(:,:), original_rhs(:,:), work(:)
    integer, allocatable :: piv(:), iwork(:)
    real(wp) :: rhs_norm, anorm
    integer :: n, nt, k, row, col, info

    factorizations = 0
    metric_residual = huge(1._wp)
    if (present(rcond)) rcond = 0._wp
    n = size(matrix,2); nt = size(rhs,2)
    allocate(factors(3*band+1,n), piv(n))
    status = NEUTRAL_LINEAR_FAILURE
    if (.not. all(ieee_is_finite(matrix)) .or. .not. all(ieee_is_finite(rhs))) return
    do row = 1, n
      if (row_scale(row) <= tiny(1._wp)) return
      rhs(row,:) = rhs(row,:)/row_scale(row)
    end do
    do col = 1, n
      do row = max(1, col-band), min(n, col+band)
        matrix(band+1+row-col,col) = matrix(band+1+row-col,col)/row_scale(row)
      end do
    end do
    factors = 0._wp
    factors(band+1:,:) = matrix
    call dgbtrf(n, n, band, band, factors, 3*band+1, piv, info)
    factorizations = 1
    if (info /= 0) return
    if (present(rcond)) then
      allocate(work(3*n), iwork(n))
      anorm = maxval(sum(abs(matrix),dim=1))
      call dgbcon('1', n, band, band, factors, 3*band+1, piv, anorm, rcond, work, iwork, info)
      if (info /= 0 .or. .not. ieee_is_finite(rcond)) return
      if (rcond < 64._wp*epsilon(1._wp)) return
      if (present(min_rcond)) then
        if (rcond < min_rcond) return
      end if
    end if
    original_rhs = rhs
    rhs_norm = norm2(original_rhs)
    call dgbtrs('N', n, band, band, nt, factors, 3*band+1, piv, rhs, n, info)
    if (info /= 0 .or. .not. all(ieee_is_finite(rhs))) return
    do k = 1, nt
      call dgbmv('N', n, n, band, band, 1._wp, matrix, 2*band+1, rhs(:,k), 1, -1._wp, original_rhs(:,k), 1)
    end do
    metric_residual = norm2(original_rhs)/max(rhs_norm, tiny(1._wp))
    status = NEUTRAL_OK
  end subroutine solve_band_system

  subroutine field_jets(f, Dr, Drr, Dt, Dtt, jets)
    real(wp), intent(in) :: f(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable, intent(out) :: jets(:,:,:)

    allocate(jets(6,size(f,1),size(f,2)))
    jets(1,:,:) = f
    jets(2,:,:) = matmul(Dr, f)
    jets(3,:,:) = matmul(f, transpose(Dt))
    jets(4,:,:) = matmul(Drr, f)
    jets(5,:,:) = matmul(Dr, jets(3,:,:))
    jets(6,:,:) = matmul(f, transpose(Dtt))
  end subroutine field_jets

  subroutine write_stationary_f_mode(result, path)
    type(physical_mode), intent(in) :: result
    character(len=*), intent(in) :: path
    integer :: unit, i, j, ios

    if (result%status /= NEUTRAL_OK) error stop 'neutral: cannot write an invalid mode'
    open(newunit=unit, file=path, status='replace', action='write', iostat=ios)
    if (ios /= 0) error stop 'neutral: cannot open eigenfunction output'
    write(unit,'(A)') '# SF gauge73+88 two-field approximation; inertial frequency zero'
    write(unit,'(A)') '# Normalization: northern-hemisphere integral (e+p) delta_U**2 sqrt(-g) dr dtheta dphi = 1'
    write(unit,'(2A)') '# EOS: ', trim(result%eos_name)
    write(unit,'(A,5I8)') '# m, n_s, n_mu, j_max, k_max: ', result%m_mode, result%n_s, result%n_mu, &
      result%j_max, result%k_max
    write(unit,'(A,*(ES24.15,1X))') '# trial coefficients: ', result%mode%coefficients
    write(unit,'(A,6ES24.15)') '# hc, r_ratio, Omega, mass, baryon_mass, T/|W|: ', &
      result%hc, result%rep, result%Omega, result%model_mass, result%model_baryon_mass, result%kinetic_binding
    write(unit,'(2A)') '# surface = RMS_mu(Delta ln h)/RMS_mu(sqrt(U**2+(H/2)**2+X**2)), X = V.ell/varpi; ', &
      'reported only'
    write(unit,'(A,7ES24.15)') '# lambda, projected_null, linear, norm, continuity, surface, overlap: ', &
      result%mode%residual, result%mode%null_residual, result%metric_residual, result%normalization_residual, &
      result%continuity_residual, result%surface_residual, result%mode%overlap
    write(unit,'(A,2I4,3ES24.15)') '# enriched j_max, k_max, scaled residual, enriched residual, ' // &
      'relative axis-ratio shift: ', result%point_trials, result%point_residuals, result%point_shift
    write(unit,'(A,16ES24.15)') '# Einstein defects (coordinate-scaled component RMS): ', result%einstein_defect
    write(unit,'(A,ES24.15)') '# scaled local Euler residual: ', result%euler_residual
    write(unit,'(A,ES24.15)') '# EOS floor / central energy density: ', result%surface_density_fraction
    write(unit,'(A)') '# r mu log_enthalpy delta_U h Lhat Im(delta_ur) Im(delta_utheta) Re(delta_uphi)'
    do j = 1, size(result%mu)
      do i = 1, size(result%r)
        write(unit,'(9ES24.15)') result%r(i), result%mu(j), result%support(i,j), result%delta_U(i,j), &
          result%h(i,j), result%Lhat(i,j), result%delta_ur(i,j), result%delta_utheta(i,j), result%delta_uphi(i,j)
      end do
    end do
    close(unit)
  end subroutine write_stationary_f_mode
end module stationary_f_mode_mod
