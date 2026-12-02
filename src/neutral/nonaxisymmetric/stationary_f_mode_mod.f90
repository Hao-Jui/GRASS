module stationary_f_mode_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use lapack_interfaces_mod, only: dgemm
  use neutral_result_mod, only: projected_mode, NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE
  use stationary_metric_mod, only: stationary_point, prepare_stationary_point, stationary_response
  use perturbation_grid_mod, only: stationary_grid, prepare_stationary_grid, angular_derivative_matrices, &
    field_jets, solve_band_system, surface_fitted_quadrature, surface_product_quadrature, uniform_background_enthalpy, &
    perturbation_radial_nodes, surface_product_set, surface_product_points, surface_moment_rows, add_surface_matter, &
    SURFACE_KERNEL_HALF_WIDTH
  use trial_functions_mod, only: make_trial_functions, orthonormal_trial_basis, NONAXISYMMETRIC_TRIAL_BASIS
  use energy_projection_mod, only: project_energy_conservation
  use f_mode_continuation_mod, only: find_projected_mode
  use toolkit_mod, only: radial_interp_stencil, prepare_radial_stencil, radial_stencil_value
  implicit none
  private
  public :: physical_mode, solve_stationary_f_mode, write_stationary_f_mode, &
    static_tide_result, solve_static_tide, match_static_tide_exterior, static_tide_exterior_pair, &
    field_jets, solve_band_system, prepare_stationary_grid, surface_fitted_quadrature, &
    stationary_grid, angular_derivative_matrices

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

  ! Surface rows of the stationary metric: support nodes per ray and product points (surface_product_points) on the
  ! nodes s; at each point the fluid state per unit e+p (e = 1-p/(e+p), p = p/(e+p), cs2 = 1, density response 0) and
  ! per unit density response (no fluid state, density response 1), and the trial jets (value, d_r, d_theta).
  type stationary_surface
    logical, allocatable :: support(:,:)
    integer, allocatable :: first(:), last(:), ray(:), cell(:)
    real(wp), allocatable :: first_weight(:)
    real(wp) :: kernel(-SURFACE_KERNEL_HALF_WIDTH:SURFACE_KERNEL_HALF_WIDTH) = 0._wp
    real(wp), allocatable :: s(:), x(:), w(:,:,:), trials(:,:,:)
    type(stationary_point), allocatable :: unit(:), dry(:)
  end type stationary_surface

contains

  subroutine solve_stationary_f_mode(m_mode, j_max, k_max, reference_coefficients, min_overlap, result, enriched)
    use para_mod, only: MDIV, s_pwr, s_gp, background_mu => mu, r_e, Omega_e, &
      gama, rho, alpha, ww, h_center, r_ratio, enthalpy_min, mass, mass_0, T_kin, mass_p, eos_file, &
      neutral_surface_density_tol, n_PT
    use eos_mod, only: pe_at_h, p_at_e_dual
    use ad_mod, only: dual, dual_var
    integer, intent(in) :: m_mode, j_max, k_max
    real(wp), intent(in) :: reference_coefficients(:), min_overlap
    type(physical_mode), intent(out) :: result
    type(physical_mode), intent(out), optional :: enriched
    type(stationary_point), allocatable :: points(:,:)
    type(surface_product_set) :: products
    type(stationary_surface) :: surface
    type(dual) :: p_dual
    real(wp), allocatable :: s(:), wm(:), ws(:), identity(:,:), Dr(:,:), Drr(:,:)
    real(wp), allocatable :: Dt(:,:), Dtt(:,:), Dt0(:,:), Dtt0(:,:), potentials(:,:,:,:)
    real(wp), allocatable :: trial(:,:,:), trial_jets(:,:,:,:), h_trial(:,:,:), L_trial(:,:,:)
    real(wp), allocatable :: rhs(:,:), radial_scale(:), radial_slope(:,:,:), polar_slope(:,:,:)
    real(wp), allocatable :: e(:,:), p(:,:), cs2(:,:), volume(:,:), rootg(:,:)
    real(wp), allocatable :: nodes(:,:), node_jets(:,:,:,:), &
      node_e(:,:), node_p(:,:), node_cs2(:,:), node_volume(:,:), node_response(:,:)
    real(wp), allocatable :: embedded(:)
    real(wp) :: q(4,6), sn, norm_u, log_h, estimated_bytes, ep_surface, p_surface, ep_center, p_center, response
    integer, allocatable :: primary_columns(:)
    integer :: i, j, k, idx, n, nt, np, status, band, orders(2)
    integer :: radial_reach, n_s, n_mu

    n_s = perturbation_radial_nodes()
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
    orders = [j_max, k_max]
    if (present(enriched)) then
      if (maxval(orders) >= 16) return
      orders = orders+1
    end if
    result%message = 'Surface density discontinuities and phase transitions require interface terms'
    if (n_PT > 0) return
    call pe_at_h(enthalpy_min, p_surface, ep_surface)
    call pe_at_h(h_center, p_center, ep_center)
    if (ep_center <= 0._wp) return
    result%surface_density_fraction = ep_surface/ep_center
    if (result%surface_density_fraction > neutral_surface_density_tol) return
    n = 2*(n_s-2)*n_mu
    np = n_s*n_mu
    nt = product(orders+1)
    if (size(reference_coefficients) /= 0 .and. size(reference_coefficients) /= (j_max+1)*(k_max+1)) return
    band = 12*n_mu
    estimated_bytes = 8._wp*n*(5*band+2)+6000._wp*np+256._wp*np*nt+24._wp*real(n_s,wp)**2
    result%message = 'Stationary metric workspace exceeds 8 GiB'
    if (estimated_bytes > 8._wp*1024._wp**3) return
    allocate(result%support(n_s,n_mu))
    call prepare_stationary_grid(m_mode, n_s, n_mu, s, result, wm, ws, identity, &
      Dr, Drr, Dt, Dtt, Dt0, Dtt0, radial_scale, potentials, radial_reach, band)
    estimated_bytes = 8._wp*n*(5*band+2)+6000._wp*np+256._wp*np*nt+24._wp*real(n_s,wp)**2
    if (estimated_bytes > 8._wp*1024._wp**3) return
    allocate(points(n_s,n_mu), e(n_s,n_mu), p(n_s,n_mu), cs2(n_s,n_mu), volume(n_s,n_mu), rootg(n_s,n_mu))
    e = 0._wp; p = 0._wp; cs2 = 0._wp; volume = 0._wp
    rootg = 0._wp; result%support = 0._wp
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
        rootg(i,j) = exp(q(1,1)+2._wp*q(3,1))*result%r(i)**2*sn
        volume(i,j) = 2._wp*acos(-1._wp)*rootg(i,j)/sn/radial_scale(i)*ws(i)*wm(j)
      end do
    end do
    call surface_fitted_quadrature(s, result%mu, wm, nodes, node_jets, node_e, node_p, node_cs2, &
      node_volume, density_response=node_response)
    call surface_product_quadrature(s, result%mu, potentials(:,1,:,:), nodes(size(nodes,1),:), status, products)
    if (status == NEUTRAL_OK) call prepare_stationary_surface(products, s, result%mu, Omega_e, m_mode, .false., &
      surface, status, orders)
    if (status /= NEUTRAL_OK) then
      result%status = status
      result%message = 'Invalid stationary surface density moments'
      return
    end if
    call make_trial_functions(m_mode, orders(1), orders(2), result%r/r_e, result%mu, trial, status, &
      radial_slope=radial_slope, polar_slope=polar_slope, radial_operator=Dr, polar_operator=Dt)
    if (status /= NEUTRAL_OK) return
    allocate(trial_jets(3,n_s,n_mu,nt))
    trial_jets(1,:,:,:) = trial
    trial_jets(2,:,:,:) = radial_slope
    trial_jets(3,:,:,:) = polar_slope
    deallocate(radial_slope, polar_slope)
    if (present(enriched)) then
      primary_columns = [((k*(orders(1)+1)+j+1, j=0,j_max), k=0,k_max)]
      call solve_stationary_metric(points, m_mode, identity, Dr, Drr, Dt, Dtt, radial_reach, &
        trial_jets, 0, 0._wp*result%mu, surface, rhs, enriched%metric_residual, status, result%factorizations, &
        primary_columns=primary_columns, primary_residual=result%metric_residual)
    else
      call solve_stationary_metric(points, m_mode, identity, Dr, Drr, Dt, Dtt, radial_reach, &
        trial_jets, 0, 0._wp*result%mu, surface, rhs, result%metric_residual, status, result%factorizations)
    end if
    if (status /= NEUTRAL_OK) then
      result%status = status
      result%message = 'Singular fixed-background metric operator'
      return
    end if
    allocate(h_trial(n_s,n_mu,nt), L_trial(n_s,n_mu,nt))
    h_trial = 0._wp; L_trial = 0._wp
    do k = 1, nt
      do j = 1, n_mu
        do i = 2, n_s-1
          idx = 2*((i-2)*n_mu+j-1)
          h_trial(i,j,k) = rhs(idx+1,k)
          L_trial(i,j,k) = rhs(idx+2,k)
        end do
      end do
    end do
    if (present(enriched)) then
      call complete_mode(result, trial_jets(:,:,:,primary_columns), h_trial(:,:,primary_columns), &
        L_trial(:,:,primary_columns), reference_coefficients)
      if (result%status /= NEUTRAL_OK) return
      enriched%r = result%r
      enriched%mu = result%mu
      enriched%support = result%support
      enriched%m_mode = m_mode
      enriched%n_s = n_s
      enriched%n_mu = n_mu
      enriched%j_max = orders(1)
      enriched%k_max = orders(2)
      enriched%eos_name = eos_file
      enriched%surface_density_fraction = result%surface_density_fraction
      allocate(embedded(nt), source=0._wp)
      embedded(primary_columns) = result%mode%coefficients
      call complete_mode(enriched, trial_jets, h_trial, L_trial, embedded)
    else
      call complete_mode(result, trial_jets, h_trial, L_trial, reference_coefficients)
    end if

  contains
    subroutine complete_mode(result, trial_jets, h_trial, L_trial, reference_coefficients)
      type(physical_mode), intent(inout) :: result
      real(wp), intent(in) :: trial_jets(:,:,:,:), h_trial(:,:,:), L_trial(:,:,:), reference_coefficients(:)
      real(wp), allocatable :: hc_jets(:,:,:), L_jets(:,:,:), jets(:,:,:), norm_error(:,:)
      real(wp) :: projected_surface, hh, tt, eq_sum(4,4), eq_norm(4,4), gscale(4)
      complex(wp) :: equations(4,4), velocity(4)
      integer :: nt, i, j, k, b, c, status

      nt = size(trial_jets,4)
      ! Integrate to the actual surface. E/cs² need not vanish there (N=1),
      ! so zero-padding a global quadrature loses first-order surface terms.
      call project_stationary_trials(m_mode, result%k_max, s, result%mu, wm, nodes, node_jets, node_e, node_p, node_cs2, &
        node_volume, node_response, trial_jets, h_trial, L_trial, &
        Dr, Drr, Dt, Dtt, reference_coefficients, min_overlap, result%mode, projected_surface, &
        result%continuity_residual, result%euler_residual)
      result%status = result%mode%status
      result%message = 'Physical-field continuation failed'
      if (result%status /= NEUTRAL_OK) return
      allocate(result%delta_U(n_s,n_mu), result%h(n_s,n_mu), result%Lhat(n_s,n_mu), &
        result%delta_ur(n_s,n_mu), result%delta_utheta(n_s,n_mu), result%delta_uphi(n_s,n_mu))
      result%delta_U = reshape(matmul(reshape(trial_jets(1,:,:,:), [np,nt]), result%mode%coefficients), [n_s,n_mu])
      result%h = 0._wp
      result%Lhat = 0._wp
      do k = 1, nt
        result%h = result%h+result%mode%coefficients(k)*h_trial(:,:,k)
        result%Lhat = result%Lhat+result%mode%coefficients(k)*L_trial(:,:,k)
      end do
      result%delta_ur = 0._wp; result%delta_utheta = 0._wp; result%delta_uphi = 0._wp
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
          result%delta_ur(i,j) = aimag(velocity(2))
          result%delta_utheta(i,j) = aimag(velocity(3))
          result%delta_uphi(i,j) = real(velocity(4),wp)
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
    end subroutine complete_mode
  end subroutine solve_stationary_f_mode

  ! Product points of the stationary surface rows (stationary_surface) from a product set on the nodes s; with
  ! trial_orders the trial jets of make_trial_functions(m_mode, trial_orders(1), trial_orders(2)), else one zero trial.
  subroutine prepare_stationary_surface(products, s, mu, Omega, m_mode, static_tide, surface, status, &
      trial_orders)
    use para_mod, only: r_e
    type(surface_product_set), intent(in) :: products
    real(wp), intent(in) :: s(:), mu(:), Omega
    integer, intent(in) :: m_mode
    logical, intent(in) :: static_tide
    type(stationary_surface), intent(out) :: surface
    integer, intent(out) :: status
    integer, intent(in), optional :: trial_orders(2)
    real(wp), allocatable :: q(:,:,:), log_h(:), ratio(:), trial(:,:,:), radial_slope(:,:,:), polar_slope(:,:,:)
    integer :: n_points, p, j, first, last

    call surface_product_points(products, s, mu, r_e, surface%x, surface%ray, surface%cell, surface%w, q, &
      log_h, ratio)
    n_points = size(surface%x)
    status = NEUTRAL_OK
    surface%s = s
    surface%first = products%first
    surface%first_weight = products%first_weight
    surface%last = products%last
    surface%kernel = products%kernel
    allocate(surface%support(size(s),size(mu)), surface%unit(n_points), surface%dry(n_points))
    surface%support = .false.
    do j = 1, size(mu)
      if (products%last(j) >= products%first(j)) surface%support(products%first(j):products%last(j),j) = .true.
    end do
    do p = 1, n_points
      call prepare_stationary_point(r_e*surface%x(p)/(1._wp-surface%x(p)), mu(surface%ray(p)), q(:,:,p), Omega, m_mode, &
        1._wp-ratio(p), ratio(p), 1._wp, surface%unit(p), status, static_tide=static_tide, density_response=0._wp)
      if (status /= NEUTRAL_OK) return
      surface%dry(p) = surface%unit(p)
      surface%dry(p)%fluid = .false.
      surface%dry(p)%e = 0._wp; surface%dry(p)%p = 0._wp
      surface%dry(p)%density_response = 1._wp
    end do
    if (.not. present(trial_orders)) then
      allocate(surface%trials(3,1,n_points))
      surface%trials = 0._wp
      return
    end if
    do j = 1, size(mu)
      first = count(surface%ray < j)+1; last = count(surface%ray <= j)
      if (last < first) cycle
      call make_trial_functions(m_mode, trial_orders(1), trial_orders(2), surface%x(first:last)/ &
        (1._wp-surface%x(first:last)), mu(j:j), trial, status, radial_slope=radial_slope, polar_slope=polar_slope)
      if (status /= NEUTRAL_OK) return
      if (.not. allocated(surface%trials)) allocate(surface%trials(3,size(trial,3),n_points))
      do p = first, last
        surface%trials(1,:,p) = trial(p-first+1,1,:)
        surface%trials(2,:,p) = radial_slope(p-first+1,1,:)/r_e
        surface%trials(3,:,p) = polar_slope(p-first+1,1,:)
      end do
    end do
    if (.not. allocated(surface%trials)) allocate(surface%trials(3,(trial_orders(1)+1)*(trial_orders(2)+1),0))
    status = NEUTRAL_BAD_INPUT
    if (.not. all(ieee_is_finite(surface%trials))) return
    status = NEUTRAL_OK
  end subroutine prepare_stationary_surface


  subroutine project_stationary_trials(m_mode, k_max, s, mu, wm, nodes, node_jets, node_e, node_p, node_cs2, &
      node_volume, node_response, trial_jets, h_trial, L_trial, &
      Dr, Drr, Dt, Dtt, reference_coefficients, min_overlap, mode, surface_residual, continuity_residual, &
      euler_residual)
    use para_mod, only: r_e, Omega_e
    integer, intent(in) :: m_mode, k_max
    real(wp), intent(in) :: s(:), mu(:), wm(:), nodes(:,:), node_jets(:,:,:,:), node_e(:,:), node_p(:,:), &
      node_cs2(:,:), node_volume(:,:), node_response(:,:), trial_jets(:,:,:,:)
    real(wp), intent(in) :: h_trial(:,:,:), L_trial(:,:,:)
    real(wp), intent(in) :: Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:), reference_coefficients(:), min_overlap
    type(projected_mode), intent(out) :: mode
    real(wp), intent(out) :: surface_residual, continuity_residual, euler_residual
    type(stationary_point) :: point
    type(radial_interp_stencil) :: stencil
    real(wp), allocatable :: h_jets(:,:,:), L_jets(:,:,:), jets(:,:,:), &
      ee(:), pp(:), cs2(:), ut(:), uphi(:), volume(:), U(:,:), Ur(:,:), Utheta(:,:), &
      vr(:,:), vtheta(:,:), vphi(:,:), huu(:,:), trace_h(:,:), energy_matrix(:,:), gram(:,:), &
      weight(:), reference(:), surface_values(:,:), surface_U(:,:), surface_H(:,:), surface_X(:,:), &
      surface_trials(:,:,:), surface_rows(:,:), transform(:,:), work(:,:), combined(:,:), &
      combined_r(:), combined_theta(:), combined_phi(:)
    real(wp) :: q(4,6), hj(6), lj(6), uj(6), rr, hh, tt, sn, c2, local_euler, unit(5), columns(5,5)
    real(wp) :: local_jets(5,size(h_trial,3)), local_values(5,size(h_trial,3))
    complex(wp) :: velocity(4)
    complex(wp) :: velocity_gradient(4,2)
    integer :: ns, nq, nm, nt, np, i, j, k, b, idx, status

    ns = size(s)
    nq = size(nodes,1)-1
    nm = size(mu)
    nt = size(h_trial,3)
    np = nq*nm
    allocate(ee(np), pp(np), cs2(np), ut(np), uphi(np), volume(np), U(np,nt), Ur(np,nt), Utheta(np,nt), &
      vr(np,nt), vtheta(np,nt), vphi(np,nt), huu(np,nt), trace_h(np,nt), surface_values(nt,nm), &
      surface_U(nt,nm), surface_H(nt,nm), surface_X(nt,nm))
    do j = 1, nm
      do i = 1, nq+1
        call sample_point()
        if (status /= NEUTRAL_OK) return
        do b = 1, 5
          unit = 0._wp; unit(b) = 1._wp
          hj = 0._wp; hj(1) = unit(4)
          lj = 0._wp; lj(1) = unit(5)
          call stationary_response(point, m_mode, unit(1:3), hj, lj, velocity=velocity, h_uu=hh, trace_h=tt, status=status)
          mode%status = status
          if (status /= NEUTRAL_OK) return
          columns(:,b) = [aimag(velocity(2)), aimag(velocity(3)), real(velocity(4),wp), hh, tt]
        end do
        do k = 1, nt
          do b = 1, 3
            local_jets(b,k) = radial_stencil_value(stencil, trial_jets(b,:,j,k))
          end do
          local_jets(4,k) = radial_stencil_value(stencil, h_trial(:,j,k))
          local_jets(5,k) = radial_stencil_value(stencil, L_trial(:,j,k))
        end do
        local_values = matmul(columns, local_jets)
        if (i <= nq) then
          ee(idx) = node_e(i,j)
          pp(idx) = node_p(i,j)
          cs2(idx) = c2
          ut(idx) = point%u(1)
          uphi(idx) = point%u(4)
          volume(idx) = node_volume(i,j)
          U(idx,:) = local_jets(1,:)
          Ur(idx,:) = local_jets(2,:)
          Utheta(idx,:) = local_jets(3,:)
          vr(idx,:) = local_values(1,:)
          vtheta(idx,:) = local_values(2,:)
          vphi(idx,:) = local_values(3,:)
          huu(idx,:) = local_values(4,:)
          trace_h(idx,:) = local_values(5,:)
        else
          surface_U(:,j) = local_jets(1,:)
          surface_H(:,j) = 0.5_wp*local_values(4,:)
          surface_X(:,j) = (local_values(1,:)*point%grad_log_ut(2)+ &
            local_values(2,:)*point%grad_log_ut(3))/point%sigma_ut
          surface_values(:,j) = surface_U(:,j)+surface_H(:,j)+surface_X(:,j)
        end if
      end do
    end do
    weight = (ee+pp)*volume
    reference = U(:,1)
    if (size(reference_coefficients) == nt) reference = matmul(U, reference_coefficients)
    ! The projection is assembled on the orthonormal basis of the Gram samples; coefficients return to the trials.
    call orthonormal_trial_basis(U, weight, transform, status)
    mode%status = status
    if (status /= NEUTRAL_OK) return
    ! Each sample array times transform, through one work buffer.
    allocate(work(np,nt))
    call dgemm('N', 'N', np, nt, nt, 1._wp, U, np, transform, nt, 0._wp, work, np); U = work
    call dgemm('N', 'N', np, nt, nt, 1._wp, Ur, np, transform, nt, 0._wp, work, np); Ur = work
    call dgemm('N', 'N', np, nt, nt, 1._wp, Utheta, np, transform, nt, 0._wp, work, np); Utheta = work
    call dgemm('N', 'N', np, nt, nt, 1._wp, vr, np, transform, nt, 0._wp, work, np); vr = work
    call dgemm('N', 'N', np, nt, nt, 1._wp, vtheta, np, transform, nt, 0._wp, work, np); vtheta = work
    call dgemm('N', 'N', np, nt, nt, 1._wp, vphi, np, transform, nt, 0._wp, work, np); vphi = work
    call dgemm('N', 'N', np, nt, nt, 1._wp, huu, np, transform, nt, 0._wp, work, np); huu = work
    call dgemm('N', 'N', np, nt, nt, 1._wp, trace_h, np, transform, nt, 0._wp, work, np); trace_h = work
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
    call find_projected_mode(energy_matrix, gram, U, weight, reference, min_overlap, mode, &
      matmul(surface_rows, transform))
    if (mode%status /= NEUTRAL_OK) return
    mode%coefficients = matmul(transform, mode%coefficients)
    ! Reported only: Delta ln h relative to the scale of its three cancelling terms.
    surface_residual = sqrt(sum(wm*matmul(mode%coefficients, surface_values)**2)/ &
      max(sum(wm*(matmul(mode%coefficients, surface_U)**2+matmul(mode%coefficients, surface_H)**2+ &
      matmul(mode%coefficients, surface_X)**2)), tiny(1._wp)))
    allocate(combined_r(np), combined_theta(np), combined_phi(np), combined(ns,nm))
    combined = reshape(matmul(reshape(trial_jets(1,:,:,:), [ns*nm,nt]), mode%coefficients), [ns,nm])
    call field_jets(combined, Dr, Drr, Dt, Dtt, jets)
    combined = reshape(matmul(reshape(h_trial, [ns*nm,nt]), mode%coefficients), [ns,nm])
    call field_jets(combined, Dr, Drr, Dt, Dtt, h_jets, first_order_only=.true.)
    combined = reshape(matmul(reshape(L_trial, [ns*nm,nt]), mode%coefficients), [ns,nm])
    call field_jets(combined, Dr, Drr, Dt, Dtt, L_jets, first_order_only=.true.)
    euler_residual = 0._wp
    do j = 1, nm
      sn = sqrt(1._wp-mu(j)**2)
      do i = 1, nq
        call sample_point()
        if (status /= NEUTRAL_OK) return
        hj = 0._wp; lj = 0._wp
        do b = 1, 6
          uj(b) = radial_stencil_value(stencil, jets(b,:,j))
        end do
        do b = 1, 3
          hj(b) = radial_stencil_value(stencil, h_jets(b,:,j))
          lj(b) = radial_stencil_value(stencil, L_jets(b,:,j))
        end do
        call stationary_response(point, m_mode, uj(1:3), hj, lj, velocity=velocity, h_uu=hh, trace_h=tt, status=status, &
          delta_U_second=uj(4:6), velocity_gradient=velocity_gradient, euler_residual=local_euler)
        mode%status = status
        if (status /= NEUTRAL_OK) return
        ! cs² times the local baryon equation is regular at a cold surface.
        combined_r(idx) = c2*aimag(velocity_gradient(2,1))+aimag(velocity(2))* &
          (c2*(q(1,2)+2._wp*q(3,2)+2._wp/rr)+point%grad_log_ut(2))
        combined_theta(idx) = c2*aimag(velocity_gradient(3,2))+aimag(velocity(3))* &
          (c2*(q(1,3)+2._wp*q(3,3)+mu(j)/sn)+point%grad_log_ut(3))
        combined_phi(idx) = m_mode*(c2*real(velocity(4),wp)+point%u(4)*(uj(1)+0.5_wp*hh+0.5_wp*c2*tt))
        euler_residual = max(euler_residual, local_euler)
      end do
    end do
    continuity_residual = sqrt(sum(weight*(combined_r+combined_theta+combined_phi)**2))/ &
      max(sqrt(sum(weight*combined_r**2))+sqrt(sum(weight*combined_theta**2))+ &
      sqrt(sum(weight*combined_phi**2)), tiny(1._wp))
  contains
    subroutine sample_point()
      rr = r_e*nodes(i,j)/(1._wp-nodes(i,j))
      q = node_jets(:,:,i,j)
      c2 = node_cs2(i,j)
      idx = min(i, nq)+(j-1)*nq
      call prepare_stationary_point(rr, mu(j), q, Omega_e, m_mode, node_e(i,j), node_p(i,j), c2, point, status, &
        surface=i == nq+1, density_response=node_response(i,j))
      mode%status = status
      if (status == NEUTRAL_OK) call prepare_radial_stencil(s, ns, nodes(i,j), stencil)
    end subroutine sample_point
  end subroutine project_stationary_trials

  subroutine solve_static_tide(i_out, i_match, tied, result, equation_pair, full_model)
    use para_mod, only: MDIV, s_pwr, r_e, Omega_e, r_ratio, active_theory, THEORY_GR, n_PT, &
      enthalpy_min, mass, G, C, KAPPA
    use eos_mod, only: pe_at_h, p_at_e_dual
    use ad_mod, only: dual, dual_var
    use toolkit_mod, only: interp
    use green_evaluation_mod, only: green_state_ready
    integer, intent(in) :: i_out, i_match(2)
    logical, intent(in) :: tied
    type(static_tide_result), intent(out) :: result
    integer, intent(in), optional :: equation_pair
    logical, intent(in), optional :: full_model
    type(stationary_point), allocatable :: points(:,:)
    type(surface_product_set) :: products
    type(stationary_surface) :: surface
    type(dual) :: p_dual
    real(wp), allocatable :: s(:), wm(:), ws(:), identity(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable :: Dt0(:,:), Dtt0(:,:), radial_scale(:), potentials(:,:,:,:), trial_jets(:,:,:,:)
    real(wp), allocatable :: rhs(:,:), h_jets(:,:,:), K_jets(:,:,:), y(:), areal_r(:)
    real(wp), allocatable :: radial_jets(:,:,:)
    real(wp) :: zero(6), ep, pres, c2, log_h, hh, tt, gscale(4), volume, volume_sum, sn, stellar_mass, radius
    real(wp) :: sum_eq(4,4), amp, factor, estimated_bytes, response
    real(wp) :: full_jets(6,6)
    complex(wp) :: equations(4,4), velocity(4)
    integer :: n_s, n_mu, n, nf, kind, pair, radial_reach, band, status, i, j, k, idx, interior_end
    logical :: independent_fields

    if (active_theory /= THEORY_GR .or. Omega_e /= 0._wp .or. r_ratio /= 1._wp) return
    if (n_PT /= 0 .or. s_pwr /= 1 .or. r_e <= 0._wp) return
    if (perturbation_radial_nodes() < 9 .or. MDIV < 3 .or. i_out < 9 .or. i_out >= perturbation_radial_nodes()) &
      return
    if (any(i_match < 4) .or. any(i_match > i_out-3)) return
    independent_fields = .false.
    if (present(full_model)) independent_fields = full_model
    if (independent_fields .and. tied) return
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
    ! The background is the Green representation of the last solve on this grid.
    if (.not. green_state_ready()) then
      result%message = 'No Green representation of the equilibrium on the current grid'
      return
    end if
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
        call prepare_stationary_point(result%r(i), result%mu(j), potentials(:,:,i,j), 0._wp, 2, ep, pres, &
          c2, points(i,j), status, static_tide=.true., density_response=response)
        if (status /= NEUTRAL_OK) then
          result%status = status
          return
        end if
      end do
    end do
    ! Spherical equilibrium fixes the surface at s = 1/2 on every ray.
    call surface_product_quadrature(s, result%mu, potentials(:,1,:,:), [(0.5_wp,j=1,n_mu)], status, products)
    if (status == NEUTRAL_OK) call prepare_stationary_surface(products, s, result%mu, 0._wp, 2, .true., surface, &
      status)
    if (status /= NEUTRAL_OK) then
      result%status = status
      result%message = 'Invalid static tide surface density moments'
      return
    end if
    call solve_stationary_metric(points, 2, identity, Dr, Drr, Dt, Dtt, radial_reach, trial_jets, kind, &
      1._wp-result%mu**2, surface, rhs, result%band_residual, result%status, result%factorizations, result%rcond)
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

  ! surface: the surface rows of the matter (surface_moment_rows, carrier 1), added to the support rows.
  subroutine solve_stationary_metric(points, m_mode, identity, Dr, Drr, Dt, Dtt, radial_reach, &
      trial_jets, response_kind, outer_h, surface, rhs, metric_residual, status, factorizations, rcond, &
      primary_columns, primary_residual)
    use para_mod, only: r_e
    type(stationary_point), intent(in) :: points(:,:)
    integer, intent(in) :: m_mode, radial_reach, response_kind
    real(wp), intent(in) :: identity(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:), trial_jets(:,:,:,:)
    real(wp), intent(in) :: outer_h(:)
    type(stationary_surface), intent(in) :: surface
    real(wp), allocatable, intent(out) :: rhs(:,:)
    real(wp), intent(out) :: metric_residual
    integer, intent(out) :: status, factorizations
    real(wp), intent(out), optional :: rcond
    integer, intent(in), optional :: primary_columns(:)
    real(wp), intent(out), optional :: primary_residual
    real(wp), allocatable :: matrix(:,:), row_scale(:), surface_delta(:,:,:,:), surface_matter(:,:,:,:,:)
    integer, allocatable :: indices(:,:,:)
    real(wp), allocatable :: coefficient(:,:,:)
    real(wp) :: zero(6), jet_map(6), value, sources(2,3)
    complex(wp) :: equations(4,4)
    integer :: n_s, n_mu, nf, n, nt, band, i, j, ii, jj, b, c, field, term, row, col, idx, last_i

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
    call surface_rows(status)
    if (status /= NEUTRAL_OK) return
    last_i = n_s-1
    if (response_kind == 1 .or. response_kind == 3 .or. response_kind == 4) last_i = n_s
    do j = 1, n_mu
      do i = 2, last_i
        idx = nf*((i-2)*n_mu+j-1)
        coefficient = 0._wp
        do field = 1, nf
          do term = 1, 6
            call unit_response(points(i,j), field, term, equations, status)
            if (status /= NEUTRAL_OK) return
            coefficient(:nf,field,term) = selected(equations, i < n_s)
          end do
        end do
        if (surface%support(i,j)) coefficient(:nf,:nf,1:2) = coefficient(:nf,:nf,1:2)+surface_matter(:,:,1:2,i,j)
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
        call trial_source(points(i,j), sources, status)
        if (status /= NEUTRAL_OK) return
        rhs(idx+1:idx+2,:) = matmul(sources, trial_jets(1:3,i,j,:))
      end do
    end do
    do j = 1, n_mu
      do i = 2, n_s-1
        if (.not. surface%support(i,j)) cycle
        idx = nf*((i-2)*n_mu+j-1)
        rhs(idx+1:idx+nf,:) = rhs(idx+1:idx+nf,:)+surface_delta(:,:,i,j)
      end do
    end do
    call solve_band_system(matrix, row_scale, band, rhs, metric_residual, status, factorizations, rcond, &
      merge(1.e-12_wp, 0._wp, response_kind == 4), primary_columns, primary_residual)

  contains

    ! Equations of the unit jet `term` of metric field `field` (h, then L or K, or the six independent fields).
    subroutine unit_response(at, field, term, equations, status, matter_stress)
      type(stationary_point), intent(in) :: at
      integer, intent(in) :: field, term
      complex(wp), intent(out), optional :: equations(4,4)
      integer, intent(out) :: status
      complex(wp), intent(out), optional :: matter_stress(4,4)
      real(wp) :: unit_h(6), unit_l(6), unit_fields(6,6), unit_hh, unit_tt
      complex(wp) :: unit_velocity(4)

      unit_h = zero; unit_l = zero
      if (field == 1) unit_h(term) = 1._wp
      if (field == 2) unit_l(term) = 1._wp
      if (response_kind == 4) then
        unit_fields = 0._wp
        unit_fields(term,field) = 1._wp
        call stationary_response(at, m_mode, zero(1:3), zero, zero, equations, unit_velocity, unit_hh, unit_tt, status, &
          full_fields=unit_fields, matter_stress=matter_stress)
      else if (response_kind == 1 .or. response_kind == 3) then
        call stationary_response(at, m_mode, zero(1:3), unit_h, zero, equations, unit_velocity, unit_hh, unit_tt, status, &
          K_field=unit_l, matter_stress=matter_stress)
      else
        call stationary_response(at, m_mode, zero(1:3), unit_h, unit_l, equations, unit_velocity, unit_hh, unit_tt, &
          status, matter_stress=matter_stress)
      end if
    end subroutine unit_response

    subroutine trial_source(at, columns, status)
      type(stationary_point), intent(in) :: at
      real(wp), intent(out) :: columns(2,3)
      integer, intent(out) :: status
      real(wp) :: unit(3), hh, tt
      complex(wp) :: velocity(4), stress(4,4)
      integer :: term

      columns = 0._wp
      status = NEUTRAL_OK
      if (.not. at%fluid .and. at%density_response == 0._wp) return
      do term = 1, 3
        unit = 0._wp; unit(term) = 1._wp
        call stationary_response(at, m_mode, unit, zero, zero, velocity=velocity, h_uu=hh, trace_h=tt, &
          status=status, matter_stress=stress)
        if (status /= NEUTRAL_OK) return
        columns(:,term) = -selected(-8._wp*acos(-1._wp)*stress, .true.)
      end do
    end subroutine trial_source

    ! The rows of this response kind taken from the equations (interior: below the outer node).
    function selected(equations, interior) result(values)
      complex(wp), intent(in) :: equations(4,4)
      logical, intent(in) :: interior
      real(wp) :: values(nf)

      if (response_kind == 4) then
        values = [real(equations(1,1),wp),real(equations(2,3),wp),aimag(equations(3,4))]
        return
      end if
      values(1) = real(equations(1,1),wp)
      if (nf == 1) return
      values(2) = aimag(equations(1,2))
      if (response_kind == 1 .or. response_kind == 3) values(2) = real(equations(2,3),wp)
      if (response_kind == 3 .and. interior) values(2) = real(equations(2,2),wp)
    end function selected

    ! Surface rows per ray: at each product point the trial sources and the value-jet matter, per unit e+p (kind 2)
    ! and per unit density response (kind 1), the own nodal rows and matter of the rows; moments to the value and
    ! d_r jets (surface_matter) and the row corrections (surface_delta).
    subroutine surface_rows(status)
      integer, intent(out) :: status
      complex(wp), allocatable :: density(:,:,:), sources(:,:,:,:), matter(:,:,:,:,:), density_matter(:,:,:,:,:), &
        rows(:,:,:,:), nodal(:,:,:,:,:), delta(:,:,:,:), zeroth(:,:,:,:,:), first_moment(:,:,:,:,:), ones(:)
      complex(wp) :: stress(4,4), block(nf,nf,6), node_ones(n_s)
      real(wp), allocatable :: zero_phase(:)
      real(wp) :: node_phase(n_s), columns(2,3)
      integer :: ray, node, p, unit_field, lo, hi, first_point, last_point

      status = NEUTRAL_OK
      allocate(surface_delta(nf,nt,n_s,n_mu), surface_matter(nf,nf,6,n_s,n_mu))
      surface_delta = 0._wp; surface_matter = 0._wp
      node_ones = (1._wp, 0._wp); node_phase = 0._wp
      do ray = 1, n_mu
        lo = surface%first(ray); hi = surface%last(ray)
        if (hi < lo) cycle
        first_point = count(surface%ray < ray)+1; last_point = count(surface%ray <= ray)
        allocate(density(nf,nt,first_point:last_point), sources(nf,nt,0:0,first_point:last_point), &
          matter(nf,nf,1,0:0,first_point:last_point), density_matter(nf,nf,1,0:0,first_point:last_point), &
          ones(first_point:last_point), zero_phase(first_point:last_point), rows(nf,nt,0:0,lo:hi), &
          nodal(nf,nf,1,0:0,lo:hi))
        density = 0._wp; sources = 0._wp; rows = 0._wp; nodal = 0._wp
        ones = (1._wp, 0._wp); zero_phase = 0._wp
        do p = first_point, last_point
          if (response_kind == 0) then
            call trial_source(surface%unit(p), columns, status)
            if (status /= NEUTRAL_OK) return
            sources(:,:,0,p) = matmul(columns, surface%trials(:,:,p))
            call trial_source(surface%dry(p), columns, status)
            if (status /= NEUTRAL_OK) return
            density(:,:,p) = matmul(columns, surface%trials(:,:,p))
          end if
          do unit_field = 1, nf
            call unit_response(surface%unit(p), unit_field, 1, status=status, matter_stress=stress)
            if (status /= NEUTRAL_OK) return
            matter(:,unit_field,1,0,p) = selected(-8._wp*acos(-1._wp)*stress, .true.)
            call unit_response(surface%dry(p), unit_field, 1, status=status, matter_stress=stress)
            if (status /= NEUTRAL_OK) return
            density_matter(:,unit_field,1,0,p) = selected(-8._wp*acos(-1._wp)*stress, .true.)
          end do
        end do
        do node = lo, hi
          if (response_kind == 0) then
            call trial_source(points(node,ray), columns, status)
            if (status /= NEUTRAL_OK) return
            rows(:,:,0,node) = matmul(columns, trial_jets(1:3,node,ray,:))
          end if
          do unit_field = 1, nf
            call unit_response(points(node,ray), unit_field, 1, status=status, matter_stress=stress)
            if (status /= NEUTRAL_OK) return
            nodal(:,unit_field,1,0,node) = selected(-8._wp*acos(-1._wp)*stress, .true.)
          end do
        end do
        allocate(delta(nf,nt,lo:hi,0:0), zeroth(nf,nf,1,lo:hi,0:0), first_moment(nf,nf,1,lo:hi,0:0))
        call surface_moment_rows(surface%kernel, lo, hi, surface%first_weight(ray), surface%s, node_ones, node_phase, &
          surface%cell(first_point:last_point), surface%x(first_point:last_point), surface%w(:,:,first_point:last_point), &
          ones, zero_phase, density, sources, matter, rows, nodal, delta, zeroth, first_moment, density_matter)
        do node = lo, hi
          surface_delta(:,:,node,ray) = real(delta(:,:,node,0), wp)
          block = (0._wp, 0._wp)
          call add_surface_matter(block, zeroth(:,:,:,node,0), first_moment(:,:,:,node,0), &
            r_e/(1._wp-surface%s(node))**2)
          surface_matter(:,:,:,node,ray) = real(block, wp)
        end do
        deallocate(density, sources, matter, density_matter, ones, zero_phase, rows, nodal, delta, zeroth, first_moment)
      end do
    end subroutine surface_rows
  end subroutine solve_stationary_metric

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
    write(unit,'(A)') NONAXISYMMETRIC_TRIAL_BASIS
    write(unit,'(A,*(ES24.15,1X))') '# trial coefficients: ', result%mode%coefficients
    write(unit,'(A,6ES24.15)') '# hc, r_ratio, Omega, mass, baryon_mass, T/|W|: ', &
      result%hc, result%rep, result%Omega, result%model_mass, result%model_baryon_mass, result%kinetic_binding
    write(unit,'(2A)') '# surface = RMS_mu(Delta ln h)/RMS_mu(sqrt(U**2+(H/2)**2+X**2)), X = V.ell/varpi; ', &
      'reported only'
    write(unit,'(A,7ES24.15)') '# sigma, projected_null, linear, norm, continuity, surface, overlap: ', &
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
