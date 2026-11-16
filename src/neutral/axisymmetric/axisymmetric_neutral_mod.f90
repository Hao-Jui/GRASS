module axisymmetric_neutral_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, DS, s_gp, background_mu => mu, D_mu, D2_mu, angular_collocation, &
    COLLOCATION_UNI, active_theory, THEORY_GR, n_PT, s_pwr, solver_type, eos_file, r_ratio, r_e, Omega_e, &
    h_center, enthalpy_min, rho, gama, alpha, ww, enthalpy, omg, MB, KSCALE, C
  use neutral_result_mod, only: projected_mode, NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE, &
    NEUTRAL_DEGENERATE
  use ad_mod, only: dual, dual_var
  use eos_mod, only: pe_at_h, p_at_e_dual, n0_at_e
  use toolkit_mod, only: interp
  use regrid_mod, only: regrid_fields
  use lapack_interfaces_mod, only: dgesv, dgesvd, dggev
  use JFNK_mod, only: apply_jacobian_fd, solve_gmres, pack_relaxation_fields, relaxation_vector_size
  use spin_workspace_mod, only: target_rho, allocate_workspace, deallocate_workspace
  use rotation_solver_mod, only: evaluate_axisymmetric_equilibrium_residual
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry, circular_velocity
  use axisymmetric_fluid_rows_mod, only: evaluate_axisymmetric_fluid_rows, potential_variation_metric
  use trial_functions_mod, only: make_trial_functions
  use f_mode_continuation_mod, only: find_projected_mode
  use stationary_f_mode_mod, only: physical_mode, prepare_stationary_grid, surface_fitted_quadrature, field_jets
  implicit none
  private
  public :: axisymmetric_mode, solve_axisymmetric_neutral, scaled_angular_momentum_gradient, &
    displacement_trial_count, embed_displacement_coefficients, write_axisymmetric_mode, &
    VARIANT_DROPPED_ANGULAR_MOMENTUM, VARIANT_UNIFORM_ROTATION, M0_FD_EPS, M0_TRUE_RESIDUAL_TOL

  ! Discriminators only (the entry never passes them): Delta j dropped with a free uniform
  ! delta Omega and no paired row; delta Omega uniform with the total-J row replacing Delta j.
  integer, parameter :: VARIANT_DROPPED_ANGULAR_MOMENTUM = 1, VARIANT_UNIFORM_ROTATION = 2
  ! Central frozen-state tangent step (owner ruling 2026-11-15, records/neutral/m0_tangent.md) and
  ! the bar on the true metric-response residual: one decade above the tangent's own noise.
  real(wp), parameter :: M0_FD_EPS = 1.e-6_wp, M0_TRUE_RESIDUAL_TOL = 1.e-6_wp
  ! Nodes with H - H_min below this fraction of h_center - H_min carry no fluid perturbation
  ! (as radial_neutral_mod.f90:22): a central tangent step must not cross the enthalpy clamp.
  real(wp), parameter :: SURFACE_MARGIN = 1.e-6_wp
  ! Directions whose (b, Omega-hat) content is below this fraction of the largest are relabelings;
  ! round-off in the weakest kept direction is then <= eps/RANK_TOL**2 ~ 1e-4 of O(1).
  real(wp), parameter :: RANK_TOL = 1.e-6_wp
  ! Off-axis refusal of a vanishing angular-momentum gradient: rigid rotation gives 1.
  real(wp), parameter :: GRADIENT_TOL = 1.e-3_wp
  integer, parameter :: GMRES_RESTART = 30, GMRES_CYCLES = 4
  integer, parameter :: TO_POTENTIAL(4) = [2, 1, 3, 4]

  type local_maps
    real(wp) :: displacement(3,4) = 0._wp, metric(3,4) = 0._wp, fluid(3,3) = 0._wp, inverse(3,3) = 0._wp
    real(wp) :: inverse_fixed(2,2) = 0._wp, energy_metric(4) = 0._wp, energy_fluid(3) = 0._wp
    real(wp) :: n = 0._wp, h = 0._wp, ut = 0._wp, uphi = 0._wp, cs2 = 0._wp, energy = 0._wp, j = 0._wp
    real(wp) :: kappa_tilde = 0._wp, ell(2) = 0._wp
    logical :: active = .false.
  end type local_maps

  type, extends(physical_mode) :: axisymmetric_mode
    integer :: variant = 0, n_trials = 0, rank = 0, pinned_nodes = 0, crossing_nodes = 0
    integer :: gmres_iterations = 0, gmres_matvecs = 0
    real(wp) :: lowest(3) = huge(1._wp), implicit_residual = huge(1._wp), background_residual = huge(1._wp)
    real(wp) :: baryon_residual = huge(1._wp), angular_momentum_residual = huge(1._wp)
    real(wp) :: euler_band_residual = huge(1._wp), symmetry_defect = huge(1._wp), local_defect = huge(1._wp)
    real(wp) :: metric_symmetry_defect = huge(1._wp)
    real(wp) :: gradient_minimum = huge(1._wp), cylindrical_minimum = huge(1._wp)
    real(wp) :: variant_scalar = huge(1._wp)
    real(wp), allocatable :: ritz(:)
  end type axisymmetric_mode

contains

  pure integer function displacement_trial_count(j_max, k_max) result(n)
    integer, intent(in) :: j_max, k_max
    n = (j_max+1)*(2*k_max+1)+k_max
  end function displacement_trial_count

  ! Coefficients of the three trial families of make_trial_functions(0, j_max, k_max, ..., polar=)
  ! placed into the (j_new, k_new) layout.
  function embed_displacement_coefficients(c, j_max, k_max, j_new, k_new) result(e)
    real(wp), intent(in) :: c(:)
    integer, intent(in) :: j_max, k_max, j_new, k_new
    real(wp) :: e(displacement_trial_count(j_new, k_new))
    integer :: j, k
    e = 0._wp
    do k = 0, k_max
      do j = 0, j_max
        e(k*(j_new+1)+j+1) = c(k*(j_max+1)+j+1)
      end do
    end do
    do k = 1, k_max
      do j = 0, j_max
        e((j_new+1)*(k_new+1)+(k-1)*(j_new+1)+j+1) = c((j_max+1)*(k_max+1)+(k-1)*(j_max+1)+j+1)
      end do
      e((j_new+1)*(2*k_new+1)+k) = c((j_max+1)*(2*k_max+1)+k)
    end do
  end function embed_displacement_coefficients

  ! Rotating m=0 neutral residual of the converged uniform GR background in para_mod. Unknowns are
  ! the displacement trials; rows 3, 4, 7 of the shared fluid rows are solved pointwise for
  ! (delta n, delta h, delta Omega), the metric response per trial solves (J_m + J_f P) dpot = -J_f a
  ! with the central frozen-state tangent, and rows 5:6 are projected against the trials with
  ! weight beta in the energy form A = sum w [(dE + j dOm)_i b_j + dOm_i dj_j]. The residual is
  ! lambda of A y = lambda G y, G the metric-free part of A, on the branch overlapping the reference:
  ! previous coefficients, else the radial profile c_s^2 b(r) at radii r (2b solution), else trial 1.
  subroutine solve_axisymmetric_neutral(j_max, k_max, fd_eps, linear_tol, reference_coefficients, min_overlap, &
      result, variant, reference_radius, reference_profile)
    integer, intent(in) :: j_max, k_max
    real(wp), intent(in) :: fd_eps, linear_tol, reference_coefficients(:), min_overlap
    type(axisymmetric_mode), intent(out) :: result
    integer, intent(in), optional :: variant
    real(wp), intent(in), optional :: reference_radius(:), reference_profile(:)
    type(stationary_point) :: point
    type(local_maps), allocatable :: node_maps(:,:), quad_maps(:,:)
    real(wp), allocatable :: s(:), wm(:), ws(:), identity(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable :: Dt0(:,:), Dtt0(:,:), radial_scale(:), potentials(:,:,:,:)
    real(wp), allocatable :: nodes(:,:), node_jets(:,:,:,:), node_e(:,:), node_p(:,:), node_cs2(:,:)
    real(wp), allocatable :: node_volume(:,:), node_log_h(:,:)
    real(wp), allocatable :: x(:), fx(:), direction(:), jv(:), rhs(:), response(:,:), base_fields(:,:,:)
    real(wp), allocatable :: grid_jets(:,:,:,:), Dt_solver(:,:), Dtt_solver(:,:), jets(:,:,:)
    real(wp), allocatable :: zr(:,:,:), zt(:,:,:), dzr(:,:,:), dzt(:,:,:)
    real(wp), allocatable :: grid_xi(:,:,:,:), quad_xi(:,:,:,:), source(:,:,:), metric_q(:,:,:), regridded(:,:,:)
    real(wp), allocatable :: b(:,:), dj(:,:), eu(:,:), dom(:,:), f0(:,:), om0(:,:), weight(:), samples(:,:)
    real(wp), allocatable :: amat(:,:), gram(:,:), local_a(:,:), z(:,:), reference(:), hessenberg(:,:)
    real(wp), allocatable :: full_coefficients(:)
    real(wp) :: rr, sn, h_scale, eps_step, implicit, true_residual, rbar(SDIV)
    integer :: nb, nf, n_s, n_mu, nq, nt, nc, i, j, k, a, info, iterations, radial_reach, band, mode_variant
    integer :: status
    logical :: own_workspace

    nb = SDIV*MDIV
    mode_variant = 0
    if (present(variant)) mode_variant = variant
    result%variant = mode_variant
    result%j_max = j_max; result%k_max = k_max; result%m_mode = 0
    result%eos_name = eos_file
    result%mode%residual = ieee_value(1._wp, ieee_quiet_nan)
    result%status = NEUTRAL_BAD_INPUT
    result%message = 'Rotating m=0 neutral point requires GR, uniform rotation and a converged background'
    if (active_theory /= THEORY_GR .or. trim(solver_type) /= 'uniform') return
    if (n_PT /= 0 .or. s_pwr /= 1 .or. angular_collocation == COLLOCATION_UNI) return
    if (SDIV < 9 .or. MDIV < 5 .or. min(j_max, k_max) < 0 .or. max(j_max, k_max) > 16) return
    if (mode_variant < 0 .or. mode_variant > VARIANT_UNIFORM_ROTATION) return
    if (.not. all(ieee_is_finite([fd_eps, linear_tol, min_overlap, r_e, Omega_e, h_center]))) return
    if (fd_eps <= 0._wp .or. linear_tol <= 0._wp .or. min_overlap <= 0._wp .or. min_overlap > 1._wp) return
    if (.not. all(ieee_is_finite(reference_coefficients))) return
    nt = displacement_trial_count(j_max, k_max)
    if (size(reference_coefficients) /= 0 .and. size(reference_coefficients) /= nt) return
    ! shortcut: realistic tables are refused until the owner rules how their crust is handled
    ! (records/neutral/m0_radial.md check 2); lift by removing this name gate.
    result%message = 'm=0 neutral: only generated polytrope tables (neutral_N*); realistic EOS pending owner ruling'
    if (eos_file(1:min(9, len(eos_file))) /= 'neutral_N') return
    result%message = 'm=0 neutral: background must rotate (Omega_e > 0, |r_ratio-1| >= 1e-3)'
    if (Omega_e <= 0._wp .or. abs(r_ratio-1._wp) < 1.e-3_wp .or. r_e <= 0._wp) return
    result%message = 'm=0 neutral: non-finite background'
    if (.not. all(ieee_is_finite(rho)) .or. .not. all(ieee_is_finite(gama)) .or. .not. all(ieee_is_finite(alpha)) &
      .or. .not. all(ieee_is_finite(ww)) .or. .not. all(ieee_is_finite(enthalpy)) .or. &
      .not. all(ieee_is_finite(omg))) return
    if (present(reference_profile)) then
      if (.not. present(reference_radius)) return
      if (size(reference_radius) /= size(reference_profile) .or. size(reference_profile) < 3) return
      if (.not. all(ieee_is_finite(reference_profile)) .or. .not. all(ieee_is_finite(reference_radius))) return
    end if

    ! Background state, its residual and the stationary grid of the m>=2 solver (m=0 matrices).
    allocate(x(6*nb+1), fx(4*nb), direction(6*nb+1), jv(4*nb), rhs(4*nb))
    allocate(base_fields(SDIV,MDIV,6))
    base_fields(:,:,1) = rho; base_fields(:,:,2) = gama; base_fields(:,:,3) = alpha
    base_fields(:,:,4) = ww; base_fields(:,:,5) = enthalpy; base_fields(:,:,6) = omg
    call pack_relaxation_fields(base_fields, x(1:size(x)-1))
    x(size(x)) = r_e
    own_workspace = .not. allocated(target_rho)
    if (own_workspace) call allocate_workspace
    call evaluate_axisymmetric_equilibrium_residual(x, fx)
    result%background_residual = maxval(abs(fx))/maxval(abs(x(1:4*nb)))
    n_s = SDIV; n_mu = MDIV-1
    call prepare_stationary_grid(0, n_s, n_mu, s, result, wm, ws, identity, Dr, Drr, Dt, Dtt, Dt0, Dtt0, &
      radial_scale, potentials, radial_reach, band)
    call surface_fitted_quadrature(s, result%mu, wm, potentials, nodes, node_jets, node_e, node_p, node_cs2, &
      node_volume, node_log_h)
    nq = (n_s+1)*n_mu

    ! Local maps on the solver grid (off axis and centre) from solver-grid background jets.
    allocate(Dt_solver(MDIV,MDIV), Dtt_solver(MDIV,MDIV), grid_jets(4,6,SDIV,MDIV), node_maps(SDIV,MDIV))
    do j = 1, MDIV
      sn = sqrt(max(0._wp, 1._wp-background_mu(j)**2))
      Dt_solver(j,:) = -sn*D_mu(j,:)
      Dtt_solver(j,:) = sn**2*D2_mu(j,:)-background_mu(j)*D_mu(j,:)
    end do
    do a = 1, 4
      call field_jets(base_fields(:,:,TO_POTENTIAL(a)), Dr, Drr, Dt_solver, Dtt_solver, jets)
      grid_jets(a,:,:,:) = jets
    end do
    h_scale = SURFACE_MARGIN*(h_center-enthalpy_min)
    result%status = NEUTRAL_LINEAR_FAILURE
    result%message = 'm=0 neutral: local fluid rows failed on the solver grid'
    do j = 1, MDIV-1
      do i = 2, SDIV-1
        if (enthalpy(i,j) <= enthalpy_min) cycle
        if (enthalpy(i,j)-enthalpy_min <= h_scale) then
          result%pinned_nodes = result%pinned_nodes+1
          cycle
        end if
        rr = r_e*s_gp(i)/(1._wp-s_gp(i))
        call prepare_point_geometry(rr, background_mu(j), grid_jets(:,:,i,j), point)
        call prepare_local_maps(point, enthalpy(i,j), node_maps(i,j), status)
        if (status /= NEUTRAL_OK) return
      end do
    end do
    if (enthalpy(1,MDIV) <= enthalpy_min+h_scale) return
    rbar = s_gp/(1._wp-s_gp)
    call make_trial_functions(0, j_max, k_max, rbar, background_mu, zr, status, zt, dzr, dzt)
    if (status /= NEUTRAL_OK) return
    allocate(grid_xi(4,SDIV,MDIV,nt))
    grid_xi(1,:,:,:) = r_e*zr; grid_xi(2,:,:,:) = zt; grid_xi(3,:,:,:) = dzr; grid_xi(4,:,:,:) = dzt

    ! Local maps at the surface-fitted quadrature nodes (EOS at the first-integral enthalpy).
    allocate(quad_maps(n_s+1,n_mu), quad_xi(4,n_s+1,n_mu,nt), weight(nq))
    weight = 0._wp
    do j = 1, n_mu
      do i = 1, n_s+1
        rr = r_e*nodes(i,j)/(1._wp-nodes(i,j))
        call prepare_point_geometry(rr, result%mu(j), node_jets(:,:,i,j), point)
        call prepare_local_maps(point, node_log_h(i,j), quad_maps(i,j), status)
        ! The vacuum surface node only feeds the Delta ln h diagnostic, so its inactive map is omitted.
        if (status /= NEUTRAL_OK .and. i == n_s+1) cycle
        if (status /= NEUTRAL_OK) then
          result%message = 'm=0 neutral: local fluid rows failed at a quadrature node'
          return
        end if
        if (i <= n_s) weight(i+(j-1)*(n_s+1)) = node_volume(i,j)*quad_maps(i,j)%n*quad_maps(i,j)%ut
      end do
      call make_trial_functions(0, j_max, k_max, nodes(:,j)/(1._wp-nodes(:,j)), result%mu(j:j), zr, status, &
        zt, dzr, dzt)
      if (status /= NEUTRAL_OK) return
      quad_xi(1,:,j,:) = r_e*zr(:,1,:); quad_xi(2,:,j,:) = zt(:,1,:)
      quad_xi(3,:,j,:) = dzr(:,1,:); quad_xi(4,:,j,:) = dzt(:,1,:)
    end do
    call angular_momentum_guard()
    result%status = NEUTRAL_BAD_INPUT
    result%message = 'm=0 neutral: angular-momentum gradient vanishes or turns over off the axis'
    if (result%gradient_minimum <= GRADIENT_TOL .or. result%cylindrical_minimum <= 0._wp) return

    ! Columns: displacement trials, plus the uniform delta Omega column in the variants.
    nc = nt
    if (mode_variant /= 0) nc = nt+1
    allocate(response(4*nb,nc), source(2,nb,nc))
    result%n_trials = nt
    result%implicit_residual = 0._wp
    result%metric_residual = 0._wp
    do k = 1, nc
      call fluid_source(k, source(:,:,k))
      direction = 0._wp
      direction(4*nb+1:5*nb) = source(1,:,k)
      direction(5*nb+1:6*nb) = source(2,:,k)
      call count_crossings(direction)
      call apply_jacobian_fd(x, fx, direction, evaluate_axisymmetric_equilibrium_residual, fd_eps, jv, status, &
        central=.true.)
      result%status = NEUTRAL_LINEAR_FAILURE
      result%message = 'm=0 neutral: frozen-state tangent refused a fluid direction'
      if (status /= 0) then
        call release()
        return
      end if
      rhs = -jv
      response(:,k) = 0._wp
      if (norm2(rhs) > 0._wp) then
        call solve_gmres(metric_operator, rhs, response(:,k), GMRES_RESTART, GMRES_CYCLES, linear_tol*norm2(rhs), &
          info, iterations, implicit, hessenberg)
        result%gmres_iterations = max(result%gmres_iterations, iterations)
        result%gmres_matvecs = result%gmres_matvecs+iterations+2
        result%implicit_residual = max(result%implicit_residual, implicit/norm2(rhs))
        if (info /= 0) then
          result%message = 'm=0 neutral: metric response did not converge (Ritz values recorded)'
          call record_ritz()
          call release()
          return
        end if
        call metric_operator(response(:,k), jv)
        true_residual = norm2(jv-rhs)/norm2(rhs)
        result%metric_residual = max(result%metric_residual, true_residual)
      end if
    end do
    call release()

    ! Responses at the quadrature nodes and the projected matrices.
    allocate(metric_q(4,nq,nc), b(nq,nc), dj(nq,nc), eu(nq,nc), dom(nq,nc), f0(nq,nc), om0(nq,nc))
    do k = 1, nc
      call regrid_fields(reshape(response(:,k), [4,SDIV,MDIV], order=[2,3,1]), s_gp, background_mu, s, result%mu, &
        2, regridded)
      do j = 1, n_mu
        do i = 1, n_s+1
          do a = 1, 4
            call interp(s, regridded(a,:,j), n_s, nodes(i,j), metric_q(a,i+(j-1)*(n_s+1),k))
          end do
        end do
      end do
      call quadrature_response(k)
    end do
    allocate(samples(2*nq,nc), amat(nt+merge(1, 0, mode_variant == VARIANT_UNIFORM_ROTATION),nc))
    do j = 1, n_mu
      do i = 1, n_s+1
        a = i+(j-1)*(n_s+1)
        samples(a,:) = sqrt(quad_maps(i,j)%energy*quad_maps(i,j)%cs2)*b(a,:)
        samples(nq+a,:) = sqrt(quad_maps(i,j)%kappa_tilde)*om0(a,:)
      end do
    end do
    amat(1:nt,:) = matmul(transpose(spread(weight, 2, nt)*b(:,1:nt)), eu)+ &
      matmul(transpose(spread(weight, 2, nt)*dj(:,1:nt)), dom)
    if (mode_variant == VARIANT_UNIFORM_ROTATION) amat(nt+1,:) = total_angular_momentum()
    local_a = matmul(transpose(spread(weight, 2, nt)*b(:,1:nt)), spread(quad_energy(), 2, nc)*f0)+ &
      matmul(transpose(spread(weight, 2, nt)*dj(:,1:nt)), om0)
    gram = matmul(transpose(samples), spread([weight, weight], 2, nc)*samples)
    result%local_defect = sqrt(sum((gram(1:nt,1:nt)-local_a(:,1:nt))**2))/sqrt(sum(gram(1:nt,1:nt)**2))
    call whiten(samples, [weight, weight], z)
    result%rank = size(z,2)
    result%status = NEUTRAL_DEGENERATE
    result%message = 'm=0 neutral: empty space after removing relabelings'
    if (result%rank == 0) return
    if (mode_variant == VARIANT_DROPPED_ANGULAR_MOMENTUM) then
      call rectangular_scalar()
      return
    end if
    allocate(reference(2*nq))
    call build_reference()
    amat = matmul(transpose(z(1:size(amat,1),:)), matmul(amat, z))
    ! The whitened Gram from the whitened samples, as find_projected_mode re-forms it.
    samples = matmul(samples, z)
    gram = matmul(transpose(samples), spread([weight, weight], 2, size(z,2))*samples)
    gram = 0.5_wp*(gram+transpose(gram))
    result%symmetry_defect = sqrt(sum((amat-transpose(amat))**2))/sqrt(sum(amat**2))
    result%metric_symmetry_defect = sqrt(sum((amat-gram-transpose(amat-gram))**2))/sqrt(sum((amat-gram)**2))
    call find_projected_mode(amat, gram, samples, [weight, weight], reference, min_overlap, result%mode)
    result%status = result%mode%status
    result%message = 'm=0 neutral: projected mode not identified (branch lost, degenerate or complex)'
    if (result%status /= NEUTRAL_OK) then
      result%mode%residual = ieee_value(1._wp, ieee_quiet_nan)
      return
    end if
    ! Through a temporary, as find_projected_mode does: the lhs changes size and aliases the rhs.
    allocate(full_coefficients(size(z,1)))
    full_coefficients = matmul(z, result%mode%coefficients)
    call move_alloc(full_coefficients, result%mode%coefficients)
    call lowest_values()
    if (mode_variant == 0) call physical_defects()
    result%status = NEUTRAL_LINEAR_FAILURE
    result%message = 'm=0 neutral: non-finite residual or defect'
    if (.not. all(ieee_is_finite([result%mode%residual, result%metric_residual, result%baryon_residual, &
      result%angular_momentum_residual, result%continuity_residual, result%surface_residual]))) return
    result%hc = h_center; result%rep = r_ratio; result%Omega = Omega_e
    result%message = 'm=0 displacement energy-form candidate; identify branch by continuation'
    result%status = NEUTRAL_OK

  contains

    subroutine release()
      if (own_workspace .and. allocated(target_rho)) call deallocate_workspace
      own_workspace = .false.
    end subroutine release

    ! Fluid perturbation (delta H, delta Omega) of column k on the solver grid at zero metric response.
    subroutine fluid_source(k, values)
      integer, intent(in) :: k
      real(wp), intent(out) :: values(2,nb)
      real(wp) :: u(3), c(3), field(SDIV,MDIV,2)
      integer :: ii, jj
      field = 0._wp
      do jj = 1, MDIV-1
        do ii = 2, SDIV-1
          if (.not. node_maps(ii,jj)%active) cycle
          if (k <= nt) then
            c = matmul(node_maps(ii,jj)%displacement, grid_xi(:,ii,jj,k))
            call local_response(node_maps(ii,jj), c, 0._wp, u)
          else
            call local_response(node_maps(ii,jj), [0._wp, 0._wp, 0._wp], 1._wp, u)
          end if
          field(ii,jj,:) = [u(2)/node_maps(ii,jj)%h, u(3)]
        end do
      end do
      call fill_axis_and_centre(field)
      values(1,:) = reshape(field(:,:,1), [nb]); values(2,:) = reshape(field(:,:,2), [nb])
    end subroutine fluid_source

    ! (J_m + J_f P) v: one central tangent on [v; P v; 0].
    subroutine metric_operator(v, av)
      real(wp), intent(in) :: v(:)
      real(wp), intent(out) :: av(:)
      real(wp) :: u(3), c(3), dp(4), field(SDIV,MDIV,2)
      integer :: ii, jj, idx, tangent_status
      field = 0._wp
      do jj = 1, MDIV-1
        do ii = 2, SDIV-1
          if (.not. node_maps(ii,jj)%active) cycle
          idx = ii+(jj-1)*SDIV
          dp(TO_POTENTIAL) = v([idx, nb+idx, 2*nb+idx, 3*nb+idx])
          c = matmul(node_maps(ii,jj)%metric, dp)
          call local_response(node_maps(ii,jj), c, 0._wp, u)
          field(ii,jj,:) = [u(2)/node_maps(ii,jj)%h, u(3)]
        end do
      end do
      call fill_axis_and_centre(field)
      direction(1:4*nb) = v
      direction(4*nb+1:5*nb) = reshape(field(:,:,1), [nb])
      direction(5*nb+1:6*nb) = reshape(field(:,:,2), [nb])
      direction(size(direction)) = 0._wp
      call apply_jacobian_fd(x, fx, direction, evaluate_axisymmetric_equilibrium_residual, fd_eps, av, &
        tangent_status, central=.true.)
    end subroutine metric_operator

    ! Production: rows 3, 4, 7 for (delta n, delta h, delta Omega). Variants: rows 3, 7 with
    ! delta Omega prescribed (zero for displacement columns, one for the uniform column).
    subroutine local_response(maps, c, prescribed, u)
      type(local_maps), intent(in) :: maps
      real(wp), intent(in) :: c(3), prescribed
      real(wp), intent(out) :: u(3)
      if (mode_variant == 0) then
        u = -matmul(maps%inverse, c)
      else
        u(3) = prescribed
        u(1:2) = -matmul(maps%inverse_fixed, c([1,3])+maps%fluid([1,3],3)*prescribed)
      end if
    end subroutine local_response

    ! Pole and centre values by quadratic extrapolation from the three nearest regular nodes.
    subroutine fill_axis_and_centre(field)
      real(wp), intent(inout) :: field(:,:,:)
      integer :: ii, jj
      do ii = 2, SDIV-1
        if (enthalpy(ii,MDIV)-enthalpy_min <= h_scale) cycle
        field(ii,MDIV,:) = lagrange3(1._wp, background_mu(MDIV-1:MDIV-3:-1), field(ii,MDIV-1:MDIV-3:-1,:))
      end do
      do jj = 1, MDIV
        field(1,jj,:) = lagrange3(0._wp, s_gp(2:4), field(2:4,jj,:))
      end do
    end subroutine fill_axis_and_centre

    subroutine count_crossings(dir)
      real(wp), intent(in) :: dir(:)
      integer :: ii
      eps_step = fd_eps*max(1._wp, norm2(x))/max(norm2(dir), tiny(1._wp))
      do ii = 1, nb
        if (x(4*nb+ii) <= enthalpy_min) cycle
        if (eps_step*abs(dir(4*nb+ii)) >= x(4*nb+ii)-enthalpy_min) result%crossing_nodes = result%crossing_nodes+1
      end do
    end subroutine count_crossings

    subroutine record_ritz()
      real(wp), allocatable :: hh(:,:), bb(:,:), ar(:), ai(:), be(:), work(:)
      real(wp) :: unused(1,1)
      integer :: m, lapack_info, col
      if (.not. allocated(hessenberg)) return
      m = size(hessenberg,2)
      allocate(hh(m,m), bb(m,m), ar(m), ai(m), be(m), work(8*m))
      hh = hessenberg(1:m,1:m)
      bb = 0._wp
      do col = 1, m
        bb(col,col) = 1._wp
      end do
      call dggev('N', 'N', m, hh, m, bb, m, ar, ai, be, unused, 1, unused, 1, work, size(work), lapack_info)
      if (lapack_info == 0) then
        result%ritz = sqrt((ar/be)**2+(ai/be)**2)
      else
        result%ritz = [ieee_value(1._wp, ieee_quiet_nan)]
      end if
    end subroutine record_ritz

    ! Quadrature-node responses of column k: tests (b, delta j) from the displacement alone,
    ! responses (E U = dE + j dOm, delta Omega) with the metric, metric-free (f, Omega-hat).
    subroutine quadrature_response(k)
      integer, intent(in) :: k
      real(wp) :: c(3), cx(3), u(3), dp(4)
      integer :: ii, jj, idx
      do jj = 1, n_mu
        do ii = 1, n_s+1
          idx = ii+(jj-1)*(n_s+1)
          associate(maps => quad_maps(ii,jj))
            if (.not. maps%active) then
              b(idx,k) = 0._wp; dj(idx,k) = 0._wp; f0(idx,k) = 0._wp; om0(idx,k) = 0._wp
              dom(idx,k) = 0._wp; eu(idx,k) = 0._wp
              cycle
            end if
            cx = 0._wp
            if (k <= nt) cx = matmul(maps%displacement, quad_xi(:,ii,jj,k))
            b(idx,k) = -cx(1)/maps%n
            dj(idx,k) = -cx(2)
            call local_response(maps, cx, merge(0._wp, 1._wp, k <= nt), u)
            f0(idx,k) = u(2)/maps%h
            om0(idx,k) = u(3)
            dp(TO_POTENTIAL) = metric_q(:,idx,k)
            c = cx+matmul(maps%metric, dp)
            call local_response(maps, c, merge(0._wp, 1._wp, k <= nt), u)
            dom(idx,k) = u(3)
            eu(idx,k) = dot_product(maps%energy_metric, dp)+dot_product(maps%energy_fluid, u)+maps%j*u(3)
          end associate
        end do
      end do
    end subroutine quadrature_response

    function quad_energy() result(values)
      real(wp) :: values(nq)
      integer :: ii, jj
      do jj = 1, n_mu
        do ii = 1, n_s+1
          values(ii+(jj-1)*(n_s+1)) = quad_maps(ii,jj)%energy
        end do
      end do
    end function quad_energy

    ! Total Lagrangian angular-momentum change sum w (delta j + xi.grad j) of each column.
    function total_angular_momentum() result(row)
      real(wp) :: row(nc), u(3), c(3), cx(3), dp(4)
      integer :: ii, jj, idx, kk
      row = 0._wp
      do kk = 1, nc
        do jj = 1, n_mu
          do ii = 1, n_s
            idx = ii+(jj-1)*(n_s+1)
            associate(maps => quad_maps(ii,jj))
              cx = 0._wp
              if (kk <= nt) cx = matmul(maps%displacement, quad_xi(:,ii,jj,kk))
              dp(TO_POTENTIAL) = metric_q(:,idx,kk)
              c = cx+matmul(maps%metric, dp)
              call local_response(maps, c, merge(0._wp, 1._wp, kk <= nt), u)
              row(kk) = row(kk)+weight(idx)*(c(2)+dot_product(maps%fluid(2,:), u))
            end associate
          end do
        end do
      end do
    end function total_angular_momentum

    ! Orthonormal basis z of the weighted sample range: relabelings (negligible content) removed.
    subroutine whiten(values, w, basis)
      real(wp), intent(in) :: values(:,:), w(:)
      real(wp), allocatable, intent(out) :: basis(:,:)
      real(wp), allocatable :: sw(:,:), sigma(:), vt(:,:), work(:)
      real(wp) :: unused(1,1)
      integer :: m, n, r, lapack_info, col
      m = size(values,1); n = size(values,2)
      allocate(sw(m,n), sigma(n), vt(n,n), work(1))
      sw = spread(sqrt(w), 2, n)*values
      call dgesvd('N', 'A', m, n, sw, m, sigma, unused, 1, vt, n, work, -1, lapack_info)
      r = int(work(1)); deallocate(work); allocate(work(r))
      call dgesvd('N', 'A', m, n, sw, m, sigma, unused, 1, vt, n, work, size(work), lapack_info)
      if (lapack_info /= 0 .or. .not. all(ieee_is_finite(sigma))) then
        allocate(basis(n,0)); return
      end if
      r = count(sigma > RANK_TOL*sigma(1))
      allocate(basis(n,r))
      do col = 1, r
        basis(:,col) = vt(col,:)/sigma(col)
      end do
    end subroutine whiten

    subroutine build_reference()
      real(wp) :: rq, bq
      integer :: ii, jj, idx, n_ref
      if (size(reference_coefficients) == nt) then
        reference = matmul(samples(:,1:nt), reference_coefficients)
      else if (present(reference_profile)) then
        reference = 0._wp
        n_ref = size(reference_profile)
        do jj = 1, n_mu
          do ii = 1, n_s+1
            idx = ii+(jj-1)*(n_s+1)
            rq = min(r_e*nodes(ii,jj)/(1._wp-nodes(ii,jj)), reference_radius(n_ref))
            bq = lagrange_profile(rq)
            if (quad_maps(ii,jj)%active) reference(idx) = sqrt(quad_maps(ii,jj)%energy/quad_maps(ii,jj)%cs2)*bq
          end do
        end do
      else
        reference = samples(:,1)
      end if
    end subroutine build_reference

    real(wp) function lagrange_profile(rq)
      real(wp), intent(in) :: rq
      integer :: lo, n_ref
      n_ref = size(reference_radius)
      lo = 1
      do while (lo < n_ref-2 .and. reference_radius(lo+1) < rq)
        lo = lo+1
      end do
      lo = min(lo, n_ref-2)
      lagrange_profile = sum(lagrange_weights(rq, reference_radius(lo:lo+2))*reference_profile(lo:lo+2))
    end function lagrange_profile

    subroutine lowest_values()
      real(wp), allocatable :: v(:)
      integer :: kk
      v = pack(result%mode%candidate_values, ieee_is_finite(result%mode%candidate_values) .and. &
        result%mode%candidate_values /= huge(1._wp))
      result%lowest = huge(1._wp)
      do kk = 1, min(3, size(v))
        result%lowest(kk) = minval(v)
        v(minloc(v, 1)) = huge(1._wp)
      end do
    end subroutine lowest_values

    ! Variant 1: normalised defect |R v|/|R|_F of the null vector v of the whitened N x (N+1) rows.
    subroutine rectangular_scalar()
      real(wp), allocatable :: rect(:,:), sigma(:), vt(:,:), work(:), zz(:,:), cols(:,:)
      real(wp) :: unused(1,1)
      integer :: m, n, lapack_info, lwork
      ! Displacement rows and columns whitened by their own samples; the uniform column normalised.
      call whiten(samples(:,1:nt), [weight, weight], zz)
      allocate(cols(nt,size(zz,2)+1))
      cols(:,1:size(zz,2)) = matmul(amat(1:nt,1:nt), zz)
      cols(:,size(zz,2)+1) = amat(1:nt,nc)/norm2(amat(1:nt,nc))*sqrt(sum(cols(:,1:size(zz,2))**2)/size(zz,2))
      rect = matmul(transpose(zz), cols)
      m = size(rect,1); n = size(rect,2)
      allocate(sigma(min(m,n)), vt(n,n), work(1))
      result%variant_scalar = sqrt(sum(rect**2))
      call dgesvd('N', 'A', m, n, rect, m, sigma, unused, 1, vt, n, work, -1, lapack_info)
      lwork = int(work(1)); deallocate(work); allocate(work(lwork))
      call dgesvd('N', 'A', m, n, rect, m, sigma, unused, 1, vt, n, work, size(work), lapack_info)
      result%status = NEUTRAL_LINEAR_FAILURE
      if (lapack_info /= 0 .or. n <= m) return
      rect = matmul(transpose(zz), cols)
      result%variant_scalar = norm2(matmul(rect, vt(n,:)))/result%variant_scalar
      result%mode%residual = result%variant_scalar
      result%status = NEUTRAL_OK
    end subroutine rectangular_scalar

    subroutine angular_momentum_guard()
      real(wp) :: scaled, cylindrical
      integer :: ii, jj
      result%gradient_minimum = huge(1._wp)
      result%cylindrical_minimum = huge(1._wp)
      do jj = 1, n_mu
        do ii = 1, n_s
          associate(maps => quad_maps(ii,jj))
            rr = r_e*nodes(ii,jj)/(1._wp-nodes(ii,jj))
            call prepare_point_geometry(rr, result%mu(jj), node_jets(:,:,ii,jj), point)
            call scaled_angular_momentum_gradient(point, maps%j, maps%displacement(2,1:2), scaled, cylindrical)
            result%gradient_minimum = min(result%gradient_minimum, scaled)
            result%cylindrical_minimum = min(result%cylindrical_minimum, cylindrical)
          end associate
        end do
      end do
    end subroutine angular_momentum_guard

    ! Row defects of the reconstructed mode: baryon and Delta j pointwise (solved locally),
    ! Euler rows 5:6 from gridded jets (beta-weighted, interior and the four-node surface band),
    ! and Delta ln h on the surface nodes.
    subroutine physical_defects()
      real(wp), allocatable :: grid_f(:,:,:), gl(:,:,:), fj(:,:,:,:), xi(:,:), pot(:,:)
      real(wp) :: u(3), c(3), cx(3), dp(4), terms(3), defect(2), term_e(2), term_o(2)
      real(wp) :: sum_d(2), sum_e(2), sum_o(2), sum_f(2), surf_num, surf_den, fq, dpj(4,3), term_f(2)
      complex(wp) :: rows(7), rows_e(7), rows_o(7), hm(4,4), dhm(4,4,4), fluid(7,3)
      integer :: ii, jj, idx, kk, aa, row_status
      allocate(grid_f(SDIV,MDIV,6), xi(4,nq), pot(4,nq))
      grid_f = 0._wp
      do kk = 1, nt
        grid_f(:,:,1) = grid_f(:,:,1)+result%mode%coefficients(kk)*reshape(source(1,:,kk), [SDIV,MDIV])
        grid_f(:,:,2) = grid_f(:,:,2)+result%mode%coefficients(kk)*reshape(source(2,:,kk), [SDIV,MDIV])
        do aa = 1, 4
          grid_f(:,:,2+aa) = grid_f(:,:,2+aa)+result%mode%coefficients(kk)* &
            reshape(response((aa-1)*nb+1:aa*nb,kk), [SDIV,MDIV])
        end do
      end do
      ! Fluid fields of the mode on the solver grid: source plus the local metric-induced part.
      call add_metric_part(grid_f)
      call regrid_fields(reshape(grid_f, [6,SDIV,MDIV], order=[2,3,1]), s_gp, background_mu, s, result%mu, 2, gl)
      allocate(fj(6,6,n_s+1,n_mu))
      do aa = 1, 6
        call field_jets(gl(aa,:,:), Dr, Drr, Dt0, Dtt0, jets)
        do jj = 1, n_mu
          do ii = 1, n_s+1
            do kk = 1, 6
              call interp(s, jets(kk,:,jj), n_s, nodes(ii,jj), fj(aa,kk,ii,jj))
            end do
          end do
        end do
      end do
      xi = 0._wp; pot = 0._wp
      do kk = 1, nt
        do jj = 1, n_mu
          do ii = 1, n_s+1
            idx = ii+(jj-1)*(n_s+1)
            xi(:,idx) = xi(:,idx)+result%mode%coefficients(kk)*quad_xi(:,ii,jj,kk)
            pot(:,idx) = pot(:,idx)+result%mode%coefficients(kk)*metric_q(:,idx,kk)
          end do
        end do
      end do
      result%baryon_residual = 0._wp; result%angular_momentum_residual = 0._wp
      sum_d = 0._wp; sum_e = 0._wp; sum_o = 0._wp; sum_f = 0._wp
      surf_num = 0._wp; surf_den = 0._wp
      do jj = 1, n_mu
        do ii = 1, n_s+1
          idx = ii+(jj-1)*(n_s+1)
          if (.not. quad_maps(ii,jj)%active) cycle
          associate(maps => quad_maps(ii,jj))
            dp(TO_POTENTIAL) = pot(:,idx)
            cx = matmul(maps%displacement, xi(:,idx))
            c = cx+matmul(maps%metric, dp)
            call local_response(maps, c, 0._wp, u)
            rr = r_e*nodes(ii,jj)/(1._wp-nodes(ii,jj))
            call prepare_point_geometry(rr, result%mu(jj), node_jets(:,:,ii,jj), point)
            dpj = 0._wp
            do aa = 1, 4
              dpj(TO_POTENTIAL(aa),:) = fj(2+aa,1:3,ii,jj)
            end do
            dpj(:,1) = dp
            call potential_variation_metric(point, dpj, hm, dhm)
            fluid = 0._wp
            fluid(1,1) = xi(1,idx); fluid(2,1) = xi(2,idx); fluid(1,2) = xi(3,idx); fluid(2,3) = xi(4,idx)
            fluid(5,1) = u(3); fluid(5,2:3) = fj(2,2:3,ii,jj)
            fluid(6,1) = u(1); fluid(7,1) = u(2)
            fq = u(2)/maps%h
            fluid(7,2:3) = maps%h*(fj(1,2:3,ii,jj)+fq*maps%ell)
            call evaluate_axisymmetric_fluid_rows(point, background_of(maps), maps%cs2, (0._wp, 0._wp), hm, dhm, &
              fluid, rows, row_status)
            if (row_status /= NEUTRAL_OK) cycle
            terms = abs(cx)+abs(matmul(maps%metric, dp))+abs(matmul(maps%fluid, u))
            result%baryon_residual = max(result%baryon_residual, abs(real(rows(3),wp))/max(terms(1), tiny(1._wp)))
            result%angular_momentum_residual = max(result%angular_momentum_residual, &
              abs(real(rows(4),wp))/max(terms(2), tiny(1._wp)))
            if (ii > n_s) then
              surf_num = surf_num+wm(jj)*(fq+dot_product(xi(1:2,idx), maps%ell))**2
              surf_den = surf_den+wm(jj)*(fq**2+dot_product(xi(1:2,idx), maps%ell)**2)
              cycle
            end if
            ! Terms of rows 5:6 = E (d f - d H/2 - dOm d F): the delta h inputs alone, the delta Omega
            ! inputs alone, and the metric remainder (three cancelling terms, as the m>=2 continuity).
            hm = 0._wp; dhm = 0._wp
            fluid(1:6,:) = 0._wp
            call evaluate_axisymmetric_fluid_rows(point, background_of(maps), maps%cs2, (0._wp, 0._wp), hm, dhm, &
              fluid, rows_e, row_status)
            term_f = abs(real(rows_e(5:6),wp))
            fluid(7,:) = 0._wp
            fluid(5,1) = u(3); fluid(5,2:3) = fj(2,2:3,ii,jj)
            call evaluate_axisymmetric_fluid_rows(point, background_of(maps), maps%cs2, (0._wp, 0._wp), hm, dhm, &
              fluid, rows_o, row_status)
            defect = abs(real(rows(5:6),wp))
            term_o = abs(real(rows_o(5:6),wp))
            term_e = abs(real(rows(5:6)-rows_e(5:6)-rows_o(5:6),wp))
            ! Band: within four radial grid spacings of the surface node.
            kk = merge(2, 1, nodes(n_s+1,jj)-nodes(ii,jj) < 4._wp*DS)
            sum_d(kk) = sum_d(kk)+weight(idx)*sum(defect**2)
            sum_e(kk) = sum_e(kk)+weight(idx)*sum(term_e**2)
            sum_o(kk) = sum_o(kk)+weight(idx)*sum(term_o**2)
            sum_f(kk) = sum_f(kk)+weight(idx)*sum(term_f**2)
          end associate
        end do
      end do
      result%continuity_residual = sqrt(sum_d(1))/max(sqrt(sum_e(1))+sqrt(sum_o(1))+sqrt(sum_f(1)), tiny(1._wp))
      result%euler_band_residual = sqrt(sum_d(2))/max(sqrt(sum_e(2))+sqrt(sum_o(2))+sqrt(sum_f(2)), tiny(1._wp))
      result%euler_residual = max(result%baryon_residual, result%angular_momentum_residual)
      result%surface_residual = sqrt(surf_num/max(surf_den, tiny(1._wp)))
      result%normalization_residual = 0._wp
    end subroutine physical_defects

    subroutine add_metric_part(field)
      real(wp), intent(inout) :: field(:,:,:)
      real(wp) :: u(3), dp(4), extra(SDIV,MDIV,2)
      integer :: ii, jj
      extra = 0._wp
      do jj = 1, MDIV-1
        do ii = 2, SDIV-1
          if (.not. node_maps(ii,jj)%active) cycle
          dp(TO_POTENTIAL) = field(ii,jj,3:6)
          call local_response(node_maps(ii,jj), matmul(node_maps(ii,jj)%metric, dp), 0._wp, u)
          extra(ii,jj,:) = [u(2)/node_maps(ii,jj)%h, u(3)]
        end do
      end do
      call fill_axis_and_centre(extra)
      field(:,:,1:2) = field(:,:,1:2)+extra
    end subroutine add_metric_part

  end subroutine solve_axisymmetric_neutral

  function background_of(maps) result(background)
    type(local_maps), intent(in) :: maps
    real(wp) :: background(3,3)
    background = 0._wp
    background(1,:) = [maps%n, maps%n/maps%cs2*maps%ell(1), maps%n/maps%cs2*maps%ell(2)]
    background(2,:) = [maps%h, maps%h*maps%ell(1), maps%h*maps%ell(2)]
    background(3,1) = Omega_e
  end function background_of

  ! Linear maps of rows 3, 4, 7 (and delta E) at one point of the uniform background with stored or
  ! first-integral log enthalpy log_h: grad H = grad ln u^t, grad n = (n/cs2) grad H. Columns:
  ! displacement jets (xi^r, xi^theta, d_r xi^r, d_theta xi^theta), potential values (gamma, rho,
  ! tau, omega), fluid (delta n, delta h, delta Omega).
  subroutine prepare_local_maps(point, log_h, maps, status)
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: log_h
    type(local_maps), intent(out) :: maps
    integer, intent(out) :: status
    type(dual) :: pressure_dual
    real(wp) :: pres, ep, norm_u, u(4), uc(4), grad_log_ut(4), dpot(4,3), scaled(3,3), rhs(3,3), row_w(3), col_w(3)
    complex(wp) :: rows(7), fluid(7,3), hm(4,4), dhm(4,4,4), zero_h(4,4), zero_dh(4,4,4), energy
    integer :: k, pivots(3), info

    status = NEUTRAL_BAD_INPUT
    call pe_at_h(max(log_h, enthalpy_min), pres, ep)
    pressure_dual = p_at_e_dual(dual_var(ep))
    maps%cs2 = pressure_dual%der
    maps%n = n0_at_e(ep)*MB*KSCALE*C**2
    maps%h = exp(max(log_h, enthalpy_min))
    if (.not. all(ieee_is_finite([maps%cs2, maps%n, maps%h]))) return
    if (maps%cs2 <= 0._wp .or. maps%n <= 0._wp) return
    call circular_velocity(point%g, point%dg, Omega_e, norm_u, u, uc, grad_log_ut)
    if (norm_u <= 0._wp) return
    maps%ut = u(1); maps%uphi = uc(4); maps%ell = grad_log_ut(2:3)
    maps%energy = maps%h/u(1); maps%j = maps%h*uc(4)
    maps%kappa_tilde = maps%h*u(1)*(point%g(4,4)+uc(4)**2*(1._wp-maps%cs2))
    zero_h = 0._wp; zero_dh = 0._wp
    do k = 1, 4
      fluid = 0._wp
      select case (k)
      case (1); fluid(1,1) = 1._wp
      case (2); fluid(2,1) = 1._wp
      case (3); fluid(1,2) = 1._wp
      case (4); fluid(2,3) = 1._wp
      end select
      call evaluate_axisymmetric_fluid_rows(point, background_of(maps), maps%cs2, (0._wp, 0._wp), zero_h, zero_dh, &
        fluid, rows, status)
      if (status /= NEUTRAL_OK) return
      maps%displacement(:,k) = real(rows([3,4,7]), wp)
      dpot = 0._wp; dpot(k,1) = 1._wp
      call potential_variation_metric(point, dpot, hm, dhm)
      fluid = 0._wp
      call evaluate_axisymmetric_fluid_rows(point, background_of(maps), maps%cs2, (0._wp, 0._wp), hm, dhm, &
        fluid, rows, status, energy)
      if (status /= NEUTRAL_OK) return
      maps%metric(:,k) = real(rows([3,4,7]), wp)
      maps%energy_metric(k) = real(energy, wp)
    end do
    do k = 1, 3
      fluid = 0._wp
      select case (k)
      case (1); fluid(6,1) = 1._wp
      case (2); fluid(7,1) = 1._wp
      case (3); fluid(5,1) = 1._wp
      end select
      call evaluate_axisymmetric_fluid_rows(point, background_of(maps), maps%cs2, (0._wp, 0._wp), zero_h, zero_dh, &
        fluid, rows, status, energy)
      if (status /= NEUTRAL_OK) return
      maps%fluid(:,k) = real(rows([3,4,7]), wp)
      maps%energy_fluid(k) = real(energy, wp)
    end do
    ! Inverse with delta n = n a, delta h = h f and rows 3, 7 divided by n, n h: O(1) entries.
    status = NEUTRAL_LINEAR_FAILURE
    col_w = [maps%n, maps%h, 1._wp]
    row_w = [1._wp/maps%n, 1._wp, 1._wp/(maps%n*maps%h)]
    do k = 1, 3
      scaled(:,k) = row_w*maps%fluid(:,k)*col_w(k)
    end do
    rhs = 0._wp
    do k = 1, 3
      rhs(k,k) = 1._wp
    end do
    call dgesv(3, 3, scaled, 3, pivots, rhs, 3, info)
    if (info /= 0) return
    do k = 1, 3
      maps%inverse(k,:) = col_w(k)*rhs(k,:)*row_w
    end do
    scaled(1:2,1:2) = reshape([row_w(1)*maps%fluid(1,1)*col_w(1), row_w(3)*maps%fluid(3,1)*col_w(1), &
      row_w(1)*maps%fluid(1,2)*col_w(2), row_w(3)*maps%fluid(3,2)*col_w(2)], [2,2])
    rhs(1:2,1:2) = reshape([1._wp, 0._wp, 0._wp, 1._wp], [2,2])
    call dgesv(2, 2, scaled(1:2,1:2), 2, pivots, rhs(1:2,1:2), 2, info)
    if (info /= 0) return
    do k = 1, 2
      maps%inverse_fixed(k,:) = col_w(k)*rhs(k,1:2)*[row_w(1), row_w(3)]
    end do
    if (.not. all(ieee_is_finite(maps%inverse)) .or. .not. all(ieee_is_finite(maps%inverse_fixed))) return
    maps%active = .true.
    status = NEUTRAL_OK
  end subroutine prepare_local_maps

  ! Scaled angular-momentum gradient varpi |grad j|/(2 j) (orthonormal, varpi = sqrt(g_phiphi)) and
  ! the sign-carrying cylindrical slope varpi d_varpi j/(2 j), from grad j of row 4 (unit xi).
  subroutine scaled_angular_momentum_gradient(point, j, grad_j, scaled, cylindrical)
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: j, grad_j(2)
    real(wp), intent(out) :: scaled, cylindrical
    real(wp) :: varpi, r, sn
    varpi = sqrt(point%g(4,4))
    r = sqrt(point%g(3,3)/point%g(2,2))
    sn = sqrt(1._wp-point%mu**2)
    scaled = varpi*sqrt(grad_j(1)**2/point%g(2,2)+grad_j(2)**2/point%g(3,3))/(2._wp*abs(j))
    cylindrical = varpi*(sn*grad_j(1)+point%mu/r*grad_j(2))/sqrt(point%g(2,2))/(2._wp*j)
  end subroutine scaled_angular_momentum_gradient

  pure function lagrange_weights(t, xs) result(w)
    real(wp), intent(in) :: t, xs(3)
    real(wp) :: w(3)
    w(1) = (t-xs(2))*(t-xs(3))/((xs(1)-xs(2))*(xs(1)-xs(3)))
    w(2) = (t-xs(1))*(t-xs(3))/((xs(2)-xs(1))*(xs(2)-xs(3)))
    w(3) = (t-xs(1))*(t-xs(2))/((xs(3)-xs(1))*(xs(3)-xs(2)))
  end function lagrange_weights

  pure function lagrange3(t, xs, ys) result(y)
    real(wp), intent(in) :: t, xs(3), ys(:,:)
    real(wp) :: y(size(ys,2)), w(3)
    w = lagrange_weights(t, xs)
    y = w(1)*ys(1,:)+w(2)*ys(2,:)+w(3)*ys(3,:)
  end function lagrange3

  subroutine write_axisymmetric_mode(result, path)
    type(axisymmetric_mode), intent(in) :: result
    character(len=*), intent(in) :: path
    integer :: unit, ios
    if (result%status /= NEUTRAL_OK) error stop 'neutral: cannot write an invalid m=0 mode'
    open(newunit=unit, file=path, status='replace', action='write', iostat=ios)
    if (ios /= 0) error stop 'neutral: cannot open m=0 mode output'
    write(unit,'(A)') '# m=0 displacement energy-form neutral candidate; inertial frequency zero'
    write(unit,'(2A)') '# EOS: ', trim(result%eos_name)
    write(unit,'(A,5I8)') '# m, n_s, n_mu, j_max, k_max: ', 0, SDIV, MDIV-1, result%j_max, result%k_max
    write(unit,'(A,*(ES24.15,1X))') '# trial coefficients: ', result%mode%coefficients
    write(unit,'(A,3ES24.15)') '# hc, r_ratio, Omega: ', result%hc, result%rep, result%Omega
    write(unit,'(A,8ES24.15)') '# lambda, null, metric true, metric implicit, baryon, Delta j, Euler, surface: ', &
      result%mode%residual, result%mode%null_residual, result%metric_residual, result%implicit_residual, &
      result%baryon_residual, result%angular_momentum_residual, result%continuity_residual, result%surface_residual
    write(unit,'(A,3ES24.15)') '# lowest three eigenvalues: ', result%lowest
    write(unit,'(A,2ES24.15)') '# scaled |grad j| minimum, cylindrical slope minimum: ', result%gradient_minimum, &
      result%cylindrical_minimum
    write(unit,'(A)') '# r mu'
    close(unit)
  end subroutine write_axisymmetric_mode
end module axisymmetric_neutral_mod
