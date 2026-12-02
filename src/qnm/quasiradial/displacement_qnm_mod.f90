module displacement_qnm_mod
  ! Role: dynamical modes only; the zero-frequency stability boundary is located by the neutral solver (neutral_constraint_mod).
  ! m = 0 displacement closure on the shared QNM bodies (records/qnm/m0_displacement_qnm.md; uniform rotation:
  ! records/qnm/m0_rotating_qnm.md): ten helicity
  ! coefficients of h on the grid, the displacement on the polar trials; v^A = lambda xi^A and (delta n, delta h,
  ! delta Omega) by the local solve of fluid rows 3, 4, 7; the metric is eliminated by one band solve and the weak
  ! form of the meridional Euler rows 5:6 (weight beta) is projected on the trials against the kinetic Gram matrix.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE, NEUTRAL_LINEAR_FAILURE
  use lapack_interfaces_mod, only: dgemm, zgemm
  use toolkit_mod, only: interp_stencil, n_order, max_or_nan
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry, circular_velocity, trace_reversed_stress
  use perturbation_grid_mod, only: surface_fitted_quadrature, uniform_background_enthalpy, field_jets, &
    angular_derivative_matrices, solve_block_system, block_row, block_sample_factor, &
    surface_product_quadrature, perturbation_radial_nodes, surface_product_set, surface_product_points, surface_moment_rows, &
    add_surface_matter, SURFACE_KERNEL_HALF_WIDTH
  use trial_functions_mod, only: make_trial_functions, orthonormal_trial_basis, trial_family_norms
  use f_mode_continuation_mod, only: real_generalized_eigenpairs
  use axisymmetric_fluid_rows_mod, only: evaluate_axisymmetric_fluid_rows, local_maps, prepare_local_maps, &
    background_of
  use qnm_metric_rows_mod, only: PAIR_FIRST, PAIR_SECOND
  use qnm_tensor_grid_mod, only: qnm_grid, prepare_qnm_grid, helicity_powers, helicity_frame_jets, &
    helicity_components, outgoing_factor, outgoing_phase, outgoing_phase_argument, qnm_unknown_index, qnm_radial_blocks, &
    assemble_qnm_field_band, classify_qnm_root, vacuum_node_terms, helicity_field_jets, &
    subtract_metric_derivative, helicity_tt_amplitude
  use qnm_mode_mod, only: smallest_qnm_eigenvalue, muller_qnm_root, newton_qnm_root, sampled_qnm_roots, &
    sampled_qnm_report, survey_qnm_band, qnm_survey_settings, qnm_survey_result, survey_result_modes, &
    sign_changes, survey_trial_request
  use qnm_survey_route_mod, only: qnm_survey_route, quasiradial_omega_per_hz
  implicit none
  private
  public :: sign_changes
  public :: displacement_qnm_setup, displacement_qnm_result, prepare_displacement_qnm, evaluate_displacement_qnm, &
    solve_displacement_qnm, displacement_tt_width
  public :: displacement_qnm_survey_state, prepare_survey_trial, evaluate_survey_trial, evaluate_displacement_survey_split, &
    survey_node_counts
  public :: survey_displacement_background, quasiradial_grid_nodes, displacement_background_refusal
  public :: displacement_grid_point, displacement_grid_stress, displacement_quadrature_point, displacement_point, &
    displacement_projection_column, accumulate_displacement_cowling, displacement_projection, &
    prepare_displacement_projection, displacement_surface_point, &
    displacement_surface_stress

  complex(wp), parameter :: ii = (0._wp, 1._wp)

  ! omega-independent data: grid, local maps at the fluid grid and quadrature nodes, trial jets
  ! (xi^r, xi^theta, d_r xi^r, d_theta xi^theta) on the kinetic-orthonormal basis of orthonormal_trial_basis
  ! (coefficients c on it are transform c on the trials of make_trial_functions, inverse = transform^-1;
  ! gram_condition is that of the trial Gram), beta weights and the kinetic Gram matrix of the samples; with
  ! coefficient_form the
  ! vacuum node blocks A0 + lambda A1 + lambda^2 A2 (vacuum_terms, vacuum_node_terms), the partition block_first and the
  ! gap of the fit; the matter block and the surface matter rows are added to the node blocks per lambda (the surface
  ! carrier is not polynomial).
  ! Surface rows (surface_moment_rows): support nodes per ray (support), kernel and product points (ray, cell,
  ! position, weights w(endpoint, kind), background jets, local maps, trial jets); at the points the unphased
  ! density stress per unit response h n/cs2 and the matter block per unit e+p; with coefficient_form the nodal
  ! matter (value jet) the rows replace. factor: the block solver's workspace, reused by every frequency;
  ! factor_lambda: the lambda it holds the factor of after a successful outgoing coefficient-form assembly, else zero.
  type displacement_qnm_setup
    integer :: status = NEUTRAL_BAD_INPUT
    type(qnm_grid) :: grid
    integer :: nt = 0, powers(2,10) = 0
    real(wp) :: mass = 0._wp, Omega = 0._wp, gram_condition = huge(1._wp)
    logical :: fixed_rotation = .false.
    logical, allocatable :: fluid(:,:)
    type(local_maps), allocatable :: maps(:,:), quad_maps(:,:)
    real(wp), allocatable :: xi(:,:,:,:), x(:,:), q(:,:,:,:), weight(:,:), quad_xi(:,:,:,:), gram(:,:)
    real(wp), allocatable :: transform(:,:), inverse(:,:)
    logical, allocatable :: support(:,:)
    integer, allocatable :: surface_first(:), surface_last(:), point_ray(:), point_cell(:)
    real(wp) :: surface_kernel(-SURFACE_KERNEL_HALF_WIDTH:SURFACE_KERNEL_HALF_WIDTH) = 0._wp
    real(wp), allocatable :: point_x(:), point_w(:,:,:), point_q(:,:,:), point_xi(:,:,:)
    type(local_maps), allocatable :: point_maps(:)
    complex(wp), allocatable :: point_density(:,:,:), point_matter(:,:,:), kernel_matter(:,:,:,:)
    logical :: coefficient_form = .false.
    real(wp) :: coefficient_gap = huge(1._wp)
    integer, allocatable :: block_first(:)
    type(block_row), allocatable :: vacuum_terms(:,:)
    type(block_sample_factor) :: factor
    complex(wp), private :: factor_lambda = (0._wp, 0._wp)
  end type displacement_qnm_setup

  type displacement_qnm_operator
    integer :: status = NEUTRAL_BAD_INPUT
    real(wp) :: gap = huge(1._wp)
    integer, allocatable :: block_first(:)
    type(block_row), allocatable :: vacuum_terms(:,:)
  end type displacement_qnm_operator

  type displacement_projection
    integer :: last_column = 0
    integer, allocatable :: first(:,:)
    real(wp), allocatable :: weights(:,:,:), weights_r(:,:,:), lapse_test(:,:,:,:)
    complex(wp), allocatable :: rhs0(:,:), rhs1(:,:), d0(:,:), c0(:,:,:,:), c1(:,:,:,:), lapse_q(:,:,:,:)
  end type displacement_projection

  type displacement_qnm_trial
    type(displacement_qnm_setup), allocatable :: setup
    real(wp), allocatable :: ray_basis(:,:,:)
    type(displacement_projection), allocatable :: projection
  end type displacement_qnm_trial

  ! Input grid and closure options for survey_qnm_band, with one metric operator per survey. When allocated, tt_widths
  ! collects the TT widths transported at certification, with the returned root and eigenvector each belongs to.
  type displacement_qnm_survey_state
    integer :: n_s = 0, n_mu = 0
    type(displacement_qnm_trial), private :: selected
    type(displacement_qnm_trial), allocatable, private :: floor_trials(:)
    type(displacement_qnm_operator), allocatable, private :: operator
    complex(wp), allocatable, private :: tt_roots(:), tt_vectors(:,:)
    real(wp), allocatable, private :: tt_widths(:)
  end type displacement_qnm_survey_state

  type displacement_qnm_result
    integer :: status = NEUTRAL_BAD_INPUT, iterations = 0, radial_nodes = -1
    complex(wp) :: omega = (0._wp, 0._wp), value = (0._wp, 0._wp)
    real(wp) :: last_step = huge(1._wp), spread = huge(1._wp), isolation = huge(1._wp), rcond = 0._wp
    real(wp) :: band_residual = huge(1._wp), reduced_residual = huge(1._wp), baryon_ratio = huge(1._wp)
    real(wp) :: euler_interior = huge(1._wp), euler_band = huge(1._wp)
    real(wp) :: lorenz_ratio = huge(1._wp), tt_ratio = huge(1._wp), local_rows(2) = huge(1._wp)
    integer :: ray_nodes = -1
    complex(wp), allocatable :: coefficients(:), metric(:)
  end type displacement_qnm_result

contains

  function displacement_background_refusal() result(reason)
    use para_mod, only: active_theory, THEORY_GR, has_scalar, n_PT, solver_type
    character(len=80) :: reason

    reason = ''
    if (active_theory /= THEORY_GR .or. has_scalar) then
      reason = 'requires GR without a scalar field'
    else if (trim(solver_type) /= 'uniform') then
      reason = 'differential rotation'
    else if (n_PT > 0) then
      reason = 'EOS has phase transitions'
    end if
  end function displacement_background_refusal

  ! Radial and angular node counts of the quasi-radial mode grid of solution_properties.
  function quasiradial_grid_nodes() result(grid)
    use para_mod, only: qnm_n_mu
    integer :: grid(2)

    grid = [perturbation_radial_nodes(), qnm_n_mu]
  end function quasiradial_grid_nodes

  ! mode_tt: the TT damping estimate of each mode (displacement_tt_width), NaN on the imaginary axis.
  ! mode_shares(k+1,n): the share of the P_2k trial family in the kinetic norm of mode n (trial_family_norms).
  subroutine survey_displacement_background(upper_edge, grid, status, trials, root_counts, unavailable, &
      mode_omega, mode_nodes, mode_tt, mode_shares)
    use para_mod, only: Omega_e, surrogate, qnm_lower_edge_hz
    real(wp), intent(in) :: upper_edge
    integer, intent(out) :: grid(2), status, trials(2), root_counts(2)
    character(len=*), intent(out) :: unavailable
    complex(wp), allocatable, intent(out) :: mode_omega(:)
    integer, allocatable, intent(out) :: mode_nodes(:,:)
    real(wp), allocatable, intent(out), optional :: mode_tt(:), mode_shares(:,:)
    type(displacement_qnm_survey_state) :: state
    type(qnm_survey_settings) :: settings
    type(qnm_survey_result) :: result
    real(wp), allocatable :: frequency(:)
    integer, allocatable :: mode_root(:)
    real(wp) :: lower_edge
    integer :: n, k
    logical :: rotating, loewner

    grid = quasiradial_grid_nodes()
    status = NEUTRAL_BAD_INPUT
    trials = -1
    root_counts = 0
    unavailable = displacement_background_refusal()
    if (len_trim(unavailable) > 0) return
    if (.not. qnm_survey_route(surrogate, loewner)) then
      unavailable = 'invalid QNM surrogate'
      return
    end if
    state%n_s = grid(1)
    state%n_mu = grid(2)
    rotating = Omega_e > 0._wp
    lower_edge = qnm_lower_edge_hz*quasiradial_omega_per_hz
    if (present(mode_tt)) allocate(state%tt_roots(0), state%tt_vectors(0,0), state%tt_widths(0))
    call survey_qnm_band(state, prepare_survey_trial, evaluate_survey_trial, survey_node_counts, rotating, &
      settings, [lower_edge, upper_edge], result, [0.02_wp, 0.6_wp], rays_if_no_nodeless=.true., &
      split=evaluate_displacement_survey_split, quadratic_exact=.true., use_split=loewner, correct_model_step=.true., &
      certified=transport_certified_tt)
    status = result%status
    trials = result%selected_set
    root_counts(2) = size(result%incomplete_windows,2)

    frequency = real(result%roots,wp)
    ! The ray roots are near the imaginary axis, separated from the real band by the lower edge.
    where (abs(frequency) < 0.5_wp*lower_edge) frequency = 0._wp
    ! On the imaginary axis, the growing root (negative imaginary part) comes first.
    call survey_result_modes(result, frequency, (frequency == 0._wp .or. frequency >= lower_edge) .and. &
      frequency < upper_edge, mode_omega, mode_nodes, tie_break=merge(aimag(result%roots), 0._wp, frequency == 0._wp), &
      mode_root=mode_root)
    root_counts(1) = size(mode_omega)
    if (present(mode_shares)) then
      allocate(mode_shares(max(trials(2), -1)+1, size(mode_omega)))
      do n = 1, size(mode_omega)
        associate(setup => state%selected%setup)
          mode_shares(:,n) = trial_family_norms(trials(1), trials(2), .true., setup%transform, setup%inverse, &
            setup%gram, result%vectors(:,mode_root(n)))
        end associate
        mode_shares(:,n) = mode_shares(:,n)/sum(mode_shares(:,n))
      end do
    end if
    if (.not. present(mode_tt)) return
    allocate(mode_tt(size(mode_omega)))
    ! mode_omega carries the zeroed ray frequency, for which the readout returns NaN. A width transported at the
    ! certification of this root and eigenvector replaces the fresh LU.
    do n = 1, size(mode_omega)
      mode_tt(n) = ieee_value(1._wp, ieee_quiet_nan)
      do k = 1, size(state%tt_widths)
        if (state%tt_roots(k) == mode_omega(n) .and. all(state%tt_vectors(:,k) == result%vectors(:,mode_root(n)))) &
          mode_tt(n) = state%tt_widths(k)
      end do
      if (.not. ieee_is_finite(mode_tt(n))) call displacement_tt_width(state%selected%setup, mode_omega(n), &
        result%vectors(:,mode_root(n)), mode_tt(n), state%operator, state%selected%projection)
    end do
  end subroutine survey_displacement_background

  ! Uniformly rotating (or nonrotating) GR background held in para_mod, m = 0, even reflection sector: n_s radial
  ! nodes of s_gp, n_mu angular nodes, trials make_trial_functions(0, j_max, k_max, polar=). exclude_monopole drops
  ! the k = 0 (l = 0) family, which decouples from l >= 2 only at Omega = 0 (refused with rotation).
  ! adiabatic_index replaces dp/de in row 7 and fixed_rotation sets
  ! delta Omega = 0 in place of row 4 (wrong variants only). coefficient_form holds the vacuum node blocks as A0 +
  ! lambda A1 + lambda^2 A2 (vacuum_node_terms) and the matter block; a failed fit refuses the setup.
  subroutine prepare_displacement_qnm(n_s, n_mu, j_max, k_max, setup, exclude_monopole, &
      adiabatic_index, fixed_rotation, coefficient_form, shared_operator)
    use para_mod, only: SDIV, r_e, r_ratio, Omega_e, enthalpy_min, mass, G, C, KAPPA, &
      rho, gama, alpha, ww, enthalpy, omg
    integer, intent(in) :: n_s, n_mu, j_max, k_max
    type(displacement_qnm_setup), intent(out) :: setup
    logical, intent(in), optional :: exclude_monopole, fixed_rotation, coefficient_form
    real(wp), intent(in), optional :: adiabatic_index
    type(displacement_qnm_operator), intent(inout), optional :: shared_operator
    type(stationary_point) :: point
    real(wp), allocatable :: zr(:,:,:), zt(:,:,:), dzr(:,:,:), dzt(:,:,:), qe(:,:), qp(:,:), qcs2(:,:)
    real(wp), allocatable :: volume(:,:), log_h(:,:), kinetic(:,:,:), work(:)
    real(wp) :: q(4,6), sn, norm_u, rr
    integer :: i, j, k, first, status, n_q
    integer, allocatable :: block_first(:)
    type(block_row), allocatable :: vacuum_terms(:,:)
    type(surface_product_set) :: products
    complex(wp), allocatable :: matter(:,:,:,:,:)
    logical :: assemble_operator

    setup%status = NEUTRAL_BAD_INPUT
    if (len_trim(displacement_background_refusal()) > 0) return
    if (.not. ieee_is_finite(Omega_e) .or. Omega_e < 0._wp .or. r_ratio <= 0._wp .or. r_ratio > 1._wp) return
    ! A rotating background is oblate and an unflattened one does not rotate; any other pair is inconsistent.
    if ((Omega_e > 0._wp) .neqv. (r_ratio < 1._wp)) return
    if (.not. all(ieee_is_finite(rho)) .or. .not. all(ieee_is_finite(gama)) .or. .not. all(ieee_is_finite(alpha)) &
      .or. .not. all(ieee_is_finite(ww)) .or. .not. all(ieee_is_finite(enthalpy)) .or. &
      .not. all(ieee_is_finite(omg))) return
    if (n_s < 8 .or. n_s > perturbation_radial_nodes() .or. n_mu < 1 .or. r_e <= 0._wp) return
    if (min(j_max, k_max) < 0 .or. max(j_max, k_max) > 16) return
    first = 1
    if (present(exclude_monopole)) then
      if (exclude_monopole) first = j_max+2
    end if
    if (first > 1 .and. (k_max == 0 .or. Omega_e > 0._wp)) return
    if (present(fixed_rotation)) setup%fixed_rotation = fixed_rotation
    setup%Omega = Omega_e
    setup%mass = mass*G/(C*C*sqrt(KAPPA))
    call prepare_qnm_grid(n_s, n_mu, setup%grid)
    call helicity_powers(0, 1, setup%powers)
    allocate(setup%fluid(n_s,n_mu), setup%maps(n_s,n_mu))
    setup%fluid = .false.
    associate(grid => setup%grid)
      ! Fluid grid nodes as solve_stationary_f_mode (stationary_f_mode_mod.f90:118-133); EOS state in the maps.
      do j = 1, n_mu
        sn = sqrt(1._wp-grid%mu(j)**2)
        do i = 2, n_s-1
          q = grid%potentials(:,:,i,j)
          norm_u = exp(q(1,1)+q(2,1))-grid%r(i)**2*sn**2*exp(q(1,1)-q(2,1))*(Omega_e-q(4,1))**2
          if (grid%r(i) > r_e .or. norm_u <= 0._wp) cycle
          if (uniform_background_enthalpy(grid%r(i), grid%mu(j), q(:,1)) <= enthalpy_min) cycle
          call prepare_point_geometry(grid%r(i), grid%mu(j), q, point)
          call prepare_local_maps(point, uniform_background_enthalpy(grid%r(i), grid%mu(j), q(:,1)), &
            setup%maps(i,j), status, adiabatic_index)
          if (status /= NEUTRAL_OK) return
          setup%fluid(i,j) = .true.
        end do
      end do
      ! Trials are used within the fluid only; r/r_e is capped to keep r^degree finite at SMAX.
      call make_trial_functions(0, j_max, k_max, min(grid%r/r_e, 4._wp), grid%mu, zr, status, zt, dzr, dzt)
      if (status /= NEUTRAL_OK) return
      setup%nt = size(zr,3)-first+1
      allocate(setup%xi(4,n_s,n_mu,setup%nt))
      setup%xi(1,:,:,:) = r_e*zr(:,:,first:); setup%xi(2,:,:,:) = zt(:,:,first:)
      setup%xi(3,:,:,:) = dzr(:,:,first:); setup%xi(4,:,:,:) = dzt(:,:,first:)
      call surface_fitted_quadrature(grid%s, grid%mu, grid%wm, setup%x, setup%q, qe, qp, qcs2, &
        volume, log_h)
      n_q = size(setup%x,1)-1
      ! Nodal stress at fluid nodes; the corrected surface moments of the density, pressure/velocity and matter terms
      ! come from the product points (surface_moment_rows), the density response in number form h n/cs2.
      call surface_product_quadrature(grid%s, grid%mu, grid%potentials(:,1,:,:), setup%x(n_q+1,:), status, products, &
        number_form=.true.)
      if (status /= NEUTRAL_OK) return
      call prepare_surface_points(setup, products, j_max, k_max, first, adiabatic_index, status)
      if (status /= NEUTRAL_OK) return
      allocate(setup%quad_maps(n_q,n_mu), setup%weight(n_q,n_mu), setup%quad_xi(4,n_q,n_mu,setup%nt), &
        kinetic(2,n_q,n_mu))
      do j = 1, n_mu
        call make_trial_functions(0, j_max, k_max, setup%x(1:n_q,j)/(1._wp-setup%x(1:n_q,j)), grid%mu(j:j), zr, &
          status, zt, dzr, dzt)
        if (status /= NEUTRAL_OK) return
        setup%quad_xi(1,:,j,:) = r_e*zr(:,1,first:); setup%quad_xi(2,:,j,:) = zt(:,1,first:)
        setup%quad_xi(3,:,j,:) = dzr(:,1,first:); setup%quad_xi(4,:,j,:) = dzt(:,1,first:)
        do i = 1, n_q
          rr = r_e*setup%x(i,j)/(1._wp-setup%x(i,j))
          call prepare_point_geometry(rr, grid%mu(j), setup%q(:,:,i,j), point)
          call prepare_local_maps(point, log_h(i,j), setup%quad_maps(i,j), status, adiabatic_index)
          if (status /= NEUTRAL_OK) return
          associate(maps => setup%quad_maps(i,j))
            ! beta d^3x = n u^t sqrt(-g) d^3x, as the neutral solver (axisymmetric_neutral_mod.f90:221).
            setup%weight(i,j) = volume(i,j)*maps%n*maps%ut
            ! Kinetic Gram: the lambda^2 coefficient of the projected Euler rows, h u^t g_AB xi^A xi^B.
            kinetic(:,i,j) = setup%weight(i,j)*maps%h*maps%ut*[point%g(2,2), point%g(3,3)]
          end associate
        end do
      end do
    end associate
    if (.not. all(ieee_is_finite(setup%xi)) .or. .not. all(ieee_is_finite(setup%quad_xi))) return
    ! Every trial sample moves to the orthonormal basis of the kinetic Gram before any pencil is assembled.
    call orthonormal_trial_basis(reshape(setup%quad_xi(1:2,:,:,:), [2*n_q*n_mu, setup%nt]), &
      reshape(kinetic, [2*n_q*n_mu]), setup%transform, status, setup%inverse, setup%gram_condition, setup%gram)
    if (status /= NEUTRAL_OK) return
    ! The rows of each trial array times transform, through one work buffer.
    allocate(work(4*max(n_s, n_q)*n_mu*setup%nt))
    call dgemm('N', 'N', 4*n_s*n_mu, setup%nt, setup%nt, 1._wp, setup%xi, 4*n_s*n_mu, setup%transform, setup%nt, &
      0._wp, work, 4*n_s*n_mu)
    setup%xi = reshape(work(:size(setup%xi)), shape(setup%xi))
    call dgemm('N', 'N', 4*n_q*n_mu, setup%nt, setup%nt, 1._wp, setup%quad_xi, 4*n_q*n_mu, setup%transform, &
      setup%nt, 0._wp, work, 4*n_q*n_mu)
    setup%quad_xi = reshape(work(:size(setup%quad_xi)), shape(setup%quad_xi))
    do k = 1, size(setup%point_x)
      setup%point_xi(:,:,k) = matmul(setup%point_xi(:,:,k), setup%transform)
      setup%point_density(:,:,k) = matmul(setup%point_density(:,:,k), setup%transform)
    end do
    setup%status = NEUTRAL_OK
    if (.not. present(coefficient_form)) return
    if (.not. coefficient_form) return
    assemble_operator = .true.
    if (present(shared_operator)) assemble_operator = .not. allocated(shared_operator%block_first)
    call displacement_matter_block(setup, matter, status)
    if (status /= NEUTRAL_OK) then
      setup%status = status
      return
    end if
    setup%kernel_matter = matter(:,:,1,:,:)
    if (assemble_operator) then
      call qnm_radial_blocks(n_s, n_mu, setup%powers, block_first)
      call vacuum_node_terms(setup%grid, setup%mass, 0, vacuum_terms, setup%coefficient_gap, status)
      if (present(shared_operator)) then
        call move_alloc(block_first, shared_operator%block_first)
        call move_alloc(vacuum_terms, shared_operator%vacuum_terms)
        shared_operator%status = status
        shared_operator%gap = setup%coefficient_gap
      else
        call move_alloc(block_first, setup%block_first)
        call move_alloc(vacuum_terms, setup%vacuum_terms)
      end if
    else
      status = shared_operator%status
      setup%coefficient_gap = shared_operator%gap
    end if
    setup%coefficient_form = status == NEUTRAL_OK
    if (status /= NEUTRAL_OK) setup%status = status
  end subroutine prepare_displacement_qnm

  ! Geometry and circular velocity on each receiving row, with EOS state on the fluid rows.
  subroutine displacement_grid_point(setup, i, j, point)
    type(displacement_qnm_setup), intent(in) :: setup
    integer, intent(in) :: i, j
    type(stationary_point), intent(out) :: point
    real(wp) :: norm_u

    call prepare_point_geometry(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), point)
    call circular_velocity(point%g, point%dg, setup%Omega, norm_u, point%u, point%uc, point%grad_log_ut)
    point%e = 0._wp; point%p = 0._wp
    if (setup%fluid(i,j)) then
      point%e = setup%maps(i,j)%e; point%p = setup%maps(i,j)%p
    end if
  end subroutine displacement_grid_point

  ! At zero displacement, rows 3, 4 and 7 and the velocity carry no lambda. Only the value jet of the
  ! metric enters the stress divided by chi, so the matter block uses the frame alone.
  subroutine displacement_matter_block(setup, matter, status)
    type(displacement_qnm_setup), intent(in) :: setup
    complex(wp), allocatable, intent(out) :: matter(:,:,:,:,:)
    integer, intent(out) :: status
    type(stationary_point) :: point
    integer :: i, j

    allocate(matter(10,10,6,setup%grid%n_s,setup%grid%n_mu))
    matter = 0._wp
    status = NEUTRAL_OK
    do j = 1, setup%grid%n_mu
      do i = 2, setup%grid%n_s-1
        if (.not. setup%fluid(i,j)) cycle
        call displacement_grid_point(setup, i, j, point)
        call displacement_matter_columns(point, setup%maps(i,j), setup%grid%r(i), setup%fixed_rotation, &
          matter(:,:,1,i,j), status)
        if (status /= NEUTRAL_OK) return
      end do
    end do
  end subroutine displacement_matter_block

  ! Matter columns -8 pi H[stress] of the unit helicity coefficients (value jet, frame alone) at one fluid point;
  ! columns of a vanishing frame are left unchanged.
  subroutine displacement_matter_columns(point, maps, r, fixed_rotation, columns, status)
    type(stationary_point), intent(in) :: point
    type(local_maps), intent(in) :: maps
    real(wp), intent(in) :: r
    logical, intent(in) :: fixed_rotation
    complex(wp), intent(inout) :: columns(:,:)
    integer, intent(out) :: status
    real(wp), parameter :: zero_xi(4) = 0._wp
    complex(wp) :: frame(6,4,4,10), h(4,4), stress(4,4)
    real(wp) :: eight_pi
    integer :: k, kk

    eight_pi = 8._wp*acos(-1._wp)
    status = NEUTRAL_OK
    call helicity_frame_jets(r, point%mu, frame)
    do k = 1, 10
      do kk = 1, 10
        h(PAIR_FIRST(kk),PAIR_SECOND(kk)) = frame(1,PAIR_FIRST(kk),PAIR_SECOND(kk),k)
        h(PAIR_SECOND(kk),PAIR_FIRST(kk)) = h(PAIR_FIRST(kk),PAIR_SECOND(kk))
      end do
      if (all(h == (0._wp, 0._wp))) cycle
      call displacement_point(point, maps, (0._wp, 0._wp), zero_xi, h, status, stress, fixed_rotation=fixed_rotation)
      if (status /= NEUTRAL_OK) return
      call helicity_components(r, point%mu, -eight_pi*stress, columns(:,k))
    end do
  end subroutine displacement_matter_columns

  ! Displacement-only stress on one receiving row: the nodal stress in the fluid, zero outside it (the surface
  ! moments enter through the surface rows).
  subroutine displacement_grid_stress(setup, i, j, point, lambda, xi, stress, status)
    type(displacement_qnm_setup), intent(in) :: setup
    integer, intent(in) :: i, j
    type(stationary_point), intent(in) :: point
    complex(wp), intent(in) :: lambda
    real(wp), intent(in) :: xi(4)
    complex(wp), intent(out) :: stress(4,4)
    integer, intent(out) :: status
    complex(wp), parameter :: zero_h(4,4) = (0._wp, 0._wp)

    stress = 0._wp
    status = NEUTRAL_OK
    if (setup%fluid(i,j)) call displacement_point(point, setup%maps(i,j), lambda, xi, zero_h, status, stress, &
      fixed_rotation=setup%fixed_rotation)
  end subroutine displacement_grid_stress

  ! Product points of the surface rows: surface_product_points, the local maps at the enthalpy model of the weights,
  ! trial jets (columns first:), the unphased density stress per unit response (delta e = -grad(log u^t).xi) and the
  ! matter columns per unit e+p.
  subroutine prepare_surface_points(setup, products, j_max, k_max, first, adiabatic_index, status)
    type(displacement_qnm_setup), intent(inout) :: setup
    type(surface_product_set), intent(in) :: products
    integer, intent(in) :: j_max, k_max, first
    real(wp), intent(in), optional :: adiabatic_index
    integer, intent(out) :: status
    type(stationary_point) :: point
    real(wp), allocatable :: zr(:,:,:), zt(:,:,:), dzr(:,:,:), dzt(:,:,:), log_h(:), ratio(:)
    complex(wp) :: stress(4,4)
    real(wp) :: r, eight_pi
    integer :: n_points, j, p, k, lo, last

    eight_pi = 8._wp*acos(-1._wp)
    associate(grid => setup%grid, nt => setup%nt)
      call surface_product_points(products, grid%s, grid%mu, grid%r_e, setup%point_x, &
        setup%point_ray, setup%point_cell, setup%point_w, setup%point_q, log_h, ratio)
      n_points = size(setup%point_x)
      setup%surface_first = products%first
      setup%surface_last = products%last
      setup%surface_kernel = products%kernel
      allocate(setup%support(grid%n_s,grid%n_mu), setup%point_maps(n_points), setup%point_xi(4,nt,n_points), &
        setup%point_density(10,nt,n_points), setup%point_matter(10,10,n_points))
      setup%support = .false.
      setup%point_matter = 0._wp
      do j = 1, grid%n_mu
        if (products%last(j) >= products%first(j)) setup%support(products%first(j):products%last(j),j) = .true.
        lo = count(setup%point_ray < j)+1; last = count(setup%point_ray <= j)
        if (last < lo) cycle
        call make_trial_functions(0, j_max, k_max, setup%point_x(lo:last)/(1._wp-setup%point_x(lo:last)), &
          grid%mu(j:j), zr, status, zt, dzr, dzt)
        if (status /= NEUTRAL_OK) return
        do p = lo, last
          k = p-lo+1
          setup%point_xi(1,:,p) = grid%r_e*zr(k,1,first:); setup%point_xi(2,:,p) = zt(k,1,first:)
          setup%point_xi(3,:,p) = dzr(k,1,first:); setup%point_xi(4,:,p) = dzt(k,1,first:)
          r = grid%r_e*setup%point_x(p)/(1._wp-setup%point_x(p))
          call prepare_point_geometry(r, grid%mu(j), setup%point_q(:,:,p), point)
          call prepare_local_maps(point, log_h(p), setup%point_maps(p), status, adiabatic_index)
          if (status /= NEUTRAL_OK) return
          call displacement_surface_point(setup, p, point)
          status = NEUTRAL_BAD_INPUT
          if (.not. (point%u(1) > 0._wp) .or. .not. (point%e+point%p > 0._wp)) return
          do k = 1, nt
            call displacement_surface_stress(setup, p, point, setup%point_xi(:,k,p), status, density=stress)
            call helicity_components(r, grid%mu(j), eight_pi*stress, setup%point_density(:,k,p))
          end do
          call displacement_matter_columns(point, setup%point_maps(p), r, setup%fixed_rotation, &
            setup%point_matter(:,:,p), status)
          if (status /= NEUTRAL_OK) return
          setup%point_matter(:,:,p) = setup%point_matter(:,:,p)/(point%e+point%p)
        end do
      end do
    end associate
    status = NEUTRAL_BAD_INPUT
    if (.not. all(ieee_is_finite(setup%point_xi))) return
    if (.not. all(ieee_is_finite(real(setup%point_density, wp))) .or. .not. all(ieee_is_finite(aimag(setup%point_density)))) &
      return
    if (.not. all(ieee_is_finite(real(setup%point_matter, wp))) .or. .not. all(ieee_is_finite(aimag(setup%point_matter)))) &
      return
    status = NEUTRAL_OK
  end subroutine prepare_surface_points

  ! Geometry, circular velocity and EOS state at product point p.
  subroutine displacement_surface_point(setup, p, point)
    type(displacement_qnm_setup), intent(in) :: setup
    integer, intent(in) :: p
    type(stationary_point), intent(out) :: point
    real(wp) :: norm_u

    call prepare_point_geometry(setup%grid%r_e*setup%point_x(p)/(1._wp-setup%point_x(p)), &
      setup%grid%mu(setup%point_ray(p)), setup%point_q(:,:,p), point)
    call circular_velocity(point%g, point%dg, setup%Omega, norm_u, point%u, point%uc, point%grad_log_ut)
    point%e = setup%point_maps(p)%e; point%p = setup%point_maps(p)%p
  end subroutine displacement_surface_point

  ! Trial stresses at product point p (point from displacement_surface_point): density, per unit response h n/cs2
  ! (delta e = -grad(log u^t).xi; no velocity or metric part, so point%e and point%p do not enter), and regular, at
  ! lambda the stress without the density response (e+p times a regular factor).
  subroutine displacement_surface_stress(setup, p, point, xi, status, lambda, density, regular)
    type(displacement_qnm_setup), intent(in) :: setup
    integer, intent(in) :: p
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: xi(4)
    integer, intent(out) :: status
    complex(wp), intent(in), optional :: lambda
    complex(wp), intent(out), optional :: density(4,4), regular(4,4)
    complex(wp), parameter :: zero_h(4,4) = (0._wp, 0._wp), zero_velocity(4) = (0._wp, 0._wp)

    status = NEUTRAL_OK
    if (present(density)) call trace_reversed_stress(point, -dot_product(point%grad_log_ut(2:3), xi(1:2)), 0._wp, &
      zero_velocity, zero_h, density)
    if (present(regular)) call displacement_point(point, setup%point_maps(p), lambda, xi, zero_h, status, regular, &
      fixed_rotation=setup%fixed_rotation, exclude_density_response=.true.)
  end subroutine displacement_surface_stress

  ! Surface rows of the sources (surface_moment_rows): per product point the density stress (kind 1) and the
  ! stress without the density response over e+p (kind 2) at lambda, unphased (carrier 1).
  subroutine displacement_surface_sources(setup, lambda, rhs, status)
    type(displacement_qnm_setup), intent(in) :: setup
    complex(wp), intent(in) :: lambda
    complex(wp), intent(inout) :: rhs(:,:)
    integer, intent(out) :: status
    type(stationary_point) :: point
    complex(wp), allocatable :: sources(:,:,:,:), rows(:,:,:,:), no_matter(:,:,:,:,:), no_nodal(:,:,:,:,:), &
      delta(:,:,:,:), zeroth(:,:,:,:,:), first_moment(:,:,:,:,:), point_factor(:)
    real(wp), allocatable :: point_phase(:)
    complex(wp) :: stress(4,4), factor(setup%grid%n_s)
    real(wp) :: phase(setup%grid%n_s), eight_pi
    integer :: n_mu, nt, i, j, p, k, row, lo, hi, first, last

    eight_pi = 8._wp*acos(-1._wp)
    n_mu = setup%grid%n_mu; nt = setup%nt
    status = NEUTRAL_OK
    factor = 1._wp; phase = 0._wp
    do j = 1, n_mu
      lo = setup%surface_first(j); hi = setup%surface_last(j)
      if (hi < lo) cycle
      first = count(setup%point_ray < j)+1; last = count(setup%point_ray <= j)
      allocate(sources(10,nt,0:0,first:last), point_factor(first:last), point_phase(first:last), &
        no_matter(10,0,1,0:0,first:last), no_nodal(10,0,1,0:0,lo:hi), rows(10,nt,0:0,lo:hi))
      point_factor = 1._wp; point_phase = 0._wp
      do p = first, last
        call displacement_surface_point(setup, p, point)
        do k = 1, nt
          call displacement_surface_stress(setup, p, point, setup%point_xi(:,k,p), status, lambda=lambda, regular=stress)
          if (status /= NEUTRAL_OK) return
          call helicity_components(setup%grid%r_e*setup%point_x(p)/(1._wp-setup%point_x(p)), setup%grid%mu(j), &
            eight_pi*stress/(point%e+point%p), sources(:,k,0,p))
        end do
      end do
      rows = 0._wp
      do i = lo, hi
        row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
        rows(:,:,0,i) = rhs(row:row+9,:)
      end do
      allocate(delta(10,nt,lo:hi,0:0), zeroth(10,0,1,lo:hi,0:0), first_moment(10,0,1,lo:hi,0:0))
      call surface_moment_rows(setup%surface_kernel, lo, hi, setup%grid%s, factor, phase, &
        setup%point_cell(first:last), &
        setup%point_x(first:last), setup%point_w(:,:,first:last), point_factor, point_phase, &
        setup%point_density(:,:,first:last), sources, no_matter, rows, no_nodal, delta, zeroth, first_moment)
      do i = lo, hi
        row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
        rhs(row:row+9,:) = rhs(row:row+9,:)+delta(:,:,i,0)
      end do
      deallocate(sources, point_factor, point_phase, no_matter, no_nodal, rows, delta, zeroth, first_moment)
    end do
  end subroutine displacement_surface_sources

  ! Surface rows of the matter (surface_moment_rows, carrier chi at phase_lambda through lambda order `order`):
  ! product-point columns per unit e+p, the nodal value-jet matter they replace; the moments are added to the value and
  ! d_r jets of blocks (node blocks in the layout of qnm_node_block).
  subroutine displacement_surface_matter(setup, phase_lambda, nodal, order, blocks)
    type(displacement_qnm_setup), intent(in) :: setup
    complex(wp), intent(in) :: phase_lambda
    complex(wp), intent(in) :: nodal(:,:,:,:)
    integer, intent(in) :: order
    complex(wp), intent(inout) :: blocks(10,10,6,setup%grid%n_s,setup%grid%n_mu,0:order)
    complex(wp), allocatable :: matter(:,:,:,:,:), nodal_matter(:,:,:,:,:), no_sources(:,:,:,:), no_rows(:,:,:,:), &
      delta(:,:,:,:), zeroth(:,:,:,:,:), first_moment(:,:,:,:,:), point_factor(:)
    real(wp), allocatable :: point_phase(:)
    complex(wp) :: factor(setup%grid%n_s)
    real(wp) :: phase(setup%grid%n_s)
    integer :: n_s, i, j, p, o, lo, hi, first, last

    n_s = setup%grid%n_s
    do i = 1, n_s
      factor(i) = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, phase_lambda)
      phase(i) = outgoing_phase_argument(setup%grid%s(i), setup%grid%r_e, setup%mass)
    end do
    do j = 1, setup%grid%n_mu
      lo = setup%surface_first(j); hi = setup%surface_last(j)
      if (hi < lo) cycle
      first = count(setup%point_ray < j)+1; last = count(setup%point_ray <= j)
      allocate(matter(10,10,1,0:order,first:last), point_factor(first:last), point_phase(first:last), &
        nodal_matter(10,10,1,0:order,lo:hi), no_sources(10,0,0:order,first:last), &
        no_rows(10,0,0:order,lo:hi))
      matter = 0._wp; nodal_matter = 0._wp
      do p = first, last
        matter(:,:,1,0,p) = setup%point_matter(:,:,p)
        point_factor(p) = outgoing_factor(setup%point_x(p), setup%grid%r_e, setup%mass, phase_lambda)
        point_phase(p) = outgoing_phase_argument(setup%point_x(p), setup%grid%r_e, setup%mass)
      end do
      do i = lo, hi
        nodal_matter(:,:,1,0,i) = nodal(:,:,i,j)
      end do
      allocate(delta(10,0,lo:hi,0:order), zeroth(10,10,1,lo:hi,0:order), first_moment(10,10,1,lo:hi,0:order))
      call surface_moment_rows(setup%surface_kernel, lo, hi, setup%grid%s, factor, phase, &
        setup%point_cell(first:last), &
        setup%point_x(first:last), setup%point_w(:,:,first:last), point_factor, point_phase, no_sources(:,:,0,:), &
        no_sources, matter, no_rows, nodal_matter, delta, zeroth, first_moment)
      do i = lo, hi
        do o = 0, order
          call add_surface_matter(blocks(:,:,:,i,j,o), zeroth(:,:,:,i,o), first_moment(:,:,:,i,o), &
            setup%grid%r_e/(1._wp-setup%grid%s(i))**2)
        end do
      end do
      deallocate(matter, point_factor, point_phase, nodal_matter, no_sources, no_rows, delta, zeroth, first_moment)
    end do
  end subroutine displacement_surface_matter

  ! The unphased grid source, affine in lambda (apply_displacement_grid_phase divides by the carrier).
  ! Nodal stress in the fluid, then the surface rows on the support.
  subroutine displacement_grid_rhs(setup, lambda, rhs, status)
    type(displacement_qnm_setup), intent(in) :: setup
    complex(wp), intent(in) :: lambda
    complex(wp), intent(out) :: rhs(:,:)
    integer, intent(out) :: status
    type(stationary_point) :: point
    complex(wp) :: stress(4,4), components(10)
    real(wp) :: eight_pi
    integer :: i, j, k, trial, index

    eight_pi = 8._wp*acos(-1._wp)
    rhs = 0._wp
    status = NEUTRAL_OK
    do j = 1, setup%grid%n_mu
      do i = 2, setup%grid%n_s-1
        if (.not. setup%fluid(i,j)) cycle
        call displacement_grid_point(setup, i, j, point)
        if (.not. (point%u(1) > 0._wp)) then
          status = NEUTRAL_BAD_INPUT
          return
        end if
        do trial = 1, setup%nt
          call displacement_grid_stress(setup, i, j, point, lambda, setup%xi(:,i,j,trial), stress, status)
          if (status /= NEUTRAL_OK) return
          call helicity_components(setup%grid%r(i), setup%grid%mu(j), eight_pi*stress, components)
          do k = 1, 10
            index = qnm_unknown_index(setup%grid%n_mu, setup%powers, k, i, j)
            rhs(index,trial) = components(k)
          end do
        end do
      end do
    end do
    call displacement_surface_sources(setup, lambda, rhs, status)
  end subroutine displacement_grid_rhs

  subroutine displacement_quadrature_point(setup, i, j, point, radius)
    type(displacement_qnm_setup), intent(in) :: setup
    integer, intent(in) :: i, j
    type(stationary_point), intent(out) :: point
    real(wp), intent(out) :: radius
    real(wp) :: norm_u

    radius = setup%grid%r_e*setup%x(i,j)/(1._wp-setup%x(i,j))
    call prepare_point_geometry(radius, setup%grid%mu(j), setup%q(:,:,i,j), point)
    call circular_velocity(point%g, point%dg, setup%Omega, norm_u, point%u, point%uc, point%grad_log_ut)
    point%e = setup%quad_maps(i,j)%e; point%p = setup%quad_maps(i,j)%p
  end subroutine displacement_quadrature_point

  ! Weighted weak form of rows 5:6. The surface term vanishes with beta.
  subroutine displacement_projection_column(setup, i, j, point, lambda, xi, h, b_test, dj_test, column, status)
    type(displacement_qnm_setup), intent(in) :: setup
    integer, intent(in) :: i, j
    type(stationary_point), intent(in) :: point
    complex(wp), intent(in) :: lambda, h(4,4)
    real(wp), intent(in) :: xi(4), b_test(:), dj_test(:)
    complex(wp), intent(out) :: column(:)
    integer, intent(out) :: status
    real(wp) :: b(1), dj(1)
    complex(wp) :: c1(size(column))

    call displacement_charge_terms(setup, i, j, point, lambda, reshape(xi, [4,1]), b, dj, status, &
      h, b_test, dj_test, column, c1)
    if (status == NEUTRAL_OK) column = column+lambda*c1
  end subroutine displacement_projection_column

  subroutine accumulate_displacement_cowling(setup, i, j, point, b_test, dj_test, d0, status)
    type(displacement_qnm_setup), intent(in) :: setup
    integer, intent(in) :: i, j
    type(stationary_point), intent(in) :: point
    real(wp), intent(out) :: b_test(:), dj_test(:)
    complex(wp), intent(inout) :: d0(:,:)
    integer, intent(out) :: status

    call displacement_charge_terms(setup, i, j, point, (0._wp, 0._wp), setup%quad_xi(:,i,j,:), &
      b_test, dj_test, status, d0=d0)
  end subroutine accumulate_displacement_cowling

  ! Row 7 can use a prescribed Gamma_1 while the background density gradient still uses the EOS sound speed.
  subroutine displacement_charge_terms(setup, i, j, point, lambda, xi, b, dj, status, h, b_test, dj_test, c0, c1, d0)
    type(displacement_qnm_setup), intent(in) :: setup
    integer, intent(in) :: i, j
    type(stationary_point), intent(in) :: point
    complex(wp), intent(in) :: lambda
    real(wp), intent(in) :: xi(:,:)
    real(wp), intent(out) :: b(:), dj(:)
    integer, intent(out) :: status
    complex(wp), intent(in), optional :: h(4,4)
    real(wp), intent(in), optional :: b_test(:), dj_test(:)
    complex(wp), intent(out), optional :: c0(:), c1(:)
    complex(wp), intent(inout), optional :: d0(:,:)
    real(wp) :: background(3,3), norm_u, u(4), uc(4), grad_log_ut(4), c, jc, z(size(b))
    complex(wp) :: hu(4), huu, driven_b(size(b)), driven_dj(size(b)), rotation(size(b)), pressure(size(b))
    complex(wp) :: motion(2,size(b)), momentum(2,size(b)), local(3,size(b))
    integer :: k

    status = NEUTRAL_BAD_INPUT
    if (.not. all(ieee_is_finite(point%g)) .or. .not. all(ieee_is_finite(point%dg))) return
    if (.not. all(ieee_is_finite(point%gi)) .or. .not. all(ieee_is_finite(point%connection))) return
    if (.not. all(ieee_is_finite([real(lambda,wp), aimag(lambda)])) .or. .not. all(ieee_is_finite(xi))) return
    if (present(h)) then
      if (.not. all(ieee_is_finite(real(h,wp))) .or. .not. all(ieee_is_finite(aimag(h)))) return
    end if
    associate(maps => setup%quad_maps(i,j), weight => setup%weight(i,j))
      background = background_of(maps)
      if (.not. all(ieee_is_finite(background)) .or. .not. ieee_is_finite(maps%cs2)) return
      if (maps%n <= 0._wp .or. maps%h <= 0._wp .or. maps%cs2 <= 0._wp) return
      call circular_velocity(point%g, point%dg, background(3,1), norm_u, u, uc, grad_log_ut)
      if (norm_u <= 0._wp) return
      motion = lambda*xi(1:2,:)
      if (.not. all(ieee_is_finite(real(motion,wp))) .or. .not. all(ieee_is_finite(aimag(motion)))) return

      c = -maps%fluid(3,1)/maps%h
      jc = maps%j*c
      b = -matmul(maps%displacement(1,:), xi)/maps%n
      dj = -matmul(maps%displacement(2,:), xi)
      driven_b = b
      driven_dj = dj
      huu = 0._wp
      if (present(h)) then
        hu = matmul(h, u)
        huu = sum(u*hu)
        driven_b = driven_b-0.5_wp*(huu+sum(point%gi*h))
        driven_dj = driven_dj-maps%h*(hu(4)+0.5_wp*uc(4)*huu)
      end if
      rotation = 0._wp
      if (setup%fixed_rotation) then
        if (.not. all(ieee_is_finite(maps%inverse_fixed))) return
        jc = 0._wp
      else
        if (.not. all(ieee_is_finite(maps%inverse)) .or. maps%kappa_tilde == 0._wp) return
        rotation = (driven_dj-jc*driven_b)/maps%kappa_tilde
      end if
      pressure = driven_b-u(1)*uc(4)*rotation
      local(1,:) = maps%n*pressure
      local(2,:) = maps%h*c*pressure
      local(3,:) = rotation
      if (.not. all(ieee_is_finite(real(local,wp))) .or. .not. all(ieee_is_finite(aimag(local)))) return

      pressure = maps%energy*(c*driven_b-0.5_wp*huu)
      if (present(h) .or. lambda /= (0._wp, 0._wp)) then
        momentum = u(1)*matmul(point%g(2:3,2:3), motion)
        if (present(h)) momentum(:,1) = momentum(:,1)+hu(2:3)
        momentum = maps%h*momentum
      end if
      if (present(d0)) then
        z = dj-jc*b
        do k = 1, size(b)
          d0(:,k) = d0(:,k)+weight*(b*real(pressure(k),wp)+z*real(rotation(k),wp))
        end do
        if (lambda /= (0._wp, 0._wp)) then
          do k = 1, size(b)
            d0(:,k) = d0(:,k)+weight*lambda*(setup%quad_xi(1,i,j,:)*momentum(1,k)+ &
              setup%quad_xi(2,i,j,:)*momentum(2,k))
          end do
        end if
      end if
      if (present(h)) then
        c0 = weight*(b_test*pressure(1)+(dj_test-jc*b_test)*rotation(1))
        c1 = weight*(setup%quad_xi(1,i,j,:)*momentum(1,1)+setup%quad_xi(2,i,j,:)*momentum(2,1))
      end if
    end associate
    status = NEUTRAL_OK
  end subroutine displacement_charge_terms

  ! The metric and its radial slope at the quadrature points come from one interpolant per point (interp_stencil) that
  ! carries the surface power (s_*-s)**(q+1) of the lapse and spatial trace, q = 1/(Gamma-1) of the EOS tail.
  subroutine prepare_displacement_projection(setup, projection, status)
    use eos_mod, only: tail_gamma
    type(displacement_qnm_setup), intent(in) :: setup
    type(displacement_projection), intent(out) :: projection
    integer, intent(out) :: status
    type(stationary_point) :: point
    complex(wp), parameter :: zero = (0._wp, 0._wp), one = (1._wp, 0._wp)
    real(wp), parameter :: zero_xi(4,1) = 0._wp
    real(wp) :: b(1), dj(1), radius, b_test(setup%nt), dj_test(setup%nt), log_beta_r, e_weight, log_phase_r
    complex(wp) :: phase_jet(6,6), lapse(10), lapse_r(10)
    complex(wp) :: frame(6,4,4,10)
    integer :: i, j, k, n, nt, n_s, n_mu, n_q, first, last

    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt; n_q = size(setup%x,1)-1
    n = qnm_unknown_index(n_mu, setup%powers, 10, n_s, n_mu)
    allocate(projection%rhs0(n,nt), projection%rhs1(n,nt), projection%d0(nt,nt))
    allocate(projection%c0(nt,10,n_q,n_mu), projection%c1(nt,10,n_q,n_mu))
    allocate(projection%weights(2*n_order+3,n_q,n_mu), projection%first(n_q,n_mu))
    allocate(projection%weights_r(2*n_order+3,n_q,n_mu), projection%lapse_test(nt,2,n_q,n_mu), &
      projection%lapse_q(10,3,n_q,n_mu))
    call displacement_grid_rhs(setup, zero, projection%rhs0, status)
    if (status /= NEUTRAL_OK) return
    call displacement_grid_rhs(setup, one, projection%rhs1, status)
    if (status /= NEUTRAL_OK) return
    projection%rhs1 = projection%rhs1-projection%rhs0
    projection%d0 = zero
    last = 1
    do j = 1, n_mu
      do i = 1, n_q
        call interp_stencil(setup%grid%s, setup%x(i,j), first, projection%weights(:,i,j), projection%weights_r(:,i,j), &
          setup%x(n_q+1,j), 1._wp/(tail_gamma-1._wp)+1._wp)
        projection%weights_r(:,i,j) = projection%weights_r(:,i,j)*(1._wp-setup%x(i,j))**2/setup%grid%r_e
        projection%first(i,j) = first
        do k = 1, size(projection%weights,1)
          if (projection%weights(k,i,j) /= 0._wp .or. projection%weights_r(k,i,j) /= 0._wp) &
            last = max(last, first+k-1)
        end do
        call displacement_quadrature_point(setup, i, j, point, radius)
        call helicity_frame_jets(radius, setup%grid%mu(j), frame)
        call accumulate_displacement_cowling(setup, i, j, point, b_test, dj_test, projection%d0, status)
        if (status /= NEUTRAL_OK) return
        associate(maps => setup%quad_maps(i,j))
          ! For the helical lapse f = -h_uu/2, use E psi^r d_r f in place of b_r E f.
          ! The analytic derivative and the weak return use the same radial interpolant.
          log_beta_r = maps%ell(1)*(1._wp+1._wp/maps%cs2)
          do k = 1, 4
            log_beta_r = log_beta_r+point%connection(k,k,2)
          end do
          e_weight = setup%weight(i,j)*maps%h/maps%ut
          projection%lapse_test(:,1,i,j) = e_weight*setup%quad_xi(1,i,j,:)
          projection%lapse_test(:,2,i,j) = e_weight*(setup%quad_xi(3,i,j,:)+log_beta_r*setup%quad_xi(1,i,j,:))
        end associate
        call outgoing_phase(setup%x(i,j), setup%grid%r_e, setup%mass, zero, phase_jet, log_phase_r)
        do k = 1, 10
          lapse(k) = -0.5_wp*sum(point%u*matmul(frame(1,:,:,k),point%u))
          lapse_r(k) = -0.5_wp*sum(point%u*matmul(frame(2,:,:,k),point%u)) &
            +(2._wp*point%grad_log_ut(2)+phase_jet(2,1))*lapse(k)
        end do
        projection%lapse_q(:,1,i,j) = lapse
        projection%lapse_q(:,2,i,j) = lapse_r
        projection%lapse_q(:,3,i,j) = log_phase_r*lapse
        do k = 1, 10
          call displacement_charge_terms(setup, i, j, point, zero, zero_xi, b, dj, status, frame(1,:,:,k), &
            b_test, dj_test, projection%c0(:,k,i,j), projection%c1(:,k,i,j))
          if (status /= NEUTRAL_OK) return
        end do
      end do
    end do
    projection%last_column = qnm_unknown_index(n_mu, setup%powers, 10, last, n_mu)
  end subroutine prepare_displacement_projection

  ! The carrier chi is taken at phase_lambda (default lambda; -lambda for the incoming control).
  subroutine apply_displacement_grid_phase(setup, projection, lambda, rhs, derivative_order, phase_lambda)
    type(displacement_qnm_setup), intent(in) :: setup
    type(displacement_projection), intent(in) :: projection
    complex(wp), intent(in) :: lambda
    complex(wp), intent(out) :: rhs(:,:)
    integer, intent(in), optional :: derivative_order
    complex(wp), intent(in), optional :: phase_lambda
    complex(wp) :: chi, carrier_lambda
    real(wp) :: phase
    integer :: i, j, first, last, n_mu, order

    order = 0
    if (present(derivative_order)) order = derivative_order
    carrier_lambda = lambda
    if (present(phase_lambda)) carrier_lambda = phase_lambda
    n_mu = setup%grid%n_mu
    rhs = 0._wp
    do i = 2, setup%grid%n_s-1
      if (.not. any(setup%fluid(i,:) .or. setup%support(i,:))) cycle
      chi = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, carrier_lambda)
      if (order > 0) phase = outgoing_phase_argument(setup%grid%s(i), setup%grid%r_e, setup%mass)
      do j = 1, n_mu
        if (.not. (setup%fluid(i,j) .or. setup%support(i,j))) cycle
        first = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
        last = first+9
        rhs(first:last,:) = (projection%rhs0(first:last,:)+lambda*projection%rhs1(first:last,:))/chi
        select case (order)
        case (1)
          rhs(first:last,:) = projection%rhs1(first:last,:)/chi+phase*rhs(first:last,:)
        case (2)
          rhs(first:last,:) = phase*(2._wp*projection%rhs1(first:last,:)/chi+phase*rhs(first:last,:))
        end select
      end do
    end do
  end subroutine apply_displacement_grid_phase

  ! The carrier chi and its radial slope are taken at phase_lambda (default lambda), as in apply_displacement_grid_phase.
  subroutine displacement_projection_matrix(setup, projection, lambda, matrix, lapse_data, lapse_order, phase_lambda)
    type(displacement_qnm_setup), intent(in) :: setup
    type(displacement_projection), target, intent(in) :: projection
    complex(wp), intent(in) :: lambda
    complex(wp), intent(out) :: matrix(:,:)
    type(displacement_projection), intent(in), optional, target :: lapse_data
    integer, intent(in), optional :: lapse_order
    complex(wp), intent(in), optional :: phase_lambda
    complex(wp) :: chi, column(setup%nt,10), scale, local_column(setup%nt,10), carrier_lambda
    complex(wp) :: derivative_column(setup%nt,10), lapse_value(10), lapse_slope(10), lambda_slope(10)
    type(displacement_projection), pointer :: lapse
    real(wp) :: phase
    integer :: order
    integer :: i, j, k, offset, node, index, n_mu

    n_mu = setup%grid%n_mu
    order = 0
    if (present(lapse_order)) order = lapse_order
    carrier_lambda = lambda
    if (present(phase_lambda)) carrier_lambda = phase_lambda
    lapse => projection
    if (present(lapse_data)) lapse => lapse_data
    matrix = 0._wp
    do j = 1, n_mu
      do i = 1, size(projection%first,1)
        chi = outgoing_factor(setup%x(i,j), setup%grid%r_e, setup%mass, carrier_lambda)
        column = projection%c0(:,:,i,j)+lambda*projection%c1(:,:,i,j)
        phase = outgoing_phase_argument(setup%x(i,j), setup%grid%r_e, setup%mass)
        lapse_value = lapse%lapse_q(:,1,i,j)
        lambda_slope = lapse%lapse_q(:,3,i,j)
        lapse_slope = lapse%lapse_q(:,2,i,j)+carrier_lambda*lambda_slope
        select case (order)
        case (1)
          lapse_slope = lambda_slope-phase*lapse_slope
          lapse_value = -phase*lapse_value
        case (2)
          lapse_slope = phase*(phase*lapse_slope-2._wp*lambda_slope)
          lapse_value = phase**2*lapse_value
        end select
        do k = 1, 10
          column(:,k) = column(:,k)+(lapse_value(k)*lapse%lapse_test(:,2,i,j) &
            +lapse_slope(k)*lapse%lapse_test(:,1,i,j))
          derivative_column(:,k) = lapse_value(k)*lapse%lapse_test(:,1,i,j)
        end do
        do offset = 1, size(projection%weights,1)
          if (projection%weights(offset,i,j) == 0._wp .and. lapse%weights_r(offset,i,j) == 0._wp) cycle
          scale = projection%weights(offset,i,j)*chi
          local_column = scale*column+chi*lapse%weights_r(offset,i,j)*derivative_column
          node = projection%first(i,j)+offset-1
          if (node == 1) then
            do k = 1, 10
              index = qnm_unknown_index(n_mu, setup%powers, k, node, j)
              if (index > 0) matrix(:,index) = matrix(:,index)+local_column(:,k)
            end do
          else
            index = qnm_unknown_index(n_mu, setup%powers, 1, node, j)
            matrix(:,index:index+9) = matrix(:,index:index+9)+local_column
          end if
        end do
      end do
    end do
  end subroutine displacement_projection_matrix

  ! Form the local phase jets at this lambda, then share the value route's phase and scatter.
  subroutine displacement_projection_derivatives(setup, projection, lambda, first, second, with_second)
    type(displacement_qnm_setup), intent(in) :: setup
    type(displacement_projection), intent(in) :: projection
    complex(wp), intent(in) :: lambda
    complex(wp), allocatable, intent(out) :: first(:,:), second(:,:)
    logical, intent(in) :: with_second
    type(displacement_projection) :: local_jet
    complex(wp) :: column(setup%nt,10)
    real(wp) :: phase
    integer :: n_q, n_mu, i, j, order

    n_q = size(projection%first,1); n_mu = setup%grid%n_mu
    local_jet%first = projection%first
    local_jet%weights = projection%weights
    allocate(local_jet%c0(setup%nt,10,n_q,n_mu), local_jet%c1(setup%nt,10,n_q,n_mu))
    local_jet%c1 = 0._wp
    do order = 1, merge(2, 1, with_second)
      do j = 1, n_mu
        do i = 1, n_q
          column = projection%c0(:,:,i,j)+lambda*projection%c1(:,:,i,j)
          phase = outgoing_phase_argument(setup%x(i,j), setup%grid%r_e, setup%mass)
          select case (order)
          case (1)
            local_jet%c0(:,:,i,j) = projection%c1(:,:,i,j)-phase*column
          case (2)
            local_jet%c0(:,:,i,j) = phase*(phase*column-2._wp*projection%c1(:,:,i,j))
          end select
        end do
      end do
      if (order == 1) then
        allocate(first(setup%nt,projection%last_column))
        call displacement_projection_matrix(setup, local_jet, lambda, first, projection, order)
      else
        allocate(second(setup%nt,projection%last_column))
        call displacement_projection_matrix(setup, local_jet, lambda, second, projection, order)
      end if
    end do
  end subroutine displacement_projection_derivatives

  ! mu(omega) is the smallest-modulus eigenvalue of (S(omega), T) at lambda = i omega.
  ! Route                                 Evaluation
  ! Metric (outgoing or incoming phase)   affine weak projection (the given cache or a local one), optional pencil
  !                                       jets on the outgoing coefficient form
  ! Cowling pencil_only with projection   cached stiffness and Gram terms, with optional jets
  ! Cowling QZ                            direct weak projection
  ! With the metric, evaluate node blocks N and metric sources B/chi, chi at the outgoing or reversed phase.
  ! Assemble and scale A = J N and factor once. Solve for U and, on the coefficient form, U' and U'' as requested.
  ! Project S = D + chi C U, with chi included in the projection matrix, and apply the product rule for its jets.
  ! Refuses lambda = 0 and non-finite omega before assembly. Diagnostics of the selected eigenvector: baryon
  ! number |sum beta b| / sum |beta b|, the strong-form Euler rows 5:6 on the fluid grid nodes (lambda delta q_A +
  ! d_A delta E + j d_A delta Omega; RMS of the defect over the RMS of its terms; interior: stencils inside nodes
  ! 2..surface, band: the rest), local_rows = the largest term-scaled residual of rows 3 and 4 after the local
  ! solve on those nodes, the sign changes of Re xi^r along the ray nearest the equator (radial_nodes) and the
  ! largest count over all rays (ray_nodes). pencil returns S(omega) once its eigenvalue is found, value_domega
  ! d mu/d omega from both eigenvectors and the full dS/dlambda (smallest_qnm_eigenvalue).
  ! Lambda derivatives are available in Cowling and on the outgoing coefficient form. pencil_only skips QZ; with the
  ! metric it returns in metric the response U metric_coefficients to the given trial coefficients.
  ! pencil_dlambda_action replaces the full pencil outputs and returns dS/dlambda applied to metric_coefficients.
  ! With it, anchor evaluates at lambda = i anchor on the factor setup holds there (refused otherwise, no LU) and
  ! returns metric and the action at omega by the order-2 series of U and the order-1 series of dS/dlambda.
  subroutine evaluate_displacement_qnm(setup, omega, value, status, cowling, incoming_phase, coefficients, metric, &
      isolation, rcond, band_residual, reduced_residual, baryon_ratio, euler_interior, euler_band, radial_nodes, &
      local_rows, ray_nodes, diagnostic_status, pencil, skip_rcond, shared_operator, factorizations, skip_residual, &
      projection, pencil_dlambda, pencil_dlambda2, pencil_only, metric_coefficients, value_domega, pencil_dlambda_action, &
      anchor)
    type(displacement_qnm_setup), intent(inout), target :: setup
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    integer, intent(out) :: status
    logical, intent(in), optional :: cowling, incoming_phase
    complex(wp), intent(out), optional :: value_domega
    complex(wp), intent(in), optional :: metric_coefficients(:), anchor
    complex(wp), allocatable, intent(out), optional :: coefficients(:), metric(:), pencil(:,:)
    complex(wp), allocatable, intent(out), optional :: pencil_dlambda(:,:), pencil_dlambda2(:,:), pencil_dlambda_action(:)
    real(wp), intent(out), optional :: isolation, rcond, band_residual, reduced_residual, baryon_ratio
    real(wp), intent(out), optional :: euler_interior, euler_band, local_rows(2)
    integer, intent(out), optional :: radial_nodes, ray_nodes, diagnostic_status
    logical, intent(in), optional :: skip_rcond, skip_residual, pencil_only
    type(displacement_qnm_operator), intent(in), target, optional :: shared_operator
    type(displacement_projection), intent(in), target, optional :: projection
    integer, intent(out), optional :: factorizations
    type(stationary_point) :: point
    complex(wp), allocatable :: matter(:,:,:,:,:), solutions(:,:), u_values(:,:,:,:), S(:,:)
    complex(wp), allocatable :: vector(:), rhs(:,:), projection_matrix(:,:)
    complex(wp), allocatable :: solutions_dlambda(:,:), solutions_dlambda2(:,:), projection_dlambda(:,:), &
      projection_dlambda2(:,:), dS(:,:), d2S(:,:)
    complex(wp), allocatable :: nodal_matter(:,:,:,:), surface(:,:,:,:,:,:)
    complex(wp), allocatable :: u_jets(:,:,:,:,:), du_jets(:,:,:,:,:), field(:,:,:,:)
    integer, allocatable :: closure_width(:,:)
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    type(displacement_projection), target :: local_projection
    type(displacement_projection), pointer :: projection_cache
    type(block_row), pointer :: vacuum_terms(:,:)
    integer, allocatable, target :: local_first(:)
    integer, pointer :: block_first(:)
    complex(wp) :: lambda, phase_lambda, frame(6,4,4,10), h(4,4), step
    complex(wp), parameter :: zero_h(4,4) = (0._wp, 0._wp), one = (1._wp, 0._wp), two = (2._wp, 0._wp)
    complex(wp) :: u_point(10)
    real(wp) :: nan, residual, local_rcond, local_isolation, rr
    real(wp) :: reduced_numerator, pencil_norm, coefficient_norm
    real(wp) :: b_test(setup%nt), dj_test(setup%nt)
    integer :: n_s, n_mu, n_q, nt, n, i, j, k, jj, index, band, n_factorizations, last_column, columns
    logical :: drop_metric, coefficient_path, with_derivative, with_second, only_pencil, cached_cowling, directional
    logical :: mixed_nodes(setup%grid%n_s,setup%grid%n_mu)

    nan = ieee_value(1._wp, ieee_quiet_nan)
    if (present(factorizations)) factorizations = 0
    value = cmplx(nan, nan, wp)
    if (present(value_domega)) value_domega = value
    if (present(isolation)) isolation = nan
    if (present(rcond)) rcond = nan
    if (present(band_residual)) band_residual = nan
    if (present(reduced_residual)) reduced_residual = nan
    if (present(baryon_ratio)) baryon_ratio = nan
    if (present(euler_interior)) euler_interior = nan
    if (present(euler_band)) euler_band = nan
    if (present(local_rows)) local_rows = nan
    if (present(radial_nodes)) radial_nodes = -1
    if (present(ray_nodes)) ray_nodes = -1
    if (present(diagnostic_status)) diagnostic_status = NEUTRAL_OK
    status = NEUTRAL_BAD_INPUT
    if (setup%status /= NEUTRAL_OK) return
    if (.not. ieee_is_finite(real(omega, wp)) .or. .not. ieee_is_finite(aimag(omega))) return
    lambda = ii*omega
    if (present(anchor)) then
      lambda = ii*anchor
      step = ii*omega-lambda
    end if
    status = NEUTRAL_DEGENERATE
    if (lambda == (0._wp, 0._wp)) return
    drop_metric = .false.
    if (present(cowling)) drop_metric = cowling
    only_pencil = .false.
    if (present(pencil_only)) only_pencil = pencil_only
    directional = present(pencil_dlambda_action)
    if (directional) then
      status = NEUTRAL_BAD_INPUT
      if (.not. only_pencil .or. drop_metric .or. .not. present(metric_coefficients)) return
      if (present(pencil) .or. present(pencil_dlambda) .or. present(pencil_dlambda2) .or. present(value_domega)) return
      if (size(metric_coefficients) /= setup%nt) return
      if (.not. all(ieee_is_finite(real(metric_coefficients,wp))) .or. &
        .not. all(ieee_is_finite(aimag(metric_coefficients)))) return
    else if (only_pencil .and. .not. present(pencil)) then
      status = NEUTRAL_BAD_INPUT
      return
    end if
    if (present(anchor)) then
      status = NEUTRAL_BAD_INPUT
      if (.not. directional .or. setup%factor_lambda /= lambda) return
    end if
    phase_lambda = lambda
    if (present(incoming_phase)) then
      if (incoming_phase) phase_lambda = -lambda
    end if
    with_second = present(pencil_dlambda2) .or. present(anchor)
    with_derivative = present(pencil_dlambda) .or. present(value_domega) .or. with_second .or. directional
    coefficient_path = setup%coefficient_form .and. phase_lambda == lambda
    nullify(projection_cache)
    if (present(projection)) then
      if (allocated(projection%first)) projection_cache => projection
    end if
    if (.not. drop_metric) then
      status = NEUTRAL_BAD_INPUT
      if (with_derivative .and. .not. coefficient_path) return
      if (.not. associated(projection_cache)) then
        call prepare_displacement_projection(setup, local_projection, status)
        if (status /= NEUTRAL_OK) return
        projection_cache => local_projection
      end if
    end if
    cached_cowling = associated(projection_cache) .and. drop_metric .and. only_pencil
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt; n_q = size(setup%x,1)-1
    n = qnm_unknown_index(n_mu, setup%powers, 10, n_s, n_mu)
    columns = merge(1, nt, directional)
    if (.not. cached_cowling .and. .not. directional) then
      allocate(solutions(n,nt))
      solutions = 0._wp
    end if
    if (.not. drop_metric) then
      ! Matter block (per omega unless the coefficient form holds it) and right-hand sides (displacement part over
      ! chi, lambda through v^A = lambda xi^A).
      mixed_nodes = .false.
      if (.not. coefficient_path) then
        call displacement_matter_block(setup, matter, status)
        if (status /= NEUTRAL_OK) return
        nodal_matter = matter(:,:,1,:,:)
        call displacement_surface_matter(setup, phase_lambda, nodal_matter, 0, matter)
        deallocate(nodal_matter)
      else
        ! The surface matter rows carry chi(y)/chi(s_i), not polynomial in lambda: added per lambda to the terms.
        allocate(surface(10,10,6,n_s,n_mu,0:merge(2, merge(1, 0, with_derivative), with_second)))
        surface = 0._wp
        call displacement_surface_matter(setup, lambda, setup%kernel_matter, ubound(surface,6), surface)
      end if
      allocate(rhs(n,nt))
      call apply_displacement_grid_phase(setup, projection_cache, lambda, rhs, phase_lambda=phase_lambda)
      if (directional) then
        status = NEUTRAL_LINEAR_FAILURE
        if (.not. all(ieee_is_finite(real(rhs,wp))) .or. .not. all(ieee_is_finite(aimag(rhs)))) return
        rhs = reshape(matmul(rhs, metric_coefficients), [n,1])
      end if
      if (present(shared_operator)) then
        block_first => shared_operator%block_first
      else
        call qnm_radial_blocks(n_s, n_mu, setup%powers, local_first)
        block_first => local_first
      end if
      if (coefficient_path) then
        if (present(shared_operator)) then
          vacuum_terms => shared_operator%vacuum_terms
        else
          vacuum_terms => setup%vacuum_terms
        end if
        if (present(anchor)) then
          call solve_block_system(block_first, rhs, residual, status, n_factorizations, local_rcond, &
            skip_rcond=.true., sample_factor=setup%factor, skip_residual=.true.)
        else
          ! Node blocks per assembly window: vacuum rows at lambda, the matter block and the surface rows (surface_terms).
          setup%factor_lambda = (0._wp, 0._wp)
          call assemble_qnm_field_band(setup%grid, lambda, 0, setup%mass, setup%powers, matrix, row_scale, band, &
            status, block_first=block_first, mixed_nodes=mixed_nodes, rhs=rhs, residual=residual, &
            factors=n_factorizations, rcond=local_rcond, skip_rcond=skip_rcond, factor=setup%factor, &
            skip_residual=skip_residual, vacuum_terms=vacuum_terms, closure_terms=surface_terms)
          if (status == NEUTRAL_OK) setup%factor_lambda = lambda
        end if
      else
        setup%factor_lambda = (0._wp, 0._wp)
        call assemble_qnm_field_band(setup%grid, lambda, 0, setup%mass, setup%powers, matrix, row_scale, band, &
          status, matter_block=matter, incoming_phase=incoming_phase, block_first=block_first, mixed_nodes=mixed_nodes, &
          rhs=rhs, residual=residual, factors=n_factorizations, rcond=local_rcond, skip_rcond=skip_rcond, &
          factor=setup%factor, skip_residual=skip_residual)
      end if
      if (n_factorizations < 0) return
      if (present(factorizations)) factorizations = n_factorizations
      if (present(rcond)) rcond = local_rcond
      if (present(band_residual)) band_residual = residual
      if (status /= NEUTRAL_OK) return
      call move_alloc(rhs, solutions)
      if (with_derivative) then
        ! Differentiate A U = B in unscaled coordinates, then apply the same row-scaled LU to each RHS.
        closure_width = merge(2,0,setup%support)
        allocate(u_jets(2,n_s,n_mu,10,columns))
        do jj = 1, columns
          call helicity_field_jets(setup%grid, setup%powers, solutions(:,jj), field, &
            radial_reach=setup%grid%radial_reach, jet_count=2)
          u_jets(:,:,:,:,jj) = field
        end do
        allocate(solutions_dlambda(n,nt))
        call apply_displacement_grid_phase(setup, projection_cache, lambda, solutions_dlambda, derivative_order=1)
        if (directional) then
          status = NEUTRAL_LINEAR_FAILURE
          if (.not. all(ieee_is_finite(real(solutions_dlambda,wp))) .or. &
            .not. all(ieee_is_finite(aimag(solutions_dlambda)))) return
          solutions_dlambda = reshape(matmul(solutions_dlambda, metric_coefficients), [n,1])
        end if
        call subtract_metric_derivative(setup%grid, setup%powers, vacuum_terms, setup%mass, lambda, u_jets, 1, 1._wp, &
          solutions_dlambda, surface_terms, closure_width)
        call solve_block_system(block_first, solutions_dlambda, residual, status, n_factorizations, &
          skip_rcond=.true., sample_factor=setup%factor, skip_residual=.true.)
        if (present(factorizations)) factorizations = factorizations+n_factorizations
        if (status /= NEUTRAL_OK) return
        if (with_second) then
          allocate(du_jets(2,n_s,n_mu,10,columns))
          do jj = 1, columns
            call helicity_field_jets(setup%grid, setup%powers, solutions_dlambda(:,jj), field, &
              radial_reach=setup%grid%radial_reach, jet_count=2)
            du_jets(:,:,:,:,jj) = field
          end do
          allocate(solutions_dlambda2(n,nt))
          call apply_displacement_grid_phase(setup, projection_cache, lambda, solutions_dlambda2, derivative_order=2)
          if (directional) then
            status = NEUTRAL_LINEAR_FAILURE
            if (.not. all(ieee_is_finite(real(solutions_dlambda2,wp))) .or. &
              .not. all(ieee_is_finite(aimag(solutions_dlambda2)))) return
            solutions_dlambda2 = reshape(matmul(solutions_dlambda2, metric_coefficients), [n,1])
          end if
          call subtract_metric_derivative(setup%grid, setup%powers, vacuum_terms, setup%mass, lambda, du_jets, 1, 2._wp, &
            solutions_dlambda2, surface_terms, closure_width)
          call subtract_metric_derivative(setup%grid, setup%powers, vacuum_terms, setup%mass, lambda, u_jets, 2, 1._wp, &
            solutions_dlambda2, surface_terms, closure_width)
          deallocate(du_jets)
          call solve_block_system(block_first, solutions_dlambda2, residual, status, n_factorizations, &
            skip_rcond=.true., sample_factor=setup%factor, skip_residual=.true.)
          if (present(factorizations)) factorizations = factorizations+n_factorizations
          if (status /= NEUTRAL_OK) return
        end if
        deallocate(u_jets)
      end if
      if (.not. directional .and. (present(euler_interior) .or. present(euler_band) .or. present(local_rows))) then
        allocate(u_values(n_s,n_mu,10,nt))
        u_values = 0._wp
        do k = 1, 10
          do j = 1, n_mu
            do i = 1, n_s
              index = qnm_unknown_index(n_mu, setup%powers, k, i, j)
              if (index > 0) u_values(i,j,k,:) = solutions(index,:)
            end do
          end do
        end do
      end if
    end if
    ! Weak form of rows 5:6 against the trials, weight beta: psi^A lambda delta q_A + b (delta E + j delta Omega)
    ! + dj delta Omega, b = -(row-3 displacement part)/n, dj = -(row-4 displacement part) (energy form of
    ! axisymmetric_neutral_mod.f90:298-299, :474-475); the boundary term carries beta = 0 at the surface. In the metric
    ! return the radial part of b E f, f = -h_uu/2 the helical lapse, enters as E psi^r d_r f
    ! (prepare_displacement_projection).
    allocate(S(nt,nt))
    if (.not. drop_metric .or. cached_cowling) S = projection_cache%d0+lambda**2*setup%gram
    if (.not. drop_metric) then
      if (directional) S = reshape(matmul(S, metric_coefficients), [nt,1])
      last_column = projection_cache%last_column
      allocate(projection_matrix(nt,last_column))
      call displacement_projection_matrix(setup, projection_cache, lambda, projection_matrix, phase_lambda=phase_lambda)
      if (directional) then
        status = NEUTRAL_BAD_INPUT
        if (.not. all(ieee_is_finite(real(projection_matrix,wp))) .or. &
          .not. all(ieee_is_finite(aimag(projection_matrix)))) return
      end if
      call zgemm('N', 'N', nt, columns, last_column, one, projection_matrix, nt, solutions, n, one, S, nt)
      if (with_derivative) then
        call displacement_projection_derivatives(setup, projection_cache, lambda, projection_dlambda, &
          projection_dlambda2, with_second)
        if (present(pencil_dlambda) .or. present(value_domega) .or. directional) then
          dS = (2._wp*lambda)*setup%gram
          if (directional) then
            if (.not. all(ieee_is_finite(real(projection_dlambda,wp))) .or. &
              .not. all(ieee_is_finite(aimag(projection_dlambda)))) return
            dS = reshape(matmul(dS, metric_coefficients), [nt,1])
          end if
          call zgemm('N', 'N', nt, columns, last_column, one, projection_dlambda, nt, solutions, n, one, dS, nt)
          call zgemm('N', 'N', nt, columns, last_column, one, projection_matrix, nt, solutions_dlambda, n, one, dS, nt)
        end if
        if (with_second) then
          d2S = two*setup%gram
          if (directional) d2S = reshape(matmul(d2S, metric_coefficients), [nt,1])
          call zgemm('N', 'N', nt, columns, last_column, one, projection_dlambda2, nt, solutions, n, one, d2S, nt)
          call zgemm('N', 'N', nt, columns, last_column, two, projection_dlambda, nt, solutions_dlambda, n, one, d2S, nt)
          call zgemm('N', 'N', nt, columns, last_column, one, projection_matrix, nt, solutions_dlambda2, n, one, d2S, nt)
        end if
      end if
    else if (.not. cached_cowling) then
      S = 0._wp
      do j = 1, n_mu
        do i = 1, n_q
          call displacement_quadrature_point(setup, i, j, point, rr)
          call displacement_charge_terms(setup, i, j, point, lambda, setup%quad_xi(:,i,j,:), b_test, dj_test, status, d0=S)
          if (status /= NEUTRAL_OK) return
        end do
      end do
    end if
    if (drop_metric) then
      if (present(pencil_dlambda) .or. present(value_domega)) dS = (2._wp*lambda)*setup%gram
      if (with_second) d2S = two*setup%gram
    end if
    status = NEUTRAL_BAD_INPUT
    if (allocated(dS)) then
      if (.not. all(ieee_is_finite(real(dS,wp))) .or. .not. all(ieee_is_finite(aimag(dS)))) return
    end if
    if (allocated(d2S)) then
      if (.not. all(ieee_is_finite(real(d2S,wp))) .or. .not. all(ieee_is_finite(aimag(d2S)))) return
    end if
    if (only_pencil) then
      if (.not. all(ieee_is_finite(real(S,wp))) .or. .not. all(ieee_is_finite(aimag(S)))) return
      if (directional) then
        if (present(anchor)) then
          solutions(:,1) = solutions(:,1)+step*solutions_dlambda(:,1)+(0.5_wp*step**2)*solutions_dlambda2(:,1)
          dS(:,1) = dS(:,1)+step*d2S(:,1)
        end if
        if (present(metric)) metric = solutions(:,1)
        pencil_dlambda_action = dS(:,1)
        status = NEUTRAL_OK
        return
      end if
      if (present(metric) .and. present(metric_coefficients) .and. .not. drop_metric) then
        if (size(metric_coefficients) /= nt) return
        metric = matmul(solutions, metric_coefficients)
      end if
      call move_alloc(S, pencil)
      if (present(pencil_dlambda)) call move_alloc(dS, pencil_dlambda)
      if (with_second) call move_alloc(d2S, pencil_dlambda2)
      status = NEUTRAL_OK
      return
    end if
    allocate(vector(nt))
    if (present(value_domega)) then
      call smallest_qnm_eigenvalue(S, setup%gram, value, vector, local_isolation, status, pencil_dlambda=dS, &
        value_domega=value_domega)
    else
      call smallest_qnm_eigenvalue(S, setup%gram, value, vector, local_isolation, status)
    end if
    ! The spherical Cowling pencil has a definite kinetic Gram and a real spectrum at real omega.
    ! Retry with real QZ if complex QZ fails to converge on the exactly real pencil.
    if (status == NEUTRAL_LINEAR_FAILURE .and. drop_metric .and. setup%Omega == 0._wp .and. aimag(omega) == 0._wp) then
      if (any(aimag(S) /= 0._wp)) return
      block
        real(wp), allocatable :: stiffness(:,:), kinetic(:,:), values(:), vectors(:,:), modulus(:)
        integer :: info, best, peak

        allocate(stiffness(nt,nt), kinetic(nt,nt), values(nt), vectors(nt,nt), modulus(nt))
        stiffness = real(S,wp); kinetic = setup%gram
        call real_generalized_eigenpairs(stiffness, kinetic, values, vectors, info)
        if (info /= 0) return
        modulus = merge(abs(values), huge(1._wp), ieee_is_finite(values))
        status = NEUTRAL_DEGENERATE
        best = minloc(modulus, dim=1)
        if (modulus(best) == huge(1._wp) .or. .not. all(ieee_is_finite(vectors(:,best)))) return
        peak = maxloc(abs(vectors(:,best)), dim=1)
        if (vectors(peak,best) == 0._wp) return
        value = cmplx(values(best), 0._wp, wp)
        vector = cmplx(vectors(:,best)/vectors(peak,best), 0._wp, wp)
        local_isolation = huge(1._wp)
        if (nt > 1 .and. modulus(best) > 0._wp) &
          local_isolation = minval(modulus, mask=[(i /= best, i = 1, nt)])/modulus(best)
        status = NEUTRAL_OK
      end block
    end if
    if (status /= NEUTRAL_OK) return
    if (present(pencil)) pencil = S
    if (present(isolation)) isolation = local_isolation
    if (present(reduced_residual)) then
      reduced_numerator = norm2(abs(matmul(S, vector)))
      pencil_norm = sqrt(sum(abs(S)**2))
      coefficient_norm = norm2(abs(vector))
      reduced_residual = reduced_numerator/(pencil_norm*coefficient_norm)
    end if
    if (present(baryon_ratio)) call baryon_number()
    if (present(radial_nodes) .or. present(ray_nodes)) call count_radial_nodes()
    if (present(euler_interior) .or. present(euler_band) .or. present(local_rows)) then
      call euler_defects(status)
      if (present(diagnostic_status)) diagnostic_status = status
      if (status /= NEUTRAL_OK) return
    end if
    if (present(coefficients)) coefficients = vector
    if (present(metric)) metric = matmul(solutions, vector)
    if (present(pencil_dlambda)) call move_alloc(dS, pencil_dlambda)
    if (with_second) call move_alloc(d2S, pencil_dlambda2)
    status = NEUTRAL_OK

  contains

    ! The matter block and the surface matter at node (i,j) (order 0, for assemble_qnm_field_band) and the lambda
    ! derivatives of the surface matter (orders 1, 2, for subtract_metric_derivative).
    subroutine surface_terms(i, j, order, dnode)
      integer, intent(in) :: i, j, order
      complex(wp), intent(inout) :: dnode(600)

      if (order == 0) dnode(1:100) = dnode(1:100)+reshape(setup%kernel_matter(:,:,i,j), [100])
      if (setup%support(i,j)) dnode = dnode+reshape(surface(:,:,:,i,j,order), [600])
    end subroutine surface_terms

    subroutine grid_point(i, j)
      integer, intent(in) :: i, j

      call displacement_grid_point(setup, i, j, point)
    end subroutine grid_point

    ! Baryon number of the perturbation, sum beta b c (b from row 3), over the sum of its moduli.
    subroutine baryon_number()
      real(wp) :: total_sum
      complex(wp) :: total, local

      total = 0._wp; total_sum = 0._wp
      do j = 1, n_mu
        do i = 1, n_q
          local = sum(-matmul(setup%quad_maps(i,j)%displacement(1,:), setup%quad_xi(:,i,j,:))/ &
            setup%quad_maps(i,j)%n*vector)*setup%weight(i,j)
          total = total+local; total_sum = total_sum+abs(local)
        end do
      end do
      baryon_ratio = abs(total)/max(total_sum, tiny(1._wp))
    end subroutine baryon_number

    ! Sign changes of Re xi^r (unit maximum) on the quadrature nodes of the ray nearest the equator and the
    ! largest count over all rays.
    subroutine count_radial_nodes()
      complex(wp) :: profile(n_q)
      integer :: count

      do j = 1, n_mu
        profile = matmul(setup%quad_xi(1,:,j,:), vector)/trial_anchor(setup%transform, vector)
        count = sign_changes(real(profile, wp)/max(maxval(abs(profile)), tiny(1._wp)))
        if (j == 1 .and. present(radial_nodes)) radial_nodes = count
        if (present(ray_nodes)) ray_nodes = merge(count, max(ray_nodes, count), j == 1)
      end do
    end subroutine count_radial_nodes

    ! Strong-form rows 5:6 (lambda delta q_A + d_A delta E + j d_A delta Omega; delta j d_A Omega = 0 for uniform
    ! rotation) of the eigenvector on the fluid grid nodes, d_A delta E and d_A delta Omega from the grid jets of
    ! fields set to zero outside the fluid; the j term enters only with rotation.
    subroutine euler_defects(row_status)
      integer, intent(out) :: row_status
      real(wp), allocatable :: Dt(:,:), Dtt(:,:), Dt0(:,:), Dtt0(:,:), re_jets(:,:,:), im_jets(:,:,:)
      real(wp), allocatable :: re_rotation(:,:,:), im_rotation(:,:,:)
      complex(wp), allocatable :: energy_field(:,:), momentum_field(:,:,:), u_mode(:,:,:), rotation_field(:,:)
      real(wp) :: sums(2,2), xi_mode_re(4), xi_mode_im(4), node_rows(2)
      complex(wp) :: defect(2), xi_mode(4), rotation_term(2)
      integer :: last, window, reach

      allocate(energy_field(n_s,n_mu), momentum_field(2,n_s,n_mu), rotation_field(n_s,n_mu), Dt(n_mu,n_mu), &
        Dtt(n_mu,n_mu), Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu))
      energy_field = 0._wp; momentum_field = 0._wp; rotation_field = 0._wp
      if (present(local_rows)) local_rows = 0._wp
      if (.not. drop_metric) then
        allocate(u_mode(n_s,n_mu,10))
        u_mode = 0._wp
        do jj = 1, nt
          u_mode = u_mode+vector(jj)*u_values(:,:,:,jj)
        end do
      end if
      do j = 1, n_mu
        do i = 2, n_s-1
          if (.not. setup%fluid(i,j)) cycle
          call grid_point(i, j)
          h = 0._wp
          if (.not. drop_metric) then
            call helicity_frame_jets(setup%grid%r(i), setup%grid%mu(j), frame)
            u_point = u_mode(i,j,:)
            do k = 1, 10
              h = h+u_point(k)*frame(1,:,:,k)
            end do
            h = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, phase_lambda)*h
          end if
          xi_mode_re = matmul(setup%xi(:,i,j,:), real(vector, wp))
          xi_mode_im = matmul(setup%xi(:,i,j,:), aimag(vector))
          xi_mode = cmplx(xi_mode_re, xi_mode_im, wp)
          call complex_displacement_point(xi_mode, h, energy_field(i,j), momentum_field(:,i,j), row_status, &
            rotation_field(i,j), node_rows)
          if (row_status /= NEUTRAL_OK) return
          if (present(local_rows)) local_rows = [max_or_nan([local_rows(1), node_rows(1)]), &
            max_or_nan([local_rows(2), node_rows(2)])]
        end do
      end do
      call angular_derivative_matrices(setup%grid, 0, 0, Dt0, Dtt0, Dt, Dtt)
      call field_jets(real(energy_field, wp), setup%grid%Dr, setup%grid%Drr, Dt, Dtt, re_jets)
      call field_jets(aimag(energy_field), setup%grid%Dr, setup%grid%Drr, Dt, Dtt, im_jets)
      if (setup%Omega > 0._wp) then
        call field_jets(real(rotation_field, wp), setup%grid%Dr, setup%grid%Drr, Dt, Dtt, re_rotation)
        call field_jets(aimag(rotation_field), setup%grid%Dr, setup%grid%Drr, Dt, Dtt, im_rotation)
      end if
      reach = setup%grid%radial_reach
      sums = 0._wp
      do j = 1, n_mu
        last = 0
        do i = 1, n_s
          if (setup%fluid(i,j)) last = i
        end do
        do i = 2, last
          if (.not. setup%fluid(i,j)) cycle
          window = merge(1, 2, i-reach >= 2 .and. i+reach <= last)
          defect = momentum_field(:,i,j)+cmplx(re_jets(2:3,i,j), im_jets(2:3,i,j), wp)
          if (setup%Omega > 0._wp) then
            rotation_term = setup%maps(i,j)%j*cmplx(re_rotation(2:3,i,j), im_rotation(2:3,i,j), wp)
            defect = defect+rotation_term
            sums(2,window) = sums(2,window)+sum((abs(momentum_field(:,i,j))+ &
              abs(cmplx(re_jets(2:3,i,j), im_jets(2:3,i,j), wp))+abs(rotation_term))**2)
          else
            sums(2,window) = sums(2,window)+sum((abs(momentum_field(:,i,j))+ &
              abs(cmplx(re_jets(2:3,i,j), im_jets(2:3,i,j), wp)))**2)
          end if
          sums(1,window) = sums(1,window)+sum(abs(defect)**2)
        end do
      end do
      if (present(euler_interior)) euler_interior = sqrt(sums(1,1)/max(sums(2,1), tiny(1._wp)))
      if (present(euler_band)) euler_band = sqrt(sums(1,2)/max(sums(2,2), tiny(1._wp)))
      row_status = NEUTRAL_OK
    end subroutine euler_defects

    ! delta E, lambda delta q_A and delta Omega at the current grid point for a complex displacement (real and
    ! imaginary parts through the real-displacement closure; the metric part enters once); node_rows is the larger
    ! term-scaled residual of rows 3 and 4 of the two local solves.
    subroutine complex_displacement_point(xi_mode, h_mode, energy_mode, momentum_mode, row_status, rotation_mode, &
        node_rows)
      complex(wp), intent(in) :: xi_mode(4), h_mode(4,4)
      complex(wp), intent(out) :: energy_mode, momentum_mode(2), rotation_mode
      integer, intent(out) :: row_status
      real(wp), intent(out) :: node_rows(2)
      complex(wp) :: e_part(2), m_part(2,2), d_part(2)
      real(wp) :: residuals(2,2)

      call displacement_point(point, setup%maps(i,j), lambda, real(xi_mode, wp), h_mode, row_status, &
        energy=e_part(1), momentum=m_part(:,1), delta_omega=d_part(1), fixed_rotation=setup%fixed_rotation, &
        row_defects=residuals(:,1))
      if (row_status /= NEUTRAL_OK) return
      call displacement_point(point, setup%maps(i,j), lambda, aimag(xi_mode), zero_h, row_status, &
        energy=e_part(2), momentum=m_part(:,2), delta_omega=d_part(2), fixed_rotation=setup%fixed_rotation, &
        row_defects=residuals(:,2))
      if (row_status /= NEUTRAL_OK) return
      energy_mode = e_part(1)+ii*e_part(2)
      momentum_mode = m_part(:,1)+ii*m_part(:,2)
      rotation_mode = d_part(1)+ii*d_part(2)
      node_rows = [max_or_nan(residuals(1,:)), max_or_nan(residuals(2,:))]
    end subroutine complex_displacement_point
  end subroutine evaluate_displacement_qnm

  ! Pointwise closure at one fluid point for a real displacement xi = (xi^r, xi^theta, d_r xi^r, d_theta xi^theta)
  ! and metric values h: v^A = lambda xi^A; (delta n, delta h, delta Omega) = -maps%inverse (rows 3, 4, 7 at zero
  ! fluid unknowns), rows that contain no s. The stress uses delta e = h delta n and
  ! delta p = n delta h; delta E; lambda delta q_A = rows 5:6 at s = lambda
  ! minus s = 0 (rows linear in s); delta Omega. fixed_rotation
  ! (wrong variant) keeps delta Omega = 0 and solves rows 3, 7 only (maps%inverse_fixed). row_defects returns
  ! |row 3| and |row 4| after the solve over the sum of the moduli of their parts before and from the solve.
  subroutine displacement_point(point, maps, lambda, xi, h, status, stress, energy, momentum, &
      delta_omega, fixed_rotation, row_defects, exclude_density_response)
    type(stationary_point), intent(in) :: point
    type(local_maps), intent(in) :: maps
    complex(wp), intent(in) :: lambda, h(4,4)
    real(wp), intent(in) :: xi(4)
    integer, intent(out) :: status
    complex(wp), intent(out), optional :: stress(4,4), energy, momentum(2), delta_omega
    logical, intent(in), optional :: fixed_rotation
    real(wp), intent(out), optional :: row_defects(2)
    logical, intent(in), optional :: exclude_density_response
    complex(wp), parameter :: zero_dh(4,4,4) = (0._wp, 0._wp), zero4(4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero44(4,4) = (0._wp, 0._wp)
    complex(wp) :: fluid(7,3), rows(7), static_rows(7), local(3), velocity(4), de, dp, stress_imaginary(4,4)
    complex(wp) :: unsolved(7)
    real(wp) :: background(3,3)
    logical :: fixed

    fixed = .false.
    if (present(fixed_rotation)) fixed = fixed_rotation
    background = background_of(maps)
    fluid = 0._wp
    fluid(1,1) = xi(1); fluid(2,1) = xi(2); fluid(1,2) = xi(3); fluid(2,3) = xi(4)
    fluid(3:4,1) = lambda*xi(1:2)
    call evaluate_axisymmetric_fluid_rows(point, background, maps%cs2, lambda, h, zero_dh, fluid, rows, status)
    if (status /= NEUTRAL_OK) return
    if (fixed) then
      local(1:2) = -matmul(maps%inverse_fixed, rows([3,7]))
      local(3) = 0._wp
    else
      local = -matmul(maps%inverse, rows([3,4,7]))
    end if
    if (present(row_defects)) unsolved = rows
    fluid(6,1) = local(1); fluid(7,1) = local(2); fluid(5,1) = local(3)
    call evaluate_axisymmetric_fluid_rows(point, background, maps%cs2, lambda, h, zero_dh, fluid, rows, status, &
      energy, velocity)
    if (status /= NEUTRAL_OK) return
    if (present(row_defects)) row_defects = abs(rows(3:4))/max(abs(unsolved(3:4))+abs(rows(3:4)-unsolved(3:4)), &
      tiny(1._wp))
    if (present(delta_omega)) delta_omega = local(3)
    if (present(momentum)) then
      call evaluate_axisymmetric_fluid_rows(point, background, maps%cs2, (0._wp, 0._wp), h, zero_dh, fluid, &
        static_rows, status)
      if (status /= NEUTRAL_OK) return
      momentum = rows(5:6)-static_rows(5:6)
    end if
    if (present(stress)) then
      de = maps%h*local(1)
      if (present(exclude_density_response)) then
        ! Row 3 contributes -h*n/cs2 times grad(log u^t) dot xi; without it delta e is e+p times a regular factor.
        if (exclude_density_response) de = de+maps%h*maps%n/maps%cs2*dot_product(maps%ell,xi(1:2))
      end if
      dp = maps%n*local(2)
      call trace_reversed_stress(point, real(de, wp), real(dp, wp), velocity, h, stress)
      call trace_reversed_stress(point, aimag(de), aimag(dp), zero4, zero44, stress_imaginary)
      stress = stress+ii*stress_imaginary
      status = NEUTRAL_LINEAR_FAILURE
      if (.not. all(ieee_is_finite(real(stress, wp))) .or. .not. all(ieee_is_finite(aimag(stress)))) return
    end if
    status = NEUTRAL_OK
  end subroutine displacement_point

  ! Root of mu(omega), then one evaluation at the root with the diagnostics and the Lorenz and TT ratios; search
  ! evaluations skip the condition estimate, the original-row residual and the diagnostics. On the outgoing coefficient
  ! form with the metric, Newton on the exact slope starts at start(1) and falls back to Muller from the three starting
  ! points on failure; otherwise Muller. sampled replaces both by the seeded sampled model from start(1)
  ! (sampled_qnm_roots rule 1): iterations is then the number of true evaluations and last_step the certification
  ! estimate (above tolerance only at the floor).
  subroutine solve_displacement_qnm(setup, start, result, tolerance, cowling, incoming_phase, stagnation, sampled, projection)
    type(displacement_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: start(3)
    type(displacement_qnm_result), intent(out) :: result
    real(wp), intent(in), optional :: tolerance
    logical, intent(in), optional :: cowling, incoming_phase, stagnation, sampled
    ! A populated projection belongs to this setup's donor and trial space.
    type(displacement_projection), intent(inout), optional, target :: projection
    type(displacement_projection), target :: local_projection
    type(displacement_projection), pointer :: cached
    type(displacement_qnm_result) :: checked
    type(sampled_qnm_report) :: report
    complex(wp), allocatable :: roots(:)
    real(wp), allocatable :: estimates(:)
    complex(wp) :: evaluated
    real(wp) :: stop_tolerance
    integer :: status
    logical :: drop_metric, model_driver, use_projection, newton_driver, terminal_checked

    stop_tolerance = 1.e-10_wp
    if (present(tolerance)) stop_tolerance = tolerance
    drop_metric = .false.
    if (present(cowling)) drop_metric = cowling
    model_driver = .false.
    if (present(sampled)) model_driver = sampled
    associate(seeds => start(:merge(1, size(start), model_driver)))
      use_projection = setup%status == NEUTRAL_OK .and. .not. drop_metric .and. &
        ieee_is_finite(stop_tolerance) .and. stop_tolerance > 0._wp .and. &
        all(ieee_is_finite(real(seeds, wp))) .and. all(ieee_is_finite(aimag(seeds)))
      if (use_projection) use_projection = all(seeds /= (0._wp, 0._wp))
    end associate
    cached => local_projection
    if (use_projection) then
      if (present(projection)) cached => projection
      if (.not. allocated(cached%first) .or. cached%last_column == 0) then
        call prepare_displacement_projection(setup, cached, status)
        if (status /= NEUTRAL_OK) cached = displacement_projection(last_column=0)
      end if
    end if
    newton_driver = setup%coefficient_form .and. .not. drop_metric
    if (present(incoming_phase)) newton_driver = newton_driver .and. .not. incoming_phase
    terminal_checked = .false.
    if (newton_driver .and. .not. model_driver) then
      call newton_qnm_root(mu_with_slope, start(1), stop_tolerance, 30, result%omega, result%iterations, &
        result%status, result%last_step, result%spread, stagnation, mu_of_omega, start)
    else if (model_driver) then
      call sampled_qnm_roots(pencil_of_omega, setup%gram, roots, estimates, result%status, seed=start(1), &
        tolerance=stop_tolerance, stagnation=stagnation, report=report, correct_model_step=.true., evaluated_root=evaluated)
      result%iterations = report%evaluations
      if (result%status /= NEUTRAL_OK) return
      result%omega = evaluated; result%last_step = estimates(1)
    else
      call muller_qnm_root(mu_of_omega, start, stop_tolerance, 30, result%omega, result%value, result%iterations, &
        result%status, result%last_step, result%spread, stagnation)
    end if
    if (result%status /= NEUTRAL_OK) return
    if (terminal_checked) then
      checked%value = result%value
      checked%status = result%status
    else
      call checked_value(result%omega, checked%value, checked%status)
    end if
    checked%omega = result%omega
    checked%iterations = result%iterations
    checked%last_step = result%last_step
    checked%spread = result%spread
    result = checked
    if (result%status /= NEUTRAL_OK) return
    if (drop_metric) then
      if (model_driver) result%omega = roots(1)
      return
    end if
    call classify_qnm_root(setup%grid, setup%powers, ii*result%omega, 0, setup%mass, result%metric, &
      result%lorenz_ratio, result%tt_ratio, status, incoming_phase)
    if (status /= NEUTRAL_OK) result%status = status
    if (model_driver .and. result%status == NEUTRAL_OK) result%omega = roots(1)

  contains

    subroutine mu_of_omega(omega, value, status, terminal)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      integer, intent(out) :: status
      logical, intent(in) :: terminal

      if (terminal) then
        call checked_value(omega, value, status)
        terminal_checked = status == NEUTRAL_OK
        if (terminal_checked) return
      end if
      ! An unanchored retry assembles and overwrites the factor workspace before using it.
      call evaluate_displacement_qnm(setup, omega, value, status, cowling, incoming_phase, skip_rcond=.true., &
        skip_residual=.true., projection=cached)
    end subroutine mu_of_omega

    subroutine checked_value(omega, value, status)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      integer, intent(out) :: status
      integer :: diagnostic_status

      call evaluate_displacement_qnm(setup, omega, value, status, cowling, incoming_phase, &
        checked%coefficients, checked%metric, checked%isolation, checked%rcond, checked%band_residual, &
        checked%reduced_residual, checked%baryon_ratio, checked%euler_interior, checked%euler_band, checked%radial_nodes, &
        checked%local_rows, checked%ray_nodes, diagnostic_status, projection=cached)
      if (status == NEUTRAL_OK) status = diagnostic_status
    end subroutine checked_value

    subroutine mu_with_slope(omega, value, slope, status)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value, slope
      integer, intent(out) :: status

      call evaluate_displacement_qnm(setup, omega, value, status, cowling, incoming_phase, skip_rcond=.true., &
        skip_residual=.true., projection=cached, value_domega=slope)
    end subroutine mu_with_slope

    subroutine pencil_of_omega(omega, value, pencil, status)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      complex(wp), allocatable, intent(out) :: pencil(:,:)
      integer, intent(out) :: status

      call evaluate_displacement_qnm(setup, omega, value, status, cowling, incoming_phase, pencil=pencil, &
        skip_rcond=.true., skip_residual=.true., projection=cached)
    end subroutine pencil_of_omega
  end subroutine solve_displacement_qnm

  ! TT outgoing-work damping estimate (records/qnm/tt_normalisation.md) of an accepted root omega with trial
  ! coefficients x: width = -(omega_r r_e^2/16) sum_j wm_j ||U_TT,j||_F^2 / N_R at omega_r = Re omega, U the metric
  ! response to x at omega_r (carrier stripped), U_TT its TT part on the last radial row (s = 1 envelope),
  ! N_R = Re(x^H S_omega x), S_omega = i dS/dlambda. NaN unless omega_r > 0 and N_R is finite and nonzero.
  ! With anchor, U and S_omega x are transported from the factor setup holds at lambda = i anchor (no LU); NaN when
  ! it holds none there or |omega_r - anchor| exceeds the guard.
  subroutine displacement_tt_width(setup, omega, x, width, shared_operator, projection, anchor)
    type(displacement_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: omega, x(:)
    real(wp), intent(out) :: width
    type(displacement_qnm_operator), intent(in), optional :: shared_operator
    type(displacement_projection), intent(in), optional :: projection
    complex(wp), intent(in), optional :: anchor
    ! The slope series error grows as 0.057 |dl|^2 (records/qnm/tt_transport_test.md): 6e-12 here, bar 3e-8.
    real(wp), parameter :: transport_limit = 1.e-5_wp
    complex(wp), allocatable :: response(:), u_jets(:,:,:,:), action(:)
    complex(wp) :: unused, amplitude(4,4), tt(3,3)
    real(wp) :: omega_r, slope, power
    integer :: status, j

    width = ieee_value(1._wp, ieee_quiet_nan)
    omega_r = real(omega, wp)
    if (.not. ieee_is_finite(omega_r) .or. omega_r <= 0._wp) return
    if (present(anchor)) then
      if (.not. abs(omega_r-anchor) <= transport_limit) return
    end if
    call evaluate_displacement_qnm(setup, cmplx(omega_r, 0._wp, wp), unused, status, metric=response, &
      pencil_dlambda_action=action, pencil_only=.true., skip_rcond=.true., skip_residual=.true., &
      shared_operator=shared_operator, projection=projection, metric_coefficients=x, anchor=anchor)
    if (status /= NEUTRAL_OK .or. .not. allocated(response)) return
    action = ii*action
    slope = real(dot_product(x, action), wp)
    if (.not. ieee_is_finite(slope) .or. abs(slope) <= 64._wp*epsilon(1._wp)*norm2(abs(x))*norm2(abs(action))) return
    call helicity_field_jets(setup%grid, setup%powers, response, u_jets, radial_reach=setup%grid%radial_reach, &
      jet_count=2)
    power = 0._wp
    do j = 1, setup%grid%n_mu
      call helicity_tt_amplitude(u_jets(1,setup%grid%n_s,j,:), setup%grid%mu(j), amplitude, tt)
      power = power+setup%grid%wm(j)*sum(abs(tt)**2)
    end do
    width = -(omega_r*setup%grid%r_e**2/16._wp)*power/slope
  end subroutine displacement_tt_width

  ! survey_certified for the mode readout: the TT width of a certified root transported from its evaluation.
  subroutine transport_certified_tt(state, evaluated, root, vector)
    class(*), intent(inout) :: state
    complex(wp), intent(in) :: evaluated, root, vector(:)
    real(wp) :: width

    select type(state)
    type is(displacement_qnm_survey_state)
      if (.not. allocated(state%tt_widths)) return
      call displacement_tt_width(state%selected%setup, root, vector, width, state%operator, state%selected%projection, &
        anchor=evaluated)
      if (.not. ieee_is_finite(width)) return
      state%tt_roots = [state%tt_roots, root]
      state%tt_widths = [state%tt_widths, width]
      state%tt_vectors = reshape([state%tt_vectors, vector], [size(vector), size(state%tt_widths)])
    end select
  end subroutine transport_certified_tt

  subroutine prepare_survey_trial(state, orders, gram, gram_condition, status, trial_slot, trial_count)
    use para_mod, only: r_ratio
    class(*), intent(inout), target :: state
    integer, intent(in) :: orders(2)
    real(wp), allocatable, intent(out) :: gram(:,:)
    real(wp), intent(out) :: gram_condition
    integer, intent(out) :: status
    integer, intent(in), optional :: trial_slot, trial_count
    type(displacement_qnm_trial), pointer :: trial
    real(wp), allocatable :: radius(:), zr(:,:,:), zt(:,:,:)
    real(wp) :: mu
    integer :: ray, k, slot
    logical :: reset, valid

    gram_condition = huge(1._wp)
    status = NEUTRAL_BAD_INPUT
    select type(state)
    type is(displacement_qnm_survey_state)
      call survey_trial_request(trial_slot, slot, trial_count, reset, valid)
      if (.not. valid) return
      if (reset) then
        if (allocated(state%floor_trials)) deallocate(state%floor_trials)
        if (allocated(state%operator)) deallocate(state%operator)
        if (allocated(state%selected%setup)) deallocate(state%selected%setup)
        if (allocated(state%selected%ray_basis)) deallocate(state%selected%ray_basis)
        if (allocated(state%selected%projection)) deallocate(state%selected%projection)
        allocate(state%operator)
        if (present(trial_count)) allocate(state%floor_trials(trial_count))
      end if
      if (present(trial_count)) then
        if (.not. allocated(state%floor_trials)) return
        if (slot > size(state%floor_trials)) return
        trial => state%floor_trials(slot)
      else if (present(trial_slot)) then
        if (.not. allocated(state%floor_trials)) return
        if (slot == 0) then
          deallocate(state%floor_trials, state%operator)
          return
        end if
        if (slot < 1 .or. slot > size(state%floor_trials)) return
        call move_alloc(state%floor_trials(slot)%setup, state%selected%setup)
        call move_alloc(state%floor_trials(slot)%ray_basis, state%selected%ray_basis)
        call move_alloc(state%floor_trials(slot)%projection, state%selected%projection)
        deallocate(state%floor_trials)
        if (.not. allocated(state%selected%ray_basis)) return
        gram = state%selected%setup%gram
        gram_condition = state%selected%setup%gram_condition
        status = NEUTRAL_OK
        return
      else
        trial => state%selected
      end if
      if (.not. ieee_is_finite(r_ratio)) return
      if (.not. allocated(trial%setup)) allocate(trial%setup)
      if (allocated(trial%ray_basis)) deallocate(trial%ray_basis)
      call prepare_displacement_qnm(state%n_s, state%n_mu, orders(1), orders(2), trial%setup, &
        coefficient_form=.true., shared_operator=state%operator)
      status = trial%setup%status
      if (status /= NEUTRAL_OK) return
      if (allocated(trial%projection)) deallocate(trial%projection)
      allocate(trial%projection)
      call prepare_displacement_projection(trial%setup, trial%projection, status)
      if (status /= NEUTRAL_OK) return
      ! Trial profiles on the pole and equator, from the centre through the surface of each ray.
      allocate(trial%ray_basis(state%n_s,trial%setup%nt,2))
      do ray = 1, 2
        mu = real(2-ray,wp)
        radius = [(real(k-1,wp)/(state%n_s-1), k=1,state%n_s)]*merge(r_ratio, 1._wp, ray == 1)
        call make_trial_functions(0, orders(1), orders(2), radius, [mu], zr, status, zt)
        if (status /= NEUTRAL_OK) return
        trial%ray_basis(:,:,ray) = trial%setup%grid%r_e*matmul(zr(:,1,:), trial%setup%transform)
      end do
      gram = trial%setup%gram
      gram_condition = trial%setup%gram_condition
    end select
  end subroutine prepare_survey_trial

  subroutine evaluate_survey_trial(state, omega, value, pencil, status, skip_rcond, trial_slot, factorizations, margin, rcond)
    class(*), intent(inout) :: state
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    complex(wp), allocatable, intent(out) :: pencil(:,:)
    integer, intent(out) :: status
    logical, intent(in), optional :: skip_rcond
    integer, intent(in), optional :: trial_slot
    integer, intent(out), optional :: factorizations
    real(wp), intent(out), optional :: margin, rcond

    status = NEUTRAL_BAD_INPUT
    value = (0._wp, 0._wp)
    if (present(factorizations)) factorizations = 0
    if (present(margin)) margin = huge(1._wp)
    if (present(rcond)) rcond = -1._wp
    select type(state)
    type is(displacement_qnm_survey_state)
      if (.not. allocated(state%operator)) return
      if (state%operator%status /= NEUTRAL_OK) return
      if (.not. allocated(state%selected%setup)) return
      if (.not. allocated(state%selected%projection)) return
      call evaluate_displacement_qnm(state%selected%setup, omega, value, status, pencil=pencil, &
        skip_rcond=skip_rcond, shared_operator=state%operator, factorizations=factorizations, skip_residual=.true., &
        projection=state%selected%projection, rcond=rcond)
    end select
  end subroutine evaluate_survey_trial

  subroutine evaluate_displacement_survey_split(state, omega, status, factorizations, pencil, pencil_dlambda, &
      pencil_dlambda2, exact, exact_dlambda, exact_dlambda2, skip_rcond, pole_distance, margin, rcond)
    class(*), intent(inout) :: state
    complex(wp), intent(in) :: omega
    integer, intent(out) :: status, factorizations
    complex(wp), allocatable, intent(out), optional :: pencil(:,:), pencil_dlambda(:,:), pencil_dlambda2(:,:)
    complex(wp), allocatable, intent(out), optional :: exact(:,:), exact_dlambda(:,:), exact_dlambda2(:,:)
    logical, intent(in), optional :: skip_rcond
    real(wp), intent(out), optional :: pole_distance, margin, rcond
    complex(wp) :: unused
    logical :: skip_condition

    status = NEUTRAL_BAD_INPUT
    factorizations = 0
    if (present(pole_distance)) pole_distance = huge(1._wp)
    if (present(margin)) margin = huge(1._wp)
    if (present(rcond)) rcond = -1._wp
    skip_condition = .true.
    if (present(skip_rcond)) skip_condition = skip_rcond
    select type(state)
    type is(displacement_qnm_survey_state)
      if (.not. allocated(state%operator)) return
      if (state%operator%status /= NEUTRAL_OK) return
      associate(trial => state%selected)
        if (.not. allocated(trial%setup) .or. .not. allocated(trial%projection)) return
        if (present(pole_distance)) status = NEUTRAL_OK
        if (present(pencil)) then
          call evaluate_displacement_qnm(trial%setup, omega, unused, status, pencil=pencil, &
            pencil_dlambda=pencil_dlambda, pencil_dlambda2=pencil_dlambda2, pencil_only=.true., &
            skip_rcond=skip_condition, shared_operator=state%operator, factorizations=factorizations, &
            skip_residual=.true., projection=trial%projection, rcond=rcond)
          if (status /= NEUTRAL_OK) return
        end if
        if (present(exact)) then
          call evaluate_displacement_qnm(trial%setup, omega, unused, status, cowling=.true., pencil=exact, &
            pencil_dlambda=exact_dlambda, pencil_dlambda2=exact_dlambda2, pencil_only=.true., projection=trial%projection)
        end if
      end associate
    end select
  end subroutine evaluate_displacement_survey_split

  subroutine survey_node_counts(state, vector, nodes)
    class(*), intent(in) :: state
    complex(wp), intent(in) :: vector(:)
    integer, intent(out) :: nodes(2)
    complex(wp), allocatable :: profile(:)
    real(wp) :: amplitude
    integer :: ray

    nodes = -1
    select type(state)
    type is(displacement_qnm_survey_state)
      if (.not. allocated(state%selected%ray_basis)) return
      do ray = 1, size(nodes)
        profile = matmul(state%selected%ray_basis(:,:,ray), vector)/trial_anchor(state%selected%setup%transform, vector)
        amplitude = maxval(abs(profile))
        if (amplitude > tiny(1._wp)) nodes(ray) = sign_changes(real(profile,wp)/amplitude)
      end do
    end select
  end subroutine survey_node_counts

  ! Largest trial coefficient (transform vector) of an eigenvector: dividing by it fixes the phase of the real
  ! profile as the unit largest coefficient does on the trials of make_trial_functions.
  pure complex(wp) function trial_anchor(transform, vector) result(anchor)
    real(wp), intent(in) :: transform(:,:)
    complex(wp), intent(in) :: vector(:)
    complex(wp) :: trial(size(transform,1))

    trial = matmul(transform, vector)
    anchor = trial(maxloc(abs(trial), dim=1))
    if (anchor == (0._wp, 0._wp)) anchor = (1._wp, 0._wp)
  end function trial_anchor

end module displacement_qnm_mod
