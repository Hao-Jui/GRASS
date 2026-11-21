module potential_qnm_mod
  ! Role: dynamical modes only; the zero-frequency stability boundary is located by the neutral solver (neutral_constraint_mod).
  ! IL92 potential solver (records/qnm/fullgr_qnm_lane3.md): ten helicity coefficients of h on the grid, V = delta p/H
  ! on trial functions; the metric is eliminated by one band solve and the weak form of R30 is projected on the trials.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE
  use perturbation_grid_mod, only: surface_fitted_quadrature, uniform_background_enthalpy, field_jets, &
    angular_derivative_matrices, solve_block_system, block_row
  use trial_functions_mod, only: make_trial_functions
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows
  use qnm_tensor_grid_mod, only: qnm_grid, prepare_qnm_grid, helicity_powers, helicity_components, outgoing_factor, &
    qnm_node_block, qnm_unknown_index, qnm_radial_blocks, assemble_qnm_metric_band
  use qnm_mode_mod, only: smallest_qnm_eigenvalue, muller_qnm_root, helicity_field_jets, metric_jets_from_units, &
    classify_qnm_root, sampled_qnm_roots, sampled_qnm_report
  use potential_closure_mod, only: potential_point, prepare_potential_point, evaluate_potential_closure
  implicit none
  private
  public :: potential_qnm_setup, potential_qnm_result, prepare_potential_qnm, evaluate_potential_qnm, &
    solve_potential_qnm, surface_cell_weights, surface_density_weights

  complex(wp), parameter :: ii = (0._wp, 1._wp)

  ! omega-independent data: grid, fluid state on the grid, trial jets, surface-fitted quadrature and Gram matrix.
  ! density_weight multiplies the density response at grid nodes (surface_cell_weights; 1 away from the surface).
  type potential_qnm_setup
    integer :: status = NEUTRAL_BAD_INPUT
    type(qnm_grid) :: grid
    integer :: m_mode = 0, nt = 0, powers(2,10) = 0
    real(wp) :: mass = 0._wp, Omega = 0._wp, surface_weight = 0.5_wp
    logical, allocatable :: fluid(:,:), quad_fluid(:,:)
    real(wp), allocatable :: e(:,:), p(:,:), cs2(:,:), trial_jets(:,:,:,:), density_weight(:,:)
    real(wp), allocatable :: x(:,:), q(:,:,:,:), qe(:,:), qp(:,:), qcs2(:,:), volume(:,:), quad_trials(:,:,:,:)
    real(wp), allocatable :: gram(:,:)
  end type potential_qnm_setup

  type potential_qnm_result
    integer :: status = NEUTRAL_BAD_INPUT, iterations = 0
    complex(wp) :: omega = (0._wp, 0._wp), value = (0._wp, 0._wp)
    real(wp) :: last_step = huge(1._wp), spread = huge(1._wp), isolation = huge(1._wp), rcond = 0._wp
    real(wp) :: band_residual = huge(1._wp), reduced_residual = huge(1._wp), margin = 0._wp
    real(wp) :: lagrangian_ratio = huge(1._wp), lorenz_ratio = huge(1._wp), tt_ratio = huge(1._wp)
    complex(wp), allocatable :: coefficients(:), metric(:)
  end type potential_qnm_result

contains

  ! Even reflection sector, m = +-2..+-5, on the GRASS background held in para_mod: n_s radial nodes of s_gp
  ! (n_s = SDIV reaches SMAX), n_mu angular nodes, trials make_trial_functions(|m|, j_max, k_max).
  ! surface_source_weight (default 1/2) is the weight of the finite density-response jump at a fluid node aligned
  ! with the surface, as solve_static_tide (stationary_f_mode_mod.f90:413-419, :471-473); a surface between nodes
  ! adds the cut cell of surface_cell_weights on each ray.
  subroutine prepare_potential_qnm(m_mode, n_s, n_mu, j_max, k_max, setup, surface_source_weight)
    use para_mod, only: SDIV, r_e, Omega_e, enthalpy_min, mass, G, C, KAPPA, active_theory, THEORY_GR, n_PT
    use eos_mod, only: pe_at_h, p_at_e_dual
    use ad_mod, only: dual, dual_var
    use toolkit_mod, only: interp
    integer, intent(in) :: m_mode, n_s, n_mu, j_max, k_max
    type(potential_qnm_setup), intent(out) :: setup
    real(wp), intent(in), optional :: surface_source_weight
    type(dual) :: p_dual
    real(wp), allocatable :: trial(:,:,:), jets(:,:,:), Dt(:,:), Dtt(:,:), Dt0(:,:), Dtt0(:,:)
    real(wp) :: q(4,6), sn, norm_u, log_h
    integer :: i, j, k, b, status

    setup%status = NEUTRAL_BAD_INPUT
    if (active_theory /= THEORY_GR .or. n_PT > 0) return
    if (n_s < 8 .or. n_s > SDIV .or. n_mu < 1 .or. r_e <= 0._wp) return
    if (present(surface_source_weight)) setup%surface_weight = surface_source_weight
    if (.not. ieee_is_finite(setup%surface_weight)) return
    if (setup%surface_weight <= 0._wp .or. setup%surface_weight > 1._wp) return
    setup%m_mode = m_mode
    setup%Omega = Omega_e
    setup%mass = mass*G/(C*C*sqrt(KAPPA))
    call prepare_qnm_grid(n_s, n_mu, setup%grid)
    call helicity_powers(m_mode, 1, setup%powers)
    allocate(setup%fluid(n_s,n_mu), setup%e(n_s,n_mu), setup%p(n_s,n_mu), setup%cs2(n_s,n_mu))
    setup%fluid = .false.; setup%e = 0._wp; setup%p = 0._wp; setup%cs2 = 0._wp
    associate(grid => setup%grid)
      ! Fluid state at grid nodes, as solve_stationary_f_mode (stationary_f_mode_mod.f90:118-133).
      do j = 1, n_mu
        sn = sqrt(1._wp-grid%mu(j)**2)
        do i = 2, n_s-1
          q = grid%potentials(:,:,i,j)
          norm_u = exp(q(1,1)+q(2,1))-grid%r(i)**2*sn**2*exp(q(1,1)-q(2,1))*(Omega_e-q(4,1))**2
          if (grid%r(i) > r_e .or. norm_u <= 0._wp) cycle
          log_h = uniform_background_enthalpy(grid%r(i), grid%mu(j), q(:,1))
          if (log_h <= enthalpy_min) cycle
          call pe_at_h(log_h, setup%p(i,j), setup%e(i,j))
          p_dual = p_at_e_dual(dual_var(setup%e(i,j)))
          setup%cs2(i,j) = p_dual%der
          setup%fluid(i,j) = setup%e(i,j)+setup%p(i,j) > 0._wp .and. setup%cs2(i,j) > 0._wp
        end do
      end do
      ! Trials are used within the fluid and its stencils only; r/r_e is capped to keep r^degree finite at SMAX.
      call make_trial_functions(abs(m_mode), j_max, k_max, min(grid%r/r_e, 4._wp), grid%mu, trial, status)
      if (status /= NEUTRAL_OK) return
      setup%nt = size(trial,3)
      allocate(Dt(n_mu,n_mu), Dtt(n_mu,n_mu), Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu), setup%trial_jets(6,n_s,n_mu,setup%nt))
      call angular_derivative_matrices(grid, abs(m_mode), 0, Dt0, Dtt0, Dt, Dtt)
      do k = 1, setup%nt
        call field_jets(trial(:,:,k), grid%Dr, grid%Drr, Dt, Dtt, jets)
        setup%trial_jets(:,:,:,k) = jets
      end do
      call surface_fitted_quadrature(grid%s, grid%mu, grid%wm, grid%potentials, setup%x, setup%q, setup%qe, &
        setup%qp, setup%qcs2, setup%volume)
      allocate(setup%quad_fluid(n_s,n_mu), setup%quad_trials(3,n_s,n_mu,setup%nt), setup%gram(setup%nt,setup%nt))
      setup%quad_fluid = setup%qe(1:n_s,:)+setup%qp(1:n_s,:) > 0._wp .and. setup%qcs2(1:n_s,:) > 0._wp
      ! Surface cell of each ray: last fluid node and the quadrature's surface x(n_s+1,j); fluid contiguous from i = 2.
      call surface_density_weights(grid%s, setup%fluid, setup%x(n_s+1,:), setup%surface_weight, &
        setup%density_weight, status)
      if (status /= NEUTRAL_OK) return
      do k = 1, setup%nt
        do j = 1, n_mu
          do i = 1, n_s
            do b = 1, 3
              call interp(grid%s, setup%trial_jets(b,:,j,k), n_s, setup%x(i,j), setup%quad_trials(b,i,j,k))
            end do
          end do
        end do
      end do
    end associate
    do k = 1, setup%nt
      do b = 1, setup%nt
        setup%gram(b,k) = sum(setup%volume*setup%quad_trials(1,:,:,b)*setup%quad_trials(1,:,:,k))
      end do
    end do
    if (.not. all(ieee_is_finite(setup%gram)) .or. .not. all(ieee_is_finite(setup%trial_jets))) return
    setup%status = NEUTRAL_OK
  end subroutine prepare_potential_qnm

  ! mu(omega): smallest-modulus eigenvalue of the projected pencil (S(omega), G) at time factor lambda = i omega.
  ! cowling drops the metric perturbation (no matter block, no band solve); incoming_phase is the wrong variant.
  ! Refuses lambda = 0, non-finite omega and any fluid node failing rigid_admission, before assembly. pencil
  ! returns S(omega) once its eigenvalue is found.
  subroutine evaluate_potential_qnm(setup, omega, value, status, cowling, incoming_phase, coefficients, metric, &
      isolation, rcond, band_residual, reduced_residual, margin, lagrangian_ratio, pencil)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    integer, intent(out) :: status
    logical, intent(in), optional :: cowling, incoming_phase
    complex(wp), allocatable, intent(out), optional :: coefficients(:), metric(:), pencil(:,:)
    real(wp), intent(out), optional :: isolation, rcond, band_residual, reduced_residual, margin, lagrangian_ratio
    type(potential_point) :: point
    complex(wp), allocatable :: matter(:,:,:,:,:), solutions(:,:), u_jets(:,:,:,:,:), field(:,:,:,:), S(:,:)
    complex(wp), allocatable :: vector(:), lagrangian(:,:,:), potential(:,:,:), rhs(:,:)
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    type(block_row), allocatable :: blocks(:)
    integer, allocatable :: block_first(:)
    complex(wp) :: lambda, phase_lambda, block(10,10,6), unit_jets(6,10,10,6), unit_gradient(4,4,4,10,6)
    complex(wp) :: force(4), velocity(4), density, pressure, stress(4,4), flux(4), source(2), components(10)
    complex(wp) :: jets(6,10), gradient(4,4,4), rows(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4)
    complex(wp) :: chi, u_point(6,10), v_jets(3), term
    complex(wp), parameter :: zero_jets(6,10) = (0._wp, 0._wp), zero_gradient(4,4,4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero_potential(3) = (0._wp, 0._wp)
    real(wp) :: eight_pi, nan, min_margin, residual, lagrangian_max, potential_max, local_rcond, local_isolation
    integer :: n_s, n_mu, nt, n, i, j, k, t, kk, jj, b, band, factorizations
    logical :: drop_metric

    nan = ieee_value(1._wp, ieee_quiet_nan)
    value = cmplx(nan, nan, wp)
    if (present(isolation)) isolation = nan
    if (present(rcond)) rcond = nan
    if (present(band_residual)) band_residual = nan
    if (present(reduced_residual)) reduced_residual = nan
    if (present(margin)) margin = nan
    if (present(lagrangian_ratio)) lagrangian_ratio = nan
    status = NEUTRAL_BAD_INPUT
    if (setup%status /= NEUTRAL_OK) return
    if (.not. ieee_is_finite(real(omega, wp)) .or. .not. ieee_is_finite(aimag(omega))) return
    lambda = ii*omega
    status = NEUTRAL_DEGENERATE
    if (lambda == (0._wp, 0._wp)) return
    drop_metric = .false.
    if (present(cowling)) drop_metric = cowling
    phase_lambda = lambda
    if (present(incoming_phase)) then
      if (incoming_phase) phase_lambda = -lambda
    end if
    eight_pi = 8._wp*acos(-1._wp)
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt
    n = qnm_unknown_index(n_mu, setup%powers, 10, n_s, n_mu)
    ! Admission at every fluid grid and quadrature node before any assembly.
    min_margin = huge(1._wp)
    do j = 1, n_mu
      do i = 1, n_s
        if (setup%fluid(i,j)) then
          call grid_point(i, j)
          if (status /= NEUTRAL_OK) return
          min_margin = min(min_margin, point%margin)
        end if
        if (setup%quad_fluid(i,j)) then
          call quadrature_point(i, j)
          if (status /= NEUTRAL_OK) return
          min_margin = min(min_margin, point%margin)
        end if
      end do
    end do
    if (present(margin)) margin = min_margin
    allocate(solutions(n,nt))
    solutions = 0._wp
    if (.not. drop_metric) then
      ! Matter block (h part of the stress) and right-hand sides (V part), both over chi.
      allocate(matter(10,10,6,n_s,n_mu), rhs(n,nt))
      matter = 0._wp; rhs = 0._wp
      do j = 1, n_mu
        do i = 2, n_s-1
          if (.not. setup%fluid(i,j)) cycle
          call grid_point(i, j)
          if (status /= NEUTRAL_OK) return
          call qnm_node_block(point%geometry, setup%grid%s(i), setup%grid%r_e, setup%mass, lambda, setup%m_mode, &
            block, status, unit_jets=unit_jets, unit_gradient=unit_gradient, incoming_phase=incoming_phase, skip_rows=.true.)
          if (status /= NEUTRAL_OK) return
          do t = 1, 6
            do k = 1, 10
              call evaluate_potential_closure(point, unit_jets(:,:,k,t), unit_gradient(:,:,:,k,t), zero_potential, &
                force, velocity, density, pressure, stress, flux, source, status)
              if (status /= NEUTRAL_OK) return
              call helicity_components(setup%grid%r(i), setup%grid%mu(j), -eight_pi*stress, matter(:,k,t,i,j))
            end do
          end do
          chi = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, phase_lambda)
          do jj = 1, nt
            v_jets = cmplx(setup%trial_jets(1:3,i,j,jj), 0._wp, wp)
            call evaluate_potential_closure(point, zero_jets, zero_gradient, v_jets, force, velocity, density, &
              pressure, stress, flux, source, status)
            if (status /= NEUTRAL_OK) return
            call helicity_components(setup%grid%r(i), setup%grid%mu(j), eight_pi*stress/chi, components)
            do kk = 1, 10
              rhs(qnm_unknown_index(n_mu, setup%powers, kk, i, j),jj) = components(kk)
            end do
          end do
        end do
      end do
      call qnm_radial_blocks(n_s, n_mu, setup%powers, block_first)
      call assemble_qnm_metric_band(setup%grid, lambda, setup%m_mode, setup%mass, setup%powers, matrix, row_scale, &
        band, status, matter_block=matter, incoming_phase=incoming_phase, block_first=block_first, blocks=blocks)
      if (status /= NEUTRAL_OK) return
      deallocate(matter)
      call solve_block_system(blocks, block_first, row_scale, rhs, residual, status, factorizations, local_rcond, &
        skip_rcond=.not. present(rcond), skip_residual=.not. present(band_residual))
      if (present(rcond)) rcond = local_rcond
      if (present(band_residual)) band_residual = residual
      if (status /= NEUTRAL_OK) return
      deallocate(blocks)
      call move_alloc(rhs, solutions)
      allocate(u_jets(6,n_s,n_mu,10,nt))
      u_point(4:6,:) = 0._wp
      do jj = 1, nt
        call helicity_field_jets(setup%grid, setup%powers, solutions(:,jj), field, first_order_only=.true.)
        u_jets(:,:,:,:,jj) = field
      end do
    end if
    ! Weak form of R30 on the trials (bilinear, surface flux zero since H = 0 there), and Delta p/H per trial.
    allocate(S(nt,nt), lagrangian(n_s,n_mu,nt), potential(n_s,n_mu,nt))
    S = 0._wp; lagrangian = 0._wp; potential = 0._wp
    do j = 1, n_mu
      do i = 1, n_s
        if (.not. setup%quad_fluid(i,j)) cycle
        call quadrature_point(i, j)
        if (status /= NEUTRAL_OK) return
        if (.not. drop_metric) then
          call qnm_node_block(point%geometry, setup%x(i,j), setup%grid%r_e, setup%mass, lambda, setup%m_mode, &
            block, status, unit_jets=unit_jets, incoming_phase=incoming_phase, skip_rows=.true.)
          if (status /= NEUTRAL_OK) return
          chi = outgoing_factor(setup%x(i,j), setup%grid%r_e, setup%mass, phase_lambda)
        end if
        do jj = 1, nt
          jets = 0._wp; gradient = 0._wp
          if (.not. drop_metric) then
            do k = 1, 10
              do t = 1, 3
                call interpolate_complex(u_jets(t,:,j,k,jj), setup%x(i,j), u_point(t,k))
              end do
            end do
            jets = chi*metric_jets_from_units(unit_jets, u_point)
            jets(4:6,:) = 0._wp
            call evaluate_qnm_metric_rows(point%geometry, lambda, setup%m_mode, jets, rows, ricci, lorenz, &
              lorenz_gradient, gradient, status, gradient_only=.true.)
            if (status /= NEUTRAL_OK) return
          end if
          v_jets = cmplx(setup%quad_trials(:,i,j,jj), 0._wp, wp)
          call evaluate_potential_closure(point, jets, gradient, v_jets, force, velocity, density, pressure, stress, &
            flux, source, status)
          if (status /= NEUTRAL_OK) return
          term = lambda*flux(1)+ii*real(setup%m_mode, wp)*flux(4)+source(1)+source(2)
          do b = 1, nt
            S(b,jj) = S(b,jj)+setup%volume(i,j)*(setup%quad_trials(1,i,j,b)*term- &
              setup%quad_trials(2,i,j,b)*flux(2)-setup%quad_trials(3,i,j,b)*flux(3))
          end do
          ! Delta p/H = V + xi.grad log u^t, xi = Q W/s (gauge invariant; zero for pure gauge).
          potential(i,j,jj) = v_jets(1)
          lagrangian(i,j,jj) = v_jets(1)+sum(flux*point%geometry%grad_log_ut)/(point%enthalpy*point%s)
        end do
      end do
    end do
    allocate(vector(nt))
    call smallest_qnm_eigenvalue(S, setup%gram, value, vector, local_isolation, status)
    if (status /= NEUTRAL_OK) return
    if (present(pencil)) pencil = S
    if (present(isolation)) isolation = local_isolation
    if (present(reduced_residual)) reduced_residual = norm2(abs(matmul(S, vector)))/ &
      (sqrt(sum(abs(S)**2))*norm2(abs(vector)))
    if (present(lagrangian_ratio)) then
      lagrangian_max = 0._wp; potential_max = 0._wp
      do j = 1, n_mu
        do i = 1, n_s
          lagrangian_max = max(lagrangian_max, abs(sum(lagrangian(i,j,:)*vector)))
          potential_max = max(potential_max, abs(sum(potential(i,j,:)*vector)))
        end do
      end do
      lagrangian_ratio = lagrangian_max/max(potential_max, tiny(1._wp))
    end if
    if (present(coefficients)) coefficients = vector
    if (present(metric)) metric = matmul(solutions, vector)
    status = NEUTRAL_OK

  contains

    subroutine grid_point(i, j)
      integer, intent(in) :: i, j

      call prepare_potential_point(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), setup%Omega, &
        setup%m_mode, lambda, setup%e(i,j), setup%p(i,j), setup%cs2(i,j), point, status)
      ! Surface-cell weight of the finite density-response jump (surface_cell_weights; the aligned case is the
      ! static-tide half weight, stationary_f_mode_mod.f90:471-473); the closure reads density_response only.
      point%geometry%density_response = setup%density_weight(i,j)*point%geometry%density_response
    end subroutine grid_point

    subroutine quadrature_point(i, j)
      integer, intent(in) :: i, j

      call prepare_potential_point(setup%grid%r_e*setup%x(i,j)/(1._wp-setup%x(i,j)), setup%grid%mu(j), &
        setup%q(:,:,i,j), setup%Omega, setup%m_mode, lambda, setup%qe(i,j), setup%qp(i,j), setup%qcs2(i,j), point, &
        status)
    end subroutine quadrature_point

    subroutine interpolate_complex(values, x, result)
      use toolkit_mod, only: interp
      complex(wp), intent(in) :: values(:)
      real(wp), intent(in) :: x
      complex(wp), intent(out) :: result
      real(wp) :: re_part, im_part

      call interp(setup%grid%s, real(values, wp), n_s, x, re_part)
      call interp(setup%grid%s, aimag(values), n_s, x, im_part)
      result = cmplx(re_part, im_part, wp)
    end subroutine interpolate_complex
  end subroutine evaluate_potential_qnm

  ! Muller root of mu(omega) from three starting points (qnm_mode_mod), then the diagnostics at the root:
  ! eigenvector, metric solution, residuals, admission margin, Delta p/H and the Lorenz and TT ratios. sampled
  ! replaces Muller by the seeded sampled model from start(1) (sampled_qnm_roots rule 1): iterations is then the
  ! number of true evaluations and last_step the certification estimate (above tolerance only at the floor).
  subroutine solve_potential_qnm(setup, start, result, tolerance, cowling, incoming_phase, stagnation, sampled)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: start(3)
    type(potential_qnm_result), intent(out) :: result
    real(wp), intent(in), optional :: tolerance
    logical, intent(in), optional :: cowling, incoming_phase, stagnation, sampled
    type(sampled_qnm_report) :: report
    complex(wp), allocatable :: roots(:)
    real(wp), allocatable :: estimates(:)
    real(wp) :: stop_tolerance
    integer :: status
    logical :: drop_metric, model_driver

    stop_tolerance = 1.e-10_wp
    if (present(tolerance)) stop_tolerance = tolerance
    drop_metric = .false.
    if (present(cowling)) drop_metric = cowling
    model_driver = .false.
    if (present(sampled)) model_driver = sampled
    if (model_driver) then
      call sampled_qnm_roots(pencil_of_omega, setup%gram, roots, estimates, result%status, seed=start(1), &
        tolerance=stop_tolerance, stagnation=stagnation, report=report)
      result%iterations = report%evaluations
      if (result%status /= NEUTRAL_OK) return
      result%omega = roots(1); result%last_step = estimates(1)
    else
      call muller_qnm_root(mu_of_omega, start, stop_tolerance, 30, result%omega, result%value, result%iterations, &
        result%status, result%last_step, result%spread, stagnation)
    end if
    if (result%status /= NEUTRAL_OK) return
    call evaluate_potential_qnm(setup, result%omega, result%value, result%status, cowling, incoming_phase, &
      result%coefficients, result%metric, result%isolation, result%rcond, result%band_residual, &
      result%reduced_residual, result%margin, result%lagrangian_ratio)
    if (result%status /= NEUTRAL_OK .or. drop_metric) return
    call classify_qnm_root(setup%grid, setup%powers, ii*result%omega, setup%m_mode, setup%mass, result%metric, &
      result%lorenz_ratio, result%tt_ratio, status, incoming_phase)
    if (status /= NEUTRAL_OK) result%status = status

  contains

    subroutine mu_of_omega(omega, value, status)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      integer, intent(out) :: status

      call evaluate_potential_qnm(setup, omega, value, status, cowling, incoming_phase)
    end subroutine mu_of_omega

    subroutine pencil_of_omega(omega, value, pencil, status)
      complex(wp), intent(in) :: omega
      complex(wp), intent(out) :: value
      complex(wp), allocatable, intent(out) :: pencil(:,:)
      integer, intent(out) :: status

      call evaluate_potential_qnm(setup, omega, value, status, cowling, incoming_phase, pencil=pencil)
    end subroutine pencil_of_omega
  end subroutine solve_potential_qnm

  ! Density-response weights (w(k-1), w(k)) at the surface cell of one ray on the uniform s grid, k the last fluid
  ! node: the trapezoid end weight sigma at s(k) plus the exact integral over [s(k), s_surface] of the source
  ! extrapolated linearly from s(k-1), s(k): w(k) = sigma+t+t^2/2, w(k-1) = 1-t^2/2, t = (s_surface-s(k))/h.
  ! Exactly (1, sigma) when the surface is aligned with s(k) (static-tide tolerance, stationary_f_mode_mod.f90:471).
  subroutine surface_cell_weights(s, k, s_surface, sigma, weights, status)
    real(wp), intent(in) :: s(:), s_surface, sigma
    integer, intent(in) :: k
    real(wp), intent(out) :: weights(2)
    integer, intent(out) :: status
    real(wp) :: t

    weights = 1._wp
    status = NEUTRAL_BAD_INPUT
    if (k < 3 .or. k >= size(s)) return
    if (.not. ieee_is_finite(s_surface) .or. .not. ieee_is_finite(sigma)) return
    if (abs(s_surface-s(k)) < 1.e-4_wp*(s(2)-s(1))) then
      weights(2) = sigma
    else
      t = (s_surface-s(k))/(s(k+1)-s(k))
      if (t < 0._wp .or. t >= 1._wp) return
      weights = [1._wp-0.5_wp*t*t, sigma+t+0.5_wp*t*t]
    end if
    status = NEUTRAL_OK
  end subroutine surface_cell_weights

  ! Density-response weights of all rays (1 away from the surface): on each ray the last fluid node k (fluid
  ! contiguous from i = 2, k >= 3) and the surface s_surface(j) give the surface cell of surface_cell_weights.
  subroutine surface_density_weights(s, fluid, s_surface, sigma, weights, status)
    real(wp), intent(in) :: s(:), s_surface(:), sigma
    logical, intent(in) :: fluid(:,:)
    real(wp), allocatable, intent(out) :: weights(:,:)
    integer, intent(out) :: status
    integer :: i, j, last

    status = NEUTRAL_BAD_INPUT
    allocate(weights(size(fluid,1),size(fluid,2)))
    weights = 1._wp
    do j = 1, size(fluid,2)
      last = 0
      do i = 1, size(fluid,1)
        if (fluid(i,j)) last = i
      end do
      if (last < 3) return
      if (.not. all(fluid(2:last,j))) return
      call surface_cell_weights(s, last, s_surface(j), sigma, weights(last-1:last,j), status)
      if (status /= NEUTRAL_OK) return
    end do
    status = NEUTRAL_OK
  end subroutine surface_density_weights
end module potential_qnm_mod
