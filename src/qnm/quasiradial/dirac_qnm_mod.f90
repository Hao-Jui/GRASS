module dirac_qnm_mod
  ! Axisymmetric modes in maximal slicing and Dirac gauge. The spatial perturbation is conformal and the
  ! metric response includes the lapse, frame dragging and meridional shift. Spherical monopoles use one ray.
  ! The displacement weak form projects each metric response on the trials; every root then follows from the
  ! real pencil K u = omega^2 (G + M_beta) u, where M_beta is the shift response.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE, NEUTRAL_LINEAR_FAILURE
  use stationary_metric_mod, only: stationary_point, linearized_ricci
  use perturbation_grid_mod, only: block_row, angular_derivative_matrices, surface_moment_rows, &
    add_surface_matter
  use f_mode_continuation_mod, only: real_generalized_eigenpairs
  use axisymmetric_fluid_rows_mod, only: potential_variation_metric, local_maps
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows, PAIR_FIRST, PAIR_SECOND
  use qnm_tensor_grid_mod, only: qnm_radial_blocks, qnm_field_radial_blocks, &
    assemble_qnm_field_band, qnm_field_unknown_index, helicity_frame_jets, jet_matmul
  use qnm_mode_mod, only: qnm_survey_settings, select_qnm_trial_set, sign_changes
  use qnm_survey_route_mod, only: dirac_rotating_trials
  use toolkit_mod, only: radial_interp_stencil, prepare_radial_stencil, radial_stencil_value
  use displacement_qnm_mod, only: displacement_qnm_setup, prepare_displacement_qnm, displacement_grid_point, &
    displacement_grid_stress, displacement_point, displacement_quadrature_point, displacement_projection_column, &
    accumulate_displacement_cowling, displacement_background_refusal, quasiradial_grid_nodes, &
    displacement_surface_point, displacement_surface_stress
  implicit none
  private
  public :: solve_dirac_qnm, dirac_background_modes, dirac_diagnostics, dirac_metric_jets, project_dirac_rows, tensor_value

  integer, parameter :: HAMILTONIAN = 1, TRACE = 2, LAPSE = 3
  integer, parameter :: CONFORMAL = 1, SHIFT = 2, LAPSE_FIELD = 3, FIELD_COUNT = 3
  integer, parameter :: POLAR = 4, AZIMUTHAL = 5, VERTICAL_SHIFT = 4, DRAG = 5, MERIDIONAL_FIELDS = 5
  integer, parameter :: dirac_powers(2,MERIDIONAL_FIELDS) = reshape([0,0, 1,0, 0,0, 0,1, 0,0], [2,5])
  integer, parameter :: TT_PART = 1, RR_PART = 2, ANGULAR_PART = 3, TR_PART = 4, TZ_PART = 5, DRAG_PART = 6
  integer, parameter :: profile_field(6) = [LAPSE_FIELD, CONFORMAL, CONFORMAL, SHIFT, VERTICAL_SHIFT, DRAG]
  complex(wp), parameter :: zero = (0._wp, 0._wp), one = (1._wp, 0._wp)
  complex(wp), parameter :: zero_h(4,4) = zero, zero_dh(4,4,4) = zero, zero_ddh(4,4,4,4) = zero
  complex(wp), parameter :: zero_jets(6,10) = zero
  real(wp), parameter :: zero_xi(4) = 0._wp, eight_pi = 8._wp*acos(-1._wp)

  type dirac_trial_state
    integer :: n_s = 0, n_mu = 0
    type(displacement_qnm_setup) :: setup
  end type dirac_trial_state

  type dirac_diagnostics
    integer :: fields = 0
    real(wp) :: block_residual = huge(1._wp), wall_seconds = 0._wp
    real(wp), allocatable :: left(:,:), right(:,:), radial_momentum(:)
  end type dirac_diagnostics

contains

  ! Axisymmetric modes of the background for solution_properties, with the outputs of
  ! survey_displacement_background: unstable roots (omega = -i growth) first, then real roots below upper_edge.
  subroutine dirac_background_modes(upper_edge, grid, status, trials, root_counts, unavailable, &
      mode_omega, mode_nodes)
    use para_mod, only: Omega_e
    real(wp), intent(in) :: upper_edge
    integer, intent(out) :: grid(2), status, trials(2), root_counts(2)
    character(len=*), intent(out) :: unavailable
    complex(wp), allocatable, intent(out) :: mode_omega(:)
    integer, allocatable, intent(out) :: mode_nodes(:,:)
    type(dirac_trial_state), target :: state
    type(qnm_survey_settings) :: settings
    complex(wp), allocatable :: omega(:)
    integer, allocatable :: nodes(:,:)
    real(wp), allocatable :: gram(:,:)
    real(wp) :: condition
    logical, allocatable :: kept(:)
    integer :: selected

    grid = quasiradial_grid_nodes()
    status = NEUTRAL_BAD_INPUT
    trials = -1
    root_counts = 0
    allocate(mode_omega(0), mode_nodes(2,0))
    unavailable = displacement_background_refusal()
    if (len_trim(unavailable) > 0) return
    state%n_s = grid(1)
    state%n_mu = grid(2)
    if (Omega_e == 0._wp) then
      call select_qnm_trial_set(state, prepare_dirac_trial, settings%spherical_trials, settings%gram_cutoff, selected, &
        gram, condition)
    else
      call select_qnm_trial_set(state, prepare_dirac_trial, dirac_rotating_trials, settings%gram_cutoff, selected, &
        gram, condition)
    end if
    status = NEUTRAL_DEGENERATE
    if (selected == 0) return
    if (Omega_e == 0._wp) then
      trials = settings%spherical_trials(:,selected)
    else
      trials = dirac_rotating_trials(:,selected)
    end if
    call solve_dirac_qnm(state%setup, omega, nodes, status)
    if (status /= NEUTRAL_OK) return
    kept = aimag(omega) /= 0._wp .or. real(omega,wp) < upper_edge
    mode_omega = pack(omega, kept)
    deallocate(mode_nodes)
    allocate(mode_nodes(2,size(mode_omega)))
    mode_nodes(1,:) = pack(nodes(1,:), kept)
    mode_nodes(2,:) = pack(nodes(2,:), kept)
    root_counts(1) = size(mode_omega)
  end subroutine dirac_background_modes

  subroutine prepare_dirac_trial(state, orders, gram, gram_condition, status, trial_slot, trial_count)
    class(*), intent(inout), target :: state
    integer, intent(in) :: orders(2)
    real(wp), allocatable, intent(out) :: gram(:,:)
    real(wp), intent(out) :: gram_condition
    integer, intent(out) :: status
    integer, intent(in), optional :: trial_slot, trial_count

    gram_condition = huge(1._wp)
    status = NEUTRAL_BAD_INPUT
    select type(state)
    type is(dirac_trial_state)
      call prepare_displacement_qnm(state%n_s, state%n_mu, orders(1), orders(2), state%setup)
      status = state%setup%status
      if (status /= NEUTRAL_OK) return
      gram = state%setup%gram
      gram_condition = state%setup%gram_condition
    end select
  end subroutine prepare_dirac_trial

  ! Every root of a prepared setup, ordered by omega^2: growing roots
  ! omega = -i sqrt(-omega^2) (largest growth first), then real roots. nodes(:,n): sign changes of xi^r on the
  ! quadrature rays nearest the pole and the equator. A complex or infinite omega^2 refuses the spectrum.
  ! reversed_lapse (wrong variant only) flips the sign of the lapse response.
  subroutine solve_dirac_qnm(setup, omega, nodes, status, reversed_lapse, diagnostics)
    type(displacement_qnm_setup), intent(inout) :: setup
    complex(wp), allocatable, intent(out) :: omega(:)
    integer, allocatable, intent(out) :: nodes(:,:)
    integer, intent(out) :: status
    logical, intent(in), optional :: reversed_lapse
    type(dirac_diagnostics), intent(out), optional :: diagnostics
    real(wp), allocatable :: profiles(:,:,:,:), stiffness(:,:), inertia(:,:), values(:), vectors(:,:), left(:,:), profile(:)
    real(wp), allocatable :: Dt(:,:,:), Dtt(:,:,:), angular(:,:), angular2(:,:), mode(:,:,:)
    real(wp) :: defect, radius, weight, norm, denom, field_jets(MERIDIONAL_FIELDS,6), xi(4), scale
    type(stationary_point) :: point
    complex(wp) :: jets(6,10), stress(4,4), background(4,4), projected(MERIDIONAL_FIELDS), radial
    logical, allocatable :: remaining(:)
    logical :: meridional
    integer :: nt, n, k, info, ray, rays(2), start, finish, rate, n_s, n_mu, i, j, f

    if (present(diagnostics)) call system_clock(start, rate)
    status = NEUTRAL_BAD_INPUT
    if (setup%status /= NEUTRAL_OK .or. .not. ieee_is_finite(setup%Omega) .or. setup%Omega < 0._wp) return
    nt = setup%nt
    if (setup%grid%n_s < 15 .or. nt < 1) return
    meridional = setup%Omega /= 0._wp .or. any(setup%xi(2,:,:,:) /= 0._wp)
    call dirac_radial_profiles(setup, meridional, profiles, defect, status)
    if (present(diagnostics)) then
      diagnostics%fields = merge(MERIDIONAL_FIELDS, FIELD_COUNT, meridional)
      diagnostics%block_residual = defect
    end if
    if (status /= NEUTRAL_OK) return
    call dirac_pencil(setup, profiles, stiffness, inertia, status, reversed_lapse)
    if (status /= NEUTRAL_OK) return
    allocate(values(nt), vectors(nt,nt))
    if (meridional) then
      allocate(left(nt,nt))
      call real_generalized_eigenpairs(stiffness, inertia, values, vectors, info, left)
    else
      call real_generalized_eigenpairs(stiffness, inertia, values, vectors, info)
    end if
    status = NEUTRAL_LINEAR_FAILURE
    if (info /= 0) return
    status = NEUTRAL_DEGENERATE
    if (any(values == huge(1._wp)) .or. .not. all(ieee_is_finite(vectors))) return
    if (meridional) then
      if (.not. all(ieee_is_finite(left))) return
    end if
    allocate(omega(nt), nodes(2,nt), remaining(nt))
    if (present(diagnostics) .and. meridional) allocate(diagnostics%left(nt,nt), diagnostics%right(nt,nt))
    remaining = .true.
    rays = [setup%grid%n_mu, 1]
    do n = 1, nt
      k = minloc(values, dim=1, mask=remaining)
      remaining(k) = .false.
      if (present(diagnostics) .and. meridional) then
        diagnostics%left(:,n) = left(:,k)
        diagnostics%right(:,n) = vectors(:,k)
      end if
      if (values(k) < 0._wp) then
        omega(n) = cmplx(0._wp, -sqrt(-values(k)), wp)
      else
        omega(n) = cmplx(sqrt(values(k)), 0._wp, wp)
      end if
      nodes(:,n) = -1
      do ray = 1, 2
        profile = matmul(setup%quad_xi(1,:,rays(ray),:), vectors(:,k))
        if (maxval(abs(profile)) > tiny(1._wp)) nodes(ray,n) = sign_changes(profile/maxval(abs(profile)))
      end do
    end do
    status = NEUTRAL_OK
    if (.not. present(diagnostics)) return
    call system_clock(finish)
    if (rate > 0) diagnostics%wall_seconds = real(finish-start,wp)/rate
    if (.not. meridional) return

    ! Reconstruct each mode's unscaled meridional shift. At lambda=1 the ratio is independent of lambda.
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu
    allocate(diagnostics%radial_momentum(nt), Dt(n_mu,n_mu,MERIDIONAL_FIELDS), Dtt(n_mu,n_mu,MERIDIONAL_FIELDS), &
      angular(n_mu,n_mu), angular2(n_mu,n_mu), mode(n_s,n_mu,MERIDIONAL_FIELDS))
    do f = 1, MERIDIONAL_FIELDS
      call angular_derivative_matrices(setup%grid, dirac_powers(1,f), dirac_powers(2,f), &
        angular, angular2, Dt(:,:,f), Dtt(:,:,f))
    end do
    do n = 1, nt
      do j = 1, n_mu
        do f = 1, MERIDIONAL_FIELDS
          mode(:,j,f) = matmul(profiles(:,f,:,j), diagnostics%right(:,n))
        end do
      end do
      norm = 0._wp; denom = 0._wp
      do j = 1, n_mu
        do i = 2, n_s-1
          radius = setup%grid%r(i)/setup%grid%r_e
          if (.not. setup%fluid(i,j) .or. radius <= 0.05_wp .or. radius >= 0.95_wp) cycle
          do f = 1, MERIDIONAL_FIELDS
            field_jets(f,1) = mode(i,j,f)
            field_jets(f,2) = dot_product(setup%grid%Dr(i,:), mode(:,j,f))
            field_jets(f,3) = dot_product(Dt(j,:,f), mode(i,:,f))
            field_jets(f,4) = dot_product(setup%grid%Drr(i,:), mode(:,j,f))
            field_jets(f,5) = dot_product(setup%grid%Dr(i,:), matmul(mode(:,:,f), Dt(j,:,f)))
            field_jets(f,6) = dot_product(Dtt(j,:,f), mode(i,:,f))
          end do
          call displacement_grid_point(setup, i, j, point)
          call dirac_metric_jets(point, setup%grid%r(i), field_jets, jets)
          xi = matmul(setup%xi(:,i,j,:), diagnostics%right(:,n))
          call displacement_grid_stress(setup, i, j, point, one, xi, stress, status)
          if (status /= NEUTRAL_OK) return
          call displacement_point(point, setup%maps(i,j), one, zero_xi, tensor_value(jets), status, background, &
            fixed_rotation=setup%fixed_rotation)
          if (status /= NEUTRAL_OK) return
          stress = stress+background
          call linearized_ricci(point, zero_h, zero_dh, zero_ddh, background, background_only=.true.)
          call project_dirac_rows(point, one, jets, stress, background, projected, status, .true., radial, scale)
          if (status /= NEUTRAL_OK) return
          weight = setup%grid%ws(i)*setup%grid%wm(j)
          norm = norm+weight*abs(radial)**2
          denom = denom+weight*scale**2
        end do
      end do
      diagnostics%radial_momentum(n) = sqrt(norm/max(denom, tiny(1._wp)))
    end do
  end subroutine solve_dirac_qnm

  ! Unphased field profiles for all displacement trials from one block solve. The spherical monopole uses
  ! the radial stencils and one ray. The additional constraints use all rays and the angular jet maps.
  subroutine dirac_radial_profiles(setup, meridional, profiles, defect, status)
    type(displacement_qnm_setup), intent(inout) :: setup
    logical, intent(in) :: meridional
    real(wp), allocatable, intent(out) :: profiles(:,:,:,:)
    real(wp), intent(out) :: defect
    integer, intent(out) :: status
    complex(wp), allocatable :: node_block(:,:,:,:,:), rhs(:,:), trace_mean(:,:,:,:), mean_source(:)
    real(wp), allocatable :: unused(:,:), row_scale(:), field_jets(:,:)
    integer, allocatable :: block_first(:)
    type(block_row), allocatable :: blocks(:)
    type(stationary_point) :: point
    complex(wp) :: jets(6,10), stress(4,4), background(4,4), column(MERIDIONAL_FIELDS), mean
    complex(wp) :: source_columns(MERIDIONAL_FIELDS,4)
    real(wp) :: radius, unit_xi(4)
    integer :: n_s, nt, n_mu, fields, n_jets, i, j, jet, field, first, band, factors, radial_row
    integer, parameter :: even_rows(3) = [HAMILTONIAN, LAPSE, AZIMUTHAL]
    logical :: shift_field, written(MERIDIONAL_FIELDS)

    n_s = setup%grid%n_s
    nt = setup%nt
    defect = huge(1._wp)
    n_mu = merge(setup%grid%n_mu, 1, meridional)
    fields = merge(MERIDIONAL_FIELDS, FIELD_COUNT, meridional)
    n_jets = merge(6, 3, meridional)
    if (meridional) then
      call qnm_field_radial_blocks(n_s, n_mu, dirac_powers, block_first)
    else
      call qnm_radial_blocks(n_s, setup%grid%n_mu, setup%powers, block_first, radial_fields=FIELD_COUNT)
    end if
    allocate(node_block(fields,fields,n_jets,n_s,n_mu), rhs(block_first(size(block_first))-1,nt), &
      field_jets(fields,n_jets))
    node_block = zero
    rhs = zero
    if (.not. meridional) then
      node_block(HAMILTONIAN,CONFORMAL,2,1,1) = one
      node_block(TRACE,SHIFT,1,1,1) = one
      node_block(LAPSE,LAPSE_FIELD,2,1,1) = one
    end if
    node_block(HAMILTONIAN,CONFORMAL,1,n_s,:) = one
    node_block(LAPSE,LAPSE_FIELD,1,n_s,:) = one
    node_block(HAMILTONIAN,CONFORMAL,2,n_s,:) = setup%grid%r(n_s)
    node_block(LAPSE,LAPSE_FIELD,2,n_s,:) = setup%grid%r(n_s)
    if (meridional) then
      node_block(AZIMUTHAL,DRAG,1,n_s,:) = 3._wp
      node_block(AZIMUTHAL,DRAG,2,n_s,:) = setup%grid%r(n_s)
      allocate(trace_mean(fields,n_jets,n_s,n_mu), mean_source(nt))
      trace_mean = zero
    end if
    do j = 1, n_mu
      do i = 2, n_s
        radius = setup%grid%r(i)
        call displacement_grid_point(setup, i, j, point)
        if (i < n_s) call linearized_ricci(point, zero_h, zero_dh, zero_ddh, background, background_only=.true.)
        do jet = 1, n_jets
          do field = 1, fields
            shift_field = field == SHIFT .or. field == VERTICAL_SHIFT
            if (.not. meridional .and. shift_field .and. jet > 2) cycle
            if (i == n_s .and. jet > merge(3, 2, meridional)) cycle
            field_jets = 0._wp
            field_jets(field,jet) = 1._wp
            call dirac_metric_jets(point, radius, field_jets, jets)
            if (i == n_s) then
              node_block(TRACE,field,jet,i,j) = trace_variation(point, jets, meridional)
              if (meridional) node_block(POLAR,field,jet,i,j) = jets(1,3)/radius
              cycle
            end if
            call unit_column(point, setup%maps(i,j), setup%fluid(i,j), background, jets, field, jet, column, written, &
              mean, status)
            if (status /= NEUTRAL_OK) return
            where (written(:fields)) node_block(:fields,field,jet,i,j) = column(:fields)
            if (meridional .and. written(TRACE)) trace_mean(field,jet,i,j) = mean
          end do
        end do
        if (i == n_s .or. .not. (setup%fluid(i,j) .or. setup%support(i,j))) cycle
        first = FIELD_COUNT*(i-1)
        if (meridional) first = qnm_field_unknown_index(n_mu, dirac_powers, 1, i, j)-1
        do jet = 1, size(unit_xi)
          unit_xi = 0._wp; unit_xi(jet) = 1._wp
          call displacement_grid_stress(setup, i, j, point, one, unit_xi, stress, status)
          if (status /= NEUTRAL_OK) return
          call source_rows(point, stress, background, source_columns(:fields,jet), status)
          if (status /= NEUTRAL_OK) return
        end do
        rhs(first+1:first+fields,:) = matmul(source_columns(:fields,:), setup%xi(:,i,j,:))
      end do
    end do
    call surface_rows(status)
    if (status /= NEUTRAL_OK) return
    status = NEUTRAL_LINEAR_FAILURE
    if (any(aimag(node_block) /= 0._wp) .or. any(aimag(rhs) /= 0._wp)) return
    if (meridional) then
      ! The monopole of div(beta) fixes the maximal-slicing row. Above it, impose radial momentum.
      do i = 2, n_s-1
        mean_source = zero
        do j = 1, n_mu
          radial_row = qnm_field_unknown_index(n_mu, dirac_powers, TRACE, i, j)
          mean_source = mean_source+setup%grid%wm(j)*rhs(radial_row,:)
        end do
        mean_source = mean_source/sum(setup%grid%wm)
        do j = 1, n_mu
          radial_row = qnm_field_unknown_index(n_mu, dirac_powers, TRACE, i, j)
          rhs(radial_row,:) = rhs(radial_row,:)-mean_source
        end do
      end do
      call assemble_qnm_field_band(setup%grid, zero, 0, setup%mass, dirac_powers, unused, row_scale, band, status, &
        block_first=block_first, blocks=blocks, node_blocks_given=.true., &
        reduced_outer_rows=.true., unphased=.true., projected_row=TRACE, angular_mean=trace_mean, &
        rhs=rhs, residual=defect, factors=factors, solve_matter=node_block)
    else
      call assemble_qnm_field_band(setup%grid, zero, 0, setup%mass, setup%powers, unused, row_scale, band, status, &
        block_first=block_first, blocks=blocks, radial_block=node_block(:,:,:,:,1), rhs=rhs, residual=defect, factors=factors)
    end if
    if (status /= NEUTRAL_OK) return
    status = NEUTRAL_LINEAR_FAILURE
    if (any(aimag(rhs) /= 0._wp)) return
    allocate(profiles(n_s,fields,nt,n_mu))
    if (meridional) then
      profiles = 0._wp
      do j = 1, n_mu
        do i = 1, n_s
          do field = 1, fields
            radial_row = qnm_field_unknown_index(n_mu, dirac_powers, field, i, j)
            if (radial_row > 0) profiles(i,field,:,j) = real(rhs(radial_row,:), wp)
          end do
        end do
      end do
    else
      do field = 1, FIELD_COUNT
        profiles(:,field,:,1) = real(rhs(field::FIELD_COUNT,:), wp)
      end do
    end if
    status = NEUTRAL_OK

  contains

    ! node_block entries of the unit jet `jet` of `field` at `at` (rows marked in written) and, with written(TRACE) on
    ! meridional rays, the TRACE projection of the angular mean; with fluid, the matter of at_maps on the value jet.
    subroutine unit_column(at, at_maps, fluid, at_background, jets, field, jet, column, written, mean, status)
      type(stationary_point), intent(in) :: at
      type(local_maps), intent(in) :: at_maps
      logical, intent(in) :: fluid
      complex(wp), intent(in) :: at_background(4,4), jets(6,10)
      integer, intent(in) :: field, jet
      complex(wp), intent(out) :: column(MERIDIONAL_FIELDS), mean
      logical, intent(out) :: written(MERIDIONAL_FIELDS)
      integer, intent(out) :: status
      complex(wp) :: column_stress(4,4), column_lambda, column_radial, column_projected(MERIDIONAL_FIELDS)
      logical :: shift_column

      column = zero; written = .false.; mean = zero
      status = NEUTRAL_OK
      shift_column = field == SHIFT .or. field == VERTICAL_SHIFT
      if (.not. meridional .and. jet <= 2) then
        column(TRACE) = trace_variation(at, jets, meridional)
        written(TRACE) = .true.
      end if
      if (.not. meridional .and. shift_column) return
      column_stress = zero
      column_lambda = merge(one, zero, shift_column)
      if (fluid .and. jet == 1) then
        if (meridional) then
          call displacement_point(at, at_maps, column_lambda, zero_xi, tensor_value(jets), status, column_stress, &
            fixed_rotation=setup%fixed_rotation)
        else
          call displacement_point(at, at_maps, zero, zero_xi, tensor_value(jets), status, column_stress)
        end if
        if (status /= NEUTRAL_OK) return
      end if
      call project_dirac_rows(at, column_lambda, jets, column_stress, at_background, column_projected, status, &
        meridional, column_radial)
      if (status /= NEUTRAL_OK) return
      if (.not. meridional) then
        column([HAMILTONIAN,LAPSE]) = column_projected([HAMILTONIAN,LAPSE])
        written([HAMILTONIAN,LAPSE]) = .true.
        return
      end if
      if (.not. shift_column) then
        column(even_rows) = column_projected(even_rows)
        written(even_rows) = .true.
      end if
      if (field == DRAG) return
      if (.not. shift_column) then
        call project_dirac_rows(at, one, jets, column_stress, at_background, column_projected, status, .true., &
          column_radial)
        if (status /= NEUTRAL_OK) return
      end if
      mean = column_projected(TRACE)
      column(TRACE) = column_radial
      column(POLAR) = column_projected(POLAR)
      written([TRACE,POLAR]) = .true.
    end subroutine unit_column

    ! Right-hand side rows of a trial stress: the projected rows with the radial row in TRACE on meridional rays,
    ! the Hamiltonian and lapse rows on the spherical monopole.
    subroutine source_rows(at, source_stress, at_background, values, status)
      type(stationary_point), intent(in) :: at
      complex(wp), intent(in) :: source_stress(4,4), at_background(4,4)
      complex(wp), intent(out) :: values(:)
      integer, intent(out) :: status
      complex(wp) :: source_projected(MERIDIONAL_FIELDS), source_radial

      call project_dirac_rows(at, one, zero_jets, source_stress, at_background, source_projected, status, meridional, &
        source_radial)
      if (status /= NEUTRAL_OK) return
      if (meridional) then
        values = -source_projected(:fields)
        values(TRACE) = -source_radial
      else
        values = zero
        values(HAMILTONIAN) = -source_projected(HAMILTONIAN)
        values(LAPSE) = -source_projected(LAPSE)
      end if
    end subroutine source_rows

    ! Value-jet matter columns at `at` (fluid state of at_maps) less their vacuum part, per unit scale.
    subroutine matter_columns(at, at_maps, at_background, radius_at, scale, columns, status)
      type(stationary_point), intent(in) :: at
      type(local_maps), intent(in) :: at_maps
      complex(wp), intent(in) :: at_background(4,4)
      real(wp), intent(in) :: radius_at, scale
      complex(wp), intent(out) :: columns(:,:)
      integer, intent(out) :: status
      type(stationary_point) :: vacuum
      complex(wp) :: unit_jets(6,10), fluid_column(MERIDIONAL_FIELDS), vacuum_column(MERIDIONAL_FIELDS), unused
      real(wp) :: unit_fields(MERIDIONAL_FIELDS,6)
      logical :: marked(MERIDIONAL_FIELDS)
      integer :: column_field

      vacuum = at
      vacuum%e = 0._wp; vacuum%p = 0._wp
      do column_field = 1, fields
        unit_fields = 0._wp
        unit_fields(column_field,1) = 1._wp
        call dirac_metric_jets(at, radius_at, unit_fields(:fields,:n_jets), unit_jets)
        call unit_column(at, at_maps, .true., at_background, unit_jets, column_field, 1, fluid_column, marked, unused, &
          status)
        if (status /= NEUTRAL_OK) return
        call unit_column(vacuum, at_maps, .false., at_background, unit_jets, column_field, 1, vacuum_column, marked, &
          unused, status)
        if (status /= NEUTRAL_OK) return
        columns(:,column_field) = (fluid_column(:fields)-vacuum_column(:fields))/scale
      end do
    end subroutine matter_columns

    ! Surface rows (surface_moment_rows, carrier 1: the profiles are unphased and real): per product point the projected
    ! trial stresses (density per unit response, the rest per unit e+p) and the value-jet matter columns per unit e+p,
    ! deconvolved by the kernel, minus the row's own nodal row and matter columns; moments to the value and d_r jets of
    ! node_block.
    subroutine surface_rows(status)
      integer, intent(out) :: status
      type(stationary_point) :: at
      complex(wp), allocatable :: density(:,:,:), sources(:,:,:,:), matter(:,:,:,:,:), rows(:,:,:,:), &
        nodal_matter(:,:,:,:,:), delta(:,:,:,:), zeroth(:,:,:,:,:), first_moment(:,:,:,:,:), ones(:)
      complex(wp) :: at_background(4,4), density_stress(4,4), regular_stress(4,4), factor(n_s)
      complex(wp) :: density_columns(fields,4), regular_columns(fields,4)
      real(wp) :: phase(n_s), radius_at, xi(4)
      real(wp), allocatable :: zero_phase(:)
      integer :: ray, node, p, k, lo, hi, first_point, last_point, row

      status = NEUTRAL_OK
      factor = one; phase = 0._wp
      do ray = 1, n_mu
        lo = setup%surface_first(ray); hi = setup%surface_last(ray)
        if (hi < lo) cycle
        first_point = count(setup%point_ray < ray)+1; last_point = count(setup%point_ray <= ray)
        allocate(density(fields,nt,first_point:last_point), sources(fields,nt,0:0,first_point:last_point), &
          matter(fields,fields,1,0:0,first_point:last_point), ones(first_point:last_point), &
          zero_phase(first_point:last_point), rows(fields,nt,0:0,lo:hi), nodal_matter(fields,fields,1,0:0,lo:hi))
        ones = one; zero_phase = 0._wp; rows = zero; nodal_matter = zero
        do p = first_point, last_point
          call displacement_surface_point(setup, p, at)
          radius_at = setup%grid%r_e*setup%point_x(p)/(1._wp-setup%point_x(p))
          call linearized_ricci(at, zero_h, zero_dh, zero_ddh, at_background, background_only=.true.)
          do k = 1, size(xi)
            xi = 0._wp; xi(k) = 1._wp
            call displacement_surface_stress(setup, p, at, xi, status, lambda=one, &
              density=density_stress, regular=regular_stress)
            if (status /= NEUTRAL_OK) return
            call source_rows(at, density_stress, at_background, density_columns(:,k), status)
            if (status /= NEUTRAL_OK) return
            call source_rows(at, regular_stress/(at%e+at%p), at_background, regular_columns(:,k), status)
            if (status /= NEUTRAL_OK) return
          end do
          density(:,:,p) = matmul(density_columns, setup%point_xi(:,:,p))
          sources(:,:,0,p) = matmul(regular_columns, setup%point_xi(:,:,p))
          call matter_columns(at, setup%point_maps(p), at_background, radius_at, at%e+at%p, matter(:,:,1,0,p), status)
          if (status /= NEUTRAL_OK) return
        end do
        do node = lo, hi
          row = FIELD_COUNT*(node-1)
          if (meridional) row = qnm_field_unknown_index(n_mu, dirac_powers, 1, node, ray)-1
          rows(:,:,0,node) = rhs(row+1:row+fields,:)
          if (.not. setup%fluid(node,ray)) cycle
          call displacement_grid_point(setup, node, ray, at)
          call linearized_ricci(at, zero_h, zero_dh, zero_ddh, at_background, background_only=.true.)
          call matter_columns(at, setup%maps(node,ray), at_background, setup%grid%r(node), 1._wp, &
            nodal_matter(:,:,1,0,node), status)
          if (status /= NEUTRAL_OK) return
        end do
        allocate(delta(fields,nt,lo:hi,0:0), zeroth(fields,fields,1,lo:hi,0:0), first_moment(fields,fields,1,lo:hi,0:0))
        call surface_moment_rows(setup%surface_kernel, lo, hi, setup%grid%s, factor, phase, &
          setup%point_cell(first_point:last_point), setup%point_x(first_point:last_point), &
          setup%point_w(:,:,first_point:last_point), ones, zero_phase, density, sources, matter, rows, nodal_matter, &
          delta, zeroth, first_moment)
        do node = lo, hi
          row = FIELD_COUNT*(node-1)
          if (meridional) row = qnm_field_unknown_index(n_mu, dirac_powers, 1, node, ray)-1
          rhs(row+1:row+fields,:) = rhs(row+1:row+fields,:)+delta(:,:,node,0)
          call add_surface_matter(node_block(:,:,:,node,ray), zeroth(:,:,:,node,0), first_moment(:,:,:,node,0), &
            setup%grid%r_e/(1._wp-setup%grid%s(node))**2)
        end do
        deallocate(density, sources, matter, ones, zero_phase, rows, nodal_matter, delta, zeroth, first_moment)
      end do
    end subroutine surface_rows

  end subroutine dirac_radial_profiles

  ! Add the lapse, conformal and drag responses to the Cowling stiffness. The meridional shift columns
  ! evaluated at lambda = 1 supply the lambda^2 inertia; the spherical monopole has only radial shift.
  subroutine dirac_pencil(setup, profiles, stiffness, inertia, status, reversed_lapse)
    type(displacement_qnm_setup), intent(in) :: setup
    real(wp), intent(in) :: profiles(:,:,:,:)
    real(wp), allocatable, intent(out) :: stiffness(:,:), inertia(:,:)
    integer, intent(out) :: status
    logical, intent(in), optional :: reversed_lapse
    type(stationary_point) :: point
    type(radial_interp_stencil) :: stencil
    complex(wp) :: variation(4,4,6), columns(setup%nt,6), response(setup%nt,setup%nt,6), terms(setup%nt,setup%nt)
    complex(wp) :: jets(6,10), d0(setup%nt,setup%nt)
    real(wp) :: b_test(setup%nt), dj_test(setup%nt), value(setup%nt,size(profiles,2)), radius, lapse_sign, drag_block
    real(wp) :: field_jets(MERIDIONAL_FIELDS,6)
    integer :: n_s, nt, i, j, part, trial, field, fields, parts, ray
    logical :: meridional

    n_s = setup%grid%n_s
    nt = setup%nt
    fields = size(profiles,2)
    meridional = fields == MERIDIONAL_FIELDS
    parts = merge(6, 4, meridional)
    response = zero
    d0 = zero
    do j = 1, setup%grid%n_mu
      ray = merge(j, 1, meridional)
      do i = 1, size(setup%x,1)-1
        call displacement_quadrature_point(setup, i, j, point, radius)
        call accumulate_displacement_cowling(setup, i, j, point, b_test, dj_test, d0, status)
        if (status /= NEUTRAL_OK) return
        variation = zero
        variation(1,1,TT_PART) = point%g(1,1)
        variation(2,2,RR_PART) = point%g(2,2)
        variation(3,3,ANGULAR_PART) = point%g(3,3)
        variation(4,4,ANGULAR_PART) = point%g(4,4)
        variation(1,2,TR_PART) = one
        variation(2,1,TR_PART) = one
        if (meridional) then
          drag_block = point%g(1,4)**2/point%g(4,4)
          variation(1,1,TT_PART) = variation(1,1,TT_PART)-drag_block
          variation(1,1,ANGULAR_PART) = drag_block
          variation(1,4,ANGULAR_PART) = point%g(1,4)
          variation(4,1,ANGULAR_PART) = point%g(1,4)
          do part = TR_PART, DRAG_PART
            field_jets = 0._wp
            field_jets(profile_field(part),1) = 1._wp
            call dirac_metric_jets(point, radius, field_jets, jets)
            variation(:,:,part) = tensor_value(jets)
          end do
        end if
        do part = 1, parts
          call displacement_projection_column(setup, i, j, point, merge(one, zero, part == TR_PART .or. part == TZ_PART), zero_xi, &
            variation(:,:,part), b_test, dj_test, columns(:,part), status)
          if (status /= NEUTRAL_OK) return
        end do
        call prepare_radial_stencil(setup%grid%s, n_s, setup%x(i,j), stencil)
        do field = 1, fields
          value(:,field) = [(radial_stencil_value(stencil, profiles(:,field,trial,ray)), trial=1,nt)]
        end do
        do part = 1, parts
          response(:,:,part) = response(:,:,part)+spread(columns(:,part),2,nt)*spread(value(:,profile_field(part)),1,nt)
        end do
      end do
    end do
    lapse_sign = 1._wp
    if (present(reversed_lapse)) then
      if (reversed_lapse) lapse_sign = -1._wp
    end if
    terms = response(:,:,RR_PART)+response(:,:,ANGULAR_PART)
    terms = d0+terms+lapse_sign*response(:,:,TT_PART)
    if (meridional) terms = terms+response(:,:,DRAG_PART)
    status = NEUTRAL_LINEAR_FAILURE
    if (any(aimag(terms) /= 0._wp) .or. any(aimag(response(:,:,TR_PART)) /= 0._wp)) return
    stiffness = real(terms, wp)
    inertia = setup%gram+real(response(:,:,TR_PART), wp)
    if (meridional) then
      if (any(aimag(response(:,:,TZ_PART)) /= 0._wp)) return
      inertia = inertia+real(response(:,:,TZ_PART), wp)
    end if
    status = NEUTRAL_OK
  end subroutine dirac_pencil

  ! Project Q_ab = R_ab - 8 pi S_ab, varying the projectors against the background. The shift jets are
  ! per unit lambda. The polar row is returned before division by lambda, so its zero-frequency limit is defined.
  subroutine project_dirac_rows(point, lambda, jets, stress, background, projected, status, meridional, radial, scale)
    type(stationary_point), intent(in) :: point
    complex(wp), intent(in) :: lambda, jets(6,10), stress(4,4), background(4,4)
    complex(wp), intent(out) :: projected(5)
    integer, intent(out) :: status
    logical, intent(in) :: meridional
    complex(wp), intent(out), optional :: radial
    real(wp), intent(out), optional :: scale
    complex(wp) :: h(4,4), reduced(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4), gradient(4,4,4)
    complex(wp) :: dn(4), dinv(3,3), dp(4,4,2), term(4,4,4), matter(4,4), time_jets(6,10)
    complex(wp) :: h_nn_rotation, trace_theta
    real(wp) :: n(4), lapse0, inv(3,3), p(4,4,2)
    integer :: k, a
    integer, parameter :: normal_rows(2) = [HAMILTONIAN,LAPSE]

    time_jets = jets
    if (meridional) time_jets(:,2:3) = lambda*jets(:,2:3)
    if (meridional .and. all(time_jets == zero)) then
      ricci = zero
      status = NEUTRAL_OK
    else
      call evaluate_qnm_metric_rows(point, lambda, 0, time_jets, reduced, ricci, lorenz, lorenz_gradient, gradient, status)
      if (status /= NEUTRAL_OK) return
    end if
    h = tensor_value(time_jets)
    lapse0 = sqrt(-point%g(1,1))
    if (meridional) lapse0 = sqrt(-point%g(1,1)+point%g(1,4)**2/point%g(4,4))
    n = [1._wp/lapse0, 0._wp, 0._wp, 0._wp]
    inv = point%gi(2:4,2:4)
    if (meridional) then
      n(4) = -point%g(1,4)*n(1)/point%g(4,4)
      inv(3,3) = 1._wp/point%g(4,4)
    end if
    dn(1) = h(1,1)/(2._wp*lapse0**3)
    dn(2:4) = -matmul(inv, h(2:4,1))/lapse0
    if (meridional) then
      h_nn_rotation = n(4)*(2._wp*n(1)*h(1,4)+n(4)*h(4,4))
      dn(1) = dn(1)+0.5_wp*n(1)*h_nn_rotation
      dn(2:4) = dn(2:4)-n(4)*matmul(inv, h(2:4,4))
      dn(4) = dn(4)-point%g(1,4)*dn(1)/point%g(4,4)
    end if
    dinv = -matmul(inv, matmul(h(2:4,2:4), inv))
    p = 0._wp
    dp = zero
    p(:,1,2) = n*n(1)
    dp(:,1,2) = dn*n(1)
    dp(1,:,2) = dp(1,:,2)+n(1)*dn
    if (meridional) then
      p(:,4,2) = n*n(4)
      dp(:,4,2) = dp(:,4,2)+dn*n(4)
      dp(4,:,2) = dp(4,:,2)+n(4)*dn
    end if
    p(:,:,1) = 0.5_wp*p(:,:,2)
    dp(:,:,1) = 0.5_wp*dp(:,:,2)
    if (meridional) then
      p(2:4,2:4,1) = p(2:4,2:4,1)+0.5_wp*inv
      dp(2:4,2:4,1) = dp(2:4,2:4,1)+0.5_wp*dinv
    else
      p(2:4,2:4,1) = 0.5_wp*inv
      dp(2:4,2:4,1) = 0.5_wp*dinv
    end if
    matter = 0.5_wp*(point%e-point%p)*point%g+(point%e+point%p)*spread(point%uc,2,4)*spread(point%uc,1,4)
    projected = zero
    do k = 1, 2
      term(:,:,1) = p(:,:,k)*ricci
      term(:,:,2) = -eight_pi*p(:,:,k)*stress
      term(:,:,3) = dp(:,:,k)*background
      term(:,:,4) = -eight_pi*dp(:,:,k)*matter
      projected(normal_rows(k)) = sum(term)
    end do
    if (.not. meridional) return
    projected(TRACE) = trace_variation(point, jets, meridional, trace_theta)
    projected(LAPSE) = projected(LAPSE)-lambda**2*projected(TRACE)/lapse0
    do a = 2, 4
      term(:,1,1) = n*ricci(:,a)
      term(:,1,2) = -eight_pi*n*stress(:,a)
      term(:,1,3) = dn*background(:,a)
      term(:,1,4) = -eight_pi*dn*matter(:,a)
      select case (a)
      case (2)
        if (present(radial)) radial = sum(term(:,1,:))
        if (present(scale)) scale = sum(abs(term(:,1,:)))
      case (3)
        projected(POLAR) = sum(term(:,1,:))-0.5_wp*lambda*trace_theta
      case (4)
        projected(AZIMUTHAL) = sum(term(:,1,:))
      end select
    end do
  end subroutine project_dirac_rows

  ! Metric jets from radial monopole jets or all six spatial jets of the circular potentials and cylindrical shift.
  subroutine dirac_metric_jets(point, radius, fields, jets)
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: radius, fields(:,:)
    complex(wp), intent(out) :: jets(6,10)
    real(wp) :: potentials(4,3), second(4,3)
    complex(wp) :: h(4,4), dh(4,4,4), ddh(4,4,4,4)
    complex(wp) :: frame(6,4,4,10), shift_jets(6,4,4), scalar(6,4,4)
    integer :: k, a, b, f, d
    logical :: meridional

    meridional = size(fields,1) == MERIDIONAL_FIELDS
    potentials = 0._wp
    potentials(1,:) = 0.5_wp*(fields(LAPSE_FIELD,:3)+fields(CONFORMAL,:3))
    potentials(2,:) = 0.5_wp*(fields(LAPSE_FIELD,:3)-fields(CONFORMAL,:3))
    potentials(3,:) = 0.5_wp*fields(CONFORMAL,:3)
    second = 0._wp
    if (meridional) then
      potentials(4,:) = fields(DRAG,:3)
      second(1,:) = 0.5_wp*(fields(LAPSE_FIELD,4:)+fields(CONFORMAL,4:))
      second(2,:) = 0.5_wp*(fields(LAPSE_FIELD,4:)-fields(CONFORMAL,4:))
      second(3,:) = 0.5_wp*fields(CONFORMAL,4:)
      second(4,:) = fields(DRAG,4:)
    else
      second(:,1) = potentials(:,3)
      potentials(:,3) = 0._wp
    end if
    call potential_variation_metric(point, potentials, h, dh, second, ddh)
    do k = 1, 10
      a = PAIR_FIRST(k)
      b = PAIR_SECOND(k)
      jets(:,k) = [h(a,b), dh(a,b,2), dh(a,b,3), ddh(a,b,2,2), ddh(a,b,2,3), ddh(a,b,3,3)]
    end do
    if (.not. meridional) then
      jets([1,2,4],2) = fields(SHIFT,:)
      return
    end if
    if (all(fields([SHIFT,VERTICAL_SHIFT],:) == 0._wp)) return
    call helicity_frame_jets(radius, point%mu, frame)
    do f = SHIFT, VERTICAL_SHIFT, VERTICAL_SHIFT-SHIFT
      if (all(fields(f,:) == 0._wp)) cycle
      scalar = zero
      do d = 1, 4
        scalar(:,d,d) = fields(f,:)
      end do
      if (f == SHIFT) then
        shift_jets = jet_matmul(0.5_wp*(frame(:,:,:,5)+frame(:,:,:,6)), scalar)
      else
        shift_jets = jet_matmul(frame(:,:,:,2), scalar)
      end if
      jets(:,2:3) = jets(:,2:3)+shift_jets(:,1,2:3)
    end do
  end subroutine dirac_metric_jets

  ! delta K / lambda = (D_i b^i - (3/2) c)/N. The circular shift has zero divergence by axisymmetry.
  complex(wp) function trace_variation(point, jets, meridional, theta) result(k)
    type(stationary_point), intent(in) :: point
    complex(wp), intent(in) :: jets(6,10)
    logical, intent(in) :: meridional
    complex(wp), intent(out), optional :: theta
    real(wp) :: log_slope(3), measure_slope, lapse0, angular(3), mixed(3), second(3), polar_slope
    complex(wp) :: br, bt, c, derivative
    integer :: a, d

    do a = 1, 3
      log_slope(a) = point%dg(a+1,a+1,2)/point%g(a+1,a+1)
    end do
    measure_slope = 0.5_wp*sum(log_slope)-log_slope(1)
    if (.not. meridional) then
      k = ((jets(2,2)+measure_slope*jets(1,2))/point%g(2,2)-1.5_wp*(jets(1,5)/point%g(2,2)))/sqrt(-point%g(1,1))
      return
    end if
    lapse0 = sqrt(-point%g(1,1)+point%g(1,4)**2/point%g(4,4))
    do a = 1, 3
      d = a+1
      angular(a) = point%dg(d,d,3)/point%g(d,d)
    end do
    polar_slope = 0.5_wp*sum(angular)-angular(2)
    br = (jets(2,2)+measure_slope*jets(1,2))/point%g(2,2)
    bt = (jets(3,3)+polar_slope*jets(1,3))/point%g(3,3)
    c = jets(1,5)/point%g(2,2)
    k = (br+bt-1.5_wp*c)/lapse0
    if (.not. present(theta)) return
    do a = 1, 3
      d = a+1
      mixed(a) = point%ddg(d,d,2,3)/point%g(d,d)-log_slope(a)*angular(a)
      second(a) = point%ddg(d,d,3,3)/point%g(d,d)-angular(a)**2
    end do
    derivative = (jets(5,2)+measure_slope*jets(3,2)+(0.5_wp*sum(mixed)-mixed(1))*jets(1,2))/point%g(2,2) &
      -angular(1)*br+(jets(6,3)+polar_slope*jets(3,3)+(0.5_wp*sum(second)-second(2))*jets(1,3))/point%g(3,3) &
      -angular(2)*bt-1.5_wp*(jets(3,5)/point%g(2,2)-angular(1)*c)
    theta = derivative/lapse0+0.5_wp*k*point%dgi(1,1,3)/point%gi(1,1)
  end function trace_variation

  pure function tensor_value(jets) result(h)
    complex(wp), intent(in) :: jets(6,10)
    complex(wp) :: h(4,4)
    integer :: k

    do k = 1, 10
      h(PAIR_FIRST(k),PAIR_SECOND(k)) = jets(1,k)
      h(PAIR_SECOND(k),PAIR_FIRST(k)) = jets(1,k)
    end do
  end function tensor_value

end module dirac_qnm_mod
