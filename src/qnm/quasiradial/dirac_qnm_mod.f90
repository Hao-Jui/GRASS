module dirac_qnm_mod
  ! Nonrotating m = 0 modes in maximal slicing and Dirac gauge (records/qnm/qnm_dirac_monopole.md): on one
  ! spherical ray h_tt = a g_tt, h_tr = lambda b and h_ij = c gamma_ij. The Hamiltonian and lapse rows (normal
  ! projections of the raw rows with the projector varied) fix c and a, and delta K = 0 fixes b from the centre.
  ! The displacement weak form projects each metric response on the trials; every root then follows from the
  ! real pencil K u = omega^2 (G + M_beta) u, where M_beta is the shift response.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE, NEUTRAL_LINEAR_FAILURE
  use stationary_metric_mod, only: stationary_point, linearized_ricci
  use perturbation_grid_mod, only: block_row, solve_block_system
  use f_mode_continuation_mod, only: real_generalized_eigenpairs
  use axisymmetric_fluid_rows_mod, only: potential_variation_metric
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows, PAIR_FIRST, PAIR_SECOND
  use qnm_tensor_grid_mod, only: qnm_radial_blocks, assemble_qnm_metric_band
  use qnm_mode_mod, only: qnm_survey_settings, select_qnm_trial_set, sign_changes
  use toolkit_mod, only: interp
  use displacement_qnm_mod, only: displacement_qnm_setup, prepare_displacement_qnm, displacement_grid_point, &
    displacement_grid_stress, displacement_point, displacement_quadrature_point, displacement_projection_column, &
    displacement_projection, prepare_displacement_projection, displacement_background_refusal, quasiradial_grid_nodes
  implicit none
  private
  public :: solve_dirac_qnm, dirac_background_modes

  integer, parameter :: HAMILTONIAN = 1, TRACE = 2, LAPSE = 3
  integer, parameter :: CONFORMAL = 1, SHIFT = 2, LAPSE_FIELD = 3, FIELD_COUNT = 3
  integer, parameter :: scalar_fields(2) = [CONFORMAL, LAPSE_FIELD]
  integer, parameter :: TT_PART = 1, RR_PART = 2, ANGULAR_PART = 3, TR_PART = 4
  integer, parameter :: profile_field(4) = [LAPSE_FIELD, CONFORMAL, CONFORMAL, SHIFT]
  complex(wp), parameter :: zero = (0._wp, 0._wp), one = (1._wp, 0._wp)
  complex(wp), parameter :: zero_h(4,4) = zero, zero_dh(4,4,4) = zero, zero_ddh(4,4,4,4) = zero
  complex(wp), parameter :: zero_jets(6,10) = zero
  real(wp), parameter :: zero_xi(4) = 0._wp, eight_pi = 8._wp*acos(-1._wp)

  type dirac_trial_state
    integer :: n_s = 0, n_mu = 0
    type(displacement_qnm_setup) :: setup
  end type dirac_trial_state

contains

  ! Quasi-radial modes of the nonrotating background for solution_properties, with the outputs of
  ! survey_displacement_background: unstable roots (omega = -i growth) first, then real roots below upper_edge.
  subroutine dirac_background_modes(upper_edge, grid, status, trials, root_counts, unavailable, &
      mode_omega, mode_nodes)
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
    call select_qnm_trial_set(state, prepare_dirac_trial, settings%spherical_trials, settings%gram_cutoff, selected, &
      gram, condition)
    status = NEUTRAL_DEGENERATE
    if (selected == 0) return
    trials = settings%spherical_trials(:,selected)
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

  ! Every root of a prepared nonrotating setup with monopole trials, ordered by omega^2: growing roots
  ! omega = -i sqrt(-omega^2) (largest growth first), then real roots. nodes(:,n): sign changes of xi^r on the
  ! quadrature rays nearest the pole and the equator. A complex or infinite omega^2 refuses the spectrum.
  ! reversed_lapse (wrong variant only) flips the sign of the lapse response.
  subroutine solve_dirac_qnm(setup, omega, nodes, status, reversed_lapse)
    type(displacement_qnm_setup), intent(inout) :: setup
    complex(wp), allocatable, intent(out) :: omega(:)
    integer, allocatable, intent(out) :: nodes(:,:)
    integer, intent(out) :: status
    logical, intent(in), optional :: reversed_lapse
    real(wp), allocatable :: profiles(:,:,:), stiffness(:,:), inertia(:,:), values(:), vectors(:,:), profile(:)
    logical, allocatable :: remaining(:)
    integer :: nt, n, k, info, ray, rays(2)

    status = NEUTRAL_BAD_INPUT
    if (setup%status /= NEUTRAL_OK .or. setup%Omega /= 0._wp) return
    nt = setup%nt
    if (setup%grid%n_s < 15 .or. nt < 1) return
    if (any(setup%xi(2,:,:,:) /= 0._wp)) return
    call dirac_radial_profiles(setup, profiles, status)
    if (status /= NEUTRAL_OK) return
    call dirac_pencil(setup, profiles, stiffness, inertia, status, reversed_lapse)
    if (status /= NEUTRAL_OK) return
    allocate(values(nt), vectors(nt,nt))
    call real_generalized_eigenpairs(stiffness, inertia, values, vectors, info)
    status = NEUTRAL_LINEAR_FAILURE
    if (info /= 0) return
    status = NEUTRAL_DEGENERATE
    if (any(values == huge(1._wp)) .or. .not. all(ieee_is_finite(vectors))) return
    allocate(omega(nt), nodes(2,nt), remaining(nt))
    remaining = .true.
    rays = [setup%grid%n_mu, 1]
    do n = 1, nt
      k = minloc(values, dim=1, mask=remaining)
      remaining(k) = .false.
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
  end subroutine solve_dirac_qnm

  ! Radial profiles (n_s, field, trial) of c, b and a for each displacement trial on the first ray. Rows: centre
  ! c' = b = a' = 0; interior Hamiltonian, delta K and lapse rows; outer node r u' + u = 0 for c and a and the
  ! delta K row for b. The scalar rows use static metric columns (they hold no lambda) and the delta K row is
  ! divided by lambda, so the operator and the profiles are real.
  subroutine dirac_radial_profiles(setup, profiles, status)
    type(displacement_qnm_setup), intent(inout) :: setup
    real(wp), allocatable, intent(out) :: profiles(:,:,:)
    integer, intent(out) :: status
    complex(wp), allocatable :: radial_block(:,:,:,:), rhs(:,:)
    real(wp), allocatable :: unused(:,:), row_scale(:)
    integer, allocatable :: block_first(:)
    type(block_row), allocatable :: blocks(:)
    type(stationary_point) :: point
    complex(wp) :: jets(6,10), stress(4,4), background(4,4), projected(2)
    real(wp) :: radial_jet(FIELD_COUNT,3), defect
    integer :: n_s, nt, i, jet, f, field, trial, first, band, factors

    n_s = setup%grid%n_s
    nt = setup%nt
    allocate(radial_block(FIELD_COUNT,FIELD_COUNT,3,n_s), rhs(FIELD_COUNT*n_s,nt))
    radial_block = zero
    rhs = zero
    radial_block(HAMILTONIAN,CONFORMAL,2,1) = one
    radial_block(TRACE,SHIFT,1,1) = one
    radial_block(LAPSE,LAPSE_FIELD,2,1) = one
    radial_block(HAMILTONIAN,CONFORMAL,1:2,n_s) = [one, cmplx(setup%grid%r(n_s), 0._wp, wp)]
    radial_block(LAPSE,LAPSE_FIELD,1:2,n_s) = [one, cmplx(setup%grid%r(n_s), 0._wp, wp)]
    do i = 2, n_s
      call displacement_grid_point(setup, i, 1, point)
      do jet = 1, 2
        do field = 1, FIELD_COUNT
          radial_jet = 0._wp
          radial_jet(field,jet) = 1._wp
          call dirac_metric_jets(point, radial_jet, jets)
          radial_block(TRACE,field,jet,i) = trace_variation(point, jets)
        end do
      end do
      if (i == n_s) cycle
      call linearized_ricci(point, zero_h, zero_dh, zero_ddh, background, background_only=.true.)
      do jet = 1, 3
        do f = 1, 2
          field = scalar_fields(f)
          radial_jet = 0._wp
          radial_jet(field,jet) = 1._wp
          call dirac_metric_jets(point, radial_jet, jets)
          stress = zero
          if (setup%fluid(i,1) .and. jet == 1) then
            call displacement_point(point, setup%maps(i,1), zero, zero_xi, tensor_value(jets), status, stress)
            if (status /= NEUTRAL_OK) return
          end if
          call project_dirac_rows(point, zero, jets, stress, background, projected, status)
          if (status /= NEUTRAL_OK) return
          radial_block(HAMILTONIAN,field,jet,i) = projected(1)
          radial_block(LAPSE,field,jet,i) = projected(2)
        end do
      end do
      if (.not. setup%fluid(i,1) .and. setup%density_moment(i,1) == 0._wp) cycle
      first = FIELD_COUNT*(i-1)
      do trial = 1, nt
        call displacement_grid_stress(setup, i, 1, point, one, setup%xi(:,i,1,trial), stress, status)
        if (status /= NEUTRAL_OK) return
        call project_dirac_rows(point, one, zero_jets, stress, background, projected, status)
        if (status /= NEUTRAL_OK) return
        rhs(first+HAMILTONIAN,trial) = -projected(1)
        rhs(first+LAPSE,trial) = -projected(2)
      end do
    end do
    status = NEUTRAL_LINEAR_FAILURE
    if (any(aimag(radial_block) /= 0._wp) .or. any(aimag(rhs) /= 0._wp)) return
    call qnm_radial_blocks(n_s, setup%grid%n_mu, setup%powers, block_first, radial_fields=FIELD_COUNT)
    call assemble_qnm_metric_band(setup%grid, zero, 0, setup%mass, setup%powers, unused, row_scale, band, status, &
      block_first=block_first, blocks=blocks, radial_block=radial_block)
    if (status /= NEUTRAL_OK) return
    call solve_block_system(blocks, block_first, row_scale, rhs, defect, status, factors)
    if (status /= NEUTRAL_OK) return
    status = NEUTRAL_LINEAR_FAILURE
    if (any(aimag(rhs) /= 0._wp)) return
    allocate(profiles(n_s,FIELD_COUNT,nt))
    do field = 1, FIELD_COUNT
      profiles(:,field,:) = real(rhs(field::FIELD_COUNT,:), wp)
    end do
    status = NEUTRAL_OK
  end subroutine dirac_radial_profiles

  ! Weak-form stiffness and inertia: the Cowling part (prepare_displacement_projection) plus the projections of
  ! the four metric responses (h_tt, h_rr, the angular h_AA, and h_tr at lambda = 1, the lambda^2 inertia).
  subroutine dirac_pencil(setup, profiles, stiffness, inertia, status, reversed_lapse)
    type(displacement_qnm_setup), intent(in) :: setup
    real(wp), intent(in) :: profiles(:,:,:)
    real(wp), allocatable, intent(out) :: stiffness(:,:), inertia(:,:)
    integer, intent(out) :: status
    logical, intent(in), optional :: reversed_lapse
    type(displacement_projection) :: projection
    type(stationary_point) :: point
    complex(wp) :: variation(4,4,4), columns(setup%nt,4), response(setup%nt,setup%nt,4), terms(setup%nt,setup%nt)
    real(wp) :: b_test(setup%nt), dj_test(setup%nt), value(FIELD_COUNT), radius, lapse_sign
    integer :: n_s, nt, i, j, part, trial, field

    call prepare_displacement_projection(setup, projection, status)
    if (status /= NEUTRAL_OK) return
    n_s = setup%grid%n_s
    nt = setup%nt
    response = zero
    do j = 1, setup%grid%n_mu
      do i = 1, n_s
        call displacement_quadrature_point(setup, i, j, point, radius)
        associate(maps => setup%quad_maps(i,j))
          b_test = -matmul(maps%displacement(1,:), setup%quad_xi(:,i,j,:))/maps%n
          dj_test = -matmul(maps%displacement(2,:), setup%quad_xi(:,i,j,:))
        end associate
        variation = zero
        variation(1,1,TT_PART) = point%g(1,1)
        variation(2,2,RR_PART) = point%g(2,2)
        variation(3,3,ANGULAR_PART) = point%g(3,3)
        variation(4,4,ANGULAR_PART) = point%g(4,4)
        variation(1,2,TR_PART) = one
        variation(2,1,TR_PART) = one
        do part = 1, 4
          call displacement_projection_column(setup, i, j, point, merge(one, zero, part == TR_PART), zero_xi, &
            variation(:,:,part), b_test, dj_test, columns(:,part), status)
          if (status /= NEUTRAL_OK) return
        end do
        do trial = 1, nt
          do field = 1, FIELD_COUNT
            call interp(setup%grid%s, profiles(:,field,trial), n_s, setup%x(i,j), value(field))
          end do
          do part = 1, 4
            response(:,trial,part) = response(:,trial,part)+columns(:,part)*value(profile_field(part))
          end do
        end do
      end do
    end do
    lapse_sign = 1._wp
    if (present(reversed_lapse)) then
      if (reversed_lapse) lapse_sign = -1._wp
    end if
    terms = response(:,:,RR_PART)+response(:,:,ANGULAR_PART)
    terms = projection%d0+terms+lapse_sign*response(:,:,TT_PART)
    status = NEUTRAL_LINEAR_FAILURE
    if (any(aimag(terms) /= 0._wp) .or. any(aimag(response(:,:,TR_PART)) /= 0._wp)) return
    stiffness = real(terms, wp)
    inertia = setup%gram+real(response(:,:,TR_PART), wp)
    status = NEUTRAL_OK
  end subroutine dirac_pencil

  ! Hamiltonian and lapse rows: the normal projections (1/2)(Q_nn + gamma^ij Q_ij) and Q_nn of
  ! Q_ab = R_ab - 8 pi S_ab, varied with the projector (delta n, delta gamma^ij) against the background Q_ab.
  subroutine project_dirac_rows(point, lambda, jets, stress, background, projected, status)
    type(stationary_point), intent(in) :: point
    complex(wp), intent(in) :: lambda, jets(6,10), stress(4,4), background(4,4)
    complex(wp), intent(out) :: projected(2)
    integer, intent(out) :: status
    complex(wp) :: h(4,4), reduced(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4), gradient(4,4,4)
    complex(wp) :: dn(4), dinv(3,3), dp(4,4,2), term(4,4,4), matter(4,4)
    real(wp) :: n(4), lapse0, inv(3,3), p(4,4,2)
    integer :: k

    call evaluate_qnm_metric_rows(point, lambda, 0, jets, reduced, ricci, lorenz, lorenz_gradient, gradient, status)
    if (status /= NEUTRAL_OK) return
    h = tensor_value(jets)
    lapse0 = sqrt(-point%g(1,1))
    n = [1._wp/lapse0, 0._wp, 0._wp, 0._wp]
    inv = point%gi(2:4,2:4)
    dn(1) = h(1,1)/(2._wp*lapse0**3)
    dn(2:4) = -matmul(inv, h(2:4,1))/lapse0
    dinv = -matmul(inv, matmul(h(2:4,2:4), inv))
    p = 0._wp
    dp = zero
    p(:,1,2) = n*n(1)
    dp(:,1,2) = dn*n(1)
    dp(1,:,2) = dp(1,:,2)+n(1)*dn
    p(:,:,1) = 0.5_wp*p(:,:,2)
    dp(:,:,1) = 0.5_wp*dp(:,:,2)
    p(2:4,2:4,1) = 0.5_wp*inv
    dp(2:4,2:4,1) = 0.5_wp*dinv
    matter = 0.5_wp*(point%e-point%p)*point%g+(point%e+point%p)*spread(point%uc,2,4)*spread(point%uc,1,4)
    do k = 1, 2
      term(:,:,1) = p(:,:,k)*ricci
      term(:,:,2) = -eight_pi*p(:,:,k)*stress
      term(:,:,3) = dp(:,:,k)*background
      term(:,:,4) = -eight_pi*dp(:,:,k)*matter
      projected(k) = sum(term)
    end do
  end subroutine project_dirac_rows

  ! Ten metric jets of unit radial jets (value, d_r, d_rr) of c, b and a: c and a through the circular
  ! potentials (h_tt = a g_tt, h_ij = c g_ij), b as the h_tr jets.
  subroutine dirac_metric_jets(point, radial, jets)
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: radial(FIELD_COUNT,3)
    complex(wp), intent(out) :: jets(6,10)
    real(wp) :: potentials(4,3), second(4,3)
    complex(wp) :: h(4,4), dh(4,4,4), ddh(4,4,4,4)
    integer :: k, a, b

    potentials = 0._wp
    potentials(1,:) = 0.5_wp*(radial(LAPSE_FIELD,:)+radial(CONFORMAL,:))
    potentials(2,:) = 0.5_wp*(radial(LAPSE_FIELD,:)-radial(CONFORMAL,:))
    potentials(3,:) = 0.5_wp*radial(CONFORMAL,:)
    second = 0._wp
    second(:,1) = potentials(:,3)
    potentials(:,3) = 0._wp
    call potential_variation_metric(point, potentials, h, dh, second, ddh)
    do k = 1, 10
      a = PAIR_FIRST(k)
      b = PAIR_SECOND(k)
      jets(:,k) = [h(a,b), dh(a,b,2), dh(a,b,3), ddh(a,b,2,2), ddh(a,b,2,3), ddh(a,b,3,3)]
    end do
    jets([1,2,4],2) = radial(SHIFT,:)
  end subroutine dirac_metric_jets

  ! delta K / lambda = (D_i(b/g_rr) - (3/2) c)/N for delta beta^r = lambda b/g_rr and h_ij = c g_ij.
  complex(wp) function trace_variation(point, jets) result(k)
    type(stationary_point), intent(in) :: point
    complex(wp), intent(in) :: jets(6,10)
    real(wp) :: log_slope(3), measure_slope
    integer :: a

    do a = 1, 3
      log_slope(a) = point%dg(a+1,a+1,2)/point%g(a+1,a+1)
    end do
    measure_slope = 0.5_wp*sum(log_slope)-log_slope(1)
    k = ((jets(2,2)+measure_slope*jets(1,2))/point%g(2,2)-1.5_wp*(jets(1,5)/point%g(2,2)))/sqrt(-point%g(1,1))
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
