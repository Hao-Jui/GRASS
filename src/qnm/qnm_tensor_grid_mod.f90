module qnm_tensor_grid_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE
  use toolkit_mod, only: max_or_nan
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry
  use perturbation_grid_mod, only: stationary_grid, prepare_stationary_grid, angular_derivative_matrices, block_row, field_jets, &
    solve_block_system, block_sample_factor
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows, PAIR_FIRST, PAIR_SECOND
  implicit none
  private
  public :: qnm_grid, prepare_qnm_grid, helicity_powers, helicity_frame_jets, helicity_components, &
    outgoing_phase, outgoing_factor, outgoing_phase_argument, qnm_node_block, qnm_unknown_index, &
    qnm_field_unknown_index, qnm_radial_blocks, qnm_field_radial_blocks, &
    assemble_qnm_metric_band, assemble_qnm_field_band, quadratic_block_terms, quadratic_block_value, &
    vacuum_node_terms, HELICITY_SPIN, HELICITY_Z_INDICES, SIXTH_DIFFERENCE, jet_matmul, &
    helicity_field_jets, subtract_metric_derivative, metric_jets_from_units, classify_qnm_root, helicity_tt_amplitude

  ! Ten helicity coefficients of h_ab exp(lambda t+i m phi) in the flat cylindrical frame
  ! (records/qnm/fullgr_boundary_3.md:17-35): tt, tz, zz, C0, t+, t-, z+, z-, ++, --.
  integer, parameter :: HELICITY_SPIN(10) = [0, 0, 0, 0, 1, -1, 1, -1, 2, -2]
  integer, parameter :: HELICITY_Z_INDICES(10) = [0, 1, 2, 0, 0, 0, 1, 1, 0, 0]
  real(wp), parameter :: SIXTH_DIFFERENCE(0:6) = [1._wp, -6._wp, 15._wp, -20._wp, 15._wp, -6._wp, 1._wp]
  complex(wp), parameter :: ii = (0._wp, 1._wp)

  type, extends(stationary_grid) :: qnm_grid
    integer :: n_s = 0, n_mu = 0, radial_reach = 0
    real(wp) :: r_e = 0._wp
    real(wp), allocatable :: s(:), wm(:), ws(:), Dr(:,:), Drr(:,:), radial_scale(:), potentials(:,:,:,:)
  end type qnm_grid

contains

  ! GRASS nodes s(1:n_s) to SMAX with the background jets of prepare_stationary_grid; the radial reach
  ! counts the one-sided rows of the outer node (static_boundary).
  subroutine prepare_qnm_grid(n_s, n_mu, grid)
    use para_mod, only: r_e
    integer, intent(in) :: n_s, n_mu
    type(qnm_grid), intent(out) :: grid
    real(wp), allocatable :: s(:), wm(:), ws(:), identity(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable :: Dt0(:,:), Dtt0(:,:), radial_scale(:), potentials(:,:,:,:)
    integer :: radial_reach, band

    call prepare_stationary_grid(0, n_s, n_mu, s, grid, wm, ws, identity, Dr, Drr, Dt, Dtt, Dt0, Dtt0, &
      radial_scale, potentials, radial_reach, band, .true.)
    call move_alloc(s, grid%s); call move_alloc(wm, grid%wm); call move_alloc(ws, grid%ws)
    call move_alloc(Dr, grid%Dr); call move_alloc(Drr, grid%Drr)
    call move_alloc(radial_scale, grid%radial_scale); call move_alloc(potentials, grid%potentials)
    grid%n_s = n_s; grid%n_mu = n_mu; grid%r_e = r_e; grid%radial_reach = radial_reach
  end subroutine prepare_qnm_grid

  ! Axis exponent q = |m-s| and equatorial parity p of each coefficient in reflection sector +-1:
  ! the coefficient is sin^q(theta) mu^p G(mu^2).
  pure subroutine helicity_powers(m_mode, sector, powers)
    integer, intent(in) :: m_mode, sector
    integer, intent(out) :: powers(2,10)
    integer :: k

    do k = 1, 10
      powers(1,k) = abs(m_mode-HELICITY_SPIN(k))
      powers(2,k) = merge(0, 1, sector*(-1)**HELICITY_Z_INDICES(k) == 1)
    end do
  end subroutine helicity_powers

  ! Jets (value, d_r, d_theta, d_rr, d_rtheta, d_thetatheta) of the coordinate tensor (t, r, theta, phi)
  ! of each unit helicity coefficient: frame(:,a,b,k) = (J B_k J^T)_ab, J the cylindrical Jacobian.
  pure subroutine helicity_frame_jets(r, mu, frame)
    real(wp), intent(in) :: r, mu
    complex(wp), intent(out) :: frame(6,4,4,10)
    complex(wp) :: jacobian(6,4,4), transposed(6,4,4), basis(6,4,4), rho(6), rho2(6)
    real(wp) :: sn, sign
    integer :: k, d

    sn = sqrt(1._wp-mu*mu)
    jacobian = 0._wp
    jacobian(1,1,1) = 1._wp; jacobian(1,4,3) = 1._wp
    jacobian(:,2,2) = [sn, 0._wp, mu, 0._wp, 0._wp, -sn]
    jacobian(:,2,4) = [mu, 0._wp, -sn, 0._wp, 0._wp, -mu]
    jacobian(:,3,2) = [r*mu, mu, -r*sn, 0._wp, -sn, -r*mu]
    jacobian(:,3,4) = [-r*sn, -sn, -r*mu, 0._wp, -mu, r*sn]
    do d = 1, 6
      transposed(d,:,:) = transpose(jacobian(d,:,:))
    end do
    rho = [r*sn, sn, r*mu, 0._wp, mu, -r*sn]
    basis = 0._wp
    do d = 1, 4
      basis(:,d,d) = rho
    end do
    basis = jet_matmul(basis, basis)
    rho2 = basis(:,1,1)
    do k = 1, 10
      basis = 0._wp
      sign = merge(1._wp, -1._wp, mod(k, 2) == 1)
      select case (k)
      case (1)
        basis(1,1,1) = 1._wp
      case (2)
        basis(1,1,4) = 1._wp; basis(1,4,1) = 1._wp
      case (3)
        basis(1,4,4) = 1._wp
      case (4)
        basis(1,2,2) = 2._wp; basis(:,3,3) = 2._wp*rho2
      case (5, 6)
        basis(1,1,2) = 1._wp; basis(1,2,1) = 1._wp
        basis(:,1,3) = sign*ii*rho; basis(:,3,1) = basis(:,1,3)
      case (7, 8)
        basis(1,4,2) = 1._wp; basis(1,2,4) = 1._wp
        basis(:,4,3) = sign*ii*rho; basis(:,3,4) = basis(:,4,3)
      case default
        basis(1,2,2) = 1._wp; basis(:,3,3) = -rho2
        basis(:,2,3) = sign*ii*rho; basis(:,3,2) = basis(:,2,3)
      end select
      frame(:,:,:,k) = jet_matmul(jet_matmul(jacobian, basis), transposed)
    end do
  end subroutine helicity_frame_jets

  ! Helicity components of a symmetric coordinate tensor (t, r, theta, phi): the inverse of the frame.
  pure subroutine helicity_components(r, mu, tensor, components)
    real(wp), intent(in) :: r, mu
    complex(wp), intent(in) :: tensor(4,4)
    complex(wp), intent(out) :: components(10)
    real(wp) :: sn, rho, inverse(4,4)
    complex(wp) :: c(4,4)

    sn = sqrt(1._wp-mu*mu); rho = r*sn
    inverse = 0._wp
    inverse(1,1) = 1._wp; inverse(3,4) = 1._wp
    inverse(2,2) = sn; inverse(2,3) = mu/r
    inverse(4,2) = mu; inverse(4,3) = -sn/r
    c = matmul(inverse, matmul(tensor, transpose(inverse)))
    components = [c(1,1), c(1,4), c(4,4), 0.25_wp*(c(2,2)+c(3,3)/rho**2), &
      0.5_wp*(c(1,2)-ii*c(1,3)/rho), 0.5_wp*(c(1,2)+ii*c(1,3)/rho), &
      0.5_wp*(c(4,2)-ii*c(4,3)/rho), 0.5_wp*(c(4,2)+ii*c(4,3)/rho), &
      0.25_wp*(c(2,2)-c(3,3)/rho**2-2._wp*ii*c(2,3)/rho), 0.25_wp*(c(2,2)-c(3,3)/rho**2+2._wp*ii*c(2,3)/rho)]
  end subroutine helicity_components

  ! C = chi u, chi = (1-s) exp(-lambda phi), phi = r_e s/(1-s)-2M log(1-s) (plan P4): transform(:,t) holds
  ! the jets of C/chi for the unit jet t of u. M is the background mass in the length unit of r_e.
  pure subroutine outgoing_phase(s, r_e, mass, lambda, transform, log_slope_dlambda)
    real(wp), intent(in) :: s, r_e, mass
    complex(wp), intent(in) :: lambda
    complex(wp), intent(out) :: transform(6,6)
    real(wp), intent(out), optional :: log_slope_dlambda
    complex(wp) :: log_slope, slope_derivative
    real(wp) :: frequency_factor
    integer :: t

    frequency_factor = 1._wp+2._wp*mass*(1._wp-s)/r_e
    log_slope = -(1._wp-s)/r_e-lambda*frequency_factor
    if (present(log_slope_dlambda)) log_slope_dlambda = -frequency_factor
    slope_derivative = (1._wp-s)**2*(1._wp+2._wp*lambda*mass)/r_e**2
    transform = 0._wp
    do t = 1, 6
      transform(t,t) = 1._wp
    end do
    transform(2,1) = log_slope
    transform(4,1) = log_slope**2+slope_derivative
    transform(4,2) = 2._wp*log_slope
    transform(5,3) = log_slope
  end subroutine outgoing_phase

  ! The factor chi = (1-s) exp(-lambda phi) of outgoing_phase itself.
  pure complex(wp) function outgoing_factor(s, r_e, mass, lambda) result(chi)
    real(wp), intent(in) :: s, r_e, mass
    complex(wp), intent(in) :: lambda

    chi = (1._wp-s)*exp(-lambda*outgoing_phase_argument(s, r_e, mass))
  end function outgoing_factor

  pure real(wp) function outgoing_phase_argument(s, r_e, mass) result(phase)
    real(wp), intent(in) :: s, r_e, mass

    phase = r_e*s/(1._wp-s)-2._wp*mass*log(1._wp-s)
  end function outgoing_phase_argument

  ! block(k',k,t): helicity row k' of the reduced metric rows (dR-grad_(a C_b), no matter) for the unit
  ! jet t of u_k at a node of the grid; the rows are divided by chi. unit_jets(:,:,k,t) and
  ! unit_gradient(:,:,:,k,t) are the metric jets (jets of C over chi) and grad h of that unit jet.
  ! skip_rows leaves block undefined and computes the metric gradient only if requested. max_jet limits the unit
  ! jets to t = 1..max_jet; the entries of the other jets in block, unit_jets and unit_gradient are left undefined.
  subroutine qnm_node_block(point, s, r_e, mass, lambda, m_mode, block, status, unit_jets, unit_gradient, &
      incoming_phase, skip_rows, max_jet)
    type(stationary_point), intent(in) :: point
    real(wp), intent(in) :: s, r_e, mass
    complex(wp), intent(in) :: lambda
    integer, intent(in) :: m_mode
    complex(wp), intent(out) :: block(10,10,6)
    integer, intent(out) :: status
    complex(wp), intent(out), optional :: unit_jets(6,10,10,6), unit_gradient(4,4,4,10,6)
    ! Wrong variant only: the incoming factor exp(+lambda phi) replaces the outgoing one.
    logical, intent(in), optional :: incoming_phase
    logical, intent(in), optional :: skip_rows
    integer, intent(in), optional :: max_jet
    complex(wp) :: frame(6,4,4,10), transform(6,6), scalar(6,4,4), h(6,4,4), jets(6,10)
    complex(wp) :: rows(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4), metric_gradient(4,4,4)
    complex(wp) :: phase_lambda
    real(wp) :: r
    integer :: k, t, d, pair, last_jet
    logical :: compute_rows

    last_jet = 6
    if (present(max_jet)) last_jet = max_jet
    compute_rows = .true.
    if (present(skip_rows)) compute_rows = .not. skip_rows
    phase_lambda = lambda
    if (present(incoming_phase)) then
      if (incoming_phase) phase_lambda = -lambda
    end if
    r = r_e*s/(1._wp-s)
    call helicity_frame_jets(r, point%mu, frame)
    call outgoing_phase(s, r_e, mass, phase_lambda, transform)
    status = NEUTRAL_OK
    do k = 1, 10
      do t = 1, last_jet
        scalar = 0._wp
        do d = 1, 4
          scalar(:,d,d) = transform(:,t)
        end do
        h = jet_matmul(frame(:,:,:,k), scalar)
        do pair = 1, 10
          jets(:,pair) = h(:,PAIR_FIRST(pair),PAIR_SECOND(pair))
        end do
        if (present(unit_jets)) unit_jets(:,:,k,t) = jets
        if (.not. compute_rows .and. .not. present(unit_gradient)) cycle
        call evaluate_qnm_metric_rows(point, lambda, m_mode, jets, rows, ricci, lorenz, lorenz_gradient, &
          metric_gradient, status, gradient_only=.not. compute_rows)
        if (status /= NEUTRAL_OK) return
        if (present(unit_gradient)) unit_gradient(:,:,:,k,t) = metric_gradient
        if (compute_rows) call helicity_components(r, point%mu, rows, block(:,k,t))
      end do
    end do
  end subroutine qnm_node_block

  ! Keep the explicit helicity shape: passing a descriptor changes floating-point code generation in callers.
  pure integer function qnm_unknown_index(n_mu, powers, k, i, j) result(index)
    integer, intent(in) :: n_mu, powers(2,10), k, i, j

    index = qnm_field_unknown_index(n_mu, powers, k, i, j)
  end function qnm_unknown_index

  ! Complex unknown and row index: centre unknowns of the q+p=0 coefficients first, then radial-major
  ! nodes i=2..n_s, angular nodes inside, the field coefficients innermost. Zero for a dropped centre value.
  pure integer function qnm_field_unknown_index(n_mu, powers, k, i, j) result(index)
    integer, intent(in) :: n_mu, powers(:,:), k, i, j

    if (i == 1) then
      index = 0
      if (sum(powers(:,k)) == 0) index = count(sum(powers(:,1:k), dim=1) == 0)
    else
      index = count(sum(powers, dim=1) == 0)+size(powers,2)*((i-2)*n_mu+j-1)+k
    end if
  end function qnm_field_unknown_index

  ! One block per radial node with unknowns. first(b) starts block b and the last entry is N+1.
  ! radial_fields gives the width for the single-ray radial_block of assemble_qnm_metric_band.
  pure subroutine qnm_radial_blocks(n_s, n_mu, powers, first, radial_fields)
    integer, intent(in) :: n_s, n_mu, powers(2,10)
    integer, allocatable, intent(out) :: first(:)
    integer, intent(in), optional :: radial_fields

    call qnm_field_radial_blocks(n_s, n_mu, powers, first, radial_fields)
  end subroutine qnm_radial_blocks

  ! The partition of qnm_radial_blocks for any field count, size(powers,2).
  pure subroutine qnm_field_radial_blocks(n_s, n_mu, powers, first, radial_fields)
    integer, intent(in) :: n_s, n_mu, powers(:,:)
    integer, allocatable, intent(out) :: first(:)
    integer, intent(in), optional :: radial_fields
    integer :: centre, i, start

    if (present(radial_fields)) then
      allocate(first(n_s+1))
      first = [(radial_fields*(i-1)+1, i=1,n_s+1)]
      return
    end if
    centre = count(sum(powers, dim=1) == 0)
    start = merge(1, 2, centre > 0)
    allocate(first(n_s+2-start))
    first(1) = 1
    do i = start+1, n_s+1
      first(i-start+1) = qnm_field_unknown_index(n_mu, powers, 1, i, 1)
    end do
  end subroutine qnm_field_radial_blocks

  ! Real 2N band of the complex system (2x2 blocks [Re,-Im;Im,Re]) in the layout of solve_band_system.
  ! Centre rows: d_r(chi u) = 0 at r = 0 for q+p=0 coefficients (C even in r), mean over angular nodes.
  ! Outer node: the sixth difference of u along each radial line, an extrapolation row and not a field
  ! equation; reduced_outer_rows keeps the reduced rows there (their u coefficient is lambda^2 rounding,
  ! fullgr_qnm_lane2.md). matter_block(:,:,:,i,j), in the layout of qnm_node_block's block, is the closure's
  ! matter part of the rows at node (i,j) (zero outside the fluid), added before the jet map. With block_first
  ! and blocks the same entries go straight into the complex blocks of the radial partition
  ! block_first (qnm_radial_blocks) for solve_block_system: matrix and row_scale are not allocated, and a nonzero
  ! entry outside the pattern or a partition not covering the unknowns is refused.
  ! node_blocks_given: matter_block holds the complete node blocks (vacuum rows included), which are not evaluated.
  ! unphased: omit the outgoing phase in the centre rows. For supplied node blocks the field count and centre
  ! regularity come from powers, and reduced_outer_rows uses the supplied outer rows.
  ! With projected_row and angular_mean, the chosen interior row uses its mean-free part and the angular mean
  ! of the supplied alternate coefficients. The outer rows are used as given.
  ! radial_block(row,field,jet,i) (blocks only): a single-ray system of size(radial_block,1) fields per node whose
  ! row at node i is the sum over jets (value, d_r, d_rr) of these coefficients, for every node including both ends.
  subroutine assemble_qnm_metric_band(grid, lambda, m_mode, mass, powers, matrix, row_scale, band, status, &
      reduced_outer_rows, matter_block, incoming_phase, block_first, blocks, node_blocks_given, radial_block)
    type(qnm_grid), intent(inout) :: grid
    complex(wp), intent(in) :: lambda
    integer, intent(in) :: m_mode, powers(2,10)
    real(wp), intent(in) :: mass
    real(wp), allocatable, intent(out) :: matrix(:,:), row_scale(:)
    integer, intent(out) :: band, status
    logical, intent(in), optional :: reduced_outer_rows
    complex(wp), intent(in), optional :: matter_block(:,:,:,:,:)
    ! Wrong variant only: the incoming factor exp(+lambda phi) replaces the outgoing one.
    logical, intent(in), optional :: incoming_phase
    integer, intent(in), optional :: block_first(:)
    type(block_row), allocatable, intent(out), optional :: blocks(:)
    logical, intent(in), optional :: node_blocks_given
    complex(wp), intent(in), optional :: radial_block(:,:,:,:)

    ! Ten-field signature: a descriptor or further optional arguments change the callers' floating-point code.
    call assemble_qnm_field_band(grid, lambda, m_mode, mass, powers, matrix, row_scale, band, status, &
      reduced_outer_rows, matter_block, incoming_phase, block_first, blocks, node_blocks_given, radial_block)
  end subroutine assemble_qnm_metric_band

  ! The assembly of assemble_qnm_metric_band for any field count, size(powers,2).
  ! A false mixed_nodes(i,j) requires the mixed coefficient to vanish, including in any projected row.
  ! row_nodes (with given node blocks): only the rows of the marked nodes, without centre or outer rows, an additive
  ! part of an operator assembled elsewhere.
  ! With block_first, blocks(1:) receives the rows of blocks block_window(1):block_window(2) (all without it), keeping
  ! the storage of an allocated blocks with room for them. vacuum_terms (vacuum_node_terms) gives the node blocks at
  ! lambda: the vacuum rows plus what closure_terms(i, j, 0, node) adds, the value counterpart of
  ! subtract_metric_derivative.
  ! With rhs nothing is assembled here: solve_block_system pulls the operator window by window (replay_rows).
  recursive subroutine assemble_qnm_field_band(grid, lambda, m_mode, mass, powers, matrix, row_scale, band, status, &
      reduced_outer_rows, matter_block, incoming_phase, block_first, blocks, node_blocks_given, radial_block, unphased, &
      projected_row, angular_mean, mixed_nodes, row_nodes, block_window, &
      rhs, residual, factors, rcond, skip_rcond, factor, skip_residual, vacuum_terms, closure_terms)
    type(qnm_grid), intent(inout) :: grid
    complex(wp), intent(in) :: lambda
    integer, intent(in) :: m_mode, powers(:,:)
    real(wp), intent(in) :: mass
    real(wp), allocatable, intent(out) :: matrix(:,:), row_scale(:)
    integer, intent(out) :: band, status
    logical, intent(in), optional :: reduced_outer_rows
    complex(wp), intent(in), optional :: matter_block(:,:,:,:,:)
    ! Wrong variant only: the incoming factor exp(+lambda phi) replaces the outgoing one.
    logical, intent(in), optional :: incoming_phase
    integer, intent(in), optional :: block_first(:)
    type(block_row), allocatable, intent(inout), optional :: blocks(:)
    logical, intent(in), optional :: node_blocks_given
    complex(wp), intent(in), optional :: radial_block(:,:,:,:)
    logical, intent(in), optional :: unphased
    integer, intent(in), optional :: projected_row
    complex(wp), intent(in), optional :: angular_mean(:,:,:,:)
    logical, intent(in), optional :: mixed_nodes(:,:), row_nodes(:,:)
    integer, intent(in), optional :: block_window(2)
    complex(wp), intent(inout), optional :: rhs(:,:)
    real(wp), intent(out), optional :: residual, rcond
    integer, intent(out), optional :: factors
    logical, intent(in), optional :: skip_rcond, skip_residual
    type(block_sample_factor), intent(inout), optional :: factor
    type(block_row), intent(in), optional :: vacuum_terms(:,0:)
    interface
      subroutine closure_terms(i, j, order, dnode)
        import :: wp
        integer, intent(in) :: i, j, order
        complex(wp), intent(inout) :: dnode(600)
      end subroutine closure_terms
    end interface
    optional :: closure_terms
    type(stationary_point) :: point
    real(wp), allocatable :: Dt(:,:,:), Dtt(:,:,:), Dt0(:,:), Dtt0(:,:)
    integer, allocatable :: block_of(:), radial_first(:)
    complex(wp) :: block(size(powers,2),size(powers,2),6), transform(6,6), phase_lambda, mean_entry, node_value(600)
    real(wp) :: angular_weights(grid%n_mu)
    real(wp) :: jet_map(6), same, delta
    integer :: n_s, n_mu, reach, n, k, kk, i, j, ii, jj, row, col, d, last_i, nb, b, fields, mix_row, ray
    integer :: offset, low, high, first_row, first_col, i_first, i_last, window(2), node
    logical :: reduced_outer, to_blocks, outside, given, use_phase, use_mixed, rows_only

    status = NEUTRAL_BAD_INPUT
    to_blocks = present(block_first)
    if (present(factors)) factors = -1
    if (present(residual)) residual = huge(1._wp)
    if ((present(block_window) .or. present(rhs)) .and. .not. to_blocks) return
    if (to_blocks .and. .not. (present(rhs) .or. present(blocks))) return
    if (present(rhs) .and. (.not. present(residual) .or. .not. present(factors))) return
    if (present(vacuum_terms) .neqv. present(closure_terms)) return
    outside = .false.
    n_s = grid%n_s; n_mu = grid%n_mu; reach = grid%radial_reach
    i_first = 1; i_last = n_s
    reduced_outer = .false.
    if (present(reduced_outer_rows)) reduced_outer = reduced_outer_rows
    use_phase = .true.
    if (present(unphased)) use_phase = .not. unphased
    phase_lambda = lambda
    if (present(incoming_phase)) then
      if (incoming_phase) phase_lambda = -lambda
    end if
    band = 0
    fields = size(powers,2)
    if (n_s < 8 .or. n_mu < 1 .or. fields < 1 .or. size(powers,1) /= 2) return
    if (any(powers < 0) .or. any(powers(2,:) > 1)) return
    if (.not. ieee_is_finite(real(lambda, wp)) .or. .not. ieee_is_finite(aimag(lambda))) return
    if (present(matter_block)) then
      if (present(vacuum_terms) .or. any(shape(matter_block) /= [fields, fields, 6, n_s, n_mu])) return
    end if
    if (present(vacuum_terms)) then
      if (size(vacuum_terms,1) /= 1 .or. size(vacuum_terms,2) /= 3 .or. fields /= 10) return
      if (any(shape(vacuum_terms(1,0)%diagonal) /= [600, n_s*n_mu])) return
    end if
    if (present(mixed_nodes)) then
      if (any(shape(mixed_nodes) /= [n_s, n_mu])) return
    end if
    given = present(vacuum_terms)
    if (present(node_blocks_given)) given = given .or. node_blocks_given
    if (given .and. .not. (present(matter_block) .or. present(vacuum_terms))) return
    rows_only = present(row_nodes)
    if (rows_only) then
      if (.not. given .or. present(radial_block) .or. present(projected_row)) return
      if (any(shape(row_nodes) /= [n_s, n_mu])) return
    end if
    mix_row = 0
    if (present(projected_row) .neqv. present(angular_mean)) return
    if (present(projected_row)) then
      if (.not. given .or. .not. to_blocks .or. present(radial_block)) return
      if (projected_row < 1 .or. projected_row > fields) return
      if (any(shape(angular_mean) /= [fields,6,n_s,n_mu])) return
      mix_row = projected_row
      angular_weights = grid%wm/sum(grid%wm)
    end if
    if (present(radial_block)) then
      fields = size(radial_block,1)
      if (.not. to_blocks .or. fields < 1) return
      if (any(shape(radial_block) /= [fields, fields, 3, n_s])) return
      n = fields*n_s
      band = 2*(fields*(reach+1)-1)+1
    else
      if (.not. given .and. fields /= 10) return
      allocate(Dt(n_mu,n_mu,fields), Dtt(n_mu,n_mu,fields), Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu))
      do k = 1, fields
        call angular_derivative_matrices(grid, powers(1,k), powers(2,k), Dt0, Dtt0, Dt(:,:,k), Dtt(:,:,k))
      end do
      n = qnm_field_unknown_index(n_mu, powers, fields, n_s, n_mu)
      band = 2*(fields*((reach+1)*n_mu-1)+fields-1)+1
    end if
    if (to_blocks) then
      if (present(radial_block)) then
        call qnm_field_radial_blocks(n_s, n_mu, powers, radial_first, radial_fields=fields)
      else
        call qnm_field_radial_blocks(n_s, n_mu, powers, radial_first)
      end if
      if (size(block_first) /= size(radial_first)) return
      if (any(block_first /= radial_first)) return
      nb = size(block_first)-1
      offset = n_s-nb
      window = [1, nb]
      if (present(block_window)) window = block_window
      if (window(1) < 1 .or. window(2) > nb .or. window(1) > window(2)) return
      if (present(rhs)) then
        call solve_block_system(block_first, rhs, residual, status, factors, rcond, skip_rcond=skip_rcond, &
          sample_factor=factor, skip_residual=skip_residual, assemble_original=replay_rows)
        return
      end if
      i_first = window(1)+offset; i_last = window(2)+offset
      if (allocated(blocks)) then
        if (size(blocks) < window(2)-window(1)+1) deallocate(blocks)
      end if
      if (.not. allocated(blocks)) allocate(blocks(window(2)-window(1)+1))
      do b = window(1), window(2)
        ! The three rows at each end use seven one-sided nodes. The upper ends of the resulting
        ! spans are nondecreasing, so each lower row already has storage for the pivot row's fill.
        low = max(1,b-3); high = min(nb,b+3)
        if (b+offset <= 3) high = 7-offset
        if (b+offset > n_s-3) low = nb-6
        k = b-window(1)+1
        blocks(k)%low = low; blocks(k)%high = high
        if (allocated(blocks(k)%diagonal)) then
          if (any(shape(blocks(k)%diagonal) /= [block_first(b+1)-block_first(b), &
            block_first(high+1)-block_first(low)])) deallocate(blocks(k)%diagonal)
        end if
        if (.not. allocated(blocks(k)%diagonal)) &
          allocate(blocks(k)%diagonal(block_first(b+1)-block_first(b),block_first(high+1)-block_first(low)))
        blocks(k)%diagonal = 0._wp
      end do
      ! Lower and upper ends are nondecreasing in the row: the window's columns lie in blocks low(first):high(last).
      allocate(block_of(block_first(blocks(1)%low):block_first(blocks(size(blocks))%high+1)-1))
      do b = blocks(1)%low, blocks(size(blocks))%high
        block_of(block_first(b):block_first(b+1)-1) = b
      end do
    else
      allocate(matrix(2*band+1,2*n), row_scale(2*n))
      matrix = 0._wp; row_scale = 0._wp
    end if
    if (present(radial_block)) then
      do i = i_first, i_last
        do ii = max(1, i-reach), min(n_s, i+reach)
          jet_map(1:3) = [merge(1._wp, 0._wp, ii == i), grid%Dr(i,ii), grid%Drr(i,ii)]
          do k = 1, fields
            col = fields*(ii-1)+k
            do kk = 1, fields
              call add_entry(fields*(i-1)+kk, col, sum(radial_block(kk,k,:,i)*jet_map(1:3)))
            end do
          end do
        end do
      end do
      if (.not. outside) status = NEUTRAL_OK
      return
    end if
    if (use_phase .and. .not. rows_only) call outgoing_phase(0._wp, grid%r_e, mass, phase_lambda, transform)
    do k = 1, fields
      if (rows_only .or. i_first > 1) exit
      row = qnm_field_unknown_index(n_mu, powers, k, 1, 1)
      if (row == 0) cycle
      if (use_phase) call add_entry(row, row, transform(2,1))
      do jj = 1, n_mu
        do ii = 1, min(n_s, reach+1)
          col = qnm_field_unknown_index(n_mu, powers, k, ii, jj)
          call add_entry(row, col, cmplx(grid%wm(jj)*grid%Dr(1,ii)/sum(grid%wm), 0._wp, wp))
        end do
      end do
    end do
    last_i = n_s
    if (.not. reduced_outer) then
      last_i = n_s-1
      do j = 1, n_mu
        if (rows_only .or. i_last < n_s) exit
        do k = 1, fields
          row = qnm_field_unknown_index(n_mu, powers, k, n_s, j)
          do d = 0, 6
            call add_entry(row, qnm_field_unknown_index(n_mu, powers, k, n_s-d, j), &
              cmplx(SIXTH_DIFFERENCE(d), 0._wp, wp))
          end do
        end do
      end do
    end if
    do i = max(2,i_first), min(last_i,i_last)
      do j = 1, n_mu
        if (rows_only) then
          if (.not. row_nodes(i,j)) cycle
        end if
        use_mixed = .true.
        if (present(mixed_nodes)) use_mixed = mixed_nodes(i,j)
        if (present(vacuum_terms)) then
          node = i+(j-1)*n_s
          node_value = vacuum_terms(1,0)%diagonal(:,node)+lambda*(vacuum_terms(1,1)%diagonal(:,node)+ &
            lambda*vacuum_terms(1,2)%diagonal(:,node))
          call closure_terms(i, j, 0, node_value)
          block = reshape(node_value, shape(block))
        else if (given) then
          block = matter_block(:,:,:,i,j)
        else
          call prepare_point_geometry(grid%r(i), grid%mu(j), grid%potentials(:,:,i,j), point)
          call qnm_node_block(point, grid%s(i), grid%r_e, mass, lambda, m_mode, block, status, &
            incoming_phase=incoming_phase)
          if (status /= NEUTRAL_OK) return
          if (present(matter_block)) block = block+matter_block(:,:,:,i,j)
        end if
        status = NEUTRAL_BAD_INPUT
        ! Off the centre the fields of a node are contiguous (qnm_field_unknown_index): one index per node.
        first_row = qnm_field_unknown_index(n_mu, powers, 1, i, j)-1
        do jj = 1, n_mu
          same = merge(1._wp, 0._wp, jj == j)
          do ii = max(1, i-reach), min(n_s, i+reach)
            if (.not. use_mixed .and. ii /= i .and. jj /= j) cycle
            delta = merge(1._wp, 0._wp, ii == i)
            first_col = qnm_field_unknown_index(n_mu, powers, 1, ii, jj)-1
            do k = 1, fields
              col = first_col+k
              if (ii == 1) col = qnm_field_unknown_index(n_mu, powers, k, ii, jj)
              if (col == 0) cycle
              jet_map(1:4) = [delta*same, grid%Dr(i,ii)*same, delta*Dt(j,jj,k), grid%Drr(i,ii)*same]
              jet_map(5) = 0._wp
              if (use_mixed) jet_map(5) = grid%Dr(i,ii)*Dt(j,jj,k)
              jet_map(6) = delta*Dtt(j,jj,k)
              if (all(jet_map == 0._wp)) cycle
              do kk = 1, fields
                row = first_row+kk
                if (use_mixed) then
                  call add_entry(row, col, sum(block(kk,k,:)*jet_map))
                else
                  call add_entry(row, col, sum(block(kk,k,1:4)*jet_map(1:4))+block(kk,k,6)*jet_map(6))
                end if
              end do
              if (mix_row == 0 .or. i == n_s) cycle
              if (use_mixed) then
                mean_entry = angular_weights(j)*sum((angular_mean(k,:,i,j)-block(mix_row,k,:))*jet_map)
              else
                mean_entry = angular_weights(j)*( &
                  sum((angular_mean(k,1:4,i,j)-block(mix_row,k,1:4))*jet_map(1:4)) + &
                  (angular_mean(k,6,i,j)-block(mix_row,k,6))*jet_map(6))
              end if
              if (mean_entry == (0._wp, 0._wp)) cycle
              do ray = 1, n_mu
                row = first_row+fields*(ray-j)+mix_row
                call add_entry(row, col, mean_entry)
              end do
            end do
          end do
        end do
      end do
    end do
    if (to_blocks) then
      if (outside) return
    else
      do col = 1, 2*n
        if (.not. all(ieee_is_finite(matrix(:,col)))) return
        do row = max(1, col-band), min(2*n, col+band)
          row_scale(row) = max(row_scale(row), abs(matrix(band+1+row-col,col)))
        end do
      end do
    end if
    status = NEUTRAL_OK

  contains

    subroutine replay_rows(original, status, window)
      type(block_row), allocatable, intent(inout) :: original(:)
      integer, intent(out) :: status
      integer, intent(in) :: window(2)
      real(wp), allocatable :: unused(:,:), replay_scale(:)
      integer :: replay_band
      call assemble_qnm_field_band(grid, lambda, m_mode, mass, powers, unused, replay_scale, replay_band, status, &
        reduced_outer_rows, matter_block, incoming_phase, block_first, original, node_blocks_given, radial_block, &
        unphased, projected_row, angular_mean, mixed_nodes, row_nodes, window, vacuum_terms=vacuum_terms, &
        closure_terms=closure_terms)
    end subroutine replay_rows

    subroutine add_entry(complex_row, complex_col, value)
      integer, intent(in) :: complex_row, complex_col
      complex(wp), intent(in) :: value
      integer :: r, c, br, bc

      if (to_blocks) then
        if (complex_col < lbound(block_of,1) .or. complex_col > ubound(block_of,1)) then
          if (value /= (0._wp, 0._wp)) outside = .true.
          return
        end if
        r = complex_row-block_first(block_of(complex_row))+1
        br = block_of(complex_row)-window(1)+1; bc = block_of(complex_col)
        if (bc >= blocks(br)%low .and. bc <= blocks(br)%high) then
          c = complex_col-block_first(blocks(br)%low)+1
          blocks(br)%diagonal(r,c) = blocks(br)%diagonal(r,c)+value
        else if (value /= (0._wp, 0._wp)) then
          outside = .true.
        end if
        return
      end if
      r = 2*complex_row-1; c = 2*complex_col-1
      matrix(band+1+r-c,c) = matrix(band+1+r-c,c)+real(value, wp)
      matrix(band+r-c,c+1) = matrix(band+r-c,c+1)-aimag(value)
      matrix(band+2+r-c,c) = matrix(band+2+r-c,c)+aimag(value)
      matrix(band+1+r-c,c+1) = matrix(band+1+r-c,c+1)+real(value, wp)
    end subroutine add_entry
  end subroutine assemble_qnm_field_band

  ! Coefficient form A(lambda) = terms(:,0) + lambda terms(:,1) + lambda^2 terms(:,2) of the block operator that
  ! assemble(lambda) writes, from assemblies at lambda = 1, -1, 2 (exact Lagrange combination).
  ! The fixed-background metric operators are quadratic (wolfram/egal_il_setup_guards.wl, section 1).
  ! gap is zero for a finite fit and huge if the fit is refused.
  subroutine quadratic_block_terms(assemble, terms, gap, status)
    interface
      subroutine assemble(lambda, blocks, status)
        import :: wp, block_row
        complex(wp), intent(in) :: lambda
        type(block_row), allocatable, intent(out) :: blocks(:)
        integer, intent(out) :: status
      end subroutine assemble
    end interface
    type(block_row), allocatable, intent(out) :: terms(:,:)
    real(wp), intent(out) :: gap
    integer, intent(out) :: status
    complex(wp), parameter :: nodes(3) = [(1._wp, 0._wp), (-1._wp, 0._wp), (2._wp, 0._wp)]
    ! weights(k,j): coefficient of lambda^k in the Lagrange polynomial of node j.
    real(wp), parameter :: weights(0:2,3) = reshape([1._wp, 0.5_wp, -0.5_wp, 1._wp/3._wp, -0.5_wp, 1._wp/6._wp, &
      -1._wp/3._wp, 0._wp, 1._wp/3._wp], [3, 3])
    type(block_row), allocatable :: blocks(:)
    integer :: j, k, b, nb

    gap = huge(1._wp)
    do j = 1, 3
      call assemble(nodes(j), blocks, status)
      if (status /= NEUTRAL_OK) return
      if (j == 1) then
        nb = size(blocks)
        allocate(terms(nb,0:2))
      end if
      status = NEUTRAL_BAD_INPUT
      if (size(blocks) /= nb) return
      do b = 1, nb
        do k = 0, 2
          if (j == 1) then
            terms(b,k)%low = blocks(b)%low; terms(b,k)%high = blocks(b)%high
            terms(b,k)%diagonal = weights(k,1)*blocks(b)%diagonal
          else
            terms(b,k)%diagonal = terms(b,k)%diagonal+weights(k,j)*blocks(b)%diagonal
          end if
        end do
      end do
    end do
    status = NEUTRAL_DEGENERATE
    do k = 0, 2
      do b = 1, nb
        if (.not. all(ieee_is_finite(real(terms(b,k)%diagonal, wp)))) return
        if (.not. all(ieee_is_finite(aimag(terms(b,k)%diagonal)))) return
      end do
    end do
    gap = 0._wp
    status = NEUTRAL_OK
  end subroutine quadratic_block_terms

  ! Blocks of A(lambda) = terms(:,0) + lambda terms(:,1) + lambda^2 terms(:,2) (Horner), or A'(lambda).
  subroutine quadratic_block_value(terms, lambda, blocks, derivative)
    type(block_row), intent(in) :: terms(:,0:)
    complex(wp), intent(in) :: lambda
    type(block_row), allocatable, intent(out) :: blocks(:)
    logical, intent(in), optional :: derivative
    integer :: nb, b
    logical :: slope

    slope = .false.
    if (present(derivative)) slope = derivative
    nb = size(terms,1)
    allocate(blocks(nb))
    do b = 1, nb
      blocks(b)%low = terms(b,0)%low; blocks(b)%high = terms(b,0)%high
      if (slope) then
        blocks(b)%diagonal = terms(b,1)%diagonal+(2._wp*lambda)*terms(b,2)%diagonal
      else
        blocks(b)%diagonal = terms(b,0)%diagonal+lambda*(terms(b,1)%diagonal+lambda*terms(b,2)%diagonal)
      end if
    end do
  end subroutine quadratic_block_value

  ! Vacuum node blocks of qnm_node_block, packed by unit jet at column i+(j-1)*n_s for i = 2..n_s-1.
  subroutine vacuum_node_terms(grid, mass, m_mode, terms, gap, status)
    type(qnm_grid), intent(in) :: grid
    real(wp), intent(in) :: mass
    integer, intent(in) :: m_mode
    type(block_row), allocatable, intent(out) :: terms(:,:)
    real(wp), intent(out) :: gap
    integer, intent(out) :: status
    type(stationary_point) :: geometry
    complex(wp) :: node_block(10,10,6), gradient(4,4,4,10,6), node_terms(10,10,6,0:2), transform(6,6)
    complex(wp) :: phase_covector(4,0:1), phase_vector(4,0:1), phase_box(0:2), gradient_vector(4,4)
    complex(wp) :: rows(4,4), correction(10,4)
    real(wp) :: s, r, mu, slope, slope_derivative, traced(4)
    integer :: i, j, k, t, a, order

    gap = huge(1._wp)
    allocate(terms(1,0:2))
    do order = 0, 2
      allocate(terms(1,order)%diagonal(600,grid%n_s*grid%n_mu), source=(0._wp, 0._wp))
    end do
    phase_covector = 0._wp
    phase_covector(4,0) = ii*m_mode
    do j = 1, grid%n_mu
      mu = grid%mu(j)
      do i = 2, grid%n_s-1
        s = grid%s(i); r = grid%r_e*s/(1._wp-s)
        call prepare_point_geometry(grid%r(i), mu, grid%potentials(:,:,i,j), geometry)
        call qnm_node_block(geometry, s, grid%r_e, mass, (0._wp, 0._wp), 0, node_block, status, &
          unit_gradient=gradient, max_jet=1)
        if (status /= NEUTRAL_OK) then
          deallocate(terms)
          return
        end if

        ! The static frame includes the carrier amplitude. Only its phase enters the scalar product rule.
        call outgoing_phase(s, grid%r_e, mass, (0._wp, 0._wp), transform, log_slope_dlambda=slope)
        phase_covector(:,1) = [1._wp, slope, 0._wp, 0._wp]
        slope_derivative = 2._wp*mass*((1._wp-s)/grid%r_e)**2
        phase_vector = matmul(geometry%gi, phase_covector)
        do a = 1, 4
          traced(a) = sum(geometry%gi*geometry%connection(a,:,:))
        end do
        phase_box(0) = sum((phase_vector(:,0)-traced)*phase_covector(:,0))
        phase_box(1) = sum((2._wp*phase_vector(:,0)-traced)*phase_covector(:,1))+geometry%gi(2,2)*slope_derivative
        phase_box(2) = sum(phase_vector(:,1)*phase_covector(:,1))

        gradient_vector(:,1) = phase_vector(:,0)
        gradient_vector(:,2:3) = geometry%gi(:,2:3)
        gradient_vector(:,4) = phase_vector(:,1)
        node_terms = 0._wp
        do k = 1, 10
          do t = 1, 4
            rows = 0._wp
            do a = 1, 4
              rows = rows-gradient_vector(a,t)*gradient(:,:,a,k,1)
            end do
            call helicity_components(r, mu, rows, correction(:,t))
          end do
          node_terms(:,k,1,0) = node_block(:,k,1)+correction(:,1)
          node_terms(:,k,2:3,0) = correction(:,2:3)
          node_terms(:,k,1,1) = correction(:,4)
          ! The frame and its projection are inverse, so the scalar wave-operator term is diagonal.
          node_terms(k,k,1,:) = node_terms(k,k,1,:)-0.5_wp*phase_box
          node_terms(k,k,2:3,0) = node_terms(k,k,2:3,0)-phase_vector(2:3,0)+0.5_wp*traced(2:3)
          node_terms(k,k,2:3,1) = -phase_vector(2:3,1)
          node_terms(k,k,4:6,0) = -0.5_wp*[geometry%gi(2,2), 2._wp*geometry%gi(2,3), geometry%gi(3,3)]
        end do
        do order = 0, 2
          terms(1,order)%diagonal(:,i+(j-1)*grid%n_s) = reshape(node_terms(:,:,:,order), [600])
        end do
      end do
    end do
    status = NEUTRAL_DEGENERATE
    do order = 0, 2
      if (.not. all(ieee_is_finite(real(terms(1,order)%diagonal, wp)))) return
      if (.not. all(ieee_is_finite(aimag(terms(1,order)%diagonal)))) return
    end do
    gap = 0._wp
    status = NEUTRAL_OK
  end subroutine vacuum_node_terms

  ! Product rule of jets (value, d_r, d_theta, d_rr, d_rtheta, d_thetatheta) for matrix products.
  pure function jet_matmul(a, b) result(c)
    complex(wp), intent(in) :: a(6,4,4), b(6,4,4)
    complex(wp) :: c(6,4,4)

    c(1,:,:) = matmul(a(1,:,:), b(1,:,:))
    c(2,:,:) = matmul(a(2,:,:), b(1,:,:))+matmul(a(1,:,:), b(2,:,:))
    c(3,:,:) = matmul(a(3,:,:), b(1,:,:))+matmul(a(1,:,:), b(3,:,:))
    c(4,:,:) = matmul(a(4,:,:), b(1,:,:))+2._wp*matmul(a(2,:,:), b(2,:,:))+matmul(a(1,:,:), b(4,:,:))
    c(5,:,:) = matmul(a(5,:,:), b(1,:,:))+matmul(a(2,:,:), b(3,:,:))+matmul(a(3,:,:), b(2,:,:))+ &
      matmul(a(1,:,:), b(5,:,:))
    c(6,:,:) = matmul(a(6,:,:), b(1,:,:))+2._wp*matmul(a(3,:,:), b(3,:,:))+matmul(a(1,:,:), b(6,:,:))
  end function jet_matmul

  ! Jets (value, d_r, d_theta, d_rr, d_rtheta, d_thetatheta) of the ten helicity coefficients u_k on the grid
  ! from a solution vector in the layout of qnm_unknown_index (dropped centre values are zero). radial_reach is
  ! passed to field_jets. The IL surface stencil retains its two higher jets in surface_jets.
  subroutine helicity_field_jets(grid, powers, solution, jets, first_order_only, radial_reach, &
      jet_count, higher_first, higher_last, surface_jets)
    type(qnm_grid), intent(inout) :: grid
    integer, intent(in) :: powers(2,10)
    complex(wp), intent(in) :: solution(:)
    complex(wp), allocatable, intent(out) :: jets(:,:,:,:)
    logical, intent(in), optional :: first_order_only
    integer, intent(in), optional :: radial_reach, jet_count, higher_first(:), higher_last(:)
    complex(wp), allocatable, intent(out), optional :: surface_jets(:,:,:,:)
    real(wp), allocatable :: Dt(:,:), Dtt(:,:), Dt0(:,:), Dtt0(:,:), field(:,:), re_jets(:,:,:), im_jets(:,:,:)
    real(wp), allocatable :: re_higher(:,:,:), im_higher(:,:,:)
    complex(wp), allocatable :: values(:,:)
    integer :: n_s, n_mu, k, i, j, index, count_jets

    n_s = grid%n_s; n_mu = grid%n_mu
    count_jets = 6
    if (present(jet_count)) count_jets = jet_count
    if (present(surface_jets)) allocate(surface_jets(2,max(0,maxval(higher_last-higher_first+1)),n_mu,10))
    allocate(jets(count_jets,n_s,n_mu,10), Dt(n_mu,n_mu), Dtt(n_mu,n_mu), Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu), &
      field(n_s,n_mu), values(n_s,n_mu))
    do k = 1, 10
      if (count_jets >= 3) call angular_derivative_matrices(grid, powers(1,k), powers(2,k), Dt0, Dtt0, Dt, Dtt)
      values = 0._wp
      do j = 1, n_mu
        do i = 1, n_s
          index = qnm_unknown_index(n_mu, powers, k, i, j)
          if (index > 0) values(i,j) = solution(index)
        end do
      end do
      field = real(values, wp)
      call field_jets(field, grid%Dr, grid%Drr, Dt, Dtt, re_jets, first_order_only, radial_reach, &
        count_jets, higher_first, higher_last, re_higher)
      field = aimag(values)
      call field_jets(field, grid%Dr, grid%Drr, Dt, Dtt, im_jets, first_order_only, radial_reach, &
        count_jets, higher_first, higher_last, im_higher)
      jets(:,:,:,k) = cmplx(re_jets, im_jets, wp)
      if (present(surface_jets)) surface_jets(:,:,:,k) = cmplx(re_higher, im_higher, wp)
    end do
  end subroutine helicity_field_jets

  ! rhs <- rhs - multiplier A^(order) x, order 1 or 2, for the operator assemble_qnm_field_band writes from node
  ! blocks: interior rows from the lambda derivative of the node blocks, the vacuum part of vacuum_terms
  ! (vacuum_node_terms) plus what closure_terms(i, j, order, dnode) adds, times the jets of x
  ! (jets(:,:,:,:,column), helicity_field_jets); centre rows from the slope of the outgoing phase, which is constant
  ! in lambda; the outer rows do not depend on lambda. Rows are unscaled. closure_width gives the number of jets
  ! used by the closure at each node (zero in vacuum); jets beyond the global arrays are stored from higher_first.
  subroutine subtract_metric_derivative(grid, powers, vacuum_terms, mass, lambda, jets, order, multiplier, rhs, &
      closure_terms, closure_width, higher_first, surface_jets)
    type(qnm_grid), intent(in) :: grid
    integer, intent(in) :: powers(2,10), order
    type(block_row), intent(in) :: vacuum_terms(:,0:)
    real(wp), intent(in) :: mass, multiplier
    complex(wp), intent(in) :: lambda, jets(:,:,:,:,:)
    complex(wp), intent(inout) :: rhs(:,:)
    integer, intent(in), optional :: closure_width(:,:), higher_first(:)
    complex(wp), intent(in), optional :: surface_jets(:,:,:,:,:)
    interface
      subroutine closure_terms(i, j, order, dnode)
        import :: wp
        integer, intent(in) :: i, j, order
        complex(wp), intent(inout) :: dnode(600)
      end subroutine closure_terms
    end interface
    complex(wp), allocatable :: jet_columns(:,:)
    complex(wp) :: dnode(600), transform(6,6)
    real(wp) :: centre_slope
    integer :: n_s, n_mu, i, j, k, t, node, row, width, closure_jets, index, local_node, global_width
    logical :: sparse

    n_s = grid%n_s; n_mu = grid%n_mu
    sparse = present(closure_width)
    global_width = size(jets,1)
    if (order == 1) then
      call outgoing_phase(0._wp, grid%r_e, mass, lambda, transform, log_slope_dlambda=centre_slope)
      do k = 1, 10
        row = qnm_unknown_index(n_mu, powers, k, 1, 1)
        if (row > 0) rhs(row,:) = rhs(row,:)-multiplier*centre_slope*jets(1,1,1,k,:)
      end do
    end if
    allocate(jet_columns(60,size(rhs,2)))
    do j = 1, n_mu
      do i = 2, n_s-1
        node = i+(j-1)*n_s
        row = qnm_unknown_index(n_mu, powers, 1, i, j)
        closure_jets = 6
        if (sparse) closure_jets = closure_width(i,j)
        width = max(3-order,closure_jets)
        ! A'' in vacuum multiplies the value of each coefficient by the same scalar.
        if (width == 1) then
          do k = 1, 10
            index = 11*(k-1)+1
            rhs(row+k-1,:) = rhs(row+k-1,:)-multiplier*(2._wp*vacuum_terms(1,2)%diagonal(index,node))*jets(1,i,j,k,:)
          end do
          cycle
        end if
        if (order == 1) then
          dnode(:100) = vacuum_terms(1,1)%diagonal(:100,node)+2._wp*lambda*vacuum_terms(1,2)%diagonal(:100,node)
          if (sparse) then
            ! Of the derivative jets only d_r enters the vacuum A', through a diagonal coefficient.
            dnode(101:) = 0._wp
            do k = 1, 10
              index = 100+11*(k-1)+1
              dnode(index) = vacuum_terms(1,1)%diagonal(index,node)
            end do
          else
            dnode(101:) = vacuum_terms(1,1)%diagonal(101:,node)+2._wp*lambda*vacuum_terms(1,2)%diagonal(101:,node)
          end if
        else if (sparse) then
          dnode = 0._wp
          do k = 1, 10
            index = 11*(k-1)+1
            dnode(index) = 2._wp*vacuum_terms(1,2)%diagonal(index,node)
          end do
        else
          dnode = 2._wp*vacuum_terms(1,2)%diagonal(:,node)
        end if
        if (closure_jets > 0) call closure_terms(i, j, order, dnode)
        do t = 1, min(width,global_width)
          do k = 1, 10
            jet_columns((t-1)*10+k,:) = jets(t,i,j,k,:)
          end do
        end do
        if (width > global_width) then
          local_node = i-higher_first(j)+1
          do t = global_width+1, width
            do k = 1, 10
              jet_columns((t-1)*10+k,:) = surface_jets(t-global_width,local_node,j,k,:)
            end do
          end do
        end if
        rhs(row:row+9,:) = rhs(row:row+9,:)-multiplier* &
          matmul(reshape(dnode(:100*width), [10,10*width]), jet_columns(:10*width,:))
      end do
    end do
  end subroutine subtract_metric_derivative

  ! Metric jets (jets of C over chi) at a point from the jets of the ten u_k and the unit jets of qnm_node_block.
  pure function metric_jets_from_units(unit_jets, u_jets) result(jets)
    complex(wp), intent(in) :: unit_jets(6,10,10,6), u_jets(6,10)
    complex(wp) :: jets(6,10)
    integer :: k, t

    jets = 0._wp
    do k = 1, 10
      do t = 1, 6
        jets = jets+u_jets(t,k)*unit_jets(:,:,k,t)
      end do
    end do
  end function metric_jets_from_units

  ! Gauge diagnostics of a converged root, necessary only (fullgr_solver_plan_2.md P5 steps 1 and 3):
  ! lorenz_ratio = max ||C|| / max ||grad h|| over nodes 2..n_s-1 (g-scaled components, chi restored);
  ! tt_ratio = max ||TT part of the spatial amplitude|| / max ||amplitude|| at the outer node, the amplitude
  ! being u(SMAX) in the orthonormal cylindrical frame and TT transverse to the radial direction.
  subroutine classify_qnm_root(grid, powers, lambda, m_mode, mass, solution, lorenz_ratio, tt_ratio, status, &
      incoming_phase)
    type(qnm_grid), intent(inout) :: grid
    integer, intent(in) :: powers(2,10), m_mode
    complex(wp), intent(in) :: lambda, solution(:)
    real(wp), intent(in) :: mass
    real(wp), intent(out) :: lorenz_ratio, tt_ratio
    integer, intent(out) :: status
    logical, intent(in), optional :: incoming_phase
    type(stationary_point) :: point
    complex(wp), allocatable :: u_jets(:,:,:,:)
    complex(wp) :: unit_jets(6,10,10,6), block(10,10,6), jets(6,10), rows(4,4), ricci(4,4), lorenz(4)
    complex(wp) :: lorenz_gradient(4,4), metric_gradient(4,4,4), chi, amplitude(4,4), tt(3,3)
    complex(wp) :: phase_lambda
    real(wp) :: scale(4), c_max, g_max, a_max, tt_max
    integer :: i, j, a, b, c

    lorenz_ratio = huge(1._wp); tt_ratio = huge(1._wp)
    status = NEUTRAL_BAD_INPUT
    if (size(solution) /= qnm_unknown_index(grid%n_mu, powers, 10, grid%n_s, grid%n_mu)) return
    phase_lambda = lambda
    if (present(incoming_phase)) then
      if (incoming_phase) phase_lambda = -lambda
    end if
    call helicity_field_jets(grid, powers, solution, u_jets)
    c_max = 0._wp; g_max = 0._wp
    do i = 2, grid%n_s-1
      chi = outgoing_factor(grid%s(i), grid%r_e, mass, phase_lambda)
      do j = 1, grid%n_mu
        call prepare_point_geometry(grid%r(i), grid%mu(j), grid%potentials(:,:,i,j), point)
        call qnm_node_block(point, grid%s(i), grid%r_e, mass, lambda, m_mode, block, status, &
          unit_jets=unit_jets, incoming_phase=incoming_phase)
        if (status /= NEUTRAL_OK) return
        jets = metric_jets_from_units(unit_jets, u_jets(:,i,j,:))
        call evaluate_qnm_metric_rows(point, lambda, m_mode, jets, rows, ricci, lorenz, lorenz_gradient, &
          metric_gradient, status)
        if (status /= NEUTRAL_OK) return
        scale = sqrt(abs([point%g(1,1), point%g(2,2), point%g(3,3), point%g(4,4)]))
        c_max = max_or_nan([c_max, abs(chi)*norm2(abs(lorenz/scale))])
        do c = 1, 4
          do b = 1, 4
            do a = 1, 4
              g_max = max_or_nan([g_max, abs(chi*metric_gradient(a,b,c))/(scale(a)*scale(b)*scale(c))])
            end do
          end do
        end do
      end do
    end do
    status = NEUTRAL_DEGENERATE
    if (g_max <= tiny(1._wp)) return
    lorenz_ratio = c_max/g_max
    a_max = 0._wp; tt_max = 0._wp
    do j = 1, grid%n_mu
      call helicity_tt_amplitude(u_jets(1,grid%n_s,j,:), grid%mu(j), amplitude, tt)
      a_max = max(a_max, sqrt(sum(abs(amplitude)**2)))
      tt_max = max(tt_max, sqrt(sum(abs(tt)**2)))
    end do
    if (a_max <= tiny(1._wp)) return
    tt_ratio = tt_max/a_max
    status = NEUTRAL_OK
  end subroutine classify_qnm_root

  ! Orthonormal (t, rho, phi, z) amplitude of the ten helicity values u on the ray mu (qnm_tensor_grid_mod frame) and
  ! the TT part P A P - P tr(P A P)/2 of its spatial block, P = I - n n^T, n = (sqrt(1-mu^2), 0, mu) radial.
  pure subroutine helicity_tt_amplitude(u, mu, amplitude, tt)
    complex(wp), intent(in) :: u(10)
    real(wp), intent(in) :: mu
    complex(wp), intent(out) :: amplitude(4,4), tt(3,3)
    complex(wp) :: spatial(3,3)
    real(wp) :: projector(3,3), normal(3), sn
    integer :: a

    amplitude = 0._wp
    amplitude(1,1) = u(1); amplitude(1,4) = u(2); amplitude(4,4) = u(3)
    amplitude(2,2) = 2._wp*u(4)+u(9)+u(10)
    amplitude(3,3) = 2._wp*u(4)-u(9)-u(10)
    amplitude(1,2) = u(5)+u(6); amplitude(1,3) = ii*(u(5)-u(6))
    amplitude(4,2) = u(7)+u(8); amplitude(4,3) = ii*(u(7)-u(8))
    amplitude(2,3) = ii*(u(9)-u(10))
    amplitude(2,1) = amplitude(1,2); amplitude(3,1) = amplitude(1,3); amplitude(4,1) = amplitude(1,4)
    amplitude(2,4) = amplitude(4,2); amplitude(3,4) = amplitude(4,3); amplitude(3,2) = amplitude(2,3)
    sn = sqrt(1._wp-mu**2)
    normal = [sn, 0._wp, mu]
    projector = 0._wp
    do a = 1, 3
      projector(a,a) = 1._wp
      projector(a,:) = projector(a,:)-normal(a)*normal
    end do
    spatial = matmul(projector, matmul(amplitude(2:4,2:4), projector))
    tt = spatial
    do a = 1, 3
      tt(a,:) = tt(a,:)-0.5_wp*projector(a,:)*(spatial(1,1)+spatial(2,2)+spatial(3,3))
    end do
  end subroutine helicity_tt_amplitude
end module qnm_tensor_grid_mod
