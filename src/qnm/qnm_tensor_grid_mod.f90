module qnm_tensor_grid_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use toolkit_mod, only: max_or_nan
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry
  use perturbation_grid_mod, only: stationary_grid, prepare_stationary_grid, angular_derivative_matrices, block_row
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows, PAIR_FIRST, PAIR_SECOND
  implicit none
  private
  public :: qnm_grid, prepare_qnm_grid, helicity_powers, helicity_frame_jets, helicity_components, &
    outgoing_phase, outgoing_factor, outgoing_phase_argument, qnm_node_block, qnm_unknown_index, &
    qnm_field_unknown_index, qnm_radial_blocks, qnm_field_radial_blocks, &
    assemble_qnm_metric_band, assemble_qnm_field_band, block_row_scale, quadratic_block_terms, quadratic_block_value, &
    HELICITY_SPIN, HELICITY_Z_INDICES, SIXTH_DIFFERENCE, jet_matmul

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

  ! Block-tridiagonal partition of the unknowns of qnm_field_unknown_index for solve_block_system: first(b) is the first
  ! complex unknown of block b and the last entry is N+1. Block 1 holds the centre values and nodes 2..7 (the
  ! centre rows and the one-sided rows of nodes 2, 3 reach node 7), then three nodes per block (centred reach 3),
  ! and the last block the final 7..9 nodes (the outer rows reach node n_s-6). radial_fields: the same node
  ! partition for radial_fields unknowns per node (radial_block of assemble_qnm_metric_band).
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
    integer :: middle, b

    middle = max(0, (n_s-14)/3)
    allocate(first(middle+3))
    first(1) = 1
    if (present(radial_fields)) then
      do b = 0, middle
        first(2+b) = radial_fields*(7+3*b)+1
      end do
      first(middle+3) = radial_fields*n_s+1
      return
    end if
    do b = 0, middle
      first(2+b) = qnm_field_unknown_index(n_mu, powers, 1, 8+3*b, 1)
    end do
    first(middle+3) = qnm_field_unknown_index(n_mu, powers, size(powers,2), n_s, n_mu)+1
  end subroutine qnm_field_radial_blocks

  ! Real 2N band of the complex system (2x2 blocks [Re,-Im;Im,Re]) in the layout of solve_band_system.
  ! Centre rows: d_r(chi u) = 0 at r = 0 for q+p=0 coefficients (C even in r), mean over angular nodes.
  ! Outer node: the sixth difference of u along each radial line, an extrapolation row and not a field
  ! equation; reduced_outer_rows keeps the reduced rows there (their u coefficient is lambda^2 rounding,
  ! fullgr_qnm_lane2.md). matter_block(:,:,:,i,j), in the layout of qnm_node_block's block, is the closure's
  ! matter part of the rows at node (i,j) (zero outside the fluid), added before the jet map. With block_first
  ! and blocks the same entries go straight into the complex blocks of the block-tridiagonal partition
  ! block_first (qnm_radial_blocks) for solve_block_system: matrix is not allocated, row_scale is per complex
  ! row, and a nonzero entry outside the pattern or a partition not covering the unknowns is refused.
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
  subroutine assemble_qnm_field_band(grid, lambda, m_mode, mass, powers, matrix, row_scale, band, status, &
      reduced_outer_rows, matter_block, incoming_phase, block_first, blocks, node_blocks_given, radial_block, unphased, &
      projected_row, angular_mean, mixed_nodes)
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
    type(block_row), allocatable, intent(out), optional :: blocks(:)
    logical, intent(in), optional :: node_blocks_given
    complex(wp), intent(in), optional :: radial_block(:,:,:,:)
    logical, intent(in), optional :: unphased
    integer, intent(in), optional :: projected_row
    complex(wp), intent(in), optional :: angular_mean(:,:,:,:)
    logical, intent(in), optional :: mixed_nodes(:,:)
    type(stationary_point) :: point
    real(wp), allocatable :: Dt(:,:,:), Dtt(:,:,:), Dt0(:,:), Dtt0(:,:)
    integer, allocatable :: block_of(:)
    complex(wp) :: block(size(powers,2),size(powers,2),6), transform(6,6), phase_lambda, mean_entry
    real(wp) :: angular_weights(grid%n_mu)
    real(wp) :: jet_map(6), same, delta
    integer :: n_s, n_mu, reach, n, k, kk, i, j, ii, jj, row, col, d, last_i, nb, b, fields, mix_row, ray
    logical :: reduced_outer, to_blocks, outside, finite, given, use_phase, use_mixed

    status = NEUTRAL_BAD_INPUT
    to_blocks = present(block_first) .and. present(blocks)
    outside = .false.
    n_s = grid%n_s; n_mu = grid%n_mu; reach = grid%radial_reach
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
      if (any(shape(matter_block) /= [fields, fields, 6, n_s, n_mu])) return
    end if
    if (present(mixed_nodes)) then
      if (any(shape(mixed_nodes) /= [n_s, n_mu])) return
    end if
    given = .false.
    if (present(node_blocks_given)) given = node_blocks_given
    if (given .and. .not. present(matter_block)) return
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
      nb = size(block_first)-1
      if (nb < 1) return
      if (block_first(1) /= 1 .or. block_first(nb+1) /= n+1 .or. any(block_first(2:) <= block_first(:nb))) return
      allocate(block_of(n), blocks(nb))
      do b = 1, nb
        block_of(block_first(b):block_first(b+1)-1) = b
        allocate(blocks(b)%diagonal(block_first(b+1)-block_first(b),block_first(b+1)-block_first(b)))
        blocks(b)%diagonal = 0._wp
        if (b > 1) then
          allocate(blocks(b)%lower(block_first(b+1)-block_first(b),block_first(b)-block_first(b-1)))
          blocks(b)%lower = 0._wp
        end if
        if (b < nb) then
          allocate(blocks(b)%upper(block_first(b+1)-block_first(b),block_first(b+2)-block_first(b+1)))
          blocks(b)%upper = 0._wp
        end if
      end do
    else
      allocate(matrix(2*band+1,2*n), row_scale(2*n))
      matrix = 0._wp; row_scale = 0._wp
    end if
    if (present(radial_block)) then
      do i = 1, n_s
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
      if (outside) return
      call block_row_scale(blocks, block_first, row_scale, finite)
      if (finite) status = NEUTRAL_OK
      return
    end if
    if (use_phase) call outgoing_phase(0._wp, grid%r_e, mass, phase_lambda, transform)
    do k = 1, fields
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
        do k = 1, fields
          row = qnm_field_unknown_index(n_mu, powers, k, n_s, j)
          do d = 0, 6
            call add_entry(row, qnm_field_unknown_index(n_mu, powers, k, n_s-d, j), &
              cmplx(SIXTH_DIFFERENCE(d), 0._wp, wp))
          end do
        end do
      end do
    end if
    do i = 2, last_i
      do j = 1, n_mu
        use_mixed = .true.
        if (present(mixed_nodes)) use_mixed = mixed_nodes(i,j)
        if (given) then
          block = matter_block(:,:,:,i,j)
        else
          call prepare_point_geometry(grid%r(i), grid%mu(j), grid%potentials(:,:,i,j), point)
          call qnm_node_block(point, grid%s(i), grid%r_e, mass, lambda, m_mode, block, status, &
            incoming_phase=incoming_phase)
          if (status /= NEUTRAL_OK) return
          if (present(matter_block)) block = block+matter_block(:,:,:,i,j)
        end if
        status = NEUTRAL_BAD_INPUT
        do jj = 1, n_mu
          same = merge(1._wp, 0._wp, jj == j)
          do ii = max(1, i-reach), min(n_s, i+reach)
            if (.not. use_mixed .and. ii /= i .and. jj /= j) cycle
            delta = merge(1._wp, 0._wp, ii == i)
            do k = 1, fields
              col = qnm_field_unknown_index(n_mu, powers, k, ii, jj)
              if (col == 0) cycle
              jet_map(1:4) = [delta*same, grid%Dr(i,ii)*same, delta*Dt(j,jj,k), grid%Drr(i,ii)*same]
              jet_map(5) = 0._wp
              if (use_mixed) jet_map(5) = grid%Dr(i,ii)*Dt(j,jj,k)
              jet_map(6) = delta*Dtt(j,jj,k)
              if (all(jet_map == 0._wp)) cycle
              do kk = 1, fields
                row = qnm_field_unknown_index(n_mu, powers, kk, i, j)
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
                row = qnm_field_unknown_index(n_mu, powers, mix_row, i, ray)
                call add_entry(row, col, mean_entry)
              end do
            end do
          end do
        end do
      end do
    end do
    if (to_blocks) then
      if (outside) return
      call block_row_scale(blocks, block_first, row_scale, finite)
      if (.not. finite) return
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

    subroutine add_entry(complex_row, complex_col, value)
      integer, intent(in) :: complex_row, complex_col
      complex(wp), intent(in) :: value
      integer :: r, c, br, bc

      if (to_blocks) then
        br = block_of(complex_row); bc = block_of(complex_col)
        r = complex_row-block_first(br)+1; c = complex_col-block_first(bc)+1
        if (br == bc) then
          blocks(br)%diagonal(r,c) = blocks(br)%diagonal(r,c)+value
        else if (br == bc+1) then
          blocks(br)%lower(r,c) = blocks(br)%lower(r,c)+value
        else if (br == bc-1) then
          blocks(br)%upper(r,c) = blocks(br)%upper(r,c)+value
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

  ! Row scale of the real embedding (largest |Re| or |Im| of each row) of block-tridiagonal blocks with partition
  ! block_first; finite is false when an entry is not finite.
  subroutine block_row_scale(blocks, block_first, row_scale, finite)
    type(block_row), intent(in) :: blocks(:)
    integer, intent(in) :: block_first(:)
    real(wp), allocatable, intent(out) :: row_scale(:)
    logical, intent(out) :: finite
    integer :: nb, b

    nb = size(blocks)
    allocate(row_scale(block_first(nb+1)-1))
    row_scale = 0._wp; finite = .true.
    do b = 1, nb
      call add_row_scale(blocks(b)%diagonal)
      if (b > 1) call add_row_scale(blocks(b)%lower)
      if (b < nb) call add_row_scale(blocks(b)%upper)
    end do

  contains

    subroutine add_row_scale(part)
      complex(wp), intent(in) :: part(:,:)
      integer :: r

      finite = finite .and. all(ieee_is_finite(real(part, wp))) .and. all(ieee_is_finite(aimag(part)))
      do r = 1, size(part,1)
        row_scale(block_first(b)+r-1) = max(row_scale(block_first(b)+r-1), maxval(abs(real(part(r,:), wp))), &
          maxval(abs(aimag(part(r,:)))))
      end do
    end subroutine add_row_scale
  end subroutine block_row_scale

  ! Coefficient form A(lambda) = terms(:,0) + lambda terms(:,1) + lambda^2 terms(:,2) of the block operator that
  ! assemble(lambda) writes, from assemblies at lambda = 1, -1, 2 (exact Lagrange combination). Degree guard: a fourth
  ! assembly at lambda = (1+i)/2 must agree with the form to gap <= 1e-12 of its largest entry (max-entry measure),
  ! otherwise NEUTRAL_DEGENERATE: the operator is not quadratic in lambda, or an entry of it is not finite.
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
    complex(wp), parameter :: nodes(3) = [(1._wp, 0._wp), (-1._wp, 0._wp), (2._wp, 0._wp)], held_out = (0.5_wp, 0.5_wp)
    ! weights(k,j): coefficient of lambda^k in the Lagrange polynomial of node j.
    real(wp), parameter :: weights(0:2,3) = reshape([1._wp, 0.5_wp, -0.5_wp, 1._wp/3._wp, -0.5_wp, 1._wp/6._wp, &
      -1._wp/3._wp, 0._wp, 1._wp/3._wp], [3, 3])
    type(block_row), allocatable :: blocks(:), form(:)
    real(wp) :: difference, largest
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
            terms(b,k)%diagonal = weights(k,1)*blocks(b)%diagonal
            if (b > 1) terms(b,k)%lower = weights(k,1)*blocks(b)%lower
            if (b < nb) terms(b,k)%upper = weights(k,1)*blocks(b)%upper
          else
            terms(b,k)%diagonal = terms(b,k)%diagonal+weights(k,j)*blocks(b)%diagonal
            if (b > 1) terms(b,k)%lower = terms(b,k)%lower+weights(k,j)*blocks(b)%lower
            if (b < nb) terms(b,k)%upper = terms(b,k)%upper+weights(k,j)*blocks(b)%upper
          end if
        end do
      end do
    end do
    call assemble(held_out, blocks, status)
    if (status /= NEUTRAL_OK) return
    call quadratic_block_value(terms, held_out, form)
    difference = 0._wp; largest = 0._wp
    do b = 1, nb
      difference = max_or_nan([difference, abs(form(b)%diagonal-blocks(b)%diagonal)])
      largest = max(largest, maxval(abs(blocks(b)%diagonal)))
      if (b > 1) then
        difference = max_or_nan([difference, abs(form(b)%lower-blocks(b)%lower)])
        largest = max(largest, maxval(abs(blocks(b)%lower)))
      end if
      if (b < nb) then
        difference = max_or_nan([difference, abs(form(b)%upper-blocks(b)%upper)])
        largest = max(largest, maxval(abs(blocks(b)%upper)))
      end if
    end do
    gap = difference/max(largest, tiny(1._wp))
    status = NEUTRAL_DEGENERATE
    if (gap <= 1.e-12_wp) status = NEUTRAL_OK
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
    if (slope) then
      do b = 1, nb
        blocks(b)%diagonal = terms(b,1)%diagonal+(2._wp*lambda)*terms(b,2)%diagonal
        if (b > 1) blocks(b)%lower = terms(b,1)%lower+(2._wp*lambda)*terms(b,2)%lower
        if (b < nb) blocks(b)%upper = terms(b,1)%upper+(2._wp*lambda)*terms(b,2)%upper
      end do
      return
    end if
    do b = 1, nb
      blocks(b)%diagonal = terms(b,0)%diagonal+lambda*(terms(b,1)%diagonal+lambda*terms(b,2)%diagonal)
      if (b > 1) blocks(b)%lower = terms(b,0)%lower+lambda*(terms(b,1)%lower+lambda*terms(b,2)%lower)
      if (b < nb) blocks(b)%upper = terms(b,0)%upper+lambda*(terms(b,1)%upper+lambda*terms(b,2)%upper)
    end do
  end subroutine quadratic_block_value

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
end module qnm_tensor_grid_mod
