module cell_green_mod
  use, intrinsic :: iso_fortran_env, only: int64
  use precision_mod, only: wp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use para_mod, only: SDIV, MDIV, LMAX, s_gp, s_pwr, s_e, rho, gama, enthalpy, velocity_sq, &
                      h_center, enthalpy_min, B_coup, omg, ww, mu, sphi, &
                      solver_type, r_e
  use rotation_law_mod, only: rotation_law_enthalpy, law_specific_momentum, law_omega_c
  use toolkit_mod, only: lagrange_monomials, cubic_turning_points, spherical_k_transfer, spherical_i_transfer
  use eos_product_quadrature_mod, only: eos_product_rule, prepare_eos_product_rule, eos_cell_products, EOS_PRODUCT_NODES
  use spectral_hub_mod, only: gauss_legendre_refined, gauss_legendre
  use brent_mod, only: brent_core
  implicit none
  private
  public :: cell_nodes, cell_cardinal, cell_inner, cell_outer, cell_first
  public :: cell_matter_rule, cell_green_calls
  public :: prepare_cell_rule, cell_kernel_moments, cell_route_powers, cell_green_column
  public :: ray_first_integral, cell_ray_integrals, ray_matter_pieces
  public :: ray_roots, ray_interval_pieces, matter_piece_moments, moment_gx, moment_gw
  public :: CELL_ROUTES, scalar_inner, scalar_outer, scalar_transfer

  ! Routes of the rule: 1 rho, 2 gama, 3 omega, 4 psi, 5 the scalar U = e**(gama/2) sphi (Yukawa kernel).
  integer, parameter :: CELL_ROUTES = 5

  ! Cell Green rule: per grid, the stencil of each radial cell (cell_first, four nodes), the
  ! monomial coefficients of its cubic cardinals in the cell coordinate, r(k-1)/r(k), and the kernel moments of the
  ! cardinals, cell_inner(:,cell,p,form) = int L (r/r_right)**p and cell_outer(:,cell,q,form) = int L (r_left/r)**q
  ! against r dr (form 1, the source over r**2) or dr/r (form 2, the source itself; not on the centre cell).
  real(wp), allocatable, save :: cell_nodes(:), cell_cardinal(:,:,:), cell_ratio(:)
  real(wp), allocatable, save :: cell_inner(:,:,:,:), cell_outer(:,:,:,:)
  integer, allocatable, save :: cell_first(:)
  ! At the condensation nodes of a whole cell (where a smooth part of the matter fills the cell): the nodes, the
  ! monomials of the cell coordinate, r and (1-s)**2 of the measure, and the kernel powers (r/r_right)**p, (r_left/r)**q.
  real(wp), allocatable, save :: node_x(:,:), node_monomials(:,:,:), node_radius(:,:), node_den(:,:)
  real(wp), allocatable, save :: node_in(:,:,:), node_out(:,:,:)
  ! The scalar route at lambda = m r_e (scalar_rule_mass): the cardinal moments with the Yukawa weights d K(r, r_right)
  ! and d J(r_left, r) of each order l = 2n in place of the powers (scalar_inner(:,cell,n,form), scalar_outer), the
  ! cell transfers K and J between r(k) and r(k+1) (scalar_transfer(cell,n,1:2)) and the inner and outer weights at
  ! the condensation nodes of a whole cell (scalar_node_in(n,node,cell), scalar_node_out).
  real(wp), allocatable, save :: scalar_inner(:,:,:,:), scalar_outer(:,:,:,:), scalar_transfer(:,:,:)
  real(wp), allocatable, save :: scalar_node_in(:,:,:), scalar_node_out(:,:,:)
  real(wp), save :: scalar_rule_mass = -1._wp
  ! The Gauss rules of 8 to 128 points of cell_kernel_moments.
  integer, parameter :: MOMENT_RULES = 5
  real(wp), save :: moment_gx(2**(MOMENT_RULES+2),MOMENT_RULES), moment_gw(2**(MOMENT_RULES+2),MOMENT_RULES)
  ! The matter and mass rules of the loaded EOS table.
  type(eos_product_rule), save :: cell_matter_rule
  type(eos_product_rule), save :: cell_mass_rule
  ! Calls of cell_green_targets in this process, for the location of a refused iterate.
  integer, save :: cell_green_calls = 0
  ! The cell cubics on one ray through the first outward root, whose cell is last. piece_root marks the monotone
  ! piece that contains it, and root_slope stores |d/ds| there for the EOS tail.
  type ray_roots
    integer :: last = 0, n_roots = 0
    real(wp), allocatable :: cell_coeff(:,:), piece_z(:,:), piece_h(:,:), root_s(:), root_slope(:)
    integer, allocatable :: n_pieces(:), piece_root(:,:)
  end type ray_roots

  ! For coincident ray profiles, two entries hold the two cuts of a native cell.
  type radial_product_cache
    integer(int64) :: serial = 0
    logical :: reflect
    real(wp) :: input(13), x(EOS_PRODUCT_NODES,2), w(EOS_PRODUCT_NODES,2,3,2)
  end type radial_product_cache
  type(radial_product_cache), allocatable, save :: radial_products(:,:)

contains

  ! Kernel moments of the cell cardinals for every inner power 0..2 LMAX+1 and outer power 0..2 LMAX, once per grid;
  ! with scalar_mass (lambda = m r_e) and scalar_band (the band of cells between the fluid runs of all rays,
  ! band_lo+1..band_hi of cell_green_targets) also the scalar route's tables, once per grid, lambda and band: the
  ! moments of form 1 and the node weights on cells 1..band_hi, those of form 2 on band_lo+1..SDIV-1.
  subroutine prepare_cell_rule(scalar_mass, scalar_band)
    real(wp), intent(in), optional :: scalar_mass
    integer, intent(in), optional :: scalar_band(2)
    real(wp) :: width, stencil(4)
    real(wp) :: unit_nodes(EOS_PRODUCT_NODES), unit_weights(EOS_PRODUCT_NODES), t, ratio_in, ratio_out
    integer :: cell, i, rule, info, n, k
    integer, save :: tabled_band(2) = -1

    if (allocated(cell_nodes)) then
      if (size(cell_nodes) == SDIV) then
        if (all(cell_nodes == s_gp)) then
          if (present(scalar_mass)) call scalar_tables(scalar_mass)
          return
        end if
      end if
      deallocate(cell_nodes, cell_cardinal, cell_ratio, cell_inner, cell_outer, cell_first)
      deallocate(node_x, node_monomials, node_radius, node_den, node_in, node_out)
    end if
    scalar_rule_mass = -1._wp
    if (SDIV < 5 .or. s_pwr /= 1) error stop 'cell Green rule: needs SDIV >= 5 and s_pwr = 1'
    allocate(cell_first(SDIV-1), cell_cardinal(4,4,SDIV-1), cell_ratio(SDIV), &
      cell_inner(4,SDIV-1,0:2*LMAX+1,2), cell_outer(4,SDIV-1,0:2*LMAX,2))
    allocate(node_x(EOS_PRODUCT_NODES,SDIV-1), node_monomials(4,EOS_PRODUCT_NODES,SDIV-1), &
      node_radius(EOS_PRODUCT_NODES,SDIV-1), node_den(EOS_PRODUCT_NODES,SDIV-1), &
      node_in(0:2*LMAX+1,EOS_PRODUCT_NODES,SDIV-1), node_out(0:2*LMAX,EOS_PRODUCT_NODES,SDIV-1))
    call gauss_legendre(EOS_PRODUCT_NODES, unit_nodes, unit_weights)
    cell_ratio(1) = 0._wp
    cell_ratio(2:) = (s_gp(:SDIV-1)/(1._wp-s_gp(:SDIV-1)))/(s_gp(2:)/(1._wp-s_gp(2:)))
    do rule = 1, MOMENT_RULES
      call gauss_legendre_refined(2**(rule+2), moment_gx(:2**(rule+2),rule), moment_gw(:2**(rule+2),rule))
    end do
    cell_inner = 0._wp
    cell_outer = 0._wp
    do cell = 1, SDIV-1
      i = min(max(1,cell-1),SDIV-3)
      cell_first(cell) = i
      width = s_gp(cell+1)-s_gp(cell)
      stencil = (s_gp(i:i+3)-s_gp(cell))/width
      call lagrange_monomials(stencil, cell_cardinal(:,:,cell), info)
      if (info /= 0) error stop 'cell Green rule: singular cardinals'
      call cell_kernel_moments(cell, .false., moment_gx, moment_gw, cell_inner(:,cell,:,1), cell_outer(:,cell,:,1))
      if (cell > 1) call cell_kernel_moments(cell, .true., moment_gx, moment_gw, cell_inner(:,cell,:,2), cell_outer(:,cell,:,2))
      ! The expressions of add_matter_products at the nodes of a whole cell.
      node_x(:,cell) = s_gp(cell)+(s_gp(cell+1)-s_gp(cell))*unit_nodes
      do n = 1, EOS_PRODUCT_NODES
        t = (node_x(n,cell)-s_gp(cell))/width
        node_monomials(:,n,cell) = [1._wp,t,t*t,t*t*t]
        node_radius(n,cell) = node_x(n,cell)/(1._wp-node_x(n,cell))
        node_den(n,cell) = (1._wp-node_x(n,cell))**2
        ratio_in = node_radius(n,cell)/(s_gp(cell+1)/(1._wp-s_gp(cell+1)))
        ratio_out = (s_gp(cell)/(1._wp-s_gp(cell)))/node_radius(n,cell)
        node_in(0,n,cell) = 1._wp
        do k = 1, 2*LMAX+1
          node_in(k,n,cell) = node_in(k-1,n,cell)*ratio_in
        end do
        node_out(0,n,cell) = 1._wp
        do k = 1, 2*LMAX
          node_out(k,n,cell) = node_out(k-1,n,cell)*ratio_out
        end do
      end do
    end do
    cell_nodes = s_gp
    if (present(scalar_mass)) call scalar_tables(scalar_mass)

  contains

    ! The scalar route's tables at lambda; optical depths between nodes from s offsets, lambda (s_b - s_a)/((1-s_a)(1-s_b)).
    subroutine scalar_tables(lambda)
      real(wp), intent(in) :: lambda
      real(wp) :: left, right, radius, slope_in(0:LMAX), slope_out(0:LMAX)
      integer :: band(2)

      band = [0, SDIV-1]
      if (present(scalar_band)) band = scalar_band
      if (lambda == scalar_rule_mass .and. all(band == tabled_band) .and. allocated(scalar_inner)) then
        if (size(scalar_inner,2) == SDIV-1) return
      end if
      if (allocated(scalar_inner)) deallocate(scalar_inner, scalar_outer, scalar_transfer, scalar_node_in, scalar_node_out)
      allocate(scalar_inner(4,SDIV-1,0:LMAX,2), scalar_outer(4,SDIV-1,0:LMAX,2), scalar_transfer(SDIV-1,0:LMAX,2), &
        scalar_node_in(0:LMAX,EOS_PRODUCT_NODES,SDIV-1), scalar_node_out(0:LMAX,EOS_PRODUCT_NODES,SDIV-1))
      scalar_inner = 0._wp
      scalar_outer = 0._wp
      scalar_node_in = 0._wp
      scalar_node_out = 0._wp
      do cell = 1, SDIV-1
        if (cell <= band(2)) call cell_kernel_moments(cell, .false., moment_gx, moment_gw, scalar_inner(:,cell,:,1), &
          scalar_outer(:,cell,:,1), scalar_mass=lambda)
        if (cell > max(1, band(1))) call cell_kernel_moments(cell, .true., moment_gx, moment_gw, scalar_inner(:,cell,:,2), &
          scalar_outer(:,cell,:,2), scalar_mass=lambda)
        width = s_gp(cell+1)-s_gp(cell)
        left = s_gp(cell)/(1._wp-s_gp(cell))
        right = s_gp(cell+1)/(1._wp-s_gp(cell+1))
        call spherical_k_transfer(LMAX, lambda*left, left/right, &
          lambda*width/((1._wp-s_gp(cell))*(1._wp-s_gp(cell+1))), transfer=scalar_transfer(cell,:,1))
        call spherical_i_transfer(LMAX, lambda*left, lambda*right, left/right, &
          lambda*width/((1._wp-s_gp(cell))*(1._wp-s_gp(cell+1))), transfer=scalar_transfer(cell,:,2))
        if (cell > band(2)) cycle
        do n = 1, EOS_PRODUCT_NODES
          radius = node_radius(n,cell)
          t = node_monomials(2,n,cell)
          call spherical_k_transfer(LMAX, lambda*radius, radius/right, &
            lambda*width*(1._wp-t)/((1._wp-node_x(n,cell))*(1._wp-s_gp(cell+1))), scalar_node_in(:,n,cell), slope_in)
          call spherical_i_transfer(LMAX, lambda*left, lambda*radius, left/radius, &
            lambda*width*t/((1._wp-s_gp(cell))*(1._wp-node_x(n,cell))), scalar_node_out(:,n,cell), slope_out)
          scalar_node_in(:,n,cell) = scalar_node_in(:,n,cell)/(slope_in+slope_out)
          scalar_node_out(:,n,cell) = scalar_node_out(:,n,cell)/(slope_in+slope_out)
        end do
      end do
      scalar_rule_mass = lambda
      tabled_band = band
    end subroutine scalar_tables
  end subroutine prepare_cell_rule

  ! Measure r dr (bounded = .false.) or dr/r on the cell, integrated in 1-s and split geometrically near SMAX, so the
  ! last cells keep one cubic through the endpoint layer; Gauss rules of 8 to 128 points until every power agrees to
  ! 1e-14 of its largest moment. On the part [s_a, s_b] of the cell (either end optional), the inner powers are
  ! taken against r(s_b) and the outer against r(s_a); from s_a > 0 the pieces also double in s, since (r(s_a)/r)**q
  ! falls on the scale s_a/q (the centre cell).
  ! scalar_mass (lambda = m r_e): column n of inner and outer takes the Yukawa weights d K(r, r(s_b)) and d J(r(s_a), r)
  ! of the order l = 2n (spherical_k_transfer, spherical_i_transfer; d = 1/(slope_in + slope_out)) in place of the
  ! powers; pieces then span at most 4/lambda in r, and above an optical width of 40 the inner moment is taken on
  ! [r(s_b) - D/lambda, r(s_b)] and the outer on [r(s_a), r(s_a) + D/lambda], D from 40 in steps of 8 until the
  ! omitted parts are below 1e-15 of the largest moment (records/core/scalar_kernel_moments.md, B_in and B_out). The
  ! transfers to the anchors factor at the piece's ends, K(r, r_b) = K(r, p) K(p, b) and J(r_a, r) = J(a, q) J(q, r):
  ! the large optical depths sit in the piece's constants, and within a piece the depths stay below 4.
  subroutine cell_kernel_moments(cell, bounded, gx, gw, inner, outer, s_a, s_b, scalar_mass)
    integer, intent(in) :: cell
    logical, intent(in) :: bounded
    real(wp), intent(in) :: gx(:,:), gw(:,:)
    real(wp), intent(out) :: inner(:,0:), outer(:,0:)
    real(wp), intent(in), optional :: s_a, s_b, scalar_mass
    real(wp) :: width, cell_complement, left_complement, right_complement, a, b, y, t, radius, radius_left, radius_right
    real(wp) :: measure, scale
    logical :: from_point
    real(wp) :: values(4), increment(4), updated(4)
    real(wp) :: partial_in(4,0:ubound(inner,2)), previous_in(4,0:ubound(inner,2)), correction_in(4,0:ubound(inner,2))
    real(wp) :: partial_out(4,0:ubound(outer,2)), previous_out(4,0:ubound(outer,2)), correction_out(4,0:ubound(outer,2))
    real(wp) :: weight_in(0:ubound(inner,2)), weight_out(0:ubound(outer,2)), slope_in(0:ubound(inner,2))
    real(wp) :: slope_out(0:ubound(outer,2)), piece_in(0:ubound(inner,2)), piece_out(0:ubound(outer,2))
    real(wp) :: window(2,2), lambda, optical, depth, spread, omitted, piece_left, piece_right
    integer :: point, rule, k, pass, passes, orders
    logical :: converged, yukawa

    cell_complement = 1._wp-s_gp(cell)
    left_complement = cell_complement
    right_complement = 1._wp-s_gp(cell+1)
    width = s_gp(cell+1)-s_gp(cell)
    radius_left = s_gp(cell)/left_complement
    radius_right = s_gp(cell+1)/right_complement
    from_point = .false.
    if (present(s_a)) then
      left_complement = 1._wp-s_a
      radius_left = s_a/left_complement
    end if
    if (present(s_a)) from_point = s_a > 0._wp
    if (present(s_b)) then
      right_complement = 1._wp-s_b
      radius_right = s_b/right_complement
    end if
    yukawa = present(scalar_mass)
    lambda = 0._wp
    passes = 1
    window(:,1) = [left_complement, right_complement]
    if (yukawa) then
      if (ubound(inner,2) /= ubound(outer,2)) error stop 'cell_kernel_moments: scalar orders differ'
      lambda = scalar_mass
      optical = lambda*(left_complement-right_complement)/(left_complement*right_complement)
      if (optical > 40._wp) then
        orders = 2*ubound(inner,2)
        spread = maxval(sum(abs(cell_cardinal(:,:,cell)), 1))
        depth = 40._wp
        do
          omitted = 4._wp*spread*exp(1._wp-depth)/(1._wp-1._wp/(lambda*radius_right))**(orders+merge(0, 2, bounded))
          if (bounded) omitted = omitted*radius_right/max(radius_left, tiny(1._wp))
          omitted = max(omitted, 4._wp*spread*exp(2._wp-depth)*(1._wp+1._wp/(lambda*radius_left+1._wp))**(orders+1) &
            *merge(1._wp, 1._wp+depth/(lambda*radius_left+1._wp), bounded))
          if (omitted <= 1.e-15_wp .or. depth >= optical) exit
          depth = depth+8._wp
        end do
        if (depth < optical) then
          passes = 2
          window(:,1) = [1._wp/(1._wp/right_complement-depth/lambda), right_complement]
          window(:,2) = [left_complement, 1._wp/(1._wp/left_complement+depth/lambda)]
        end if
      end if
    end if
    inner = 0._wp
    outer = 0._wp
    do pass = 1, passes
      a = window(1,pass)
      do
        b = max(window(2,pass),0.5_wp*a)
        if (from_point) b = max(b,2._wp*a-1._wp)
        if (lambda > 0._wp) b = max(b,1._wp/(1._wp/a+4._wp/lambda))
        if (yukawa) then
          ! The piece's ends p (complement b) and q (complement a) and its transfers K(p, r_b), J(r_a, q).
          piece_right = (s_gp(cell)+(cell_complement-b))/b
          piece_left = (s_gp(cell)+(cell_complement-a))/a
          piece_in = 1._wp
          piece_out = 1._wp
          if (b /= right_complement) call spherical_k_transfer(ubound(inner,2), lambda*piece_right, &
            piece_right/radius_right, lambda*(b-right_complement)/(b*right_complement), transfer=piece_in)
          if (a /= left_complement) call spherical_i_transfer(ubound(outer,2), lambda*radius_left, lambda*piece_left, &
            radius_left/piece_left, lambda*(left_complement-a)/(left_complement*a), transfer=piece_out)
        end if
        do rule = 1, size(gx,2)
          partial_in = 0._wp; correction_in = 0._wp
          partial_out = 0._wp; correction_out = 0._wp
          do point = 1, 2**(rule+2)
            y = a-(a-b)*gx(point,rule)
            t = (cell_complement-a+(a-b)*gx(point,rule))/width
            radius = (s_gp(cell)+width*t)/y
            if (bounded) then
              measure = (a-b)*gw(point,rule)/(radius*y**2)
            else
              measure = (a-b)*gw(point,rule)*radius/y**2
            end if
            values = measure*matmul([1._wp,t,t*t,t*t*t], cell_cardinal(:,:,cell))
            if (yukawa) then
              ! Optical depths to the piece's ends from complement offsets, exact near s = 1.
              call spherical_k_transfer(ubound(inner,2), lambda*radius, radius/piece_right, &
                lambda*(a-b)*(1._wp-gx(point,rule))/(y*b), weight_in, slope_in)
              call spherical_i_transfer(ubound(outer,2), lambda*piece_left, lambda*radius, piece_left/radius, &
                lambda*(a-b)*gx(point,rule)/(a*y), weight_out, slope_out)
              weight_in = piece_in*weight_in/(slope_in+slope_out)
              weight_out = piece_out*weight_out/(slope_in+slope_out)
            end if
            scale = 1._wp
            do k = 0, ubound(inner,2)
              if (yukawa) scale = weight_in(k)
              increment = values*scale-correction_in(:,k)
              updated = partial_in(:,k)+increment
              correction_in(:,k) = (updated-partial_in(:,k))-increment
              partial_in(:,k) = updated
              scale = scale*(radius/radius_right)
            end do
            scale = 1._wp
            do k = 0, ubound(outer,2)
              if (yukawa) scale = weight_out(k)
              increment = values*scale-correction_out(:,k)
              updated = partial_out(:,k)+increment
              correction_out(:,k) = (updated-partial_out(:,k))-increment
              partial_out(:,k) = updated
              scale = scale*(radius_left/radius)
            end do
          end do
          if (.not. all(ieee_is_finite(partial_in)) .or. .not. all(ieee_is_finite(partial_out))) &
            error stop 'cell Green rule: nonfinite kernel moment'
          if (rule > 1) then
            converged = .true.
            do k = 0, ubound(inner,2)
              if (maxval(abs(partial_in(:,k)-previous_in(:,k))) > 1.e-14_wp*maxval(abs(partial_in(:,k)))) converged = .false.
            end do
            do k = 0, ubound(outer,2)
              if (maxval(abs(partial_out(:,k)-previous_out(:,k))) > 1.e-14_wp*maxval(abs(partial_out(:,k)))) &
                converged = .false.
            end do
            if (converged) exit
          end if
          previous_in = partial_in
          previous_out = partial_out
        end do
        if (rule > size(gx,2)) then
          write(*,*) 'cell Green rule: kernel moment missed tolerance', cell, bounded, a, b
          error stop 'cell Green rule: kernel moment missed tolerance'
        end if
        if (passes == 1 .or. pass == 1) inner = inner+partial_in
        if (passes == 1 .or. pass == 2) outer = outer+partial_out
        if (b == window(2,pass)) exit
        a = b
      end do
    end do
  end subroutine cell_kernel_moments

  ! Inner and outer kernel powers of route (1 rho, 2 gama, 3 omega, 4 psi) and multipole n: the native Green function
  ! of each route is r**(-p) int_0^r r'**(p+1) (S/r'**2) dr' + r**q int_r^inf r'**(1-q) (S/r'**2) dr'. The scalar
  ! (route 5) has the Yukawa kernel; its powers are those of its massless limit, route 1's.
  pure subroutine cell_route_powers(route, n, p, q)
    integer, intent(in) :: route, n
    integer, intent(out) :: p, q
    select case (route)
    case (1, 5)
      p = 2*n+1; q = 2*n
    case (2)
      p = 2*n; q = 2*n-2
    case (3)
      p = 2*n+1; q = 2*n-2
    case default
      p = 2*n; q = 2*n
    end select
  end subroutine cell_route_powers

  ! One D2 column from the cell moments: the prefix scaled to the right end of each cell, the suffix to its left end.
  ! prefix_nodes(k) and suffix_nodes(k), the two parts of column(k) (prefix 0 at the centre, suffix 0 at SMAX).
  ! transfer_in(cell), transfer_out(cell): the kernel's transfers across the cell in place of (r(k)/r(k+1))**p, **q.
  subroutine cell_green_column(p, q, inner, outer, column, prefix_nodes, suffix_nodes, transfer_in, transfer_out)
    integer, intent(in) :: p, q
    real(wp), intent(in) :: inner(:), outer(:)
    real(wp), intent(out) :: column(:)
    real(wp), intent(out), optional :: prefix_nodes(:), suffix_nodes(:)
    real(wp), intent(in), optional :: transfer_in(:), transfer_out(:)
    real(wp) :: prefix, suffix
    integer :: cell

    suffix = 0._wp
    column(SDIV) = suffix
    do cell = SDIV-1, 1, -1
      if (present(transfer_out)) then
        suffix = outer(cell)+transfer_out(cell)*suffix
      else
        suffix = outer(cell)+cell_ratio(cell+1)**q*suffix
      end if
      column(cell) = suffix
    end do
    if (present(suffix_nodes)) suffix_nodes = column
    if (present(prefix_nodes)) prefix_nodes(1) = 0._wp
    prefix = 0._wp
    do cell = 1, SDIV-1
      if (present(transfer_in)) then
        prefix = transfer_in(cell)*prefix+inner(cell)
      else
        prefix = cell_ratio(cell+1)**p*prefix+inner(cell)
      end if
      column(cell+1) = column(cell+1)+prefix
      if (present(prefix_nodes)) prefix_nodes(cell+1) = prefix
    end do
  end subroutine cell_green_column

  ! The unclamped first integral on ray (above the floor; centre-anchored as the radius equation makes it, with the
  ! rotation law's term at the nodal angular velocity, F from it on every node, the dry ones included) and the last
  ! node of the fluid run from the centre. law_scale takes omg and ww to the law's units (1 during the iteration, r_e
  ! after it). checked: it must equal the stored enthalpy where that is not clamped (the state of an update of
  ! update_eos_and_velocity). frozen_enthalpy: the stored enthalpy is an independent unknown (the frozen-state map);
  ! it is the profile on the nodes above the floor, and the clamped nodes take the first integral of the fields
  ! anchored on the last node of the wet run from the centre, with the law's Omega_c the ray's centre value. At an
  ! update of update_eos_and_velocity both agree with the checked profile to rounding.
  subroutine ray_first_integral(ray, checked, law_scale, raw_h, last, frozen_enthalpy, roots)
    integer, intent(in) :: ray
    logical, intent(in) :: checked
    real(wp), intent(in) :: law_scale
    real(wp), intent(out) :: raw_h(:)
    integer, intent(out) :: last
    logical, intent(in), optional :: frozen_enthalpy
    type(ray_roots), intent(out), optional :: roots
    real(wp) :: F(SDIV), omega_c
    integer :: k, anchor
    logical :: frozen

    frozen = .false.
    if (present(frozen_enthalpy)) frozen = frozen_enthalpy
    if (frozen) then
      ! The first integral without its constant; the state, not the solver's h_center and Omega_c, sets both.
      raw_h = -0.5_wp*(gama(:,ray)+rho(:,ray))-0.5_wp*log(max(1.e-30_wp,1._wp-velocity_sq(:,ray)))
      omega_c = law_omega_c
      law_omega_c = law_scale*omg(1,ray)
    else
      raw_h =(h_center-enthalpy_min)+0.5_wp*((gama(1,ray)+rho(1,ray))-(gama(:,ray)+rho(:,ray))) &
        -0.5_wp*log(max(1.e-30_wp,1._wp-velocity_sq(:,ray)))
    end if
    ! The scalar's term, B/4 (sphi**2 - sphi_c**2) (update_eos_and_velocity); the frozen anchor removes its constant.
    if (B_coup /= 0._wp) raw_h = raw_h+0.25_wp*B_coup*(sphi(:,ray)**2-sphi(1,ray)**2)
    F = 0._wp
    if (trim(solver_type) == "uryu") F = law_specific_momentum(law_scale*omg(:,ray), law_scale*ww(:,ray), &
      exp(2._wp*rho(:,ray)), s_gp, mu(ray))
    raw_h = rotation_law_enthalpy(raw_h, law_scale*omg(:,ray), F)
    if (frozen) then
      law_omega_c = omega_c
      anchor = 1
      do k = 1, SDIV
        if (.not. (enthalpy(k,ray) > enthalpy_min)) exit
        anchor = k
      end do
      raw_h = (enthalpy(anchor,ray)-enthalpy_min)+(raw_h-raw_h(anchor))
      where (enthalpy(:,ray) > enthalpy_min) raw_h = enthalpy(:,ray)-enthalpy_min
    end if
    if (checked) then
      if (maxval(abs(max(raw_h,0._wp)-(enthalpy(:,ray)-enthalpy_min)), mask=s_gp <= s_e) > 64._wp*epsilon(1._wp)) &
        error stop 'cell Green rule: first integral disagrees with the enthalpy'
    end if
    last = 0
    do k = 1, SDIV
      if (.not. (raw_h(k) > 0._wp)) exit
      last = k
    end do
    if (last < 2 .or. last >= SDIV) then
      write(*,*) 'cell Green rule: no surface on ray', ray, last
      error stop 'cell Green rule: no surface on ray'
    end if
    if (present(roots)) call ray_root_pass(raw_h, last, ray, roots)
  end subroutine ray_first_integral

  ! Matter ray integrals of mass_radius on the cell rule: results(j,col) = int r**weight_power(col) dr/ds
  ! (A (e+p) + B p + N rho_0) ds over the fluid of ray j, with the prefactors (A, B, N) = prefactor(s,j,col,1:3)
  ! cubic per cell and the EOS at the cubic of the first integral of the solved fields (ray_matter_pieces with the
  ! rest-mass kind). The stored enthalpy lags these fields by the last update, so it is not compared.
  subroutine cell_ray_integrals(prefactor, weight_power, results, s_hi)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use eos_product_quadrature_mod, only: EOS_PRODUCT_MASS
    real(wp), intent(in) :: prefactor(:,:,:,:)
    integer, intent(in) :: weight_power(:)
    real(wp), intent(out) :: results(:,:)
    real(wp), intent(in), optional :: s_hi(:)
    integer, parameter :: np = EOS_PRODUCT_NODES
    real(wp) :: raw_h(SDIV), smooth(4,3*size(weight_power)), pref(3*size(weight_power)), width, t, radius, measure
    real(wp), allocatable :: out_width(:), out_x(:,:,:), out_w(:,:,:,:)
    integer, allocatable :: out_cell(:)
    integer :: n_col, ray, last, n_out, k, cell, i, part, node, col, status
    type(ray_roots) :: roots

    n_col = size(weight_power)
    if (any(shape(prefactor) /= [SDIV,MDIV,n_col,3]) .or. any(shape(results) /= [MDIV,n_col])) &
      error stop 'cell_ray_integrals: shape mismatch'
    if (present(s_hi)) then
      if (size(s_hi) /= MDIV .or. .not. all(ieee_is_finite(s_hi))) error stop 'cell_ray_integrals: invalid upper limits'
    end if
    call prepare_cell_rule()
    call prepare_eos_product_rule(EOS_PRODUCT_MASS, cell_mass_rule, status, &
      gauss_points=EOS_PRODUCT_NODES)
    if (status /= 0) error stop 'cell Green rule: EOS without a usable tail'
    allocate(out_cell(3*SDIV), out_width(3*SDIV), out_x(np,2,3*SDIV), out_w(np,3,2,3*SDIV))
    results = 0._wp
    do ray = 1, MDIV
      if (present(s_hi)) then
        if (s_hi(ray) <= s_gp(1)) cycle
      end if
      call ray_first_integral(ray, .false., r_e, raw_h, last)
      if (present(s_hi)) then
        call ray_matter_pieces(raw_h, last, cell_mass_rule, ray, n_out, out_cell, out_width, out_x, out_w, roots, s_hi(ray))
      else
        call ray_matter_pieces(raw_h, last, cell_mass_rule, ray, n_out, out_cell, out_width, out_x, out_w, roots)
      end if
      cell = 0
      do k = 1, n_out
        if (out_cell(k) /= cell) then
          cell = out_cell(k)
          i = cell_first(cell)
          width = s_gp(cell+1)-s_gp(cell)
          smooth = matmul(cell_cardinal(:,:,cell), reshape(prefactor(i:i+3,ray,:,:), [4,3*n_col]))
        end if
        do part = 1, 2
          do node = 1, np
            if (all(out_w(node,:,part,k) == 0._wp)) cycle
            t = (out_x(node,part,k)-s_gp(cell))/width
            pref = matmul([1._wp,t,t*t,t*t*t], smooth)
            radius = out_x(node,part,k)/(1._wp-out_x(node,part,k))
            do col = 1, n_col
              measure = out_width(k)*radius**weight_power(col)/(1._wp-out_x(node,part,k))**2
              results(ray,col) = results(ray,col)+measure* &
                (pref(col)*out_w(node,1,part,k)+pref(n_col+col)*out_w(node,2,part,k)+pref(2*n_col+col)*out_w(node,3,part,k))
            end do
          end do
        end do
      end do
    end do
  end subroutine cell_ray_integrals

  ! On each piece through the first outward root, return its cell, width, nodes and endpoint-summed EOS weights.
  subroutine ray_matter_pieces(raw_h, last, rule, ray, n_out, out_cell, out_width, out_x, out_w, roots, s_hi)
    real(wp), intent(in) :: raw_h(:)
    integer, intent(in) :: last, ray
    type(eos_product_rule), intent(in) :: rule
    integer, intent(out) :: n_out, out_cell(:)
    real(wp), intent(out) :: out_width(:), out_x(:,:,:), out_w(:,:,:,:)
    type(ray_roots), intent(out) :: roots
    real(wp), intent(in), optional :: s_hi
    real(wp) :: upper

    call ray_root_pass(raw_h, last, ray, roots)
    n_out = 0
    upper = s_gp(last+1)
    if (present(s_hi)) upper = min(upper, s_hi)
    call ray_interval_pieces(roots, rule, ray, 1, last, s_gp(1), upper, n_out, out_cell, out_width, out_x, out_w)
  end subroutine ray_matter_pieces

  ! The nodal bound last can skip a vacuum gap lying wholly inside a cell.
  subroutine ray_root_pass(raw_h, last, ray, roots)
    real(wp), intent(in) :: raw_h(:)
    integer, intent(in) :: last, ray
    type(ray_roots), intent(out) :: roots
    real(wp) :: coeff(4), turning(2), za, zb, width, left_h, right_h, scaled, t
    integer :: n_roots, piece, cell, i, k, node
    logical :: found

    allocate(roots%cell_coeff(4,SDIV-1), roots%piece_z(0:3,SDIV-1), roots%piece_h(0:3,SDIV-1), &
      roots%root_s(3*SDIV), roots%root_slope(3*SDIV), roots%n_pieces(SDIV-1), roots%piece_root(3,SDIV-1))
    associate(cell_coeff => roots%cell_coeff, piece_z => roots%piece_z, piece_h => roots%piece_h, &
              root_s => roots%root_s, root_slope => roots%root_slope, n_pieces => roots%n_pieces, &
              piece_root => roots%piece_root)
    n_roots = 0
    outward: do cell = 1, last
      i = cell_first(cell)
      width = s_gp(cell+1)-s_gp(cell)
      coeff = matmul(cell_cardinal(:,:,cell), raw_h(i:i+3))
      cell_coeff(:,cell) = coeff
      call cubic_turning_points(coeff, turning, k)
      n_pieces(cell) = k+1
      piece_z(0,cell) = 0._wp
      piece_z(1:k,cell) = turning(1:k)
      piece_z(k+1,cell) = 1._wp
      piece_h(0,cell) = raw_h(cell)
      do node = 1, k
        piece_h(node,cell) = dot_product([1._wp,turning(node),turning(node)**2,turning(node)**3], coeff)
      end do
      piece_h(k+1,cell) = raw_h(cell+1)
      piece_root(:,cell) = 0
      do piece = 1, n_pieces(cell)
        za = piece_z(piece-1,cell); zb = piece_z(piece,cell)
        left_h = piece_h(piece-1,cell); right_h = piece_h(piece,cell)
        if (.not. (left_h > 0._wp) .or. right_h > 0._wp) cycle
        if (right_h == 0._wp) then
          t = zb
        else
          call brent_core(sqrt(2._wp), sqrt(2._wp), sqrt(2._wp), 0._wp, scaled, root_residual, &
            relative_tol=8._wp*epsilon(1._wp), found=found)
          if (.not. found) then
            write(*,*) 'cell Green rule: root lost its bracket; call, ray, cell, piece', cell_green_calls, ray, cell, piece
            error stop 'cell Green rule: root lost its bracket'
          end if
          t = za+(zb-za)*max(0._wp,min(1._wp,scaled-1._wp))
        end if
        n_roots = n_roots+1
        root_s(n_roots) = s_gp(cell)+width*t
        root_slope(n_roots) = abs(coeff(2)+t*(2._wp*coeff(3)+3._wp*t*coeff(4)))/width
        piece_root(piece,cell) = n_roots
        roots%last = cell
        exit outward
      end do
    end do outward
    end associate
    if (n_roots == 0) then
      write(*,*) 'cell Green rule: no outward cubic root on ray', ray, last
      error stop 'cell Green rule: no outward cubic root on ray'
    end if
    roots%n_roots = n_roots

  contains

    ! The first integral of the current piece over (left_h - right_h) at its shifted coordinate t in [1, 2].
    subroutine root_residual(t_local, residual)
      real(wp), intent(in) :: t_local
      real(wp), intent(out) :: residual
      real(wp) :: z

      z = za+(t_local-1._wp)*(zb-za)
      residual = dot_product([1._wp,z,z*z,z*z*z], coeff)/(left_h-right_h)
    end subroutine root_residual
  end subroutine ray_root_pass

  ! The wet pieces of the part [s_lo, s_hi] of the cells first_cell..last_cell on a ray (roots of ray_root_pass),
  ! appended after n_out; whole cells give their pieces unchanged. On the wet part of every piece the shared EOS cell products run with the
  ! first integral decreasing along the body's coordinate (a rising piece is reflected, x -> a+b-x). The tail weight
  ! is measured from the piece's own root in the part, else from the nearest root in the direction of decreasing
  ! enthalpy; inward of the first run that is the mirror of the first root through the centre. A piece cut by the
  ! part is dry beyond its own root and wholly wet when that root lies outside the part. ray is for messages only.
  subroutine ray_interval_pieces(roots, rule, ray, first_cell, last_cell, s_lo, s_hi, n_out, out_cell, out_width, out_x, &
      out_w)
    type(ray_roots), intent(in) :: roots
    type(eos_product_rule), intent(in) :: rule
    integer, intent(in) :: ray, first_cell, last_cell
    real(wp), intent(in) :: s_lo, s_hi
    integer, intent(inout) :: n_out, out_cell(:)
    real(wp), intent(inout) :: out_width(:), out_x(:,:,:), out_w(:,:,:,:)
    integer, parameter :: np = EOS_PRODUCT_NODES
    real(wp) :: coeff(4), za, zb, piece_a, piece_b, right, width, surface, slope, left_h, right_h, h_a, h_b
    real(wp) :: x(np,2), w(np,2,size(out_w,2),2), log_h_nodes(np,2)
    integer :: cell, piece, k, node, kind, slot
    logical :: found, reflect, hit
    real(wp) :: cache_input(13)

    if (allocated(radial_products)) then
      if (size(radial_products,2) /= SDIV-1) deallocate(radial_products)
    end if
    if (.not. allocated(radial_products)) allocate(radial_products(2,SDIV-1))
    associate(piece_z => roots%piece_z, piece_h => roots%piece_h, root_s => roots%root_s, &
              root_slope => roots%root_slope, n_pieces => roots%n_pieces, piece_root => roots%piece_root, &
              n_roots => roots%n_roots)
    do cell = first_cell, min(last_cell, roots%last)
      width = s_gp(cell+1)-s_gp(cell)
      coeff = roots%cell_coeff(:,cell)
      do piece = 1, n_pieces(cell)
        za = piece_z(piece-1,cell); zb = piece_z(piece,cell)
        piece_a = s_gp(cell)+width*za
        if (piece == 1) piece_a = s_gp(cell)
        piece_b = s_gp(cell)+width*zb
        if (piece == n_pieces(cell)) piece_b = s_gp(cell+1)
        if (piece_a >= root_s(1)) exit
        reflect = piece_h(piece-1,cell) < piece_h(piece,cell)
        if (reflect) then
          left_h = piece_h(piece,cell); right_h = piece_h(piece-1,cell)
        else
          left_h = piece_h(piece-1,cell); right_h = piece_h(piece,cell)
        end if
        if (.not. (left_h > 0._wp)) cycle
        k = piece_root(piece,cell)
        if (piece_a < s_lo .or. piece_b > s_hi) then
          h_a = piece_h(piece-1,cell); h_b = piece_h(piece,cell)
          if (piece_a < s_lo) then
            piece_a = s_lo
            za = (s_lo-s_gp(cell))/width
            h_a = dot_product([1._wp,za,za*za,za*za*za], coeff)
          end if
          if (piece_b > s_hi) then
            piece_b = s_hi
            zb = (s_hi-s_gp(cell))/width
            h_b = dot_product([1._wp,zb,zb*zb,zb*zb*zb], coeff)
          end if
          if (piece_b <= piece_a) cycle
          if (k /= 0) then
            if (reflect .and. root_s(k) >= piece_b) cycle
            if (.not. reflect .and. root_s(k) <= piece_a) cycle
            if (root_s(k) <= piece_a .or. root_s(k) >= piece_b) k = 0
          end if
          if (reflect) then
            left_h = h_b; right_h = max(h_a, 0._wp)
          else
            left_h = h_a; right_h = max(h_b, 0._wp)
          end if
        end if
        if (k /= 0) then
          surface = root_s(k)
          slope = root_slope(k)
          if (reflect) surface = piece_a+piece_b-surface
          right = surface
          right_h = 0._wp
        else
          right = piece_b
          if (reflect) then
            k = 0
            do node = 1, n_roots
              if (root_s(node) <= piece_a) k = node
            end do
            if (k /= 0) then
              surface = piece_a+piece_b-root_s(k)
              slope = root_slope(k)
            else
              surface = piece_a+piece_b+root_s(1)
              slope = root_slope(1)
            end if
          else
            do node = 1, n_roots
              k = node
              if (root_s(node) >= piece_b) exit
            end do
            if (root_s(k) < piece_b) error stop 'cell Green rule: wet run without an outer root'
            surface = root_s(k)
            slope = root_slope(k)
          end if
        end if
        hit = .false.
        slot = merge(1,2,s_lo == s_gp(cell))
        cache_input = [s_gp(cell:cell+1),piece_a,piece_b,right,surface,slope,left_h,right_h,coeff]
        associate(cached => radial_products(slot,cell))
          if (cached%serial == rule%serial) then
            hit = (cached%reflect .eqv. reflect) .and. all(transfer(cached%input,[0_int64],13) == &
              transfer(cache_input,[0_int64],13))
            if (hit) then
              x = cached%x
              w = cached%w(:,:,:size(out_w,2),:)
            end if
          end if
        end associate
        if (.not. hit) then
          call eos_cell_products(rule, piece_a, piece_b, right, surface, slope, &
            left_h, right_h, piece_model, piece_local_model, x, w, log_h_nodes, found, profile=coeff)
          if (found) then
            associate(cached => radial_products(slot,cell))
              cached%serial = rule%serial
              cached%reflect = reflect
              cached%input = cache_input
              cached%x = x
              cached%w(:,:,:size(out_w,2),:) = w
            end associate
          end if
        else
          found = .true.
        end if
        if (.not. found) then
          write(*,*) 'cell Green rule: EOS knot crossing lost its bracket; call, ray, cell, piece', &
            cell_green_calls, ray, cell, piece
          error stop 'cell Green rule: EOS knot crossing lost its bracket'
        end if
        if (reflect) x = piece_a+piece_b-x
        n_out = n_out+1
        out_cell(n_out) = cell
        out_width(n_out) = piece_b-piece_a
        out_x(:,:,n_out) = x
        do kind = 1, size(out_w,2)
          out_w(:,kind,:,n_out) = w(:,1,kind,:)+w(:,2,kind,:)
        end do
      end do
    end do
    end associate

  contains

    ! The cell cubic seen by eos_cell_products on the current piece: at x (reflected x -> a+b-x on a rising piece)
    ! and at the piece's shifted coordinate t in [1, 2], running from the body's left end.
    real(wp) function piece_model(x_piece)
      real(wp), intent(in) :: x_piece
      real(wp) :: z

      if (reflect) then
        z = ((piece_a+piece_b-x_piece)-s_gp(cell))/width
      else
        z = (x_piece-s_gp(cell))/width
      end if
      piece_model = dot_product([1._wp,z,z*z,z*z*z], coeff)
    end function piece_model

    real(wp) function piece_local_model(t_local)
      real(wp), intent(in) :: t_local
      real(wp) :: z

      if (reflect) then
        z = zb-(t_local-1._wp)*(zb-za)
      else
        z = za+(t_local-1._wp)*(zb-za)
      end if
      piece_local_model = dot_product([1._wp,z,z*z,z*z*z], coeff)
    end function piece_local_model
  end subroutine ray_interval_pieces

  ! The matter of one wet piece of cell (nodes x(:,part), endpoint-summed weights w(:,kind,part) of e+p and p in units
  ! of the piece, width piece_width) into the moments of every route and multipole n_lo..n_hi:
  ! m_in(n,route) += int (r/radius_in)**p (A (e+p) + B p) r dr and m_out(n,route) += int (radius_out/r)**q (...) r dr,
  ! with A, B the cell cubics smooth(:,2 route-1), smooth(:,2 route) of the prefactors over r**2. Without radius_in
  ! and radius_out these are the cell's ends, and a part on the condensation nodes of the whole cell reads the grid
  ! tables of the same expressions. The scalar (route 5, at scalar_mass) takes the Yukawa weights of
  ! cell_kernel_moments in place of the powers.
  subroutine matter_piece_moments(cell, piece_width, x, w, smooth, n_lo, n_hi, m_in, m_out, radius_in, radius_out, &
      scalar_mass)
    integer, intent(in) :: cell, n_lo(CELL_ROUTES), n_hi(CELL_ROUTES)
    real(wp), intent(in) :: piece_width, x(EOS_PRODUCT_NODES,2), w(EOS_PRODUCT_NODES,2,2), smooth(4,2*CELL_ROUTES)
    real(wp), intent(inout) :: m_in(0:LMAX,CELL_ROUTES), m_out(0:LMAX,CELL_ROUTES)
    real(wp), intent(in), optional :: radius_in, radius_out, scalar_mass
    real(wp) :: pref(2*CELL_ROUTES), power_in(0:2*LMAX+1), power_out(0:2*LMAX), wep, wp_, t, radius, kernel
    real(wp) :: ratio_in, ratio_out, width, source, right_radius, left_radius
    real(wp) :: scalar_in(0:LMAX), scalar_out(0:LMAX), slope_in(0:LMAX), slope_out(0:LMAX)
    integer :: part_, node_, route_, n_, k_, p_(0:LMAX,4), q_(0:LMAX,4)
    logical :: tables, whole_cell, scalar_route

    scalar_route = n_hi(CELL_ROUTES) >= n_lo(CELL_ROUTES)
    if (scalar_route .and. .not. present(scalar_mass)) error stop 'matter_piece_moments: scalar route without its mass'
    do route_ = 1, 4
      do n_ = n_lo(route_), n_hi(route_)
        call cell_route_powers(route_, n_, p_(n_,route_), q_(n_,route_))
      end do
    end do
    width = s_gp(cell+1)-s_gp(cell)
    tables = .not. (present(radius_in) .or. present(radius_out))
    right_radius = s_gp(cell+1)/(1._wp-s_gp(cell+1))
    left_radius = s_gp(cell)/(1._wp-s_gp(cell))
    if (present(radius_in)) right_radius = radius_in
    if (present(radius_out)) left_radius = radius_out
    do part_ = 1, 2
      whole_cell = tables .and. part_ == 1 .and. all(x(:,1) == node_x(:,cell))
      do node_ = 1, EOS_PRODUCT_NODES
        wep = w(node_,1,part_)
        wp_ = w(node_,2,part_)
        if (wep == 0._wp .and. wp_ == 0._wp) cycle
        if (whole_cell) then
          pref = matmul(node_monomials(:,node_,cell), smooth)
          kernel = piece_width*node_radius(node_,cell)/node_den(node_,cell)
          power_in = node_in(:,node_,cell)
          power_out = node_out(:,node_,cell)
          if (scalar_route) then
            if (scalar_mass /= scalar_rule_mass) error stop 'matter_piece_moments: scalar tables of another mass'
            scalar_in = scalar_node_in(:,node_,cell)
            scalar_out = scalar_node_out(:,node_,cell)
          end if
        else
          t = (x(node_,part_)-s_gp(cell))/width
          pref = matmul([1._wp,t,t*t,t*t*t], smooth)
          radius = x(node_,part_)/(1._wp-x(node_,part_))
          kernel = piece_width*radius/(1._wp-x(node_,part_))**2
          ratio_in = radius/right_radius
          ratio_out = left_radius/radius
          power_in(0) = 1._wp
          do k_ = 1, ubound(power_in,1)
            power_in(k_) = power_in(k_-1)*ratio_in
          end do
          power_out(0) = 1._wp
          do k_ = 1, ubound(power_out,1)
            power_out(k_) = power_out(k_-1)*ratio_out
          end do
          if (scalar_route) then
            ! Wet pieces lie inside the star, where radius differences are well conditioned.
            call spherical_k_transfer(LMAX, scalar_mass*radius, ratio_in, scalar_mass*(right_radius-radius), &
              scalar_in, slope_in)
            call spherical_i_transfer(LMAX, scalar_mass*left_radius, scalar_mass*radius, ratio_out, &
              scalar_mass*(radius-left_radius), scalar_out, slope_out)
            scalar_in = scalar_in/(slope_in+slope_out)
            scalar_out = scalar_out/(slope_in+slope_out)
          end if
        end if
        do route_ = 1, 4
          source = pref(2*route_-1)*wep+pref(2*route_)*wp_
          do n_ = n_lo(route_), n_hi(route_)
            m_in(n_,route_) = m_in(n_,route_)+kernel*power_in(p_(n_,route_))*source
            m_out(n_,route_) = m_out(n_,route_)+kernel*power_out(q_(n_,route_))*source
          end do
        end do
        if (scalar_route) then
          source = pref(2*CELL_ROUTES-1)*wep+pref(2*CELL_ROUTES)*wp_
          do n_ = n_lo(CELL_ROUTES), n_hi(CELL_ROUTES)
            m_in(n_,CELL_ROUTES) = m_in(n_,CELL_ROUTES)+kernel*scalar_in(n_)*source
            m_out(n_,CELL_ROUTES) = m_out(n_,CELL_ROUTES)+kernel*scalar_out(n_)*source
          end do
        end if
      end do
    end do
  end subroutine matter_piece_moments

end module cell_green_mod
