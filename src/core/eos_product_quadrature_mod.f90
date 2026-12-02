! EOS products on radial cells (eos_cell_products) for the cell Green rule and the surface product quadrature: the
! loaded table's knots, its analytic tail and the enthalpy moments of its rows.
module eos_product_quadrature_mod
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use para_mod, only: enthalpy_min, log_h, log_e, MB, KSCALE, C
  use eos_mod, only: pe_at_h, e_at_h, n0_at_h, tail_gamma, find_cell
  use spectral_hub_mod, only: gauss_legendre, gauss_legendre_refined, legendre_sequence
  use brent_mod, only: brent_core
  use toolkit_mod, only: lagrange_monomials, cubic_turning_points, expm1_safe
  implicit none
  private
  public :: EOS_PRODUCT_NODES, EOS_PRODUCT_RESPONSE, EOS_PRODUCT_NUMBER, EOS_PRODUCT_PRESSURE, EOS_PRODUCT_MASS
  public :: eos_product_rule, prepare_eos_product_rule, eos_cell_products, surface_power_moments

  ! EOS products on a radial cell (eos_cell_products): condensation nodes per part, and the kind sets
  ! (density response, e+p), (number response, e+p), (e+p, p) and (e+p, p, rest-mass density).
  integer, parameter :: EOS_PRODUCT_NODES = 6
  integer, parameter :: product_degree = 6, geometry_panels = 4, geometry_order = 13, enthalpy_order = 12
  integer, parameter :: eos_leaf_degree = enthalpy_order-1, clip_order = (eos_leaf_degree+product_degree+2)/2
  integer, parameter :: EOS_PRODUCT_RESPONSE = 1, EOS_PRODUCT_NUMBER = 2, EOS_PRODUCT_PRESSURE = 3, EOS_PRODUCT_MASS = 4
  ! EOS knots above the floor, radial fallback panel breaks, and the analytic tail at the first knot: the EOS there per
  ! tail kind (density response, e+p, p, rest-mass density). The cell rule also stores table moments in local enthalpy
  ! coordinates for closed-cell monotone pieces. table: the loaded table the rule was built for; serial: its key.
  integer(int64), save :: eos_product_serial = 0
  type eos_product_rule
    integer(int64) :: serial = 0
    integer :: kinds = EOS_PRODUCT_RESPONSE
    real(wp) :: table(3) = -1.0_wp
    real(wp), allocatable :: knots(:), breaks(:)
    real(wp) :: power = 0.0_wp, join(4) = 0.0_wp
    real(wp), allocatable :: gx(:), gw(:)
    real(wp) :: unit_nodes(EOS_PRODUCT_NODES) = 0.0_wp
    real(wp) :: lagrange(EOS_PRODUCT_NODES,EOS_PRODUCT_NODES) = 0.0_wp
    integer :: first_leaf = 0
    real(wp), allocatable :: moment_bounds(:,:), moments(:,:,:), leaf_eos(:,:,:)
    real(wp) :: sample_cardinal(4,4) = 0.0_wp, geometry_x(geometry_order) = 0.0_wp
    real(wp) :: radial_weights(EOS_PRODUCT_NODES+1,geometry_order,geometry_panels) = 0.0_wp
    real(wp) :: clip_x(clip_order) = 0.0_wp, clip_weights(clip_order,0:product_degree) = 0.0_wp
    real(wp) :: projection(0:product_degree,0:product_degree) = 0.0_wp
    real(wp) :: enthalpy_x(enthalpy_order) = 0.0_wp, powers(enthalpy_order,0:product_degree) = 0.0_wp
    real(wp) :: binomial(0:product_degree,0:product_degree) = 0.0_wp
  end type eos_product_rule

  abstract interface
    ! Enthalpy model above the floor on one cell.
    real(wp) function cell_enthalpy_model(x)
      import :: wp
      real(wp), intent(in) :: x
    end function cell_enthalpy_model
  end interface

contains

  ! The values at t of the Lagrange basis whose monomial coefficients lagrange_monomials gives, by Horner.
  pure function cardinal_values(lagrange, t) result(values)
    real(wp), intent(in) :: lagrange(:,:), t
    real(wp) :: values(size(lagrange,2))
    integer :: k

    values = 0._wp
    do k = size(lagrange,1), 1, -1
      values = values*t+lagrange(k,:)
    end do
  end function cardinal_values

  ! integrals(k) = int_0^1 t**k (1-f t)**(q-1) dt on a wet interval below the surface (t inward-to-outward, f its width
  ! over the depth of its inner end), k = 0..ubound, for the tail product rules; zero for an empty interval.
  pure subroutine surface_power_moments(wet, surface, q, integrals)
    real(wp), intent(in) :: wet(2), surface, q
    real(wp), intent(out) :: integrals(0:)
    real(wp) :: depth, fraction, ratio, coefficient, binomial, largest, term
    integer :: j, k, l

    integrals = 0._wp
    if (wet(2) <= wet(1)) return
    depth = surface-wet(1)
    fraction = (wet(2)-wet(1))/depth
    ratio = 1._wp-fraction
    ! A local binomial series up to f = 1/2 avoids the cancellation of the primitives, which lose (1/f)**(k+1).
    if (fraction < 0.5_wp) then
      do j = 0, ubound(integrals,1)
        integrals(j) = 1._wp/real(j+1,wp)
      end do
      coefficient = 1._wp
      do k = 1, 96
        coefficient = coefficient*fraction*(real(k,wp)-q)/real(k,wp)
        largest = 0._wp
        do j = 0, ubound(integrals,1)
          term = coefficient/real(k+j+1,wp)
          integrals(j) = integrals(j)+term
          largest = max(largest, abs(term)/integrals(j))
        end do
        if (largest <= epsilon(1._wp)) exit
      end do
    else
      do j = 0, ubound(integrals,1)
        binomial = 1._wp
        do l = 0, j
          integrals(j) = integrals(j)+binomial*(1._wp-ratio**(q+real(l,wp)))/(q+real(l,wp))
          binomial = -binomial*real(j-l,wp)/real(l+1,wp)
        end do
        integrals(j) = integrals(j)/fraction**(j+1)
      end do
    end if
  end subroutine surface_power_moments

  ! The EOS constants of eos_cell_products for the loaded table; status 0, or 1 without a usable tail or knot table.
  ! A rule already built for the loaded table and these kinds is kept: each rule variable has one set of options.
  ! The rule keeps enthalpy moments, with radial panels at every knot on cells containing stationary points;
  ! gauss_points per panel defaults to four.
  subroutine prepare_eos_product_rule(kinds, rule, status, gauss_points)
    integer, intent(in) :: kinds
    type(eos_product_rule), intent(inout) :: rule
    integer, intent(out) :: status
    integer, intent(in), optional :: gauss_points
    type(eos_product_rule) :: fresh
    real(wp) :: table(3), unused(EOS_PRODUCT_NODES)
    integer :: info, n_gauss

    status = 1
    if (.not. allocated(log_h)) return
    if (size(log_h) < 2 .or. tail_gamma <= 1._wp .or. tail_gamma > 2._wp) return
    table = [real(size(log_h),wp), log_h(1), log_h(size(log_h))]
    status = 0
    if (rule%kinds == kinds .and. all(rule%table == table)) return
    status = 1
    rule = fresh
    rule%knots = exp(log_h)-enthalpy_min
    if (rule%knots(1) <= 0._wp .or. rule%knots(2) <= rule%knots(1)) return
    call eos_product_values(EOS_PRODUCT_MASS, exp(log_h(1)), rule%join(2:4))
    call eos_product_values(EOS_PRODUCT_RESPONSE, exp(log_h(1)), rule%join(1:2))
    if (.not. ieee_is_finite(rule%join(1)) .or. rule%join(1) <= 0._wp) return
    rule%power = 1._wp/(tail_gamma-1._wp)
    rule%kinds = kinds
    rule%breaks = rule%knots
    n_gauss = 4
    if (present(gauss_points)) n_gauss = gauss_points
    allocate(rule%gx(n_gauss), rule%gw(n_gauss))
    call gauss_legendre(size(rule%gx), rule%gx, rule%gw)
    call gauss_legendre(EOS_PRODUCT_NODES, rule%unit_nodes, unused)
    call lagrange_monomials(rule%unit_nodes, rule%lagrange, info)
    if (info /= 0) return
    call prepare_enthalpy_moments(rule,status)
    if (status /= 0) return
    eos_product_serial = eos_product_serial+1
    rule%serial = eos_product_serial
    rule%table = table
  end subroutine prepare_eos_product_rule

  ! Tree nodes own EOS moments in the enthalpy coordinate [-1,1] of their interval.
  subroutine prepare_enthalpy_moments(rule, status)
    type(eos_product_rule), intent(inout) :: rule
    integer, intent(out) :: status
    integer :: leaf, parent, n_leaves, n_kinds, row, n, degree, panel, g, k
    real(wp) :: join_e, pressure, energy, cut, scaled, bounds(2), z, t, unused, basis
    real(wp) :: eos_projection(enthalpy_order,0:eos_leaf_degree), legendre_coeff(0:eos_leaf_degree,0:eos_leaf_degree)
    real(wp) :: values(enthalpy_order,3), delta(enthalpy_order,3), series(0:eos_leaf_degree,3)
    real(wp) :: enthalpy_w(enthalpy_order), geometry_w(geometry_order), clip_w(clip_order)
    real(wp) :: leaf_moments(0:product_degree,3)
    real(wp), parameter :: sample_nodes(4) = [0._wp,1._wp/3._wp,2._wp/3._wp,1._wp]
    logical :: found

    status = 1
    ! The inverse pressure and number-density interpolants use the same energy rows as e(H).
    ! Their tail match may extend into the first table interval when the printed energy is lower.
    if (rule%kinds == EOS_PRODUCT_RESPONSE .or. rule%kinds == EOS_PRODUCT_NUMBER) then
      call pe_at_h(enthalpy_min+rule%knots(1), pressure, join_e)
      if (join_e > exp(log_e(1))) then
        row = find_cell(log_e,log(join_e))
        bounds = rule%knots(row:row+1)
        energy = join_e
        call brent_core(sqrt(2._wp),sqrt(2._wp),sqrt(2._wp),0._wp,scaled,join_residual, &
          relative_tol=epsilon(1._wp),found=found)
        if (.not. found) return
        cut = bounds(1)+(scaled-1._wp)*(bounds(2)-bounds(1))
        if (cut > bounds(1) .and. cut < bounds(2)) &
          rule%breaks = [rule%knots(:row),cut,rule%knots(row+1:)]
      end if
    end if

    call gauss_legendre_refined(enthalpy_order,rule%enthalpy_x,enthalpy_w)
    call gauss_legendre_refined(clip_order,rule%clip_x,clip_w)
    call gauss_legendre_refined(geometry_order,rule%geometry_x,geometry_w)
    do degree = 0, product_degree
      rule%powers(:,degree) = enthalpy_w*(2._wp*rule%enthalpy_x-1._wp)**degree
      rule%clip_weights(:,degree) = clip_w*(2._wp*rule%clip_x-1._wp)**degree
    end do
    ! The six cardinals and Q = prod_n (t-x_n) on the condensation interval, weighted at the geometry nodes.
    do panel = 1, geometry_panels
      do g = 1, geometry_order
        t = (real(panel-1,wp)+rule%geometry_x(g))/geometry_panels
        rule%radial_weights(:,g,panel) = geometry_w(g)*[cardinal_values(rule%lagrange,t),product(t-rule%unit_nodes)]
      end do
    end do
    call lagrange_monomials(sample_nodes,rule%sample_cardinal,status)
    if (status /= 0) return
    rule%binomial(0,0) = 1._wp
    do n = 1, product_degree
      rule%binomial(n,0) = 1._wp
      rule%binomial(n,n) = 1._wp
      do degree = 1, n-1
        rule%binomial(n,degree) = rule%binomial(n-1,degree-1)+rule%binomial(n-1,degree)
      end do
    end do
    legendre_coeff = 0._wp
    legendre_coeff(0,0) = 1._wp
    legendre_coeff(1,1) = 1._wp
    do n = 2, eos_leaf_degree
      legendre_coeff(1:n,n) = (2*n-1)*legendre_coeff(0:n-1,n-1)/n
      legendre_coeff(0:n-2,n) = legendre_coeff(0:n-2,n)-(n-1)*legendre_coeff(0:n-2,n-2)/n
    end do

    do degree = 0, product_degree
      rule%projection(degree,:) = real(2*degree+1,wp)*legendre_coeff(0:product_degree,degree)
    end do
    do g = 1, enthalpy_order
      z = 2._wp*rule%enthalpy_x(g)-1._wp
      do degree = 0, eos_leaf_degree
        call legendre_sequence(degree,z,basis,unused)
        eos_projection(g,degree) = real(2*degree+1,wp)*enthalpy_w(g)*basis
      end do
    end do
    n_leaves = size(rule%breaks)-1
    n_kinds = merge(3,2,rule%kinds == EOS_PRODUCT_MASS)
    rule%first_leaf = 1
    do while (rule%first_leaf < n_leaves)
      rule%first_leaf = 2*rule%first_leaf
    end do
    n = 2*rule%first_leaf-1
    allocate(rule%moment_bounds(2,n),rule%moments(0:product_degree,n_kinds,n), &
      rule%leaf_eos(0:eos_leaf_degree,n_kinds,n_leaves))
    rule%moment_bounds = rule%breaks(size(rule%breaks))
    rule%moments = 0._wp
    ! Sample each EOS interval once (as a row beyond the table). The same nodes give its moments and a local
    ! interpolating polynomial.
    do leaf = 1, n_leaves
      n = rule%first_leaf+leaf-1
      rule%moment_bounds(:,n) = rule%breaks(leaf:leaf+1)
      call gauss_enthalpy_moments(rule,size(rule%breaks),rule%moment_bounds(:,n),leaf_moments(:,:n_kinds), &
        values(:,:n_kinds))
      rule%moments(:,:,n) = leaf_moments(:,:n_kinds)
      do k = 1, n_kinds
        delta(:,k) = values(:,k)-values(1,k)
        series(:,k) = matmul(delta(:,k),eos_projection)
        series(0,k) = series(0,k)+values(1,k)
        rule%leaf_eos(:,k,leaf) = matmul(legendre_coeff,series(:,k))
      end do
    end do
    do parent = rule%first_leaf-1, 1, -1
      leaf = 2*parent
      rule%moment_bounds(:,parent) = [rule%moment_bounds(1,leaf),rule%moment_bounds(2,leaf+1)]
      do n = leaf, leaf+1
        call add_rebased_moments(rule%binomial,rule%moment_bounds(:,n),rule%moment_bounds(:,parent), &
          rule%moments(:,:,n),rule%moments(:,:,parent))
      end do
    end do

  contains

    subroutine join_residual(t, residual)
      real(wp), intent(in) :: t
      real(wp), intent(out) :: residual

      if (t <= 1._wp) then
        residual = exp(log_e(row))/energy-1._wp
      else if (t >= 2._wp) then
        residual = exp(log_e(row+1))/energy-1._wp
      else
        residual = e_at_h(enthalpy_min+bounds(1)+(t-1._wp)*(bounds(2)-bounds(1)))/energy-1._wp
      end if
    end subroutine join_residual
  end subroutine prepare_enthalpy_moments

  ! Complete table intervals come from the tree; only the two intersected intervals are sampled.
  subroutine eos_range_moments(rule, bounds, moments)
    type(eos_product_rule), intent(in) :: rule
    real(wp), intent(in) :: bounds(2)
    real(wp), intent(out) :: moments(0:,:)
    real(wp) :: clip(2), partial(0:product_degree,size(moments,2))
    integer :: first, last, l, r, end_row
    ! The last lower end's row, shared by the next upper end along a ray: a find_cell hint, checked against the knots,
    ! so it never changes a result.
    integer, save :: row = 1

    end_row = size(rule%breaks)
    last = find_cell(rule%breaks,bounds(2),row)
    first = find_cell(rule%breaks,bounds(1),last)
    row = first
    if (bounds(1) >= rule%breaks(end_row)) first = end_row
    if (bounds(2) >= rule%breaks(end_row)) last = end_row
    if (first == last) then
      call gauss_enthalpy_moments(rule,first,bounds,moments)
      return
    end if
    moments = 0._wp
    clip = [bounds(1),rule%breaks(first+1)]
    call gauss_enthalpy_moments(rule,first,clip,partial)
    call add_rebased_moments(rule%binomial,clip,bounds,partial,moments)
    clip = [rule%breaks(last),bounds(2)]
    call gauss_enthalpy_moments(rule,last,clip,partial)
    call add_rebased_moments(rule%binomial,clip,bounds,partial,moments)
    l = rule%first_leaf+first
    r = rule%first_leaf+last-2
    do while (l <= r)
      if (mod(l,2) == 1) then
        call add_rebased_moments(rule%binomial,rule%moment_bounds(:,l),bounds,rule%moments(:,:,l),moments)
        l = l+1
      end if
      if (mod(r,2) == 0) then
        call add_rebased_moments(rule%binomial,rule%moment_bounds(:,r),bounds,rule%moments(:,:,r),moments)
        r = r-1
      end if
      l = l/2
      r = r/2
    end do
  end subroutine eos_range_moments

  ! A clipped interval lies in one EOS row. Its cached polynomial and the moment weight
  ! have degree at most eos_leaf_degree+product_degree, integrated by clip_order nodes. A row beyond the table (every
  ! row while the rule is built) samples the EOS at the enthalpy nodes; values returns those samples.
  subroutine gauss_enthalpy_moments(rule, row, bounds, moments, values)
    type(eos_product_rule), intent(in) :: rule
    integer, intent(in) :: row
    real(wp), intent(in) :: bounds(2)
    real(wp), intent(out) :: moments(0:,:)
    real(wp), intent(out), optional :: values(:,:)
    real(wp) :: width, scale, z(clip_order), value(clip_order), start, span, samples(enthalpy_order,size(moments,2))
    integer :: j, kind, g

    moments = 0._wp
    width = bounds(2)-bounds(1)
    if (width <= 0._wp) return
    if (row < size(rule%breaks)) then
      scale = 2._wp/(rule%breaks(row+1)-rule%breaks(row))
      start = (bounds(1)-rule%breaks(row))*scale-1._wp
      span = width*scale
      z = start+span*rule%clip_x
      do kind = 1, size(moments,2)
        value = rule%leaf_eos(eos_leaf_degree,kind,row)
        do j = eos_leaf_degree-1, 0, -1
          value = value*z+rule%leaf_eos(j,kind,row)
        end do
        moments(:,kind) = width*matmul(value,rule%clip_weights)
      end do
    else
      ! Beyond the last table knot use the EOS's existing extrapolation.
      do g = 1, enthalpy_order
        call eos_product_values(rule%kinds,enthalpy_min+(bounds(1)+width*rule%enthalpy_x(g)),samples(g,:))
      end do
      moments = width*matmul(transpose(rule%powers),samples)
      if (present(values)) values = samples
    end if
  end subroutine gauss_enthalpy_moments

  ! With z_parent = shift + scale*z_child, translate the small local moments before summing.
  pure subroutine add_rebased_moments(binomial, child, parent, moments, total)
    real(wp), intent(in) :: binomial(0:,0:), child(2), parent(2), moments(0:,:)
    real(wp), intent(inout) :: total(0:,:)
    real(wp) :: shift, scale, span, shift_pow(0:product_degree), scale_pow(0:product_degree)
    integer :: j, k

    if (child(2) <= child(1)) return
    span = parent(2)-parent(1)
    shift = ((child(1)-parent(1))-(parent(2)-child(2)))/span
    scale = (child(2)-child(1))/span
    shift_pow(0) = 1._wp
    scale_pow(0) = 1._wp
    do j = 1, product_degree
      shift_pow(j) = shift*shift_pow(j-1)
      scale_pow(j) = scale*scale_pow(j-1)
    end do
    do j = 0, product_degree
      do k = 0, j
        total(j,:) = total(j,:)+((binomial(j,k)*shift_pow(j-k))*scale_pow(k))*moments(k,:)
      end do
    end do
  end subroutine add_rebased_moments

  subroutine eos_product_values(kinds, value, scalar)
    integer, intent(in) :: kinds
    real(wp), intent(in) :: value
    real(wp), intent(out) :: scalar(:)
    real(wp) :: p, e, response

    select case (kinds)
    case (EOS_PRODUCT_NUMBER)
      call pe_at_h(value,p,e,number_response=response)
      response = response*(MB*C*C*KSCALE)*exp(value)
      scalar = [response,e+p]
    case (EOS_PRODUCT_PRESSURE)
      call pe_at_h(value,p,e)
      scalar = [e+p,p]
    case (EOS_PRODUCT_MASS)
      call pe_at_h(value,p,e)
      scalar = [e+p,p,n0_at_h(value)*MB*KSCALE*C*C]
    case default
      call pe_at_h(value,p,e,density_response=response)
      scalar = [response,e+p]
    end select
  end subroutine eos_product_values

  ! Products of the EOS kind pair on the fluid part [left, right] of the cell [left, cell_right]. model(x) is the
  ! enthalpy above the floor, decreasing from left_h at left to right_h at right (zero when right is the surface), and
  ! local_model(t) the same function of the shifted cell coordinate t = 1+(x-left)/(cell_right-left). Gauss panels
  ! break at the EOS knots and are condensed on the Lagrange basis of EOS_PRODUCT_NODES nodes (part 1); below the first
  ! knot the analytic tail uses the (surface-x)**(Q-1) moments of surface_power_moments, Q = q for the response, q+1
  ! for e+p and q+2 for p (part 2). sum_n w(n,e,kind,part) f(x(n,part)) integrates hat_e f times the kind over the part
  ! in units of the cell width, hat_1 = 1 at left and hat_2 = 1 at cell_right; log_h is the enthalpy model at x.
  ! found: present, a knot crossing without a bracket returns found = .false. instead of stopping.
  recursive subroutine eos_cell_products(rule, left, cell_right, right, surface, slope_at_surface, left_h, right_h, &
      model, local_model, x, w, log_h, found, profile)
    type(eos_product_rule), intent(in) :: rule
    real(wp), intent(in) :: left, cell_right, right, surface, slope_at_surface, left_h, right_h
    procedure(cell_enthalpy_model) :: model, local_model
    real(wp), intent(out) :: x(:,:), w(:,:,:,:), log_h(:,:)
    logical, intent(out), optional :: found
    integer, parameter :: np = EOS_PRODUCT_NODES
    real(wp), intent(in), optional :: profile(4)
    real(wp) :: width, panel_left, panel_right, knot, scaled_cut, xg, value, scalar(size(w,3))
    real(wp) :: coeff(4), turning(2), vertex, end_slope
    integer :: turns
    logical :: stationary
    real(wp), allocatable :: point_x(:), point_w(:,:,:)
    integer :: k, points, node, panels, kinds_n

    x = 0._wp; w = 0._wp; log_h = 0._wp
    if (present(found)) found = .true.
    width = cell_right-left
    kinds_n = size(w,3)
    if (allocated(rule%moments)) then
      if (left_h <= rule%knots(1)) then
        call tail_products(left, right)
        return
      end if
      ! The optional polynomial covers the entire native cell, even for a clipped or reflected piece.
      if (present(profile)) then
        coeff = profile
      else
        coeff = matmul(rule%sample_cardinal, [left_h,model(left+width/3._wp), &
          model(cell_right-width/3._wp),model(cell_right)])
      end if
      call cubic_turning_points(coeff,turning,turns)
      end_slope = coeff(2)+2._wp*coeff(3)+3._wp*coeff(4)
      stationary = turns > 0 .or. coeff(2) == 0._wp .or. end_slope == 0._wp
      if (coeff(4) /= 0._wp .and. coeff(3)**2 == 3._wp*coeff(4)*coeff(2)) then
        vertex = -coeff(3)/(3._wp*coeff(4))
        stationary = stationary .or. (vertex > 0._wp .and. vertex < 1._wp)
      end if
      if (.not. stationary) then
        panel_right = right
        if (right_h < rule%knots(1)) then
          if (.not. locate_knot(rule%knots(1))) return
          panel_right = max(left,min(right,left+(scaled_cut-1._wp)*width))
        end if
        call condense_enthalpy_products(panel_right,left_h,max(right_h,rule%knots(1)))
        if (right_h < rule%knots(1)) call tail_products(panel_right,right)
        return
      end if
    end if

    allocate(point_x(64), point_w(2,kinds_n,64))
    points = 0
    panels = 0
    panel_left = left
    ! Above the tail, each EOS knot in the cell starts a new Gauss panel.
    k = find_cell(rule%breaks, left_h)
    if (left_h > rule%breaks(size(rule%breaks))) k = size(rule%breaks)
    if (rule%breaks(k) >= left_h) k = k-1
    do while (k >= 1)
      if (rule%breaks(k) <= right_h) exit
      if (.not. locate_knot(rule%breaks(k))) return
      panel_right = max(panel_left, min(right, left+(scaled_cut-1._wp)*width))
      call add_crust_panel(panel_left, panel_right)
      panel_left = panel_right
      k = k-1
    end do
    if (right_h < rule%knots(1)) then
      call crust_products(left, panel_left)
      call tail_products(panel_left, right)
    else
      call add_crust_panel(panel_left, right)
      call crust_products(left, right)
    end if

  contains

    ! Project the derivative of the radial primitive on Legendre degrees 0..6 in enthalpy.
    ! By orthogonality the same contraction projects the EOS measure on those degrees and
    ! integrates that projection against the original radial hat times the condensation basis.
    recursive subroutine condense_enthalpy_products(b, h_a, h_b)
      real(wp), intent(in) :: b, h_a, h_b
      real(wp) :: bounds(2), moments(0:product_degree,kinds_n), projection(0:product_degree,kinds_n)
      real(wp) :: start, finish, step, span, u, scale
      real(wp) :: polynomials(geometry_order,0:product_degree), z(geometry_order)
      real(wp) :: scalar(geometry_order,kinds_n), cardinals(np+1,kinds_n)
      integer :: panel, g, j, n, kind

      if (b <= left) return
      x(:,1) = left+(b-left)*rule%unit_nodes
      do n = 1, np
        log_h(n,1) = enthalpy_min+model(x(n,1))
      end do
      step = (b-left)/geometry_panels
      scale = (b-left)/width
      cardinals = 0._wp
      bounds(1) = h_a
      do panel = 1, geometry_panels
        start = left+(panel-1)*step
        finish = left+panel*step
        ! A rounded empty panel has zero radial measure and leaves the enthalpy bounds unchanged.
        if (finish == start) cycle
        bounds(2) = bounds(1)
        bounds(1) = h_b
        if (panel < geometry_panels .and. finish < b) bounds(1) = model(finish)
        span = bounds(2)-bounds(1)
        ! Two roundings of the same cubic (4 terms each) differ by up to 8 eps of its value: such a reversal is flat.
        if (span < 0._wp .and. -span <= 8._wp*epsilon(1._wp)*maxval(abs(bounds))) then
          bounds(1) = bounds(2)
          span = 0._wp
        end if
        if (.not. (span >= 0._wp)) then
          if (.not. present(found)) error stop 'EOS cell product rule: nonmonotone enthalpy panel'
          found = .false.
          return
        end if

        if (span > 0._wp) then
          call eos_range_moments(rule,bounds,moments)
          projection = matmul(rule%projection,moments)/span
          do g = 1, geometry_order
            z(g) = 2._wp*((model(start+(finish-start)*rule%geometry_x(g))-bounds(1))/span)-1._wp
          end do
        else
          ! A panel narrower than the enthalpy's rounding (equal end values): the EOS is constant on it.
          projection = 0._wp
          call eos_product_values(rule%kinds,enthalpy_min+bounds(1),projection(0,:))
          z = 0._wp
        end if
        polynomials(:,0) = 1._wp
        polynomials(:,1) = z
        do j = 2, product_degree
          polynomials(:,j) = (real(2*j-1,wp)/j)*z*polynomials(:,j-1)-(real(j-1,wp)/j)*polynomials(:,j-2)
        end do
        scalar = matmul(polynomials,projection)
        u = (finish-start)/width
        cardinals = cardinals+u*matmul(rule%radial_weights(:,:,panel),scalar)
      end do
      ! The native right hat is scale*t on [left, b], and t L_n = x_n L_n + c_n Q with c_n the t**5 coefficient of L_n.
      do kind = 1, kinds_n
        w(:,2,kind,1) = scale*(rule%unit_nodes*cardinals(:np,kind)+rule%lagrange(np,:)*cardinals(np+1,kind))
        w(:,1,kind,1) = cardinals(:np,kind)-w(:,2,kind,1)
      end do
    end subroutine condense_enthalpy_products

    ! scaled_cut where the piece crosses level; .false. only when found is present and the bracket was lost.
    recursive logical function locate_knot(level) result(located)
      real(wp), intent(in) :: level

      knot = level
      call brent_core(sqrt(2._wp), sqrt(2._wp), sqrt(2._wp), 0._wp, scaled_cut, knot_residual, &
        relative_tol=8._wp*epsilon(1._wp), found=found)
      located = .true.
      if (present(found)) located = found
    end function locate_knot

    recursive subroutine knot_residual(t, residual)
      real(wp), intent(in) :: t
      real(wp), intent(out) :: residual
      ! Work in the local cell coordinate to keep Brent's abscissas distinct as the bracket shrinks.
      residual = (local_model(t)-knot)/(left_h-right_h)
    end subroutine knot_residual

    recursive subroutine add_crust_panel(a, b)
      real(wp), intent(in) :: a, b
      real(wp) :: t

      if (b <= a) return
      panels = panels+1
      do node = 1, size(rule%gx)
        xg = a+(b-a)*rule%gx(node)
        value = enthalpy_min+model(xg)
        t = (xg-left)/width
        call eos_product_values(rule%kinds,value,scalar)
        call record_point((b-a)/width*rule%gw(node)*[1._wp-t,t],scalar)
      end do
    end subroutine add_crust_panel

    subroutine record_point(hat_weights, scalars)
      real(wp), intent(in) :: hat_weights(2), scalars(:)
      integer :: kind_
      real(wp), allocatable :: grown_x(:), grown_w(:,:,:)

      if (points == size(point_x)) then
        allocate(grown_x(2*points), grown_w(2,kinds_n,2*points))
        grown_x(:points) = point_x; grown_w(:,:,:points) = point_w
        call move_alloc(grown_x, point_x); call move_alloc(grown_w, point_w)
      end if
      points = points+1
      point_x(points) = xg
      do kind_ = 1, kinds_n
        point_w(:,kind_,points) = hat_weights*scalars(kind_)
      end do
    end subroutine record_point

    ! Part 1 on [a, b]: the recorded knot-panel points condensed onto the Lagrange basis of the unit nodes.
    recursive subroutine crust_products(a, b)
      real(wp), intent(in) :: a, b
      real(wp) :: t, basis(np)
      integer :: g, n

      if (b <= a) return
      x(:,1) = a+(b-a)*rule%unit_nodes
      do n = 1, np
        log_h(n,1) = enthalpy_min+model(x(n,1))
      end do
      ! One panel of the condensation nodes' own Gauss rule condenses to itself.
      if (panels == 1 .and. size(rule%gx) == np) then
        do n = 1, np
          w(n,:,:,1) = point_w(:,:,n)
        end do
        return
      end if
      do g = 1, points
        t = (point_x(g)-a)/(b-a)
        basis = cardinal_values(rule%lagrange,t)
        do n = 1, np
          w(n,:,:,1) = w(n,:,:,1)+point_w(:,:,g)*basis(n)
        end do
      end do
    end subroutine crust_products

    ! Part 2, the tail on [a, b]: w_kind = P_kind d**(Q-1) with P_kind interpolated at the unit nodes.
    recursive subroutine tail_products(a, b)
      real(wp), intent(in) :: a, b
      real(wp) :: hat0(2), hat1(2), exponent, mu_k(0:np), depth_a, regular
      integer :: n, kind, endpoint
      integer, parameter :: exponent_offset(4) = [0, 1, 2, 1]
      ! Tail kinds of each kind set: 1 response (Q = q), 2 e+p (q+1), 3 p (q+2), 4 rest-mass density (q+1).
      integer, parameter :: tail_kinds(3,4) = reshape([1, 2, 0, 1, 2, 0, 2, 3, 0, 2, 3, 4], [3, 4])

      if (b <= a) return
      x(:,2) = a+(b-a)*rule%unit_nodes
      do n = 1, np
        log_h(n,2) = enthalpy_min+model(x(n,2))
      end do
      depth_a = surface-a
      hat0 = [cell_right-a, a-left]/width
      hat1 = (b-a)/width*[-1._wp, 1._wp]
      do kind = 1, kinds_n
        exponent = rule%power+real(exponent_offset(tail_kinds(kind,rule%kinds)),wp)
        call surface_power_moments([a,b], surface, exponent, mu_k)
        do n = 1, np
          regular = tail_prefactor(x(n,2), tail_kinds(kind,rule%kinds))
          do endpoint = 1, 2
            w(n,endpoint,kind,2) = (b-a)/width*depth_a**(exponent-1._wp)*regular* &
              sum(rule%lagrange(:,n)*(hat0(endpoint)*mu_k(0:np-1)+hat1(endpoint)*mu_k(1:np)))
          end do
        end do
      end do
    end subroutine tail_products

    ! The regular quotient of the tail kind (1 response, 2 e+p, 3 p, 4 rest-mass density) over d**(Q-1), normalised by the EOS at the join;
    ! it extends to the dry endpoint with the surface slope.
    recursive real(wp) function tail_prefactor(x_tail, tail_kind) result(prefactor)
      real(wp), intent(in) :: x_tail
      integer, intent(in) :: tail_kind
      real(wp) :: depth, response_scale

      depth = 0._wp
      response_scale = slope_at_surface
      if (abs(surface-x_tail) > 8._wp*spacing(surface)) then
        depth = model(x_tail)
        response_scale = expm1_safe(depth)/(surface-x_tail)
      end if
      select case (tail_kind)
      case (2)
        prefactor = rule%join(2)*exp(depth-rule%knots(1))*(response_scale/expm1_safe(rule%knots(1)))**rule%power
      case (3)
        prefactor = rule%join(3)*(response_scale/expm1_safe(rule%knots(1)))**(rule%power+1._wp)
      case (4)
        prefactor = rule%join(4)*(response_scale/expm1_safe(rule%knots(1)))**rule%power
      case default
        prefactor = rule%join(1)*exp(2._wp*(depth-rule%knots(1)))* &
          (response_scale/expm1_safe(rule%knots(1)))**(rule%power-1._wp)
      end select
    end function tail_prefactor
  end subroutine eos_cell_products

end module eos_product_quadrature_mod
