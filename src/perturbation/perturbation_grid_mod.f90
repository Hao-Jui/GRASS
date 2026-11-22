module perturbation_grid_mod
  ! Grid, derivative matrices, field jets, band solve and surface-fitted quadrature shared by the neutral and QNM solvers.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE
  use spectral_hub_mod, only: gauss_legendre, barycentric_diff_matrices
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use regrid_mod, only: regrid_fields
  use toolkit_mod, only: integrate_profiles
  use lapack_interfaces_mod, only: dgbtrf, dgbtrs, dgbmv, dgbcon, zgetrf, zgetrs, zgemm, dlacn2, dgesv
  implicit none
  private
  public :: stationary_grid, prepare_stationary_grid, angular_derivative_matrices, field_jets, &
    solve_band_system, solve_block_system, subtract_block_product, block_row, block_sample_factor, surface_fitted_quadrature, &
    uniform_background_enthalpy, surface_density_moments, surface_power_moments, perturbation_radial_nodes, &
    surface_product_set, SURFACE_PRODUCT_NODES

  type stationary_grid
    real(wp), allocatable :: r(:), mu(:)
  end type stationary_grid

  ! Product quadrature of the corrected surface moments R_i[f] = f_i + <f>_i - sum_d kernel(d) f_(i+d)
  ! (records/qnm/il_surface_package_design.md): support nodes first..last per ray, the kernel (hat moments of the
  ! cardinals of interp), and per cell i and part p (1 above the Gamma-tail join, 2 the tail) nodes x(:,p,i,ray) with
  ! weights w(n,e,kind,p,i,ray), endpoint e (1 node i, 2 node i+1), kind 1 the moment's response and 2 e+p, so that
  ! <w_kind G>_i is the sum of w G(x) over cells i-1 and i (exact for G of degree < SURFACE_PRODUCT_NODES).
  integer, parameter :: SURFACE_PRODUCT_NODES = 6
  type surface_product_set
    integer, allocatable :: first(:), last(:)
    real(wp) :: kernel(-6:4) = 0._wp
    real(wp), allocatable :: x(:,:,:,:), w(:,:,:,:,:,:)
  end type surface_product_set

  ! One block row of a complex block-tridiagonal operator: diagonal, sub-diagonal and super-diagonal blocks;
  ! after factor_block_tridiagonal the factored Schur diagonal block, the sub-diagonal block and
  ! diagonal^-1 times the super-diagonal block.
  type block_row
    complex(wp), allocatable :: diagonal(:,:), lower(:,:), upper(:,:)
    integer, allocatable :: pivots(:)
  end type block_row

  integer, parameter :: unfactored = -2
  type block_sample_factor
    private
    integer :: info = unfactored
    type(block_row), allocatable :: original(:)
  end type block_sample_factor

contains

  ! Surface-fitted quadrature of the uniformly rotating fluid: on each ray mu(j) the surface s_*
  ! where the first integral reaches enthalpy_min, Gauss-Legendre nodes x(i,j) = s_* gx(i) for
  ! i <= size(s) and the surface node x(size(s)+1,j) = s_*; interpolated background jets q, EOS state
  ! at the first-integral enthalpy (log_enthalpy, bounded below by the surface) and volume weights
  ! (northern half, azimuth included).
  subroutine surface_fitted_quadrature(s, mu, wm, potentials, x, q, e, p, cs2, volume, log_enthalpy, density_response)
    use para_mod, only: r_e, Omega_e, enthalpy_min
    use toolkit_mod, only: interp
    use brent_mod, only: brent_core
    use eos_mod, only: pe_at_h, p_at_e_dual
    use ad_mod, only: dual, dual_var
    real(wp), intent(in) :: s(:), mu(:), wm(:), potentials(:,:,:,:)
    real(wp), allocatable, intent(out) :: x(:,:), q(:,:,:,:), e(:,:), p(:,:), cs2(:,:), volume(:,:)
    real(wp), allocatable, intent(out), optional :: log_enthalpy(:,:)
    real(wp), allocatable, intent(out), optional :: density_response(:,:)
    type(dual) :: p_dual
    real(wp), allocatable :: gx(:), gw(:)
    real(wp) :: s_surface, rr, log_h, guess
    integer :: ns, nm, i, j, a, b, last_fluid

    ns = size(s)
    nm = size(mu)
    allocate(gx(ns), gw(ns), x(ns+1,nm), q(4,6,ns+1,nm), e(ns+1,nm), p(ns+1,nm), cs2(ns+1,nm), volume(ns,nm))
    if (present(log_enthalpy)) allocate(log_enthalpy(ns+1,nm))
    if (present(density_response)) allocate(density_response(ns+1,nm))
    call gauss_legendre(ns, gx, gw)
    do j = 1, nm
      last_fluid = 1
      do i = 2, ns
        call surface_enthalpy(s(i), log_h)
        if (log_h <= 0._wp) exit
        last_fluid = i
      end do
      guess = 0.5_wp*(s(last_fluid)+s(min(last_fluid+1, ns)))
      call brent_core(guess, 1.01_wp, 1.01_wp, 1.e-12_wp, s_surface, surface_enthalpy)
      do i = 1, ns+1
        x(i,j) = s_surface
        if (i <= ns) x(i,j) = s_surface*gx(i)
        rr = r_e*x(i,j)/(1._wp-x(i,j))
        do a = 1, 4
          do b = 1, 6
            call interp(s, potentials(a,b,:,j), ns, x(i,j), q(a,b,i,j))
          end do
        end do
        log_h = max(enthalpy_min, uniform_background_enthalpy(rr, mu(j), q(:,1,i,j)))
        if (i == ns+1) log_h = enthalpy_min
        if (present(log_enthalpy)) log_enthalpy(i,j) = log_h
        if (present(density_response)) then
          call pe_at_h(log_h, p(i,j), e(i,j), density_response=density_response(i,j))
        else
          call pe_at_h(log_h, p(i,j), e(i,j))
        end if
        p_dual = p_at_e_dual(dual_var(e(i,j)))
        cs2(i,j) = p_dual%der
        if (i <= ns) volume(i,j) = 2._wp*acos(-1._wp)*exp(q(1,1,i,j)+2._wp*q(3,1,i,j))*rr**2* &
          r_e/(1._wp-x(i,j))**2*s_surface*gw(i)*wm(j)
      end do
    end do
  contains
    subroutine surface_enthalpy(x, fx)
      real(wp), intent(in) :: x
      real(wp), intent(out) :: fx
      real(wp) :: v(4), rr, norm_u
      integer :: a

      do a = 1, 4
        call interp(s, potentials(a,1,:,j), ns, x, v(a))
      end do
      rr = r_e*x/(1._wp-x)
      norm_u = exp(v(1)+v(2))-rr**2*(1._wp-mu(j)**2)*exp(v(1)-v(2))*(Omega_e-v(4))**2
      fx = -1._wp
      if (norm_u > 0._wp) fx = uniform_background_enthalpy(rr, mu(j), v)-enthalpy_min
    end subroutine surface_enthalpy
  end subroutine surface_fitted_quadrature

  real(wp) function uniform_background_enthalpy(r, mu, potential, velocity_squared) result(h)
    use para_mod, only: h_center, gama, rho, Omega_e
    use spin_updates_mod, only: barotropic_enthalpy
    real(wp), intent(in) :: r, mu, potential(4)
    real(wp), intent(out), optional :: velocity_squared
    real(wp) :: velocity_sq

    velocity_sq = (Omega_e-potential(4))**2*r*r*(1._wp-mu*mu)*exp(-2._wp*potential(2))
    if (present(velocity_squared)) velocity_squared = velocity_sq
    h = barotropic_enthalpy(h_center, gama(1,1)+rho(1,1)-potential(1)-potential(2), velocity_sq)
  end function uniform_background_enthalpy

  ! Deposit the EOS density response on native linear endpoint functions. The displacement closure uses h*n/cs2
  ! and IL uses (e+p)/cs2. They coincide in the analytic tail and use their own nodal values in the bulk.
  ! products: the product quadrature of the corrected moments on the support (surface_product_set); the moments
  ! themselves are unchanged.
  subroutine surface_density_moments(s, mu, potentials, cutoff, nodal_response, moments, status, number_form, products)
    use para_mod, only: r_e, enthalpy_min, log_h, MB, C, KSCALE
    use eos_mod, only: pe_at_h, tail_gamma, pchip_slopes, hermite_eval, hermite_eval_dual, find_cell
    use ad_mod, only: dual, dual_var
    use toolkit_mod, only: expm1_safe, interp
    use brent_mod, only: brent_core
    real(wp), intent(in) :: s(:), mu(:), potentials(:,:,:), cutoff(:), nodal_response(:,:)
    real(wp), allocatable, intent(out) :: moments(:,:)
    integer, intent(out) :: status
    logical, intent(in), optional :: number_form
    type(surface_product_set), intent(out), optional :: products
    integer, parameter :: quadrature_order = 4, np = SURFACE_PRODUCT_NODES
    real(wp) :: gx(quadrature_order), gw(quadrature_order), spacing_s, surface, join_response, power
    real(wp) :: h(size(s)), slopes(size(s)), fit_floor, slope_at_surface, knot
    real(wp) :: left, right, panel_left, panel_right, left_h, right_h, width, scaled_cut
    real(wp) :: radial_weight, eos_weight, blend, cell(2), sample(2), taper_at, prefactor(2), panel_prefactor(2)
    real(wp) :: x, value, response, p, e, velocity_squared, join_enthalpy
    real(wp) :: unit_nodes(np), unit_weights(np), lagrange(np,np), vandermonde(np,np), panel_values(3,quadrature_order)
    real(wp), allocatable :: knots(:), point_x(:), point_w(:,:,:)

    type(dual) :: h_at_surface
    logical :: number_density, product_cell
    integer :: ns, nm, ray, i, last, guard, k, node, points, info, pivots(np)

    status = NEUTRAL_BAD_INPUT
    ns = size(s); nm = size(mu)
    if (ns < 5 .or. nm < 1 .or. size(cutoff) /= nm) return
    if (any(shape(nodal_response) /= [ns,nm]) .or. any(shape(potentials) /= [4,ns,nm])) return
    if (.not. all(ieee_is_finite(s)) .or. .not. all(ieee_is_finite(cutoff))) return
    if (.not. all(ieee_is_finite(potentials))) return
    if (.not. all(ieee_is_finite(mu)) .or. any(abs(mu) >= 1._wp)) return
    if (.not. all(ieee_is_finite(nodal_response)) .or. any(nodal_response < 0._wp)) return
    if (.not. ieee_is_finite(r_e) .or. r_e <= 0._wp) return
    if (s(1) < 0._wp .or. s(ns) > 1._wp .or. any(s(2:) <= s(:ns-1))) return
    spacing_s = (s(ns)-s(1))/real(ns-1,wp)
    if (maxval(abs(s(2:)-s(:ns-1)-spacing_s)) > 16._wp*epsilon(spacing_s)) return
    if (any(cutoff <= s(3)) .or. any(cutoff >= s(ns-1))) return
    if (.not. allocated(log_h)) return

    if (size(log_h) < 2 .or. tail_gamma <= 1._wp .or. tail_gamma > 2._wp) return
    knots = exp(log_h)-enthalpy_min
    if (knots(1) <= 0._wp .or. knots(2) <= knots(1)) return
    call pe_at_h(exp(log_h(1)), p, e, density_response=join_response)
    if (.not. ieee_is_finite(join_response) .or. join_response <= 0._wp) return
    join_enthalpy = e+p
    power = 1._wp/(tail_gamma-1._wp)
    number_density = .false.
    if (present(number_form)) number_density = number_form
    call gauss_legendre(quadrature_order, gx, gw)
    allocate(moments(ns,nm))
    moments = 0._wp
    if (present(products)) then
      allocate(products%first(nm), products%last(nm), products%x(np,2,ns,nm), products%w(np,2,2,2,ns,nm))
      products%first = 0; products%last = -1; products%x = 0._wp; products%w = 0._wp
      call product_kernel()
      ! Monomial coefficients of the Lagrange basis on the unit Gauss nodes: lagrange(k+1,n) multiplies t**k in L_n.
      call gauss_legendre(np, unit_nodes, unit_weights)
      lagrange = 0._wp
      do node = 1, np
        lagrange(node,node) = 1._wp
        do k = 0, np-1
          vandermonde(node,k+1) = unit_nodes(node)**k
        end do
      end do
      call dgesv(np, np, vandermonde, np, pivots, lagrange, np, info)
      if (info /= 0) return
      allocate(point_x(64), point_w(2,2,64))
    end if

    do ray = 1, nm
      surface = cutoff(ray)
      last = find_cell(s, surface)
      guard = last+2
      if (s(guard) >= 1._wp) return
      do i = 1, guard
        x = r_e*s(i)/(1._wp-s(i))
        h(i) = uniform_background_enthalpy(x, mu(ray), potentials(:,i,ray), velocity_squared)
        if (.not. ieee_is_finite(velocity_squared) .or. velocity_squared >= 1._wp) return
      end do
      if (.not. all(ieee_is_finite(h(:guard)))) return
      call pchip_slopes(s(:guard), h(:guard), guard, slopes(:guard))
      call hermite_eval_dual(s(:guard), h(:guard), slopes(:guard), last, dual_var(surface), h_at_surface)
      fit_floor = h_at_surface%val
      slope_at_surface = -h_at_surface%der
      if (.not. ieee_is_finite(slope_at_surface) .or. slope_at_surface <= 0._wp) return
      h(:guard) = h(:guard)-fit_floor
      if (present(products)) then
        ! Support: from 7 nodes above the last node above the tail join to 6 nodes past the cut cell.
        node = last
        do k = last, 1, -1
          node = k
          if (h(k) >= knots(1)) exit
        end do
        products%first(ray) = max(2, node-7)
        products%last(ray) = min(ns-1, last+6)
      end if
      do i = 1, last
        left = s(i)
        right = min(s(i+1),surface)
        if (right <= left) exit
        width = s(i+1)-left
        left_h = h(i)
        right_h = 0._wp
        if (right < surface) right_h = h(i+1)
        radial_weight = smoothstep((2._wp*spacing_s-(surface-s(i+1)))/spacing_s)
        taper_at = (knots(2)-right_h)/(knots(2)-knots(1))
        eos_weight = smoothstep(taper_at)
        blend = radial_weight+eos_weight*(1._wp-radial_weight)
        cell = 0.5_wp*nodal_response(i:i+1,ray)
        product_cell = .false.
        if (present(products)) product_cell = i >= products%first(ray)-1
        if (blend > 0._wp .or. product_cell) then
          if (right_h < 0._wp .or. left_h <= right_h) return
          sample = 0._wp
          points = 0
          panel_left = left
          ! Above the tail, each EOS knot in the cell starts a new Gauss panel.
          k = find_cell(knots, left_h)
          if (left_h > knots(size(knots))) k = size(knots)
          if (knots(k) >= left_h) k = k-1
          do while (k >= 1)
            knot = knots(k)
            if (knot <= right_h) exit
            call brent_core(sqrt(2._wp), sqrt(2._wp), sqrt(2._wp), 0._wp, scaled_cut, knot_residual, &
              relative_tol=8._wp*epsilon(1._wp))
            panel_right = max(panel_left, min(right, left+(scaled_cut-1._wp)*width))
            call add_crust_panel(panel_left, panel_right)
            panel_left = panel_right
            k = k-1
          end do
          if (right_h < knots(1)) then
            prefactor = [tail_prefactor(left),tail_prefactor(s(i+1))]
            panel_prefactor = prefactor(1)+(prefactor(2)-prefactor(1))*([panel_left,right]-left)/width
            call surface_power_moments([left,s(i+1)], [panel_left,right], surface, power, panel_prefactor, cell)
            sample = sample+cell
            if (product_cell) then
              call crust_products(left, panel_left)
              call tail_products(panel_left, right)
            end if
          else
            call add_crust_panel(panel_left, right)
            if (product_cell) call crust_products(left, right)
          end if
          cell = (1._wp-blend)*0.5_wp*nodal_response(i:i+1,ray)+blend*sample
          ! A product-only cell keeps its nodal moment.
          if (blend <= 0._wp) cell = 0.5_wp*nodal_response(i:i+1,ray)
        end if
        moments(i:i+1,ray) = moments(i:i+1,ray)+cell
      end do
    end do
    if (.not. all(ieee_is_finite(moments))) return
    status = NEUTRAL_OK

  contains

    pure real(wp) function smoothstep(t) result(weight)
      real(wp), intent(in) :: t
      real(wp) :: z
      z = min(1._wp,max(0._wp,t))
      weight = z*z*(3._wp-2._wp*z)
    end function smoothstep

    subroutine knot_residual(t, residual)
      real(wp), intent(in) :: t
      real(wp), intent(out) :: residual
      ! Work in the local cell coordinate to keep Brent's abscissas distinct as the bracket shrinks.
      residual = (hermite_eval([1._wp,2._wp],h(i:i+1),width*slopes(i:i+1),1,t)-knot)/(left_h-right_h)
    end subroutine knot_residual

    subroutine add_crust_panel(a, b)
      real(wp), intent(in) :: a, b
      real(wp) :: t

      if (b <= a) return
      do node = 1, quadrature_order
        x = a+(b-a)*gx(node)
        value = enthalpy_min+hermite_eval(s,h,slopes,i,x)
        if (number_density) then
          call pe_at_h(value, p, e, number_response=response)
          response = response*(MB*C*C*KSCALE)*exp(value)
        else
          call pe_at_h(value, p, e, density_response=response)
        end if
        t = (x-left)/width
        sample = sample+(b-a)/width*gw(node)*response*[1._wp-t,t]
        panel_values(:,node) = [x, response, e+p]
      end do
      if (.not. product_cell) return
      do node = 1, quadrature_order
        x = panel_values(1,node)
        t = (x-left)/width
        call record_point((b-a)/width*gw(node)*[1._wp-t,t], panel_values(2:3,node))
      end do
    end subroutine add_crust_panel

    subroutine record_point(hat_weights, scalars)
      real(wp), intent(in) :: hat_weights(2), scalars(2)
      real(wp), allocatable :: grown_x(:), grown_w(:,:,:)

      if (points == size(point_x)) then
        allocate(grown_x(2*points), grown_w(2,2,2*points))
        grown_x(:points) = point_x; grown_w(:,:,:points) = point_w
        call move_alloc(grown_x, point_x); call move_alloc(grown_w, point_w)
      end if
      points = points+1
      point_x(points) = x
      point_w(:,1,points) = hat_weights*scalars(1)
      point_w(:,2,points) = hat_weights*scalars(2)
    end subroutine record_point

    ! Part 1 of cell i on [a, b]: the recorded knot-panel points condensed onto the Lagrange basis of six nodes.
    subroutine crust_products(a, b)
      real(wp), intent(in) :: a, b
      real(wp) :: t, basis
      integer :: g, n, power_index

      if (b <= a) return
      products%x(:,1,i,ray) = a+(b-a)*unit_nodes
      do g = 1, points
        t = (point_x(g)-a)/(b-a)
        do n = 1, np
          basis = 0._wp
          do power_index = np, 1, -1
            basis = basis*t+lagrange(power_index,n)
          end do
          products%w(n,:,:,1,i,ray) = products%w(n,:,:,1,i,ray)+point_w(:,:,g)*basis
        end do
      end do
    end subroutine crust_products

    ! Part 2 of cell i, the tail on [a, b]: w_kind = P_kind d**(Q-1), Q = q (response) or q+1 (e+p), with P_kind
    ! interpolated at six nodes and the moments of d**(Q-1) t**k of surface_power_moments.
    subroutine tail_products(a, b)
      real(wp), intent(in) :: a, b
      real(wp) :: hat0(2), hat1(2), exponent, mu_k(0:np), unused(2), depth_a, regular
      integer :: n, kind, endpoint

      if (b <= a) return
      products%x(:,2,i,ray) = a+(b-a)*unit_nodes
      depth_a = surface-a
      hat0 = [s(i+1)-a, a-left]/width
      hat1 = (b-a)/width*[-1._wp, 1._wp]
      do kind = 1, 2
        exponent = power+real(kind-1,wp)
        call surface_power_moments([left,s(i+1)], [a,b], surface, exponent, [1._wp,1._wp], unused, integrals=mu_k)
        do n = 1, np
          regular = tail_prefactor(products%x(n,2,i,ray), enthalpy_density=kind == 2)
          do endpoint = 1, 2
            products%w(n,endpoint,kind,2,i,ray) = (b-a)/width*depth_a**(exponent-1._wp)*regular* &
              sum(lagrange(:,n)*(hat0(endpoint)*mu_k(0:np-1)+hat1(endpoint)*mu_k(1:np)))
          end do
        end do
      end do
    end subroutine tail_products

    ! kernel(d): hat moment of the cardinal of node d of interp (window n-5..n+3 about the nearest node n).
    subroutine product_kernel()
      real(wp) :: nodes(-8:8), unit(-8:8), kx(8), kw(8), y, cardinal
      integer :: d, piece, g

      nodes = [(real(g,wp), g = -8, 8)]
      call gauss_legendre(8, kx, kw)
      products%kernel = 0._wp
      do d = -6, 4
        unit = 0._wp; unit(d) = 1._wp
        do piece = 0, 3
          do g = 1, 8
            y = -1._wp+0.5_wp*(real(piece,wp)+kx(g))
            call interp(nodes, unit, 17, y, cardinal)
            products%kernel(d) = products%kernel(d)+0.5_wp*kw(g)*(1._wp-abs(y))*cardinal
          end do
        end do
      end do
    end subroutine product_kernel

    ! enthalpy_density: e+p over d**power instead of the response over d**(power-1).
    real(wp) function tail_prefactor(x_tail, enthalpy_density) result(prefactor)
      real(wp), intent(in) :: x_tail
      logical, intent(in), optional :: enthalpy_density
      real(wp) :: depth, response_scale

      depth = 0._wp
      response_scale = slope_at_surface
      if (abs(surface-x_tail) > 8._wp*spacing(surface)) then
        depth = hermite_eval(s,h,slopes,i,x_tail)
        response_scale = expm1_safe(depth)/(surface-x_tail)
      end if
      if (present(enthalpy_density)) then
        if (enthalpy_density) then
          prefactor = join_enthalpy*exp(depth-knots(1))*(response_scale/expm1_safe(knots(1)))**power
          return
        end if
      end if
      ! The regular quotient extends to the dry endpoint. Normalize by the EOS response at the join.
      prefactor = join_response*exp(2._wp*(depth-knots(1)))*(response_scale/expm1_safe(knots(1)))**(power-1._wp)
    end function tail_prefactor
  end subroutine surface_density_moments

  ! On a clipped interval integrate d**(q-1) times the two native hats and a linear prefactor, divided by native h.
  ! integrals(k) = int_0^1 t**k (1-f t)**(q-1) dt on the wet interval (t inward-to-outward, f its width over the depth
  ! of its inner end), k = 0..ubound, for product rules.
  pure subroutine surface_power_moments(cell, wet, surface, q, prefactor, moment, integrals)
    real(wp), intent(in) :: cell(2), wet(2), surface, q, prefactor(2)
    real(wp), intent(out) :: moment(2)
    real(wp), intent(out), optional :: integrals(0:)
    real(wp) :: width, depth, fraction, ratio, integral(0:2), primitive(0:2), coefficient, terms(0:2)
    real(wp) :: hat(2), change(2), prefactor_change, binomial, largest, term
    integer :: j, k, l

    moment = 0._wp
    if (present(integrals)) integrals = 0._wp
    if (wet(2) <= wet(1)) return
    width = cell(2)-cell(1)
    depth = surface-wet(1)
    fraction = (wet(2)-wet(1))/depth
    ratio = 1._wp-fraction
    ! t runs inward-to-outward on the wet interval. A local binomial series avoids subtracting nearly equal
    ! primitive values for a thin panel far from the surface.
    if (fraction < 0.25_wp) then
      integral = [1._wp,0.5_wp,1._wp/3._wp]
      coefficient = 1._wp
      do k = 1, 48
        coefficient = coefficient*fraction*(real(k,wp)-q)/real(k,wp)
        terms = coefficient/[real(k+1,wp),real(k+2,wp),real(k+3,wp)]
        integral = integral+terms
        if (maxval(abs(terms)) <= epsilon(1._wp)*maxval(abs(integral))) exit
      end do
    else
      do j = 0, 2
        primitive(j) = (1._wp-ratio**(q+real(j,wp)))/(q+real(j,wp))
      end do
      integral(0) = primitive(0)/fraction
      integral(1) = (primitive(0)-primitive(1))/fraction**2
      integral(2) = (primitive(0)-2._wp*primitive(1)+primitive(2))/fraction**3
    end if
    hat = [cell(2)-wet(1),wet(1)-cell(1)]/width
    change = (wet(2)-wet(1))/width*[-1._wp,1._wp]
    prefactor_change = prefactor(2)-prefactor(1)
    moment = (wet(2)-wet(1))/width*depth**(q-1._wp)* &
      (hat*(prefactor(1)*integral(0)+prefactor_change*integral(1))+ &
      change*(prefactor(1)*integral(1)+prefactor_change*integral(2)))
    if (.not. present(integrals)) return
    ! The same two routes, the series up to f = 1/2: the primitives lose (1/f)**(k+1) to cancellation.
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

  ! Radial nodes of the perturbation solvers: every background_refinement-th node of the background s_gp.
  integer function perturbation_radial_nodes() result(n_s)
    use para_mod, only: SDIV, background_refinement

    if (background_refinement < 1) error stop 'background_refinement must be at least 1'
    if (mod(SDIV-1, background_refinement) /= 0) error stop 'SDIV-1 must be a multiple of background_refinement'
    n_s = (SDIV-1)/background_refinement+1
  end function perturbation_radial_nodes

  ! n_s perturbation nodes s = s_gp(1::background_refinement); with refinement the background jets are taken on
  ! the background nodes and injected, the derivative matrices act on the perturbation nodes.
  subroutine prepare_stationary_grid(m_mode, n_s, n_mu, s, result, wm, ws, identity, &
      Dr, Drr, Dt, Dtt, Dt0, Dtt0, radial_scale, potentials, radial_reach, band, static_boundary)
    use para_mod, only: SDIV, MDIV, s_gp, background_mu => mu, r_e, gama, rho, alpha, ww, background_refinement
    integer, intent(in) :: m_mode, n_s, n_mu
    ! Keep the base fused 1-mu**2 evaluation; reusing its rounded square changes mode bytes.
    class(stationary_grid), volatile, intent(inout) :: result
    real(wp), allocatable, intent(out) :: s(:), wm(:), ws(:), identity(:,:)
    real(wp), allocatable, intent(out) :: Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:), Dt0(:,:), Dtt0(:,:)
    real(wp), allocatable, intent(out) :: radial_scale(:), potentials(:,:,:,:)
    integer, intent(out) :: radial_reach, band
    real(wp), allocatable :: gx(:), gw(:), old_fields(:,:,:), background(:,:,:), jets(:,:,:)
    real(wp), allocatable :: fine_identity(:,:), fine_Dr(:,:), fine_Drr(:,:), fine_scale(:), fine_background(:,:,:)
    logical, intent(in), optional :: static_boundary
    integer :: i, ii, field, last_i, stride, n_fine

    stride = background_refinement
    if (stride < 1) error stop 'background_refinement must be at least 1'
    n_fine = 1+(n_s-1)*stride
    if (n_fine > SDIV) error stop 'prepare_stationary_grid: perturbation grid exceeds the background grid'
    allocate(s(n_s), gx(2*n_mu), gw(2*n_mu), wm(n_mu), ws(n_s), identity(n_s,n_s), &
      Dr(n_s,n_s), Drr(n_s,n_s), Dt(n_mu,n_mu), Dtt(n_mu,n_mu), &
      Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu), radial_scale(n_s))
    s = s_gp(1:n_fine:stride)
    allocate(result%r(n_s), result%mu(n_mu))
    result%r = r_e*s/(1._wp-s)
    call gauss_legendre(2*n_mu, gx, gw)
    result%mu = 2._wp*gx(n_mu+1:)-1._wp
    wm = 2._wp*gw(n_mu+1:)
    call angular_derivative_matrices(result, m_mode, 0, Dt0, Dtt0, Dt, Dtt)
    call radial_derivative_matrices(s, stride, identity, Dr, Drr, radial_scale)
    call integrate_profiles(s, identity, ws)
    radial_reach = 0
    last_i = n_s-1
    if (present(static_boundary)) then
      if (static_boundary) last_i = n_s
    end if
    do ii = 2, last_i
      do i = 2, last_i
        if (Dr(i,ii) /= 0._wp .or. Drr(i,ii) /= 0._wp) radial_reach = max(radial_reach, abs(i-ii))
      end do
    end do
    band = 2*((radial_reach+1)*n_mu-1)+1
    allocate(old_fields(4,SDIV,MDIV))
    old_fields(1,:,:) = gama
    old_fields(2,:,:) = rho
    old_fields(3,:,:) = alpha
    old_fields(4,:,:) = ww
    call regrid_fields(old_fields, s_gp, background_mu, s, result%mu, 2, background)
    allocate(potentials(4,6,n_s,n_mu))
    if (stride == 1) then
      do field = 1, 4
        call field_jets(background(field,:,:), Dr, Drr, Dt0, Dtt0, jets)
        potentials(field,:,:,:) = jets
      end do
    else
      allocate(fine_identity(n_fine,n_fine), fine_Dr(n_fine,n_fine), fine_Drr(n_fine,n_fine), fine_scale(n_fine))
      call radial_derivative_matrices(s_gp(:n_fine), 1, fine_identity, fine_Dr, fine_Drr, fine_scale)
      deallocate(fine_identity)
      call regrid_fields(old_fields, s_gp, background_mu, s_gp(:n_fine), result%mu, 2, fine_background)
      do field = 1, 4
        call field_jets(fine_background(field,:,:), fine_Dr, fine_Drr, Dt0, Dtt0, jets)
        potentials(field,:,:,:) = jets(:,1:n_fine:stride,:)
        potentials(field,1,:,:) = background(field,:,:)
      end do
    end if
    deallocate(old_fields)
  end subroutine prepare_stationary_grid

  ! Matrices of d/dr and d2/dr2 on node values at the uniform nodes s, spaced stride*DS, and ds/dr.
  subroutine radial_derivative_matrices(s, stride, identity, Dr, Drr, radial_scale)
    use para_mod, only: r_e
    real(wp), intent(in) :: s(:)
    integer, intent(in) :: stride
    real(wp), intent(out) :: identity(:,:), Dr(:,:), Drr(:,:), radial_scale(:)
    integer :: i, n_s

    n_s = size(s)
    identity = 0._wp
    do i = 1, n_s
      identity(i,i) = 1._wp
    end do
    do i = 1, n_s
      call deriv_s_and_ss_1d(identity(:,i), Dr(:,i), Drr(:,i))
    end do
    ! deriv_s_and_ss_1d differences on the background spacing DS.
    if (stride > 1) then
      Dr = Dr/real(stride, wp)
      Drr = Drr/real(stride, wp)**2
    end if
    do i = 1, n_s
      radial_scale(i) = (1._wp-s(i))**2/r_e
      Drr(i,:) = radial_scale(i)**2*Drr(i,:)-2._wp*(1._wp-s(i))**3/r_e**2*Dr(i,:)
      Dr(i,:) = radial_scale(i)*Dr(i,:)
    end do
  end subroutine radial_derivative_matrices

  ! theta-derivative matrices on the grid's mu nodes for sin^exponent(theta) mu^parity G(mu^2) (Dt, Dtt)
  ! and for G(mu^2) (Dt0, Dtt0).
  subroutine angular_derivative_matrices(grid, exponent, parity, Dt0, Dtt0, Dt, Dtt)
    ! Volatile (which forbids intent(in)) keeps the base fused 1-mu**2 evaluation; reusing its rounded
    ! square changes mode bytes.
    class(stationary_grid), volatile, intent(inout) :: grid
    integer, intent(in) :: exponent, parity
    real(wp), intent(out) :: Dt0(:,:), Dtt0(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable :: Dz(:,:), Dzz(:,:)
    real(wp) :: sn, theta_factor
    integer :: j, k, n_mu

    if (exponent < 0 .or. parity < 0 .or. parity > 1) error stop 'angular_derivative_matrices: invalid power'
    n_mu = size(grid%mu)
    allocate(Dz(n_mu,n_mu), Dzz(n_mu,n_mu))
    call barycentric_diff_matrices(grid%mu**2, Dz, Dzz)
    do j = 1, n_mu
      sn = sqrt(1._wp-grid%mu(j)**2)
      Dt0(j,:) = -2._wp*sn*grid%mu(j)*Dz(j,:)
      Dtt0(j,:) = 4._wp*sn**2*grid%mu(j)**2*Dzz(j,:)+ &
        (2._wp-4._wp*grid%mu(j)**2)*Dz(j,:)
      Dt(j,:) = Dt0(j,:)
      Dtt(j,:) = Dtt0(j,:)
      if (parity == 1) then
        ! (mu G)' = mu G'-sn G and (mu G)'' = mu G''-2 sn G'-mu G on node values mu G.
        Dt(j,:) = grid%mu(j)*Dt0(j,:)/grid%mu
        Dtt(j,:) = (grid%mu(j)*Dtt0(j,:)-2._wp*sn*Dt0(j,:))/grid%mu
        Dt(j,j) = Dt(j,j)-sn/grid%mu(j)
        Dtt(j,j) = Dtt(j,j)-1._wp
      end if
      Dtt(j,:) = Dtt(j,:)+2._wp*exponent*grid%mu(j)/sn*Dt(j,:)
      Dt(j,j) = Dt(j,j)+exponent*grid%mu(j)/sn
      Dtt(j,j) = Dtt(j,j)+exponent*(exponent-1)*grid%mu(j)**2/sn**2-exponent
      do k = 1, n_mu
        theta_factor = (sn/sqrt(1._wp-grid%mu(k)**2))**exponent
        Dt(j,k) = Dt(j,k)*theta_factor
        Dtt(j,k) = Dtt(j,k)*theta_factor
      end do
    end do
  end subroutine angular_derivative_matrices

  subroutine solve_band_system(matrix, row_scale, band, rhs, metric_residual, status, factorizations, rcond, &
      min_rcond)
    real(wp), intent(inout) :: matrix(:,:), rhs(:,:)
    real(wp), intent(in) :: row_scale(:)
    integer, intent(in) :: band
    real(wp), intent(out) :: metric_residual
    integer, intent(out) :: status, factorizations
    real(wp), intent(out), optional :: rcond
    real(wp), intent(in), optional :: min_rcond
    real(wp), allocatable :: factors(:,:), original_rhs(:,:), work(:)
    integer, allocatable :: piv(:), iwork(:)
    real(wp) :: rhs_norm, anorm
    integer :: n, nt, k, row, col, info

    factorizations = 0
    metric_residual = huge(1._wp)
    if (present(rcond)) rcond = 0._wp
    n = size(matrix,2); nt = size(rhs,2)
    allocate(factors(3*band+1,n), piv(n))
    status = NEUTRAL_LINEAR_FAILURE
    if (.not. all(ieee_is_finite(matrix)) .or. .not. all(ieee_is_finite(rhs))) return
    do row = 1, n
      if (row_scale(row) <= tiny(1._wp)) return
      rhs(row,:) = rhs(row,:)/row_scale(row)
    end do
    do col = 1, n
      do row = max(1, col-band), min(n, col+band)
        matrix(band+1+row-col,col) = matrix(band+1+row-col,col)/row_scale(row)
      end do
    end do
    factors = 0._wp
    factors(band+1:,:) = matrix
    call dgbtrf(n, n, band, band, factors, 3*band+1, piv, info)
    factorizations = 1
    if (info /= 0) return
    if (present(rcond)) then
      allocate(work(3*n), iwork(n))
      anorm = maxval(sum(abs(matrix),dim=1))
      call dgbcon('1', n, band, band, factors, 3*band+1, piv, anorm, rcond, work, iwork, info)
      if (info /= 0 .or. .not. ieee_is_finite(rcond)) return
      if (rcond < 64._wp*epsilon(1._wp)) return
      if (present(min_rcond)) then
        if (rcond < min_rcond) return
      end if
    end if
    original_rhs = rhs
    rhs_norm = norm2(original_rhs)
    call dgbtrs('N', n, band, band, nt, factors, 3*band+1, piv, rhs, n, info)
    if (info /= 0 .or. .not. all(ieee_is_finite(rhs))) return
    do k = 1, nt
      call dgbmv('N', n, n, band, band, 1._wp, matrix, 2*band+1, rhs(:,k), 1, -1._wp, original_rhs(:,k), 1)
    end do
    metric_residual = norm2(original_rhs)/max(rhs_norm, tiny(1._wp))
    status = NEUTRAL_OK
  end subroutine solve_band_system

  ! Row-scaled solve of the complex block-tridiagonal system rows (partition block_first: first unknown of each
  ! block, last entry N+1; row_scale per complex row) for all right-hand sides, with the refusals, residual norm
  ! and meaning of rcond of solve_band_system on the real 2N embedding (1-norm from block column sums, LAPACK's
  ! estimator dlacn2 on block solves in place of dgbcon). rows is overwritten by its factors.
  ! A sample_factor is paired with the same rows, partition and row scales across unchecked RHS batches.
  ! skip_rcond returns -1 for an unestimated condition. LU and solved-RHS checks still apply.
  subroutine solve_block_system(rows, block_first, row_scale, rhs, metric_residual, status, factorizations, &
      rcond, min_rcond, skip_rcond, sample_factor, skip_residual)
    type(block_row), intent(inout) :: rows(:)
    integer, intent(in) :: block_first(:)
    real(wp), intent(in) :: row_scale(:)
    complex(wp), intent(inout) :: rhs(:,:)
    real(wp), intent(out) :: metric_residual
    integer, intent(out) :: status, factorizations
    real(wp), intent(out), optional :: rcond
    real(wp), intent(in), optional :: min_rcond
    logical, intent(in), optional :: skip_rcond
    type(block_sample_factor), intent(inout), target, optional :: sample_factor
    logical, intent(in), optional :: skip_residual
    complex(wp), parameter :: one = (1._wp, 0._wp)
    type(block_sample_factor), target :: local_factor
    type(block_sample_factor), pointer :: factor
    complex(wp), allocatable :: solution(:,:), original_rhs(:,:)
    real(wp), allocatable :: work(:), estimate_vector(:), column_sums(:)
    integer, allocatable :: signs(:)
    real(wp) :: rhs_norm, anorm, inverse_norm
    integer :: n, nb, b, first, last, row, kase, isave(3)
    logical :: estimate_condition, compute_residual

    factorizations = 0
    metric_residual = huge(1._wp)
    compute_residual = .true.
    if (present(skip_residual)) compute_residual = .not. skip_residual
    if (present(rcond)) rcond = 0._wp
    estimate_condition = present(rcond)
    if (present(skip_rcond)) then
      if (skip_rcond) then
        estimate_condition = .false.
        if (present(rcond)) rcond = -1._wp
      end if
    end if
    n = size(rhs,1); nb = size(rows)
    status = NEUTRAL_LINEAR_FAILURE
    factor => local_factor
    if (present(sample_factor)) then
      factor => sample_factor
      if (factor%info /= unfactored) then
        if (estimate_condition) return
        if (compute_residual .and. .not. allocated(factor%original)) return
      end if
    end if
    if (nb < 1 .or. size(block_first) /= nb+1 .or. size(row_scale) /= n) return
    if (block_first(1) /= 1 .or. block_first(nb+1) /= n+1) return
    if (.not. all(ieee_is_finite(real(rhs, wp))) .or. .not. all(ieee_is_finite(aimag(rhs)))) return
    if (any(row_scale <= tiny(1._wp))) return
    if (factor%info == unfactored) then
      do b = 1, nb
        if (.not. finite_block(rows(b)%diagonal)) return
        if (b > 1) then
          if (.not. finite_block(rows(b)%lower)) return
        end if
        if (b < nb) then
          if (.not. finite_block(rows(b)%upper)) return
        end if
      end do
    end if
    do row = 1, n
      rhs(row,:) = rhs(row,:)/row_scale(row)
    end do
    if (factor%info == unfactored) then
      if (compute_residual) allocate(factor%original(nb))
      if (estimate_condition) then
        allocate(column_sums(n))
        column_sums = 0._wp
      end if
      do b = 1, nb
        first = block_first(b); last = block_first(b+1)-1
        do row = first, last
          rows(b)%diagonal(row-first+1,:) = rows(b)%diagonal(row-first+1,:)/row_scale(row)
          if (b > 1) rows(b)%lower(row-first+1,:) = rows(b)%lower(row-first+1,:)/row_scale(row)
          if (b < nb) rows(b)%upper(row-first+1,:) = rows(b)%upper(row-first+1,:)/row_scale(row)
        end do
        if (estimate_condition) then
          column_sums(first:last) = column_sums(first:last)+sum(abs(real(rows(b)%diagonal, wp))+ &
            abs(aimag(rows(b)%diagonal)), dim=1)
          if (b > 1) column_sums(block_first(b-1):first-1) = column_sums(block_first(b-1):first-1)+ &
            sum(abs(real(rows(b)%lower, wp))+abs(aimag(rows(b)%lower)), dim=1)
          if (b < nb) column_sums(last+1:block_first(b+2)-1) = column_sums(last+1:block_first(b+2)-1)+ &
            sum(abs(real(rows(b)%upper, wp))+abs(aimag(rows(b)%upper)), dim=1)
        end if
        ! Unfactored copies for the residual; factorisation leaves the sub-diagonal blocks intact.
        if (compute_residual) then
          factor%original(b)%diagonal = rows(b)%diagonal
          if (b < nb) factor%original(b)%upper = rows(b)%upper
        end if
      end do
      call factor_block_tridiagonal(rows, block_first, factor%info)
      if (factor%info < 0) return
      factorizations = 1
    end if
    if (factor%info /= 0) return
    if (estimate_condition) then
      allocate(solution(n,1), work(2*n), estimate_vector(2*n), signs(2*n))
      anorm = maxval(column_sums)
      inverse_norm = 0._wp; kase = 0
      do
        call dlacn2(2*n, estimate_vector, work, signs, inverse_norm, kase, isave)
        if (kase == 0) exit
        solution(:,1) = cmplx(work(1::2), work(2::2), wp)
        call apply_block_inverse(rows, block_first, solution, kase == 2)
        work(1::2) = real(solution(:,1), wp); work(2::2) = aimag(solution(:,1))
      end do
      if (inverse_norm /= 0._wp) rcond = (1._wp/inverse_norm)/anorm
      if (.not. ieee_is_finite(rcond)) return
      if (rcond < 0._wp) return
      if (rcond < 64._wp*epsilon(1._wp)) return
      if (present(min_rcond)) then
        if (rcond < min_rcond) return
      end if
    end if
    if (compute_residual) then
      original_rhs = rhs
      rhs_norm = norm2([norm2(real(original_rhs, wp)), norm2(aimag(original_rhs))])
    end if
    call apply_block_inverse(rows, block_first, rhs, .false.)
    if (.not. all(ieee_is_finite(real(rhs, wp))) .or. .not. all(ieee_is_finite(aimag(rhs)))) return
    status = NEUTRAL_OK
    if (.not. compute_residual) return
    call subtract_block_product(rows, block_first, rhs, original_rhs, one, unfactored=factor%original)
    metric_residual = norm2([norm2(real(original_rhs, wp)), norm2(aimag(original_rhs))])/max(rhs_norm, tiny(1._wp))

  contains

    logical function finite_block(part)
      complex(wp), intent(in) :: part(:,:)

      finite_block = all(ieee_is_finite(real(part, wp))) .and. all(ieee_is_finite(aimag(part)))
    end function finite_block
  end subroutine solve_block_system

  ! rhs <- rhs - multiplier*A*x. After LU the original diagonal and upper blocks can be supplied separately.
  subroutine subtract_block_product(rows, block_first, x, rhs, multiplier, unfactored)
    type(block_row), intent(in), target :: rows(:)
    integer, intent(in) :: block_first(:)
    complex(wp), intent(in) :: x(:,:), multiplier
    complex(wp), intent(inout) :: rhs(:,:)
    type(block_row), intent(in), target, optional :: unfactored(:)
    type(block_row), pointer :: original(:)
    complex(wp), parameter :: one = (1._wp, 0._wp)
    integer :: b, first, last, nb, nt

    original => rows
    if (present(unfactored)) original => unfactored
    nb = size(rows); nt = size(rhs,2)
    do b = 1, nb
      first = block_first(b); last = block_first(b+1)-1
      call zgemm('N', 'N', last-first+1, nt, last-first+1, -multiplier, original(b)%diagonal, last-first+1, &
        x(first:last,:), last-first+1, one, rhs(first:last,:), last-first+1)
      if (b > 1) call zgemm('N', 'N', last-first+1, nt, first-block_first(b-1), -multiplier, rows(b)%lower, &
        last-first+1, x(block_first(b-1):first-1,:), first-block_first(b-1), one, rhs(first:last,:), last-first+1)
      if (b < nb) call zgemm('N', 'N', last-first+1, nt, block_first(b+2)-last-1, -multiplier, original(b)%upper, &
        last-first+1, x(last+1:block_first(b+2)-1,:), block_first(b+2)-last-1, one, rhs(first:last,:), last-first+1)
    end do
  end subroutine subtract_block_product

  ! Block LU (partial pivoting inside the diagonal blocks) of rows in place. info = -1: blocks inconsistent with
  ! the partition block_first; info > 0: a singular diagonal block.
  subroutine factor_block_tridiagonal(rows, block_first, info)
    type(block_row), intent(inout) :: rows(:)
    integer, intent(in) :: block_first(:)
    integer, intent(out) :: info
    complex(wp), parameter :: one = (1._wp, 0._wp)
    integer :: nb, b, size_b, size_previous

    info = -1
    nb = size(rows)
    do b = 1, nb
      size_b = block_first(b+1)-block_first(b)
      if (size_b < 1 .or. any(shape(rows(b)%diagonal) /= [size_b, size_b])) return
      if (b > 1) then
        if (any(shape(rows(b)%lower) /= [size_b, block_first(b)-block_first(b-1)])) return
      end if
      if (b < nb) then
        if (any(shape(rows(b)%upper) /= [size_b, block_first(b+2)-block_first(b+1)])) return
      end if
    end do
    do b = 1, nb
      size_b = block_first(b+1)-block_first(b)
      if (allocated(rows(b)%pivots)) deallocate(rows(b)%pivots)
      allocate(rows(b)%pivots(size_b))
      if (b > 1) then
        size_previous = block_first(b)-block_first(b-1)
        call zgemm('N', 'N', size_b, size_b, size_previous, -one, rows(b)%lower, size_b, rows(b-1)%upper, &
          size_previous, one, rows(b)%diagonal, size_b)
      end if
      call zgetrf(size_b, size_b, rows(b)%diagonal, size_b, rows(b)%pivots, info)
      if (info /= 0) then
        info = abs(info)
        return
      end if
      if (b < nb) call zgetrs('N', size_b, size(rows(b)%upper,2), rows(b)%diagonal, size_b, rows(b)%pivots, &
        rows(b)%upper, size_b, info)
    end do
    info = 0
  end subroutine factor_block_tridiagonal

  ! x <- A^-1 x, or A^-H x with adjoint (the transpose of the real embedding), from factor_block_tridiagonal.
  subroutine apply_block_inverse(rows, block_first, x, adjoint)
    type(block_row), intent(in) :: rows(:)
    integer, intent(in) :: block_first(:)
    complex(wp), intent(inout) :: x(:,:)
    logical, intent(in) :: adjoint
    complex(wp), parameter :: one = (1._wp, 0._wp)
    complex(wp), allocatable :: part(:,:), neighbour(:,:)
    integer :: nb, b, size_b, size_other, nt, info

    nb = size(rows); nt = size(x,2)
    if (.not. adjoint) then
      do b = 1, nb
        size_b = block_first(b+1)-block_first(b)
        part = x(block_first(b):block_first(b+1)-1,:)
        if (b > 1) then
          size_other = block_first(b)-block_first(b-1)
          neighbour = x(block_first(b-1):block_first(b)-1,:)
          call zgemm('N', 'N', size_b, nt, size_other, -one, rows(b)%lower, size_b, neighbour, size_other, one, &
            part, size_b)
        end if
        call zgetrs('N', size_b, nt, rows(b)%diagonal, size_b, rows(b)%pivots, part, size_b, info)
        x(block_first(b):block_first(b+1)-1,:) = part
      end do
      do b = nb-1, 1, -1
        size_b = block_first(b+1)-block_first(b); size_other = block_first(b+2)-block_first(b+1)
        part = x(block_first(b):block_first(b+1)-1,:)
        neighbour = x(block_first(b+1):block_first(b+2)-1,:)
        call zgemm('N', 'N', size_b, nt, size_other, -one, rows(b)%upper, size_b, neighbour, size_other, one, &
          part, size_b)
        x(block_first(b):block_first(b+1)-1,:) = part
      end do
    else
      do b = 2, nb
        size_b = block_first(b+1)-block_first(b); size_other = block_first(b)-block_first(b-1)
        part = x(block_first(b):block_first(b+1)-1,:)
        neighbour = x(block_first(b-1):block_first(b)-1,:)
        call zgemm('C', 'N', size_b, nt, size_other, -one, rows(b-1)%upper, size_other, neighbour, size_other, &
          one, part, size_b)
        x(block_first(b):block_first(b+1)-1,:) = part
      end do
      do b = nb, 1, -1
        size_b = block_first(b+1)-block_first(b)
        part = x(block_first(b):block_first(b+1)-1,:)
        if (b < nb) then
          size_other = block_first(b+2)-block_first(b+1)
          neighbour = x(block_first(b+1):block_first(b+2)-1,:)
          call zgemm('C', 'N', size_b, nt, size_other, -one, rows(b+1)%lower, size_other, neighbour, size_other, &
            one, part, size_b)
        end if
        call zgetrs('C', size_b, nt, rows(b)%diagonal, size_b, rows(b)%pivots, part, size_b, info)
        x(block_first(b):block_first(b+1)-1,:) = part
      end do
    end if
  end subroutine apply_block_inverse

  ! radial_reach: Dr and Drr vanish beyond |i-ii| > radial_reach (prepare_stationary_grid), so the radial products
  ! run over the band only.
  subroutine field_jets(f, Dr, Drr, Dt, Dtt, jets, first_order_only, radial_reach)
    real(wp), intent(in) :: f(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable, intent(out) :: jets(:,:,:)
    logical, intent(in), optional :: first_order_only
    integer, intent(in), optional :: radial_reach
    integer :: i, lo, hi

    allocate(jets(6,size(f,1),size(f,2)))
    jets(1,:,:) = f
    if (present(radial_reach)) then
      do i = 1, size(f,1)
        lo = max(1, i-radial_reach); hi = min(size(f,1), i+radial_reach)
        jets(2,i,:) = matmul(Dr(i,lo:hi), f(lo:hi,:))
      end do
    else
      jets(2,:,:) = matmul(Dr, f)
    end if
    jets(3,:,:) = matmul(f, transpose(Dt))
    if (present(first_order_only)) then
      if (first_order_only) then
        jets(4:6,:,:) = 0._wp
        return
      end if
    end if
    if (present(radial_reach)) then
      do i = 1, size(f,1)
        lo = max(1, i-radial_reach); hi = min(size(f,1), i+radial_reach)
        jets(4,i,:) = matmul(Drr(i,lo:hi), f(lo:hi,:))
        jets(5,i,:) = matmul(Dr(i,lo:hi), jets(3,lo:hi,:))
      end do
    else
      jets(4,:,:) = matmul(Drr, f)
      jets(5,:,:) = matmul(Dr, jets(3,:,:))
    end if
    jets(6,:,:) = matmul(f, transpose(Dtt))
  end subroutine field_jets
end module perturbation_grid_mod
