module perturbation_grid_mod
  ! Grid, derivative matrices, field jets, band solve and surface-fitted quadrature shared by the neutral and QNM solvers.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_LINEAR_FAILURE
  use spectral_hub_mod, only: gauss_legendre, gauss_power_rule, barycentric_diff_matrices
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use toolkit_mod, only: integrate_profiles
  use eos_product_quadrature_mod, only: surface_power_moments, EOS_PRODUCT_NODES
  use lapack_interfaces_mod, only: dgbtrf, dgbtrs, dgbmv, dgbcon, dlacn2, dgesv, dgemm, dgemv, dgetrf, dgetrs
  implicit none
  private
  public :: stationary_grid, prepare_stationary_grid, angular_derivative_matrices, field_jets, &
    solve_band_system, solve_block_system, block_row, block_sample_factor, surface_fitted_quadrature, &
    uniform_background_enthalpy, surface_product_quadrature, surface_power_moments, perturbation_radial_nodes, &
    surface_product_set, SURFACE_PRODUCT_NODES, surface_product_points, surface_moment_rows, add_surface_matter, &
    fitted_panel_rule, FITTED_PANEL_NODES, SURFACE_KERNEL_HALF_WIDTH

  ! Gauss nodes per panel of the surface-fitted rule (fitted_panel_rule).
  integer, parameter :: FITTED_PANEL_NODES = 4
  ! Radial cells below the last fluid node of a ray whose panels take the surface power weight.
  integer, parameter :: SURFACE_LAYER_CELLS = 4
  ! EOS kinks (eos_kink_enthalpies), on the change of d ln c_s^2/d ln p at a table row:
  ! floor: measured joins 0.0996 (SLy_SRq) to 0.257 (MPA1_SR row 1); smooth SR and polytrope tables at most 3.7e-4.
  real(wp), parameter :: KINK_FLOOR = 2.e-2_wp
  ! isolation against rows k+-2: joins 16 (SLy_SRq) to 1030 (MPA1_SR_rows row 288); steep smooth SLy_HP rows 1.0.
  real(wp), parameter :: KINK_ISOLATION = 4._wp
  ! Weak panels are halved (at most PANEL_BISECTIONS times) where halving changes the density-response estimate by
  ! more than PANEL_RESOLUTION, relative. Measured (chi .10, 801 x 16): SLy_HP crust panels 4.5e-4 to 4.6e-2;
  ! MPA1_SR_rows at most 1.2e-5 (beside its kink), MPA1_SR and the N1 polytrope at most 2.4e-8.
  real(wp), parameter :: PANEL_RESOLUTION = 1.e-4_wp
  integer, parameter :: PANEL_BISECTIONS = 3

  type stationary_grid
    real(wp), allocatable :: r(:), mu(:)
  end type stationary_grid

  ! Product quadrature of the corrected surface rows D_i[f] = sum_d kernel(d) <f>_(i+d), d = -2..2.
  ! The five hats form the Peano kernel of the seven-point second difference. The set stores rows first..last per ray
  ! and, per cell i and part p (1 above the Gamma-tail join, 2 the tail),
  ! nodes x(:,p,i,ray) with weights w(n,e,kind,p,i,ray), endpoint e (1 node i, 2 node i+1), kind 1 the moment's
  ! response and 2 e+p, so that <w_kind G>_i is the sum of w G(x) over cells i-1 and i (exact for G of degree
  ! < SURFACE_PRODUCT_NODES).
  ! log_h(n,p,i,ray): the enthalpy model of the weights at x (enthalpy_min plus the monotone fit), inside the fluid.
  ! first_weight(ray): the share of row first's correction (surface_moment_rows lo_weight), so the rows stay
  ! continuous as the start moves with the surface.
  integer, parameter :: SURFACE_PRODUCT_NODES = EOS_PRODUCT_NODES
  integer, parameter :: SURFACE_KERNEL_HALF_WIDTH = 2
  real(wp), parameter :: SURFACE_KERNEL(-SURFACE_KERNEL_HALF_WIDTH:SURFACE_KERNEL_HALF_WIDTH) = &
    [1._wp/90._wp, -23._wp/180._wp, 37._wp/30._wp, -23._wp/180._wp, 1._wp/90._wp]
  type surface_product_set
    integer, allocatable :: first(:), last(:)
    real(wp) :: kernel(-SURFACE_KERNEL_HALF_WIDTH:SURFACE_KERNEL_HALF_WIDTH) = SURFACE_KERNEL
    real(wp), allocatable :: first_weight(:), x(:,:,:,:), w(:,:,:,:,:,:), log_h(:,:,:,:)
  end type surface_product_set

  ! Packed block row: diagonal stores all columns of blocks low through high in order.
  ! solve_block_system moves it to planes, the row-scaled real (rows 1:s) and imaginary (rows s+1:2s) parts of
  ! the same columns and 2s trailing columns; after LU these are the updated lower blocks, the Schur diagonal block,
  ! the normalized upper blocks and, trailing, the LU factors of the real embedding of the Schur block (pivots).
  type block_row
    integer :: low = 1, high = 1
    complex(wp), allocatable :: diagonal(:,:)
    real(wp), allocatable :: planes(:,:)
    integer, allocatable :: pivots(:)
  end type block_row

  ! Workspace of solve_block_system, kept by its owner across frequencies: the factor store (rows: planes and
  ! pivots), the row scales, the solution planes x(:,:,1:2) (real, imaginary) and the rows of one assembly window.
  integer, parameter :: unfactored = -2
  type block_sample_factor
    private
    integer :: info = unfactored
    type(block_row), allocatable :: rows(:), window(:)
    real(wp), allocatable :: row_scale(:), x(:,:,:)
  end type block_sample_factor

contains

  ! Surface-fitted quadrature of the uniformly rotating fluid: on each ray mu(j) the surface s_* where the first
  ! integral reaches enthalpy_min and fitted_panel_rule on panels split where the integrands are not smooth: the
  ! stencil switches of interp (midpoints of s(k) and s(k+1), k = n_order+2..size(s)-n_order), the EOS kinks (first
  ! integral at the enthalpies of eos_kink_enthalpies) and s_*, with the power weight (s_*-s)**a of
  ! the density response, a = 1/(Gamma-1)-1, on the panels from the one that reaches SURFACE_LAYER_CELLS cells below
  ! the ray's last fluid node. A breakpoint whose terminal panel would put a node at the floor
  ! enthalpy joins that panel. Nodes x(i,j) for i <= n_q = size(x,1)-1 (a ray with fewer points repeats its last
  ! node with zero volume) and the surface node x(n_q+1,j) = s_*; background jets q of the Green representation (also
  ! in the first integral of the root search), EOS state at the first-integral enthalpy (log_enthalpy, bounded below by
  ! the surface) and volume weights (northern half, azimuth included).
  subroutine surface_fitted_quadrature(s, mu, wm, x, q, e, p, cs2, volume, log_enthalpy, density_response)
    use, intrinsic :: iso_fortran_env, only: error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use para_mod, only: r_e, Omega_e, enthalpy_min, h_center, s_gp, native_mu => mu, SDIV, MDIV
    use toolkit_mod, only: n_order
    use brent_mod, only: brent_core
    use eos_mod, only: pe_at_h, p_at_e_dual, tail_gamma, find_cell
    use ad_mod, only: dual, dual_var
    use green_evaluation_mod, only: green_state_ready
    use stationary_metric_mod, only: stationary_point, prepare_point_geometry, circular_velocity
    real(wp), intent(in) :: s(:), mu(:), wm(:)
    real(wp), allocatable, intent(out) :: x(:,:), q(:,:,:,:), e(:,:), p(:,:), cs2(:,:), volume(:,:)
    real(wp), allocatable, intent(out), optional :: log_enthalpy(:,:)
    real(wp), allocatable, intent(out), optional :: density_response(:,:)
    type(dual) :: p_dual
    real(wp), allocatable :: switches(:), breaks(:), ray_x(:), ray_w(:), nodes(:,:), weights(:,:), green_q(:,:,:)
    real(wp), allocatable :: kinks(:), grown(:,:)
    real(wp) :: s_surface(size(mu)), gx(FITTED_PANEL_NODES), gw(FITTED_PANEL_NODES)
    real(wp) :: lx(FITTED_PANEL_NODES), lw(FITTED_PANEL_NODES)
    real(wp) :: native_roots(MDIV), ray_roots(2), mu_abs
    real(wp) :: kink_image, level, rr, log_h, exponent, fx
    integer :: ray_points(size(mu)), ns, nm, n_q, i, j, last, status, first_layer, kink
    integer :: ray_lo, ray_hi, first_native, last_native

    ns = size(s)
    nm = size(mu)
    if (.not. green_state_ready(native_roots)) error stop 'surface_fitted_quadrature: no Green representation'
    exponent = 1._wp/(tail_gamma-1._wp)-1._wp
    kinks = eos_kink_enthalpies()
    switches = 0.5_wp*(s(n_order+2:ns-n_order)+s(n_order+3:ns-n_order+1))
    ! The terminal panel's rule (fitted_panel_rule with f = 1), whose outermost node must lie in the fluid.
    call gauss_power_rule(FITTED_PANEL_NODES, 1._wp, exponent, gx, gw)
    call gauss_legendre(FITTED_PANEL_NODES, lx, lw)
    allocate(nodes(FITTED_PANEL_NODES*(ns+2),nm), weights(FITTED_PANEL_NODES*(ns+2),nm))
    do j = 1, nm
      mu_abs = abs(mu(j))
      ray_lo = find_cell(native_mu, mu_abs)
      ray_hi = min(MDIV, ray_lo+1)
      if (mu_abs == native_mu(ray_lo)) ray_hi = ray_lo
      if (mu_abs == native_mu(ray_hi)) ray_lo = ray_hi
      ray_roots = native_roots([ray_lo,ray_hi])
      ! Allow a cell on either side for the difference between the cell and point first integrals.
      first_native = max(1, find_cell(s_gp, minval(ray_roots))-1)
      last_native = min(SDIV, find_cell(s_gp, maxval(ray_roots))+2)
      s_surface(j) = level_image(enthalpy_min, s_gp(last_native))
      breaks = [0._wp, pack(switches, switches < s_surface(j))]
      do kink = 1, size(kinks)
        if (h_center <= kinks(kink)) cycle
        kink_image = level_image(kinks(kink), s_surface(j))
        if (kink_image > 0._wp .and. kink_image < s_surface(j)) &
          breaks = [pack(breaks, breaks < kink_image), kink_image, pack(breaks, breaks >= kink_image)]
      end do
      level = enthalpy_min
      last = size(breaks)
      do while (last > 1)
        call surface_enthalpy(breaks(last)+(s_surface(j)-breaks(last))*gx(FITTED_PANEL_NODES), fx)
        if (fx > 0._wp) exit
        last = last-1
      end do
      breaks = [breaks(:last), s_surface(j)]
      call bisect_unresolved_panels()
      ! The power weight from the panel that reaches SURFACE_LAYER_CELLS below the last fluid node.
      first_layer = max(1, count(breaks < s(max(1, count(s < s_surface(j))-SURFACE_LAYER_CELLS))))
      call fitted_panel_rule(breaks, breaks(first_layer), exponent, ray_x, ray_w, status)
      if (status /= NEUTRAL_OK) error stop 'surface_fitted_quadrature: invalid panel breakpoints'
      if (size(ray_x) > size(nodes,1)) then
        allocate(grown(size(ray_x),nm))
        grown(:size(nodes,1),:) = nodes
        call move_alloc(grown, nodes)
        allocate(grown(size(ray_x),nm))
        grown(:size(weights,1),:) = weights
        call move_alloc(grown, weights)
      end if
      ray_points(j) = size(ray_x)
      nodes(:size(ray_x),j) = ray_x
      weights(:size(ray_x),j) = ray_w
    end do
    n_q = maxval(ray_points)
    allocate(x(n_q+1,nm), q(4,6,n_q+1,nm), e(n_q+1,nm), p(n_q+1,nm), cs2(n_q+1,nm), volume(n_q,nm))
    if (present(log_enthalpy)) allocate(log_enthalpy(n_q+1,nm))
    if (present(density_response)) allocate(density_response(n_q+1,nm))
    do j = 1, nm
      do i = 1, n_q+1
        x(i,j) = s_surface(j)
        if (i <= n_q) x(i,j) = nodes(min(i, ray_points(j)),j)
      end do
    end do
    ! Point-major across rays, so rays sharing a radius share its radial modes.
    allocate(green_q(4,6,(n_q+1)*nm))
    call green_point_potentials(reshape(transpose(x), [(n_q+1)*nm]), reshape(spread(mu, 2, n_q+1), [(n_q+1)*nm]), &
      green_q)
    do j = 1, nm
      do i = 1, n_q+1
        rr = r_e*x(i,j)/(1._wp-x(i,j))
        q(:,:,i,j) = green_q(:,:,j+(i-1)*nm)
        log_h = max(enthalpy_min, uniform_background_enthalpy(rr, mu(j), q(:,1,i,j)))
        if (i == n_q+1) log_h = enthalpy_min
        if (present(log_enthalpy)) log_enthalpy(i,j) = log_h
        if (present(density_response)) then
          call pe_at_h(log_h, p(i,j), e(i,j), density_response=density_response(i,j))
        else
          call pe_at_h(log_h, p(i,j), e(i,j))
        end if
        p_dual = p_at_e_dual(dual_var(e(i,j)))
        cs2(i,j) = p_dual%der
        if (i > n_q) cycle
        volume(i,j) = 0._wp
        if (i <= ray_points(j)) volume(i,j) = 2._wp*acos(-1._wp)*exp(q(1,1,i,j)+2._wp*q(3,1,i,j))*rr**2* &
          r_e/(1._wp-x(i,j))**2*weights(i,j)*wm(j)
      end do
    end do
  contains
    ! First outward crossing on the scan, including minima that fall between scan points near the native roots.
    real(wp) function level_image(target, upper) result(image)
      real(wp), intent(in) :: target, upper
      real(wp), parameter :: relative_tol = 8._wp*epsilon(1._wp)
      real(wp) :: left, right, f_left, f_right, slope_left, slope_right, turn, f_turn, minimum, minimum_s
      integer :: node, native
      logical :: found

      level = target
      left = s(1)
      call surface_enthalpy(left, f_left)
      if (.not. ieee_is_finite(f_left) .or. f_left <= 0._wp) error stop 'level_image: centre is not above level'
      minimum = f_left
      minimum_s = left
      node = 2
      native = first_native
      do while (left < upper)
        right = upper
        if (node <= ns) right = min(right, s(node))
        if (native <= last_native) right = min(right, s_gp(native))
        if (node <= ns) then
          if (right == s(node)) node = node+1
        end if
        if (native <= last_native) then
          if (right == s_gp(native)) native = native+1
        end if
        if (right <= left) cycle

        call surface_enthalpy(right, f_right)
        if (.not. ieee_is_finite(f_right)) error stop 'level_image: invalid point enthalpy on scan'
        if (left >= s_gp(first_native)) then
          call surface_slope(left, slope_left)
          call surface_slope(right, slope_right)
          if (.not. all(ieee_is_finite([slope_left,slope_right]))) error stop 'level_image: invalid point slope on scan'
          if (slope_left < 0._wp .and. slope_right >= 0._wp) then
            call brent_core(left, 1._wp, 1._wp, 0._wp, turn, surface_slope, &
              relative_tol=relative_tol, bracket=[left,right])
            call surface_enthalpy(turn, f_turn)
            if (.not. ieee_is_finite(f_turn)) error stop 'level_image: invalid point enthalpy at minimum'
            if (f_turn < minimum) then
              minimum = f_turn
              minimum_s = turn
            end if
            if (f_turn <= 0._wp) then
              right = turn
              f_right = f_turn
            end if
          end if
        end if
        if (f_right <= 0._wp) then
          call brent_core(left, 1._wp, 1._wp, 0._wp, image, surface_enthalpy, &
            relative_tol=relative_tol, found=found, bracket=[left,right])
          if (.not. found) error stop 'level_image: lost point enthalpy bracket'
          return
        end if
        if (f_right < minimum) then
          minimum = f_right
          minimum_s = right
        end if
        left = right
      end do
      ! At a native-ray tangency the point first integral can have no bracket. Use the saved cubic surface.
      if (target == enthalpy_min .and. mu(j) == native_mu(ray_lo)) then
        image = ray_roots(1)
        return
      end if
      write(error_unit,'(A,I0,A,ES24.15)') 'level_image: ray ', j, ' mu ', mu(j)
      write(error_unit,'(A,2ES24.15)') 'level_image: native roots ', ray_roots
      write(error_unit,'(A,2ES24.15)') 'level_image: minimum search bounds ', s_gp(first_native), upper
      write(error_unit,'(A,3ES24.15)') 'level_image: level, minimum s, h-level ', target, minimum_s, minimum
      error stop 'level_image: no outward point enthalpy bracket'
    end function level_image

    subroutine surface_enthalpy(x, fx)
      real(wp), intent(in) :: x
      real(wp), intent(out) :: fx
      real(wp) :: v(4), rr, norm_u, point_q(4,6,1)

      call green_point_potentials([x], [mu(j)], point_q, values_only=.true.)
      v = point_q(:,1,1)
      rr = r_e*x/(1._wp-x)
      norm_u = exp(v(1)+v(2))-rr**2*(1._wp-mu(j)**2)*exp(v(1)-v(2))*(Omega_e-v(4))**2
      fx = ieee_value(1._wp, ieee_quiet_nan)
      if (norm_u > 0._wp) fx = uniform_background_enthalpy(rr, mu(j), v)-level
    end subroutine surface_enthalpy

    ! Halves each panel of ray j where the 4-point Gauss estimate of the density response (e+p)/c_s^2 over
    ! (H-H_s)**exponent, on the panel's first-integral span (linear in s between its ends), differs from the sum over
    ! the two halves by more than PANEL_RESOLUTION, relative; halves are tested again, at most PANEL_BISECTIONS times.
    subroutine bisect_unresolved_panels()
      real(wp) :: point_q(4,6,size(breaks))
      real(wp), allocatable :: ends(:), cuts(:), cut_h(:)
      logical, allocatable :: checked(:), split(:), cut_checked(:)
      integer :: k, depth, n

      call green_point_potentials(breaks, spread(mu(j), 1, size(breaks)), point_q, values_only=.true.)
      allocate(ends(size(breaks)), checked(size(breaks)-1))
      do k = 1, size(breaks)
        ends(k) = uniform_background_enthalpy(r_e*breaks(k)/(1._wp-breaks(k)), mu(j), point_q(:,1,k))
      end do
      ends(size(breaks)) = enthalpy_min
      checked = .false.
      do depth = 1, PANEL_BISECTIONS
        split = .not. checked .and. breaks(2:) > breaks(:size(breaks)-1)
        do k = 1, size(split)
          if (split(k)) split(k) = panel_change(ends(k), ends(k+1)) > PANEL_RESOLUTION
        end do
        if (.not. any(split)) return
        n = size(breaks)+count(split)
        allocate(cuts(n), cut_h(n), cut_checked(n-1))
        cuts(1) = breaks(1); cut_h(1) = ends(1)
        n = 1
        do k = 1, size(split)
          if (split(k)) then
            n = n+1
            cuts(n) = 0.5_wp*(breaks(k)+breaks(k+1)); cut_h(n) = 0.5_wp*(ends(k)+ends(k+1))
            cut_checked(n-1) = .false.
          end if
          n = n+1
          cuts(n) = breaks(k+1); cut_h(n) = ends(k+1)
          cut_checked(n-1) = .not. split(k)
        end do
        call move_alloc(cuts, breaks); call move_alloc(cut_h, ends); call move_alloc(cut_checked, checked)
      end do
    end subroutine bisect_unresolved_panels

    ! Relative change of the 4-point Gauss estimate of the density response over (H-H_s)**exponent on [h_outer, h_inner]
    ! when the interval is halved.
    real(wp) function panel_change(h_inner, h_outer) result(change)
      real(wp), intent(in) :: h_inner, h_outer
      real(wp) :: whole, halves, span
      integer :: g

      span = h_inner-h_outer
      whole = 0._wp; halves = 0._wp
      do g = 1, FITTED_PANEL_NODES
        whole = whole+lw(g)*panel_response(h_outer+span*lx(g))
        halves = halves+0.5_wp*lw(g)*(panel_response(h_outer+0.5_wp*span*lx(g))+ &
          panel_response(h_outer+0.5_wp*span*(1._wp+lx(g))))
      end do
      change = 0._wp
      if (halves /= 0._wp) change = abs(whole-halves)/abs(halves)
    end function panel_change

    real(wp) function panel_response(h_value) result(response)
      real(wp), intent(in) :: h_value
      real(wp) :: pressure, energy

      response = 0._wp
      if (.not. h_value > enthalpy_min) return
      call pe_at_h(h_value, pressure, energy, density_response=response)
      response = response/(h_value-enthalpy_min)**exponent
    end function panel_response

    subroutine surface_slope(x, fx)
      real(wp), intent(in) :: x
      real(wp), intent(out) :: fx
      type(stationary_point) :: at
      real(wp) :: point_q(4,6,1), rr, norm_u, u(4), uc(4), grad_log_ut(4)

      fx = 0._wp
      if (x == 0._wp) return
      call green_point_potentials([x], [mu(j)], point_q)
      rr = r_e*x/(1._wp-x)
      call prepare_point_geometry(rr, mu(j), point_q(:,:,1), at)
      call circular_velocity(at%g, at%dg, Omega_e, norm_u, u, uc, grad_log_ut)
      ! At fixed Omega_e the first integral has dH/dr = d log(u^t)/dr.
      fx = ieee_value(1._wp, ieee_quiet_nan)
      if (norm_u > 0._wp) fx = grad_log_ut(2)
    end subroutine surface_slope
  end subroutine surface_fitted_quadrature

  ! Composite rule on the panels [breaks(k), breaks(k+1)] (nondecreasing; breaks(size) is the surface s_*): per
  ! nonempty panel FITTED_PANEL_NODES nodes x, weights w exact for polynomials of degree 2n-1 (Gauss-Legendre) on
  ! the panels left of tail_start and, on the others, for (s_*-s)**exponent times polynomials of degree 2n-1 (the
  ! positive Gauss rule of that weight, gauss_power_rule, divided by (s_*-x)**exponent so that w acts on the full
  ! integrand).
  subroutine fitted_panel_rule(breaks, tail_start, exponent, x, w, status)
    real(wp), intent(in) :: breaks(:), tail_start, exponent
    real(wp), allocatable, intent(out) :: x(:), w(:)
    integer, intent(out) :: status
    integer, parameter :: n = FITTED_PANEL_NODES
    real(wp) :: gx(n), gw(n), tx(n), tw(n), a, b, surface, depth
    integer :: panel, points

    status = NEUTRAL_BAD_INPUT
    if (size(breaks) < 2 .or. .not. all(ieee_is_finite(breaks))) return
    if (.not. ieee_is_finite(tail_start) .or. .not. ieee_is_finite(exponent) .or. exponent < 0._wp) return
    if (any(breaks(2:) < breaks(:size(breaks)-1))) return
    surface = breaks(size(breaks))
    if (surface <= breaks(1)) return
    call gauss_legendre(n, gx, gw)
    allocate(x(n*count(breaks(2:) > breaks(:size(breaks)-1))), w(n*count(breaks(2:) > breaks(:size(breaks)-1))))
    points = 0
    do panel = 1, size(breaks)-1
      a = breaks(panel)
      b = breaks(panel+1)
      if (b <= a) cycle
      if (a < tail_start) then
        x(points+1:points+n) = a+(b-a)*gx
        w(points+1:points+n) = (b-a)*gw
      else
        depth = surface-a
        call gauss_power_rule(n, (b-a)/depth, exponent, tx, tw)
        x(points+1:points+n) = a+(b-a)*tx
        ! The node's depth as two nonnegative parts, positive for a nonempty panel.
        w(points+1:points+n) = (b-a)*tw*(depth/((b-a)*(1._wp-tx)+(surface-b)))**exponent
      end if
      points = points+n
    end do
    if (.not. all(ieee_is_finite(w))) return
    status = NEUTRAL_OK
  end subroutine fitted_panel_rule

  ! Enthalpies (first-integral levels) of the kinks of the loaded EOS: table rows k where the slope of ln c_s^2 over
  ! ln p changes by more than KINK_FLOOR, by at least as much as at rows k-1 and k+1, and by more than KINK_ISOLATION
  ! times as much as at rows k-2 and k+2. c_s^2 is the EOS's at the rows; below row 1 the slope is the surface
  ! polytrope's, 1-1/Gamma_s-p/(e+p) at row 1.
  function eos_kink_enthalpies() result(levels)
    use para_mod, only: log_e, log_p, log_h
    use eos_mod, only: p_at_e_dual, tail_gamma
    use ad_mod, only: dual, dual_var
    real(wp), allocatable :: levels(:)
    real(wp), allocatable :: slope(:), change(:)
    real(wp) :: previous, current
    type(dual) :: p_dual
    integer :: n, k

    n = size(log_p)
    allocate(levels(0))
    if (n < 5) return
    ! slope(k): the cell of rows k and k+1; slope(-2:0) the surface polytrope's.
    allocate(slope(-2:n-1))
    slope(-2:0) = 1._wp-1._wp/tail_gamma-exp(log_p(1))/(exp(log_e(1))+exp(log_p(1)))
    previous = 0._wp
    do k = 1, n
      p_dual = p_at_e_dual(dual_var(exp(log_e(k))))
      current = log(p_dual%der)
      if (k > 1) slope(k-1) = (current-previous)/(log_p(k)-log_p(k-1))
      previous = current
    end do
    change = abs(slope(-1:)-slope(-2:n-2))
    ! change(i) is the change at row i-2.
    do k = 1, n-3
      if (change(k+2) > KINK_FLOOR .and. change(k+2) >= max(change(k+1), change(k+3)) .and. &
        change(k+2) > KINK_ISOLATION*max(change(k), change(k+4))) levels = [levels, exp(log_h(k))]
    end do
  end function eos_kink_enthalpies

  ! angular_velocity: the fluid's at the point (default Omega_e, uniform rotation).
  real(wp) function uniform_background_enthalpy(r, mu, potential, velocity_squared, angular_velocity) result(h)
    use para_mod, only: h_center, gama, rho, Omega_e
    use spin_updates_mod, only: barotropic_enthalpy
    real(wp), intent(in) :: r, mu, potential(4)
    real(wp), intent(out), optional :: velocity_squared
    real(wp), intent(in), optional :: angular_velocity
    real(wp) :: velocity_sq, omega

    omega = Omega_e
    if (present(angular_velocity)) omega = angular_velocity
    velocity_sq = (omega-potential(4))**2*r*r*(1._wp-mu*mu)*exp(-2._wp*potential(2))
    if (present(velocity_squared)) velocity_squared = velocity_sq
    h = barotropic_enthalpy(h_center, gama(1,1)+rho(1,1)-potential(1)-potential(2), velocity_sq)
  end function uniform_background_enthalpy

  ! Product quadrature of the corrected surface moments on the support (surface_product_set) for the EOS density
  ! response and e+p on native linear endpoint functions (eos_cell_products on the first integral of the Green
  ! representation, its floor and slope at the cutoff; potentials: the nodal values, for the rows and the cell ends).
  ! number_form: the displacement closure's response h*n/cs2 in place of (e+p)/cs2 above the tail join; the two
  ! coincide in the analytic tail.
  subroutine surface_product_quadrature(s, mu, potentials, cutoff, status, products, number_form)
    use para_mod, only: r_e, log_h, Omega_e
    use eos_mod, only: find_cell
    use eos_product_quadrature_mod, only: eos_product_rule, prepare_eos_product_rule, eos_cell_products, &
      EOS_PRODUCT_RESPONSE, EOS_PRODUCT_NUMBER
    use stationary_metric_mod, only: stationary_point, prepare_point_geometry, circular_velocity
    real(wp), intent(in) :: s(:), mu(:), potentials(:,:,:), cutoff(:)
    integer, intent(out) :: status
    type(surface_product_set), intent(out) :: products
    logical, intent(in), optional :: number_form
    integer, parameter :: np = SURFACE_PRODUCT_NODES
    type(eos_product_rule) :: rule
    real(wp) :: spacing_s, surface, h(size(s)), fit_floor, slope_at_surface
    real(wp) :: left, right, left_h, right_h, width, x, velocity_squared
    real(wp) :: surface_q(4,6,1), norm_u, u(4), uc(4), grad_log_ut(4)
    type(stationary_point) :: at
    integer :: ns, nm, ray, i, last, guard, first_cell, kinds, rule_status

    status = NEUTRAL_BAD_INPUT
    ns = size(s); nm = size(mu)
    if (ns < 5 .or. nm < 1 .or. size(cutoff) /= nm) return
    if (any(shape(potentials) /= [4,ns,nm])) return
    if (.not. all(ieee_is_finite(s)) .or. .not. all(ieee_is_finite(cutoff))) return
    if (.not. all(ieee_is_finite(potentials))) return
    if (.not. all(ieee_is_finite(mu)) .or. any(abs(mu) >= 1._wp)) return
    if (.not. ieee_is_finite(r_e) .or. r_e <= 0._wp) return
    if (s(1) < 0._wp .or. s(ns) > 1._wp .or. any(s(2:) <= s(:ns-1))) return
    spacing_s = (s(ns)-s(1))/real(ns-1,wp)
    if (maxval(abs(s(2:)-s(:ns-1)-spacing_s)) > 16._wp*epsilon(spacing_s)) return
    if (any(cutoff <= s(3)) .or. any(cutoff >= s(ns-1))) return
    if (.not. allocated(log_h)) return

    kinds = EOS_PRODUCT_RESPONSE
    if (present(number_form)) then
      if (number_form) kinds = EOS_PRODUCT_NUMBER
    end if
    call prepare_eos_product_rule(kinds, rule, rule_status)
    if (rule_status /= 0) return
    allocate(products%first(nm), products%last(nm), products%first_weight(nm), products%x(np,2,ns,nm), &
      products%w(np,2,2,2,ns,nm), products%log_h(np,2,ns,nm))
    products%first = 0; products%last = -1; products%first_weight = 1._wp
    products%x = 0._wp; products%w = 0._wp; products%log_h = 0._wp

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
      ! The first integral at fixed Omega_e has dH/dr = d log(u^t)/dr (circular_velocity's gradient).
      call green_point_potentials([surface], [mu(ray)], surface_q)
      x = r_e*surface/(1._wp-surface)
      fit_floor = uniform_background_enthalpy(x, mu(ray), surface_q(:,1,1))
      call prepare_point_geometry(x, mu(ray), surface_q(:,:,1), at)
      call circular_velocity(at%g, at%dg, Omega_e, norm_u, u, uc, grad_log_ut)
      slope_at_surface = -grad_log_ut(2)*r_e/(1._wp-surface)**2
      if (.not. ieee_is_finite(slope_at_surface) .or. slope_at_surface <= 0._wp) return
      h(:guard) = h(:guard)-fit_floor
      ! Rows start seven nodes inward of the surface layer (SURFACE_LAYER_CELLS below the last node), at least one cell
      ! from the centre; the first row fades out as the surface nears the next node, where the start moves out by
      ! one. Each end of the hat support extends one cell beyond its outermost hat centre.
      products%first(ray) = max(SURFACE_KERNEL_HALF_WIDTH+2, last-SURFACE_LAYER_CELLS-7)
      if (products%first(ray) == last-SURFACE_LAYER_CELLS-7) &
        products%first_weight(ray) = (s(last+1)-surface)/(s(last+1)-s(last))
      first_cell = products%first(ray)-SURFACE_KERNEL_HALF_WIDTH-1
      products%last(ray) = min(ns-1, last+SURFACE_KERNEL_HALF_WIDTH+1)
      do i = first_cell, last
        left = s(i)
        right = min(s(i+1),surface)
        if (right <= left) exit
        width = s(i+1)-left
        left_h = h(i)
        right_h = 0._wp
        if (right < surface) right_h = h(i+1)
        if (right_h < 0._wp .or. left_h <= right_h) return
        call eos_cell_products(rule, left, s(i+1), right, surface, slope_at_surface, left_h, right_h, &
          evaluated_enthalpy, cell_enthalpy, products%x(:,:,i,ray), products%w(:,:,:,:,i,ray), products%log_h(:,:,i,ray))
      end do
    end do
    if (.not. all(ieee_is_finite(products%w)) .or. .not. all(ieee_is_finite(products%log_h))) return
    status = NEUTRAL_OK

  contains

    real(wp) function cell_enthalpy(t)
      real(wp), intent(in) :: t
      cell_enthalpy = evaluated_enthalpy(s(i)+(t-1._wp)*width)
    end function cell_enthalpy

    ! The first integral of the Green representation on the ray at x_ray, above the floor.
    real(wp) function evaluated_enthalpy(x_ray) result(value)
      real(wp), intent(in) :: x_ray
      real(wp) :: point_q(4,6,1)

      call green_point_potentials([x_ray], [mu(ray)], point_q, values_only=.true.)
      value = uniform_background_enthalpy(r_e*x_ray/(1._wp-x_ray), mu(ray), point_q(:,1,1))-fit_floor
    end function evaluated_enthalpy
  end subroutine surface_product_quadrature

  ! Points of a product set in ray, cell, part and node order (cells and parts with a nonzero weight): position x,
  ! ray, cell, weights w(endpoint, kind), background jets q as in surface_fitted_quadrature, the
  ! enthalpy model of the weights log_h (inside the fluid on the support) and p/(e+p) at the first-integral enthalpy
  ! of those jets (zero where e+p vanishes there).
  subroutine surface_product_points(products, s, mu, r_e, x, ray, cell, w, q, log_h, ratio)
    use para_mod, only: enthalpy_min
    use eos_mod, only: pe_at_h
    type(surface_product_set), intent(in) :: products
    real(wp), intent(in) :: s(:), mu(:), r_e
    real(wp), allocatable, intent(out) :: x(:), w(:,:,:), q(:,:,:), log_h(:), ratio(:)
    integer, allocatable, intent(out) :: ray(:), cell(:)
    real(wp) :: r, p, e, first_integral
    integer :: n_points, j, i, part, n, point

    n_points = count(any(any(any(products%w /= 0._wp, dim=1), dim=1), dim=1))*SURFACE_PRODUCT_NODES
    allocate(x(n_points), ray(n_points), cell(n_points), w(2,2,n_points), q(4,6,n_points), log_h(n_points), &
      ratio(n_points))
    point = 0
    do j = 1, size(mu)
      do i = 1, size(s)
        do part = 1, 2
          if (all(products%w(:,:,:,part,i,j) == 0._wp)) cycle
          do n = 1, SURFACE_PRODUCT_NODES
            point = point+1
            x(point) = products%x(n,part,i,j)
            ray(point) = j
            cell(point) = i
            w(:,:,point) = products%w(n,:,:,part,i,j)
            log_h(point) = products%log_h(n,part,i,j)
          end do
        end do
      end do
    end do
    call green_point_potentials(x, mu(ray), q)
    do point = 1, n_points
      r = r_e*x(point)/(1._wp-x(point))
      first_integral = uniform_background_enthalpy(r, mu(ray(point)), q(:,1,point))
      call pe_at_h(max(first_integral, enthalpy_min), p, e)
      ratio(point) = 0._wp
      if (e+p > 0._wp) ratio(point) = p/(e+p)
    end do
  end subroutine surface_product_points

  ! One ray of the corrected surface rows D_i[f] = sum_d kernel(d) <f>_(i+d), d = -2..2 (surface_product_set;
  ! records/qnm/il_surface_package_d1.md, revision) on the rows lo..hi, through the lambda order of delta = D_i minus
  ! the closure's nodal row at i. A carrier c (factor at the nodes s, x_factor at the points x: the outgoing chi, or 1
  ! for a real lambda-free closure; d/dlambda log c = -phase) takes every term to its row, which is over c(s_i).
  ! Sources: per point the unphased density (kind 1) and sources (kind 2, lambda jets) weighted at both endpoints n of
  ! its cell, times kernel(n-i) over c(s_i). Matter (kind 2, rows over c(x)) acts on the jets of the unknowns at x:
  ! zeroth and first moments about s_i carried by c(x)/c(s_i), minus the nodal matter at i (add_surface_matter maps
  ! them onto node jets). density_matter: matter of kind 1 (a closure whose density response multiplies the
  ! unknowns). No other nodal sample enters, so the rows are continuous in the surface position; rows and
  ! nodal_matter span lo..hi. lo_weight scales row lo's corrections (surface_product_set first_weight).
  subroutine surface_moment_rows(kernel, lo, hi, lo_weight, s, factor, phase, cell, x, w, x_factor, x_phase, density, &
      sources, matter, rows, nodal_matter, delta, zeroth, first_moment, density_matter)
    integer, intent(in) :: lo, hi, cell(:)
    real(wp), intent(in) :: kernel(-SURFACE_KERNEL_HALF_WIDTH:SURFACE_KERNEL_HALF_WIDTH), s(:), phase(:), x(:), w(:,:,:), &
      x_phase(:), lo_weight
    complex(wp), intent(in) :: factor(:), x_factor(:), density(:,:,:), sources(:,:,0:,:), matter(:,:,:,0:,:)
    complex(wp), intent(in) :: rows(:,:,0:,lo:), nodal_matter(:,:,:,0:,lo:)
    complex(wp), intent(in), optional :: density_matter(:,:,:,0:,:)
    complex(wp), intent(out) :: delta(:,:,lo:,0:), zeroth(:,:,:,lo:,0:), first_moment(:,:,:,lo:,0:)
    complex(wp) :: source(size(delta,1),size(delta,2),0:2), ratio(0:2), carried(0:2)
    integer :: order, point, endpoint, node, i

    order = ubound(delta,4)
    delta = 0._wp; zeroth = 0._wp; first_moment = 0._wp
    do point = 1, size(x)
      do endpoint = 1, 2
        node = cell(point)+endpoint-1
        source = 0._wp
        source(:,:,0) = w(endpoint,1,point)*density(:,:,point)
        source(:,:,0:order) = source(:,:,0:order)+w(endpoint,2,point)*sources(:,:,:,point)
        do i = max(lo, node-SURFACE_KERNEL_HALF_WIDTH), min(hi, node+SURFACE_KERNEL_HALF_WIDTH)
          delta(:,:,i,0) = delta(:,:,i,0)+kernel(node-i)*source(:,:,0)/factor(i)
          if (order >= 1) delta(:,:,i,1) = delta(:,:,i,1)+kernel(node-i)* &
            (source(:,:,1)+phase(i)*source(:,:,0))/factor(i)
          if (order >= 2) delta(:,:,i,2) = delta(:,:,i,2)+kernel(node-i)* &
            (source(:,:,2)+2._wp*phase(i)*source(:,:,1)+phase(i)**2*source(:,:,0))/factor(i)
          call carrier_ratio(x_factor(point), x_phase(point), i, carried)
          ratio = kernel(node-i)*w(endpoint,2,point)*carried
          call add_carried(zeroth(:,:,:,i,:), ratio, matter(:,:,:,:,point))
          call add_carried(first_moment(:,:,:,i,:), (x(point)-s(i))*ratio, matter(:,:,:,:,point))
          if (.not. present(density_matter)) cycle
          ratio = kernel(node-i)*w(endpoint,1,point)*carried
          call add_carried(zeroth(:,:,:,i,:), ratio, density_matter(:,:,:,:,point))
          call add_carried(first_moment(:,:,:,i,:), (x(point)-s(i))*ratio, density_matter(:,:,:,:,point))
        end do
      end do
    end do
    ratio = [(-1._wp,0._wp), (0._wp,0._wp), (0._wp,0._wp)]
    do i = lo, hi
      delta(:,:,i,:) = delta(:,:,i,:)-rows(:,:,0:order,i)
      call add_carried(zeroth(:,:,:,i,:), ratio, nodal_matter(:,:,:,:,i))
    end do
    if (hi >= lo) then
      delta(:,:,lo,:) = lo_weight*delta(:,:,lo,:)
      zeroth(:,:,:,lo,:) = lo_weight*zeroth(:,:,:,lo,:)
      first_moment(:,:,:,lo,:) = lo_weight*first_moment(:,:,:,lo,:)
    end if

  contains

    ! c(y)/c(s_target) and its first two lambda derivatives (d/dlambda is -(phase(y)-phase(s_target)) times it).
    subroutine carrier_ratio(value, value_phase, target, ratio)
      complex(wp), intent(in) :: value
      real(wp), intent(in) :: value_phase
      integer, intent(in) :: target
      complex(wp), intent(out) :: ratio(0:2)
      real(wp) :: shift

      shift = value_phase-phase(target)
      ratio(0) = value/factor(target)
      ratio(1) = -shift*ratio(0)
      ratio(2) = shift**2*ratio(0)
    end subroutine carrier_ratio

    ! target += ratio x block with the product rule through the lambda order.
    subroutine add_carried(target, ratio, block_terms)
      complex(wp), intent(inout) :: target(:,:,:,0:)
      complex(wp), intent(in) :: ratio(0:2), block_terms(:,:,:,0:)

      target(:,:,:,0) = target(:,:,:,0)+ratio(0)*block_terms(:,:,:,0)
      if (order >= 1) target(:,:,:,1) = target(:,:,:,1)+ratio(0)*block_terms(:,:,:,1)+ratio(1)*block_terms(:,:,:,0)
      if (order >= 2) target(:,:,:,2) = target(:,:,:,2)+ratio(0)*block_terms(:,:,:,2)+ &
        2._wp*ratio(1)*block_terms(:,:,:,1)+ratio(2)*block_terms(:,:,:,0)
    end subroutine add_carried
  end subroutine surface_moment_rows

  ! Matter moments of surface_moment_rows onto node block jets (value, d_r, d_theta, d_rr, d_rtheta, d_thetatheta):
  ! zeroth to the first size(zeroth,3) jets, and scale = dr/ds times the first moment of jets 1, 2, 3 to jets 2, 4, 5.
  subroutine add_surface_matter(block, zeroth, first_moment, scale)
    complex(wp), intent(inout) :: block(:,:,:)
    complex(wp), intent(in) :: zeroth(:,:,:), first_moment(:,:,:)
    real(wp), intent(in) :: scale
    integer, parameter :: raised(3) = [2, 4, 5]
    integer :: jet

    block(:,:,1:size(zeroth,3)) = block(:,:,1:size(zeroth,3))+zeroth
    do jet = 1, size(first_moment,3)
      block(:,:,raised(jet)) = block(:,:,raised(jet))+scale*first_moment(:,:,jet)
    end do
  end subroutine add_surface_matter

  ! Radial nodes of the perturbation solvers: every background_refinement-th node of the background s_gp.
  integer function perturbation_radial_nodes() result(n_s)
    use para_mod, only: SDIV, background_refinement

    if (background_refinement < 1) error stop 'background_refinement must be at least 1'
    if (mod(SDIV-1, background_refinement) /= 0) error stop 'SDIV-1 must be a multiple of background_refinement'
    n_s = (SDIV-1)/background_refinement+1
  end function perturbation_radial_nodes

  ! On the n_s perturbation nodes s = s_gp(1::background_refinement), form background jets with the grid's own stencil
  ! from the Green representation's values there.
  subroutine prepare_stationary_grid(m_mode, n_s, n_mu, s, result, wm, ws, identity, &
      Dr, Drr, Dt, Dtt, Dt0, Dtt0, radial_scale, potentials, radial_reach, band, static_boundary)
    use para_mod, only: SDIV, s_gp, r_e, background_refinement
    integer, intent(in) :: m_mode, n_s, n_mu
    ! Keep the base fused 1-mu**2 evaluation; reusing its rounded square changes mode bytes.
    class(stationary_grid), volatile, intent(inout) :: result
    real(wp), allocatable, intent(out) :: s(:), wm(:), ws(:), identity(:,:)
    real(wp), allocatable, intent(out) :: Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:), Dt0(:,:), Dtt0(:,:)
    real(wp), allocatable, intent(out) :: radial_scale(:), potentials(:,:,:,:)
    integer, intent(out) :: radial_reach, band
    real(wp), allocatable :: gx(:), gw(:), background(:,:,:), jets(:,:,:), node_q(:,:,:)
    logical, intent(in), optional :: static_boundary
    integer :: i, ii, j, field, last_i, stride, n_fine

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
    ! s-major, so the rays of a node share its radial modes.
    allocate(background(4,n_s,n_mu), node_q(4,6,n_s*n_mu))
    call green_point_potentials(reshape(spread(s, 1, n_mu), [n_s*n_mu]), reshape(spread(result%mu, 2, n_s), &
      [n_s*n_mu]), node_q, values_only=.true.)
    do j = 1, n_mu
      background(:,:,j) = node_q(:,1,j:n_s*n_mu:n_mu)
    end do
    allocate(potentials(4,6,n_s,n_mu))
    do field = 1, 4
      call field_jets(background(field,:,:), Dr, Drr, Dt0, Dtt0, jets)
      potentials(field,:,:,:) = jets
    end do
  end subroutine prepare_stationary_grid

  ! q(1:4,1:6,k) = (gama, rho, alpha, ww) and their jets (value, d_r, d_theta, d_rr, d_rtheta, d_thetatheta) at
  ! (s(k), mu(k)) from green_evaluate, in the convention of field_jets (r = r_e s/(1-s), the chain rule of
  ! radial_derivative_matrices). values_only: channels 2..6 are zero. The cell rule's state of the current grid is
  ! required.
  subroutine green_point_potentials(s, mu, q, values_only)
    use para_mod, only: r_e
    use green_evaluation_mod, only: green_evaluate
    real(wp), intent(in) :: s(:), mu(:)
    real(wp), intent(out) :: q(:,:,:)
    logical, intent(in), optional :: values_only
    integer, parameter :: order(4) = [2, 1, 3, 4]
    real(wp) :: fields(size(s),4), scale, curve
    real(wp), allocatable :: jets(:,:,:)
    integer :: k, a, status
    logical :: values

    values = .false.
    if (present(values_only)) values = values_only
    q = 0._wp
    if (values) then
      call green_evaluate(s, mu, fields, status)
    else
      allocate(jets(size(s),4,6))
      call green_evaluate(s, mu, fields, status, jets=jets)
    end if
    if (status /= 0) error stop 'green_point_potentials: no Green representation of the background at the points'
    do k = 1, size(s)
      if (values) then
        q(:,1,k) = fields(k,order)
        cycle
      end if
      scale = (1._wp-s(k))**2/r_e
      curve = -2._wp*(1._wp-s(k))**3/r_e**2
      do a = 1, 4
        q(a,1,k) = jets(k,order(a),1)
        q(a,2,k) = scale*jets(k,order(a),2)
        q(a,3,k) = jets(k,order(a),3)
        q(a,4,k) = scale**2*jets(k,order(a),4)+curve*jets(k,order(a),2)
        q(a,5,k) = scale*jets(k,order(a),5)
        q(a,6,k) = jets(k,order(a),6)
      end do
    end do
  end subroutine green_point_potentials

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
      min_rcond, primary_columns, primary_residual)
    real(wp), intent(inout) :: matrix(:,:), rhs(:,:)
    real(wp), intent(in) :: row_scale(:)
    integer, intent(in) :: band
    real(wp), intent(out) :: metric_residual
    integer, intent(out) :: status, factorizations
    real(wp), intent(out), optional :: rcond
    real(wp), intent(in), optional :: min_rcond
    integer, intent(in), optional :: primary_columns(:)
    real(wp), intent(out), optional :: primary_residual
    real(wp), allocatable :: factors(:,:), original_rhs(:,:), work(:)
    integer, allocatable :: piv(:), iwork(:)
    real(wp) :: rhs_norm, primary_norm, anorm
    integer :: n, nt, k, row, col, info

    factorizations = 0
    metric_residual = huge(1._wp)
    if (present(primary_residual)) primary_residual = huge(1._wp)
    if (present(rcond)) rcond = 0._wp
    n = size(matrix,2); nt = size(rhs,2)
    status = NEUTRAL_LINEAR_FAILURE
    if (present(primary_columns) .neqv. present(primary_residual)) return
    if (present(primary_columns)) then
      if (size(primary_columns) == 0 .or. any(primary_columns < 1) .or. any(primary_columns > nt)) return
    end if
    allocate(factors(3*band+1,n), piv(n))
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
    if (present(primary_columns)) primary_norm = norm2(original_rhs(:,primary_columns))
    call dgbtrs('N', n, band, band, nt, factors, 3*band+1, piv, rhs, n, info)
    if (info /= 0 .or. .not. all(ieee_is_finite(rhs))) return
    do k = 1, nt
      call dgbmv('N', n, n, band, band, 1._wp, matrix, 2*band+1, rhs(:,k), 1, -1._wp, original_rhs(:,k), 1)
    end do
    metric_residual = norm2(original_rhs)/max(rhs_norm, tiny(1._wp))
    if (present(primary_residual)) primary_residual = &
      norm2(original_rhs(:,primary_columns))/max(primary_norm, tiny(1._wp))
    status = NEUTRAL_OK
  end subroutine solve_band_system

  ! Row-scaled solve of the complex block-banded system with partition block_first (first unknown of each block,
  ! last entry N+1) for all right-hand sides, with the refusals, residual norm and meaning of rcond of
  ! solve_band_system on the real 2N embedding (1-norm from block column sums, LAPACK's estimator dlacn2 on block
  ! solves in place of dgbcon; its vector holds the real parts, then the imaginary parts).
  ! assemble_original(window_rows, status, window) writes the unscaled rows of blocks window(1):window(2) to
  ! window_rows(1:), reusing their storage. With it the operator is pulled window by window into the factor store and
  ! factored, and the residual replays it; without it the factor of sample_factor (the workspace, kept by its owner
  ! across frequencies) from its last call with assemble_original is applied (no rcond, no residual).
  ! skip_rcond returns -1 for an unestimated condition. LU and solved-RHS checks still apply.
  subroutine solve_block_system(block_first, rhs, metric_residual, status, factorizations, &
      rcond, min_rcond, skip_rcond, sample_factor, skip_residual, assemble_original)
    integer, intent(in) :: block_first(:)
    complex(wp), intent(inout) :: rhs(:,:)
    real(wp), intent(out) :: metric_residual
    integer, intent(out) :: status, factorizations
    real(wp), intent(out), optional :: rcond
    real(wp), intent(in), optional :: min_rcond
    logical, intent(in), optional :: skip_rcond
    type(block_sample_factor), intent(inout), target, optional :: sample_factor
    logical, intent(in), optional :: skip_residual
    interface
      subroutine assemble_original(original, status, window)
        import :: block_row
        type(block_row), allocatable, intent(inout) :: original(:)
        integer, intent(out) :: status
        integer, intent(in) :: window(2)
      end subroutine assemble_original
    end interface
    optional :: assemble_original
    integer, parameter :: window_size = 4
    type(block_sample_factor), target :: local_factor
    type(block_sample_factor), pointer :: factor
    type(block_row) :: replayed
    real(wp), allocatable :: work(:), estimate_vector(:), column_sums(:), residual(:,:,:)
    integer, allocatable :: signs(:)
    real(wp) :: rhs_norm, anorm, inverse_norm
    integer :: n, nt, nb, b, k, kase, isave(3), window(2), size_b, col_first, width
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
    n = size(rhs,1); nt = size(rhs,2); nb = size(block_first)-1
    status = NEUTRAL_LINEAR_FAILURE
    if ((compute_residual .or. estimate_condition) .and. .not. present(assemble_original)) return
    factor => local_factor
    if (present(sample_factor)) factor => sample_factor
    if (nb < 1) return
    if (block_first(1) /= 1 .or. block_first(nb+1) /= n+1 .or. any(block_first(2:) <= block_first(:nb))) return
    if (.not. all(ieee_is_finite(real(rhs, wp))) .or. .not. all(ieee_is_finite(aimag(rhs)))) return
    if (present(assemble_original)) then
      factor%info = unfactored
      if (allocated(factor%rows)) then
        if (size(factor%rows) /= nb .or. size(factor%row_scale) /= n) deallocate(factor%rows, factor%row_scale)
      end if
      if (.not. allocated(factor%rows)) allocate(factor%rows(nb), factor%row_scale(n))
      if (estimate_condition) then
        allocate(column_sums(n))
        column_sums = 0._wp
      end if
      do b = 1, nb, window_size
        window = [b, min(nb,b+window_size-1)]
        if (.not. pulled(window)) return
        do k = window(1), window(2)
          if (.not. moved_to_planes(k, factor%window(k-b+1), factor%rows(k), .true.)) return
          if (estimate_condition) then
            col_first = block_first(factor%rows(k)%low); width = block_first(factor%rows(k)%high+1)-col_first
            column_sums(col_first:col_first+width-1) = column_sums(col_first:col_first+width-1)+ &
              sum(abs(factor%rows(k)%planes(:,:width)), dim=1)
          end if
        end do
      end do
      call factor_block_banded(factor%rows, block_first, factor%info)
      if (factor%info < 0) return
      factorizations = 1
    end if
    if (factor%info /= 0) return
    if (size(factor%rows) /= nb .or. size(factor%row_scale) /= n) return
    if (allocated(factor%x)) then
      if (any(shape(factor%x) /= [n, nt, 2])) deallocate(factor%x)
    end if
    if (.not. allocated(factor%x)) allocate(factor%x(n,nt,2))
    do k = 1, nt
      factor%x(:,k,1) = real(rhs(:,k), wp)/factor%row_scale
      factor%x(:,k,2) = aimag(rhs(:,k))/factor%row_scale
    end do
    if (estimate_condition) then
      allocate(work(2*n), estimate_vector(2*n), signs(2*n))
      anorm = maxval(column_sums)
      inverse_norm = 0._wp; kase = 0
      do
        call dlacn2(2*n, estimate_vector, work, signs, inverse_norm, kase, isave)
        if (kase == 0) exit
        call apply_block_inverse(factor%rows, block_first, n, 1, work(:n), work(n+1:), kase == 2)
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
      residual = factor%x
      rhs_norm = norm2(residual)
    end if
    call apply_block_inverse(factor%rows, block_first, n, nt, factor%x(:,:,1), factor%x(:,:,2), .false.)
    if (.not. all(ieee_is_finite(factor%x))) return
    rhs = cmplx(factor%x(:,:,1), factor%x(:,:,2), wp)
    if (compute_residual) then
      do b = 1, nb, window_size
        window = [b, min(nb,b+window_size-1)]
        if (.not. pulled(window)) return
        do k = window(1), window(2)
          if (.not. moved_to_planes(k, factor%window(k-b+1), replayed, .false.)) return
          size_b = block_first(k+1)-block_first(k)
          col_first = block_first(replayed%low); width = block_first(replayed%high+1)-col_first
          call plane_product('N', size_b, nt, width, -1._wp, replayed%planes(1,1), replayed%planes(size_b+1,1), &
            2*size_b, factor%x(col_first,1,1), factor%x(col_first,1,2), n, 1._wp, residual(block_first(k),1,1), &
            residual(block_first(k),1,2), n)
        end do
      end do
      metric_residual = norm2(residual)/max(rhs_norm, tiny(1._wp))
    end if
    status = NEUTRAL_OK

  contains

    ! The rows of window(1):window(2) into the workspace window; status is that of the assembly.
    logical function pulled(window)
      integer, intent(in) :: window(2)

      call assemble_original(factor%window, status, window)
      pulled = status == NEUTRAL_OK
      if (pulled) pulled = size(factor%window) >= window(2)-window(1)+1
      if (status == NEUTRAL_OK) status = NEUTRAL_LINEAR_FAILURE
    end function pulled

    ! Rows of block b (original, unscaled) divided by their row scales into the leading columns of row%planes (real
    ! parts, then imaginary parts), in one pass per row. With new_scale the row scales are taken first (largest |Re|
    ! or |Im| of each row); false for a pattern other than the partition's or a zero row. A non-finite
    ! entry is left to the solve, whose solution it makes non-finite (refused there).
    logical function moved_to_planes(b, original, row, new_scale) result(moved)
      integer, intent(in) :: b
      type(block_row), intent(in) :: original
      type(block_row), intent(inout) :: row
      logical, intent(in) :: new_scale
      real(wp) :: scale(block_first(b+1)-block_first(b))
      integer :: size_b, first, width, col

      moved = .false.
      size_b = block_first(b+1)-block_first(b); first = block_first(b)
      if (original%low < 1 .or. original%low > b .or. original%high < b .or. original%high > nb) return
      if (.not. allocated(original%diagonal)) return
      width = block_first(original%high+1)-block_first(original%low)
      if (any(shape(original%diagonal) /= [size_b, width])) return
      if (new_scale) then
        scale = 0._wp
        do col = 1, width
          scale = max(scale, abs(real(original%diagonal(:,col), wp)), abs(aimag(original%diagonal(:,col))))
        end do
        if (any(scale <= tiny(1._wp))) return
        factor%row_scale(first:first+size_b-1) = scale
      end if
      row%low = original%low; row%high = original%high
      if (allocated(row%planes)) then
        if (any(shape(row%planes) /= [2*size_b, width+2*size_b])) deallocate(row%planes)
      end if
      if (.not. allocated(row%planes)) allocate(row%planes(2*size_b,width+2*size_b))
      do col = 1, width
        row%planes(:size_b,col) = real(original%diagonal(:,col), wp)/factor%row_scale(first:first+size_b-1)
        row%planes(size_b+1:,col) = aimag(original%diagonal(:,col))/factor%row_scale(first:first+size_b-1)
      end do
      moved = .true.
    end function moved_to_planes
  end subroutine solve_block_system

  ! Block LU of the plane rows in place: the Schur diagonal block D enters its real embedding [Dr -Di; Di Dr] in the
  ! trailing columns, factored there with partial pivoting (pivots), and the upper blocks become D^-1 A12 by its
  ! solves, so that the sweeps take products with the lower and upper blocks and the same solves for D.
  ! info = -1: blocks inconsistent with the partition block_first; info > 0: a singular diagonal block.
  subroutine factor_block_banded(rows, block_first, info)
    type(block_row), intent(inout) :: rows(:)
    integer, intent(in) :: block_first(:)
    integer, intent(out) :: info
    integer :: nb, b, j, size_b, size_other, d, e, lower, target, upper_width, lower_reach

    nb = size(rows)
    lower_reach = maxval([(b-rows(b)%low, b=1,nb)])
    do b = 1, nb
      size_b = block_first(b+1)-block_first(b)
      d = block_first(b)-block_first(rows(b)%low)+1
      e = size(rows(b)%planes,2)-2*size_b+1
      rows(b)%planes(:size_b,e:e+size_b-1) = rows(b)%planes(:size_b,d:d+size_b-1)
      rows(b)%planes(size_b+1:,e+size_b:) = rows(b)%planes(:size_b,d:d+size_b-1)
      rows(b)%planes(size_b+1:,e:e+size_b-1) = rows(b)%planes(size_b+1:,d:d+size_b-1)
      rows(b)%planes(:size_b,e+size_b:) = -rows(b)%planes(size_b+1:,d:d+size_b-1)
      if (allocated(rows(b)%pivots)) then
        if (size(rows(b)%pivots) /= 2*size_b) deallocate(rows(b)%pivots)
      end if
      if (.not. allocated(rows(b)%pivots)) allocate(rows(b)%pivots(2*size_b))
      call dgetrf(2*size_b, 2*size_b, rows(b)%planes(1,e), 2*size_b, rows(b)%pivots, info)
      if (info /= 0) then
        info = abs(info)
        return
      end if
      upper_width = block_first(rows(b)%high+1)-block_first(b+1)
      if (upper_width == 0) cycle
      call dgetrs('N', 2*size_b, upper_width, rows(b)%planes(1,e), 2*size_b, rows(b)%pivots, &
        rows(b)%planes(1,d+size_b), 2*size_b, info)
      if (info /= 0) return
      do j = b+1, min(nb,b+lower_reach)
        if (rows(j)%low > b) cycle
        if (rows(j)%high < rows(b)%high) then
          info = -1
          return
        end if
        size_other = block_first(j+1)-block_first(j)
        lower = block_first(b)-block_first(rows(j)%low)+1
        target = lower+size_b
        call plane_product('N', size_other, upper_width, size_b, -1._wp, rows(j)%planes(1,lower), &
          rows(j)%planes(size_other+1,lower), 2*size_other, rows(b)%planes(1,d+size_b), &
          rows(b)%planes(size_b+1,d+size_b), 2*size_b, 1._wp, rows(j)%planes(1,target), &
          rows(j)%planes(size_other+1,target), 2*size_other)
      end do
    end do
    info = 0
  end subroutine factor_block_banded

  ! (cr + i ci) <- beta (cr + i ci) + alpha op(ar + i ai) (br + i bi) on real planes: four real products, matrix-vector
  ! for one column. op(a) is m by k; with trans 'C' it is the conjugate transpose of a, stored k by m.
  subroutine plane_product(trans, m, n, k, alpha, ar, ai, lda, br, bi, ldb, beta, cr, ci, ldc)
    character(len=1), intent(in) :: trans
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    real(wp), intent(in) :: alpha, beta, ar(lda,*), ai(lda,*), br(ldb,*), bi(ldb,*)
    real(wp), intent(inout) :: cr(ldc,*), ci(ldc,*)
    real(wp) :: conjugate
    integer :: rows_a, cols_a
    character(len=1) :: op

    conjugate = 1._wp; op = 'N'; rows_a = m; cols_a = k
    if (trans == 'C') then
      conjugate = -1._wp; op = 'T'; rows_a = k; cols_a = m
    end if
    if (n == 1) then
      call dgemv(op, rows_a, cols_a, alpha, ar, lda, br, 1, beta, cr, 1)
      call dgemv(op, rows_a, cols_a, -conjugate*alpha, ai, lda, bi, 1, 1._wp, cr, 1)
      call dgemv(op, rows_a, cols_a, alpha, ar, lda, bi, 1, beta, ci, 1)
      call dgemv(op, rows_a, cols_a, conjugate*alpha, ai, lda, br, 1, 1._wp, ci, 1)
    else
      call dgemm(op, 'N', m, n, k, alpha, ar, lda, br, ldb, beta, cr, ldc)
      call dgemm(op, 'N', m, n, k, -conjugate*alpha, ai, lda, bi, ldb, 1._wp, cr, ldc)
      call dgemm(op, 'N', m, n, k, alpha, ar, lda, bi, ldb, beta, ci, ldc)
      call dgemm(op, 'N', m, n, k, conjugate*alpha, ai, lda, br, ldb, 1._wp, ci, ldc)
    end if
  end subroutine plane_product

  ! x <- A^-1 x, or A^-H x with adjoint (the transpose of the real embedding), on the plane factors of
  ! factor_block_banded; xr and xi hold the real and imaginary parts of x. Per block, the forward sweep takes one
  ! product with all lower blocks of the row (contiguous columns, as are the rows of x they meet) and the embedding
  ! solve for D, the backward sweep one product with all upper blocks.
  subroutine apply_block_inverse(rows, block_first, n, nt, xr, xi, adjoint)
    type(block_row), intent(in) :: rows(:)
    integer, intent(in) :: block_first(:), n, nt
    real(wp), intent(inout) :: xr(n,nt), xi(n,nt)
    logical, intent(in) :: adjoint
    real(wp), allocatable :: part(:,:)
    integer :: nb, b, j, size_b, size_other, d, c, reach, first, low, upper_width, widest, info

    nb = size(rows)
    if (nt == 0) return
    widest = maxval(block_first(2:)-block_first(:nb))
    allocate(part(2*widest,nt))
    if (.not. adjoint) then
      do b = 1, nb
        size_b = block_first(b+1)-block_first(b); first = block_first(b); low = block_first(rows(b)%low)
        d = first-low+1
        if (d > 1) call plane_product('N', size_b, nt, d-1, -1._wp, rows(b)%planes(1,1), rows(b)%planes(size_b+1,1), &
          2*size_b, xr(low,1), xi(low,1), n, 1._wp, xr(first,1), xi(first,1), n)
        part(:size_b,:) = xr(first:first+size_b-1,:); part(size_b+1:2*size_b,:) = xi(first:first+size_b-1,:)
        call dgetrs('N', 2*size_b, nt, rows(b)%planes(1,size(rows(b)%planes,2)-2*size_b+1), 2*size_b, rows(b)%pivots, &
          part, 2*widest, info)
        xr(first:first+size_b-1,:) = part(:size_b,:); xi(first:first+size_b-1,:) = part(size_b+1:2*size_b,:)
      end do
      do b = nb-1, 1, -1
        size_b = block_first(b+1)-block_first(b); first = block_first(b)
        d = first-block_first(rows(b)%low)+1
        upper_width = block_first(rows(b)%high+1)-block_first(b+1)
        if (upper_width > 0) call plane_product('N', size_b, nt, upper_width, -1._wp, rows(b)%planes(1,d+size_b), &
          rows(b)%planes(size_b+1,d+size_b), 2*size_b, xr(first+size_b,1), xi(first+size_b,1), n, 1._wp, xr(first,1), &
          xi(first,1), n)
      end do
    else
      reach = maxval([(rows(b)%high-b, b=1,nb)])
      do b = 2, nb
        size_b = block_first(b+1)-block_first(b); first = block_first(b)
        do j = max(1,b-reach), b-1
          if (rows(j)%high < b) cycle
          size_other = block_first(j+1)-block_first(j)
          c = first-block_first(rows(j)%low)+1
          call plane_product('C', size_b, nt, size_other, -1._wp, rows(j)%planes(1,c), rows(j)%planes(size_other+1,c), &
            2*size_other, xr(block_first(j),1), xi(block_first(j),1), n, 1._wp, xr(first,1), xi(first,1), n)
        end do
      end do
      reach = maxval([(b-rows(b)%low, b=1,nb)])
      do b = nb, 1, -1
        size_b = block_first(b+1)-block_first(b); first = block_first(b)
        do j = b+1, min(nb,b+reach)
          if (rows(j)%low > b) cycle
          size_other = block_first(j+1)-block_first(j)
          c = first-block_first(rows(j)%low)+1
          call plane_product('C', size_b, nt, size_other, -1._wp, rows(j)%planes(1,c), rows(j)%planes(size_other+1,c), &
            2*size_other, xr(block_first(j),1), xi(block_first(j),1), n, 1._wp, xr(first,1), xi(first,1), n)
        end do
        part(:size_b,:) = xr(first:first+size_b-1,:); part(size_b+1:2*size_b,:) = xi(first:first+size_b-1,:)
        call dgetrs('T', 2*size_b, nt, rows(b)%planes(1,size(rows(b)%planes,2)-2*size_b+1), 2*size_b, rows(b)%pivots, &
          part, 2*widest, info)
        xr(first:first+size_b-1,:) = part(:size_b,:); xi(first:first+size_b-1,:) = part(size_b+1:2*size_b,:)
      end do
    end if
  end subroutine apply_block_inverse

  ! radial_reach: Dr and Drr vanish beyond |i-ii| > radial_reach (prepare_stationary_grid), so the radial products
  ! run over the band only.
  ! With three global jets, higher_jets gathers d_rr and d_rtheta over the supplied interval on each ray.
  subroutine field_jets(f, Dr, Drr, Dt, Dtt, jets, first_order_only, radial_reach, &
      jet_count, higher_first, higher_last, higher_jets)
    real(wp), intent(in) :: f(:,:), Dr(:,:), Drr(:,:), Dt(:,:), Dtt(:,:)
    real(wp), allocatable, intent(out) :: jets(:,:,:)
    logical, intent(in), optional :: first_order_only
    integer, intent(in), optional :: radial_reach, jet_count, higher_first(:), higher_last(:)
    real(wp), allocatable, intent(out), optional :: higher_jets(:,:,:)
    integer :: i, j, lo, hi, count_jets, local_node

    count_jets = 6
    if (present(jet_count)) count_jets = jet_count
    allocate(jets(count_jets,size(f,1),size(f,2)))
    jets(1,:,:) = f
    if (present(radial_reach)) then
      do i = 1, size(f,1)
        lo = max(1, i-radial_reach); hi = min(size(f,1), i+radial_reach)
        jets(2,i,:) = matmul(Dr(i,lo:hi), f(lo:hi,:))
      end do
    else
      jets(2,:,:) = matmul(Dr, f)
    end if
    if (count_jets == 2) return
    jets(3,:,:) = matmul(f, transpose(Dt))
    if (present(higher_jets) .and. present(higher_first) .and. present(higher_last)) then
      allocate(higher_jets(2,max(0,maxval(higher_last-higher_first+1)),size(f,2)))
      higher_jets = 0._wp
      do j = 1, size(f,2)
        do i = higher_first(j), higher_last(j)
          lo = 1; hi = size(f,1)
          if (present(radial_reach)) then
            lo = max(lo,i-radial_reach); hi = min(hi,i+radial_reach)
          end if
          local_node = i-higher_first(j)+1
          higher_jets(1,local_node,j) = dot_product(Drr(i,lo:hi), f(lo:hi,j))
          higher_jets(2,local_node,j) = dot_product(Dr(i,lo:hi), jets(3,lo:hi,j))
        end do
      end do
    end if
    if (count_jets == 3) return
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
