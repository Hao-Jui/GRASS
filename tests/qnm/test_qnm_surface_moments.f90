program test_qnm_surface_moments
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite
  use precision_mod, only: wp
  use para_mod, only: eos_file, r_e, Omega_e, h_center, enthalpy_min, SMAX, DS, SDIV, MDIV, s_gp, &
    initialize_theory, active_theory, THEORY_GR, solver_type, angular_collocation, COLLOCATION_LEG, shooting, &
    SHOOT_FIX2_RP, r_ratio, e_center, p_center, C, KSCALE
  use eos_mod, only: loadEos, pe_at_h, tail_gamma, p_at_e, h_at_p
  use grid_mod, only: make_grid, GridTrig
  use sphere_mod, only: sphere
  use rotation_solver_mod, only: rotation_solver
  use green_evaluation_mod, only: green_evaluate
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use perturbation_grid_mod, only: surface_product_quadrature, surface_power_moments, surface_product_set, &
    surface_product_points, surface_moment_rows, add_surface_matter, uniform_background_enthalpy, SURFACE_PRODUCT_NODES, &
    fitted_panel_rule, FITTED_PANEL_NODES, SURFACE_KERNEL_HALF_WIDTH
  use ope_eq_mod, only: deriv_s_and_ss_1d
  use toolkit_mod, only: interp_stencil, interp
  use spectral_hub_mod, only: gauss_legendre
  use test_utils, only: assert_true, max_or_nan, test_summary
  implicit none

  integer, parameter :: ns = 25, aligned = 15
  real(wp) :: h, x, q, beta, exact_power, power_error, slope_error, cut, nan, inf
  real(wp) :: nodes(ns), potential(4,ns,1), background(4,ns,1), offsets(7), wet(2)
  real(wp) :: powers(0:7), gx12(12), gw12(12), grid17(17), weights(11), slopes(11), plain(11), values(17)
  real(wp) :: polynomial_slope, totals(2,7), gap(2,2), readout_gap(2)
  real(wp), allocatable :: point_x(:), point_w(:,:,:), point_q(:,:,:), point_log_h(:), point_ratio(:)
  integer, allocatable :: point_ray(:), point_cell(:)
  type(surface_product_set) :: products
  integer :: first, first_plain, i, j, k, unit, status, n, part
  logical :: ordered
  character(256) :: input
  character(64) :: tails(3)
  namelist /surface_manufactured/ offsets, eos_file, tails

  call get_command_argument(1, input)
  open(newunit=unit, file=trim(input), status='old', action='read')
  read(unit, nml=surface_manufactured)
  close(unit)
  write(*, nml=surface_manufactured)
  h = SMAX/real(ns-1,wp)

  ! Product-rule integrals: the cut cell (f = 1) against Beta(k+1,q) = k!/(q(q+1)..(q+k)), a thin panel (series)
  ! and a deep panel (primitives) against 12-point Gauss of the smooth integrand.
  call gauss_legendre(12, gx12, gw12)
  power_error = 0._wp
  do n = 1, 3
    q = 1._wp
    if (n == 2) q = 1.25_wp
    if (n == 3) q = 3._wp
    call surface_power_moments([0.2_wp,0.5_wp], 0.5_wp, q, powers)
    do k = 0, 7
      beta = 1._wp/q
      do i = 1, k
        beta = beta*real(i,wp)/(q+real(i,wp))
      end do
      power_error = max_or_nan([power_error, abs(powers(k)-beta)/beta])
    end do
    do j = 1, 2
      wet = [0.2_wp, merge(0.21_wp, 0.35_wp, j == 1)]
      call surface_power_moments(wet, 0.5_wp, q, powers)
      do k = 0, 7
        exact_power = 0._wp
        do i = 1, 12
          exact_power = exact_power+gw12(i)*gx12(i)**k*(1._wp-(wet(2)-wet(1))/(0.5_wp-wet(1))*gx12(i))**(q-1._wp)
        end do
        power_error = max_or_nan([power_error, abs(powers(k)-exact_power)/exact_power])
      end do
    end do
  end do
  write(*,'(A,ES24.15)') 'SURFACE_POWER_INTEGRALS max relative error ', power_error
  call assert_true('product-rule power integrals match Beta and Gauss references', power_error <= 1.e-12_wp)
  call surface_power_moments([0.2_wp,0.2_wp], 0.5_wp, 1._wp, powers)
  call assert_true('zero-width panel gives zero integrals', all(powers == 0._wp))
  call fitted_rule_check()

  ! interp_stencil: the default weights are unchanged by the slope option, which differentiates degree 8 exactly.
  grid17 = [(0.05_wp*real(i,wp), i = 0, 16)]
  values = 1._wp+grid17*(0.3_wp-grid17**2*(2._wp-grid17**5))
  call interp_stencil(grid17(1:12), 0.523_wp, first_plain, plain)
  call interp_stencil(grid17(1:12), 0.523_wp, first, weights, derivative_weights=slopes)
  polynomial_slope = 0.3_wp-6._wp*0.523_wp**2+8._wp*0.523_wp**7
  slope_error = abs(sum(slopes*values(first:first+10))-polynomial_slope)/abs(polynomial_slope)
  write(*,'(A,ES24.15)') 'ONE_SIDED_SLOPE relative error ', slope_error
  call assert_true('slope option leaves the weights bitwise', first == first_plain .and. all(weights == plain))
  call assert_true('one-sided slope weights differentiate degree 8', slope_error <= 1.e-10_wp)

  ! With the surface power: slopes of a quadratic plus (s_*-s)_+**2.25 at twelve points of the three wet cells below a
  ! mid-cell surface; the plain interpolant keeps the O(h**1.25) slope error of the power.
  cut = grid17(9)+0.37_wp*0.05_wp
  values = 1._wp+grid17*(0.3_wp-2._wp*grid17)+0.5_wp*max(cut-grid17, 0._wp)**2.25_wp
  readout_gap = 0._wp
  do i = 1, 12
    x = cut-0.05_wp*(real(i,wp)-0.5_wp)/4._wp
    polynomial_slope = 0.3_wp-4._wp*x-1.125_wp*(cut-x)**1.25_wp
    call interp_stencil(grid17, x, first, weights, slopes)
    readout_gap(2) = max_or_nan([readout_gap(2), abs(sum(slopes*values(first:first+10))-polynomial_slope)])
    call interp_stencil(grid17, x, first, weights, slopes, cut, 2.25_wp)
    readout_gap(1) = max_or_nan([readout_gap(1), abs(sum(slopes*values(first:first+10))-polynomial_slope)])
  end do
  write(*,'(A,2ES24.15)') 'SURFACE_READOUT slope error with and without the power ', readout_gap
  call assert_true('surface power readout beats the plain slope at the surface', &
    readout_gap(1) <= 1.e-8_wp .and. readout_gap(2) > 1.e-8_wp)

  call shared_body_check()

  ! The background: the cell-rule sphere of the namelist EOS at e_c = 2e15 g/cm^3 (241 x 41), its Green representation
  ! on the nodes; the enthalpy above the floor is moved by h_center so that it vanishes at a chosen node. The nodes are
  ! every tenth solver node, the same uniform grid on [0, SMAX] as exact nodes of the representation.
  call solve_sphere()
  nodes = s_gp(1:SDIV:10)
  call green_profile(nodes, background(:,:,1))
  potential = background
  call place_zero(nodes(aligned))
  cut = nodes(aligned)+0.01_wp*h
  call surface_product_quadrature(nodes, [0.5_wp], potential, [cut], status, products)
  call assert_true('finite product set', status == NEUTRAL_OK)
  if (status == NEUTRAL_OK) then
    block
      integer, parameter :: half_width = SURFACE_KERNEL_HALF_WIDTH
      real(wp), parameter :: exact_weights(-2:2) = [1._wp/90._wp, -23._wp/180._wp, 37._wp/30._wp, &
        -23._wp/180._wp, 1._wp/90._wp]
      real(wp), parameter :: old_weights(-4:4) = [1._wp/3150._wp, -109._wp/25200._wp, 43._wp/1400._wp, &
        -4343._wp/25200._wp, 1627._wp/1260._wp, -4343._wp/25200._wp, 43._wp/1400._wp, -109._wp/25200._wp, 1._wp/3150._wp]
      real(wp), parameter :: exponents(3) = [0._wp, 0.25_wp, 2._wp], theta_values(3) = [0.1_wp, 0.5_wp, 1._wp]
      real(wp) :: u(-10:8), first_difference(-10:8), second_difference(-10:8), hat_averages(-12:9), moments(0:1)
      real(wp) :: saved_ds, a, theta, width, scale, kernel_error, identity_error, wrong_gap, case_gap
      integer :: a_index, theta_index

      kernel_error = max_or_nan(abs(products%kernel-exact_weights))
      identity_error = 0._wp; wrong_gap = huge(1._wp)
      saved_ds = DS; DS = 1._wp
      do a_index = 1, size(exponents)
        a = exponents(a_index)
        do theta_index = 1, size(theta_values)
          theta = theta_values(theta_index)
          u = [(max(theta-real(i,wp),0._wp)**(a+2._wp)/((a+1._wp)*(a+2._wp)), i = -10, 8)]
          call deriv_s_and_ss_1d(u, first_difference, second_difference)
          hat_averages = 0._wp
          do i = lbound(hat_averages,1), 0
            wet = [real(i,wp), min(real(i+1,wp),theta)]
            call surface_power_moments(wet, theta, a+1._wp, moments)
            width = wet(2)-wet(1)
            scale = width*(theta-wet(1))**a
            hat_averages(i:i+1) = hat_averages(i:i+1)+scale*[moments(0)-width*moments(1), width*moments(1)]
          end do
          case_gap = 0._wp
          do i = -7, 5
            identity_error = max_or_nan([identity_error, &
              abs(sum(products%kernel*hat_averages(i-half_width:i+half_width))-second_difference(i))])
            case_gap = max_or_nan([case_gap, abs(sum(old_weights*hat_averages(i-4:i+4))-second_difference(i))])
          end do
          wrong_gap = min(wrong_gap, case_gap)
        end do
      end do
      DS = saved_ds
      write(*,'(A,3ES24.15)') 'SURFACE_KERNEL weight error, seven-point identity error, smallest old-kernel gap ', &
        kernel_error, identity_error, wrong_gap
      call assert_true('five-hat kernel equals the exact weights', kernel_error <= 1.e-14_wp)
      call assert_true('five-hat moments match the seven-point second difference', identity_error <= 1.e-12_wp)
      call assert_true('old nine-hat kernel fails the seven-point identity', wrong_gap > 1.e-4_wp)
    end block
    call assert_true('rows span the cut cell, cells start three below the first row', products%first(1) >= 4 .and. &
      products%first(1) <= aligned .and. products%last(1) == aligned+3 .and. &
      any(products%w(:,:,:,:,aligned,1) /= 0._wp) .and. any(products%w(:,:,:,:,products%first(1)-3,1) /= 0._wp) .and. &
      all(products%w(:,:,:,:,:products%first(1)-4,1) == 0._wp))
    call assert_true('product nodes lie on the wet cell', all(products%x(:,2,aligned,1) > nodes(aligned) .and. &
      products%x(:,2,aligned,1) < cut) .or. all(products%x(:,1,aligned,1) > nodes(aligned)))
    call assert_true('no weight beyond the cut cell', all(products%w(:,:,:,:,aligned+1:,1) == 0._wp))
    call assert_true('enthalpy model inside the fluid on the wet product nodes', &
      all(pack(products%log_h(:,:,:,1), products%x(:,:,:,1) > 0._wp) > enthalpy_min))
    ! The flattened points follow the set in ray, cell, part and node order.
    call surface_product_points(products, nodes, [0.5_wp], r_e, point_x, point_ray, point_cell, point_w, &
      point_q, point_log_h, point_ratio)
    ordered = size(point_x) == count(any(any(any(products%w /= 0._wp, dim=1), dim=1), dim=1))*SURFACE_PRODUCT_NODES
    k = 0
    do i = 1, ns
      do part = 1, 2
        if (all(products%w(:,:,:,part,i,1) == 0._wp) .or. .not. ordered) cycle
        do n = 1, SURFACE_PRODUCT_NODES
          k = k+1
          ordered = ordered .and. point_x(k) == products%x(n,part,i,1) .and. point_cell(k) == i .and. &
            point_ray(k) == 1 .and. all(point_w(:,:,k) == products%w(n,:,:,part,i,1)) .and. &
            point_log_h(k) == products%log_h(n,part,i,1) .and. point_ratio(k) >= 0._wp .and. point_ratio(k) < 1._wp
        end do
      end do
    end do
    call assert_true('flattened product points follow the set', ordered .and. k == size(point_x))
  end if
  ! A surface near the centre: the first row stops one cell from it (fixed start, full weight).
  call place_zero(nodes(9))
  call surface_product_quadrature(nodes(:13), [0.5_wp], potential(:,:13,:), [nodes(9)+0.01_wp*h], status, products)
  call assert_true('rows near the centre start one cell from it', status == NEUTRAL_OK)
  if (status == NEUTRAL_OK) call assert_true('rows near the centre start one cell from it', &
    products%first(1) == SURFACE_KERNEL_HALF_WIDTH+2 .and. products%first_weight(1) == 1._wp)
  call place_zero(nodes(aligned))
  ! The surface on a node and within 1e-3..1e-7 cells of it: finite sets whose total weights on the cells next to the
  ! cut move continuously (the inner end of the cells follows the last node, a separate event).
  totals = 0._wp
  do j = 1, size(offsets)
    cut = nodes(aligned)+h*offsets(j)
    call surface_product_quadrature(nodes, [0.5_wp], potential, [cut], status, products)
    call assert_true('surface on or next to a node accepted', status == NEUTRAL_OK)
    if (status /= NEUTRAL_OK) cycle
    call assert_true('weights finite with the surface on or next to a node', all(ieee_is_finite(products%w)))
    do k = 1, 2
      totals(k,j) = sum(products%w(:,:,k,:,aligned-4:,1))
    end do
  end do
  ! offsets: 0, then +-1e-3, +-1e-5, +-1e-7 cells about the node. A jump across the node would not shrink with the
  ! offset; the total weights move linearly with it.
  gap(:,1) = abs(totals(:,5)-totals(:,4))/abs(totals(:,1))
  gap(:,2) = abs(totals(:,7)-totals(:,6))/abs(totals(:,1))
  write(*,'(A,4ES24.15)') 'SURFACE_NODE_CROSSING relative change of the total weights over 2e-5, 2e-7 cells ', gap
  call assert_true('total weights continuous as the surface crosses a node', &
    all(gap(:,2) <= 0.02_wp*gap(:,1)+1.e-14_wp))
  nan = ieee_value(0._wp, ieee_quiet_nan); inf = ieee_value(0._wp, ieee_positive_inf)
  do j = 1, 5
    select case (j)
    case (1); cut = nodes(1)
    case (2); cut = nodes(ns-1)
    case (3); cut = nodes(ns)
    case (4); cut = nan
    case (5); cut = inf
    end select
    call surface_product_quadrature(nodes, [0.5_wp], potential, [cut], status, products)
    call assert_true('invalid cutoff refused', status == NEUTRAL_BAD_INPUT)
  end do
  call surface_product_quadrature(nodes, [0.5_wp], potential, nodes(:0), status, products)
  call assert_true('missing ray cutoff refused', status == NEUTRAL_BAD_INPUT)
  nodes(2) = nodes(1)
  call surface_product_quadrature(nodes, [0.5_wp], potential, [nodes(aligned)], status, products)
  call assert_true('zero-width native cell refused', status == NEUTRAL_BAD_INPUT)
  nodes(2) = s_gp(11)
  potential = 0._wp
  call surface_product_quadrature(nodes, [0.5_wp], potential, [nodes(aligned)], status, products)
  call assert_true('surface without a simple enthalpy zero refused', status == NEUTRAL_BAD_INPUT)
  potential(1,aligned,1) = nan
  call surface_product_quadrature(nodes, [0.5_wp], potential, [nodes(aligned)], status, products)
  call assert_true('non-finite surface geometry refused', status == NEUTRAL_BAD_INPUT)
  potential = background
  do i = 2, ns-1
    x = r_e*nodes(i)/(1._wp-nodes(i))
    potential(4,i,1) = 2._wp/(x*sqrt(0.75_wp))
    potential(1,i,1) = potential(1,i,1)-log(1.e-30_wp)
  end do
  call surface_product_quadrature(nodes, [0.5_wp], potential, [nodes(aligned)], status, products)
  call assert_true('spacelike surface geometry refused', status == NEUTRAL_BAD_INPUT)
  do j = 1, size(tails)
    call crossing_check(trim(tails(j)))
  end do
  call test_summary('qnm_surface_moments')

contains

  ! fitted_panel_rule: positive and exact for (s_*-s)**a times polynomials of degree 2n-1 on tail panels (a = 0.25,
  ! 1, 3, 9, 19; panels at the midpoints of a uniform grid) and for polynomials of degree 2n-1 left of the tail join;
  ! the integral of a fixed integrand changes to first order when the join or the surface passes a panel end; invalid
  ! breakpoints refused.
  subroutine fitted_rule_check()
    integer, parameter :: cells = 24, n = FITTED_PANEL_NODES
    real(wp), parameter :: surface = 0.4871_wp, join = 0.4_wp, exponents(5) = [0.25_wp, 1._wp, 3._wp, 9._wp, 19._wp]
    real(wp), parameter :: offsets(3) = [1.e-3_wp, 1.e-5_wp, 1.e-7_wp]
    real(wp) :: spacing, midpoints(cells), coefficients(0:2*n-1), exact, rule_error, mixed_error, base, jumps(2,3)
    real(wp) :: decay
    real(wp), allocatable :: x(:), w(:)
    integer :: case_index, k, status, o, side
    logical :: positive

    spacing = 0.5_wp/real(cells,wp)
    midpoints = [((real(k,wp)-0.5_wp)*spacing, k = 1, cells)]
    coefficients = [((-1._wp)**k/real(k+1,wp), k = 0, 2*n-1)]
    rule_error = 0._wp
    positive = .true.
    do case_index = 1, size(exponents)
      call fitted_panel_rule([0._wp, pack(midpoints, midpoints < surface), surface], 0._wp, exponents(case_index), &
        x, w, status)
      call assert_true('tail-only fitted rule accepted', status == NEUTRAL_OK)
      positive = positive .and. all(w > 0._wp)
      exact = 0._wp
      do k = 0, 2*n-1
        exact = exact+coefficients(k)*surface**(exponents(case_index)+k+1)/(exponents(case_index)+k+1)
      end do
      rule_error = max_or_nan([rule_error, &
        abs(sum(w*tail_integrand(x, exponents(case_index), 2*n-1))-exact)/abs(exact)])
    end do
    call fitted_panel_rule([0._wp, pack(midpoints, midpoints < join), join, &
      pack(midpoints, midpoints > join .and. midpoints < surface), surface], join, 1._wp, x, w, status)
    exact = 0._wp
    do k = 0, n-1
      exact = exact+coefficients(k)*surface**(k+2)/real(k+2,wp)
    end do
    mixed_error = abs(sum(w*tail_integrand(x, 1._wp, n-1))-exact)/abs(exact)
    write(*,'(A,2ES24.15)') 'FITTED_RULE exactness, tail-only and mixed (relative) ', rule_error, mixed_error
    call assert_true('fitted rule weights positive on tail panels up to a = 19', positive)
    call assert_true('fitted rule exact for (s_*-s)**a times degree 2n-1 on tail panels', rule_error <= 1.e-12_wp)
    call assert_true('fitted rule exact for degree 2n-1 left of the join', status == NEUTRAL_OK .and. &
      mixed_error <= 1.e-12_wp)

    ! The join (row 1) and the surface (row 2) passing the panel end at midpoints(20) by +-offset cells.
    jumps = 0._wp
    do o = 1, size(offsets)
      do side = -1, 1, 2
        call fitted_panel_rule([0._wp, pack(midpoints, midpoints < midpoints(20)+side*offsets(o)*spacing), &
          midpoints(20)+side*offsets(o)*spacing, pack(midpoints, midpoints > midpoints(20)+side*offsets(o)*spacing &
          .and. midpoints < surface), surface], midpoints(20)+side*offsets(o)*spacing, 0.25_wp, x, w, status)
        call assert_true('fitted rule with the join at a panel end accepted', status == NEUTRAL_OK)
        jumps(1,o) = jumps(1,o)+side*sum(w*smooth_integrand(x, surface))
        base = midpoints(20)+side*offsets(o)*spacing
        call fitted_panel_rule([0._wp, pack(midpoints, midpoints < base), base], join, 0.25_wp, x, w, status)
        call assert_true('fitted rule with the surface at a panel end accepted', status == NEUTRAL_OK)
        jumps(2,o) = jumps(2,o)+side*sum(w*smooth_integrand(x, base))
      end do
    end do
    write(*,'(A,6ES12.4)') 'FITTED_RULE crossing jumps (join; surface) at 1e-3, 1e-5, 1e-7 cells ', &
      jumps(1,:), jumps(2,:)
    ! Per row: linear (or faster) decay of the jump over two decades of the offset, or a jump at rounding level.
    decay = 0._wp
    do k = 1, 2
      if (maxval(abs(jumps(k,:))) <= 1.e-14_wp) cycle
      decay = max_or_nan([decay, abs(jumps(k,2))/abs(jumps(k,1)), abs(jumps(k,3))/abs(jumps(k,2))])
    end do
    call assert_true('fitted rule continuous to first order as a breakpoint passes a panel end', decay <= 2.e-2_wp)

    call fitted_panel_rule([0._wp, 0.3_wp, 0.2_wp, surface], join, 0.25_wp, x, w, status)
    call assert_true('decreasing breakpoints refused', status == NEUTRAL_BAD_INPUT)
    call fitted_panel_rule([0._wp, 0.3_wp, surface], join, -0.5_wp, x, w, status)
    call assert_true('negative tail exponent refused', status == NEUTRAL_BAD_INPUT)
    call fitted_panel_rule([0._wp, ieee_value(1._wp, ieee_quiet_nan), surface], join, 0.25_wp, x, w, status)
    call assert_true('non-finite breakpoint refused', status == NEUTRAL_BAD_INPUT)
    call fitted_panel_rule([0._wp, 0.3_wp, 0.3_wp, surface], join, 0.25_wp, x, w, status)
    call assert_true('repeated breakpoint gives an empty panel', status == NEUTRAL_OK .and. size(x) == 2*n)
  end subroutine fitted_rule_check

  ! (s_*-s)**a sum_k (-1)**k/(k+1) (s_*-s)**k, k <= top, with s_* = 0.4871 (fitted_rule_check).
  elemental real(wp) function tail_integrand(s, a, top) result(f)
    real(wp), intent(in) :: s, a
    integer, intent(in) :: top
    integer :: k

    f = 0._wp
    do k = 0, top
      f = f+(-1._wp)**k/real(k+1,wp)*(0.4871_wp-s)**(a+k)
    end do
  end function tail_integrand

  elemental real(wp) function smooth_integrand(s, cut) result(f)
    real(wp), intent(in) :: s, cut

    f = (cut-s)**0.25_wp*exp(s)
  end function smooth_integrand

  ! surface_moment_rows against hand-assembled rows, its lambda jets against central differences of the carrier, and
  ! add_surface_matter's jet map.
  subroutine shared_body_check()
    integer, parameter :: n = 21, lo = 9, hi = 11
    real(wp), parameter :: step = 1.e-4_wp
    real(wp) :: s(n), kernel(-SURFACE_KERNEL_HALF_WIDTH:SURFACE_KERNEL_HALF_WIDTH), phase(n), w(2,2,2), xs(2), &
      x_phase(2), scale, gaps(4)
    complex(wp) :: factor(n), x_factor(2), density(1,1,2), sources(1,1,0:2,2), matter(1,1,1,0:2,2)
    complex(wp) :: rows(1,1,0:2,lo:hi), nodal(1,1,1,0:2,lo:hi), dmatter(1,1,1,0:2,2)
    complex(wp) :: delta(1,1,lo:hi,0:2), zeroth(1,1,1,lo:hi,0:2), first_moment(1,1,1,lo:hi,0:2)
    complex(wp) :: shifted(1,1,lo:hi,0:0,2), shifted_zeroth(1,1,1,lo:hi,0:0,2), expected(3), block(1,1,6), lambda
    integer :: cell(2), d, i, sign_index, point, endpoint, node

    s = [(0.04_wp*real(i-1,wp), i = 1, n)]
    kernel = [(0.01_wp*real(d+7,wp), d = lbound(kernel,1), ubound(kernel,1))]
    cell = [lo, hi-1]
    xs = [s(lo)+0.3_wp*(s(lo+1)-s(lo)), s(hi-1)+0.7_wp*(s(hi)-s(hi-1))]
    w(:,:,1) = reshape([0.2_wp, 0.1_wp, 0.4_wp, 0.3_wp], [2,2]); w(:,:,2) = reshape([0.5_wp, 0.6_wp, 0.7_wp, 0.8_wp], [2,2])
    density(1,1,:) = [(1.5_wp,0.5_wp), (0.25_wp,-1._wp)]
    sources = 0._wp; sources(1,1,0,:) = [(2._wp,1._wp), (-1._wp,0.5_wp)]
    matter = 0._wp; matter(1,1,1,0,:) = [(0.75_wp,0._wp), (1.25_wp,-0.5_wp)]
    dmatter = 0._wp; dmatter(1,1,1,0,:) = [(0.3_wp,0.2_wp), (-0.4_wp,0._wp)]
    rows = 0._wp; nodal = 0._wp
    do i = lo, hi
      rows(1,1,0,i) = cmplx(real(i,wp), 1._wp, wp)
      nodal(1,1,1,0,i) = cmplx(0.5_wp*real(i,wp), -0.25_wp, wp)
    end do
    ! Carrier 1: row lo by hand (the points deposit at hats lo, lo+1 and hi-1, hi, each times kernel(hat-lo)), minus
    ! the row's own nodal row and matter.
    factor = (1._wp, 0._wp); phase = 0._wp; x_factor = (1._wp, 0._wp); x_phase = 0._wp
    call surface_moment_rows(kernel, lo, hi, 1._wp, s, factor, phase, cell, xs, w, x_factor, x_phase, density, &
      sources(:,:,0:0,:), &
      matter(:,:,:,0:0,:), rows(:,:,0:0,:), nodal(:,:,:,0:0,:), delta(:,:,:,0:0), zeroth(:,:,:,:,0:0), &
      first_moment(:,:,:,:,0:0), dmatter(:,:,:,0:0,:))
    expected = [-rows(1,1,0,lo), -nodal(1,1,1,0,lo), (0._wp,0._wp)]
    do point = 1, 2
      do endpoint = 1, 2
        node = cell(point)+endpoint-1
        expected(1) = expected(1)+kernel(node-lo)*(w(endpoint,1,point)*density(1,1,point)+ &
          w(endpoint,2,point)*sources(1,1,0,point))
        expected(2) = expected(2)+kernel(node-lo)*(w(endpoint,2,point)*matter(1,1,1,0,point)+ &
          w(endpoint,1,point)*dmatter(1,1,1,0,point))
        expected(3) = expected(3)+kernel(node-lo)*(xs(point)-s(lo))*(w(endpoint,2,point)*matter(1,1,1,0,point)+ &
          w(endpoint,1,point)*dmatter(1,1,1,0,point))
      end do
    end do
    gaps(1) = max(abs(delta(1,1,lo,0)-expected(1)), abs(zeroth(1,1,1,lo,0)-expected(2)), &
      abs(first_moment(1,1,1,lo,0)-expected(3)))/maxval(abs(expected))
    write(*,'(A,ES24.15)') 'SHARED_BODY hand-assembled row relative gap ', gaps(1)
    call assert_true('surface_moment_rows equals the hand-assembled corrected row', gaps(1) <= 1.e-14_wp)
    ! Outgoing-type carrier c = (1-s) exp(-lambda phi(s)): orders 1 and 2 against central differences in lambda.
    lambda = (0.3_wp, 0.8_wp)
    phase = 2._wp*s+s**2; x_phase = 2._wp*xs+xs**2
    call carried(lambda, factor, x_factor)
    sources(1,1,1,:) = [(0.1_wp,-0.2_wp), (0.3_wp,0._wp)]; matter(1,1,1,1,:) = [(0.2_wp,0.1_wp), (0._wp,0.4_wp)]
    rows(1,1,1,:) = (0.05_wp,0.02_wp); nodal(1,1,1,1,:) = (-0.03_wp,0.01_wp)
    call surface_moment_rows(kernel, lo, hi, 1._wp, s, factor, phase, cell, xs, w, x_factor, x_phase, density, &
      sources(:,:,0:1,:), matter(:,:,:,0:1,:), rows(:,:,0:1,:), nodal(:,:,:,0:1,:), delta(:,:,:,0:1), &
      zeroth(:,:,:,:,0:1), first_moment(:,:,:,:,0:1))
    do sign_index = 1, 2
      call carried(lambda+real(3-2*sign_index,wp)*step, factor, x_factor)
      call surface_moment_rows(kernel, lo, hi, 1._wp, s, factor, phase, cell, xs, w, x_factor, x_phase, density, &
        sources(:,:,0:0,:)+real(3-2*sign_index,wp)*step*sources(:,:,1:1,:), &
        matter(:,:,:,0:0,:)+real(3-2*sign_index,wp)*step*matter(:,:,:,1:1,:), &
        rows(:,:,0:0,:)+real(3-2*sign_index,wp)*step*rows(:,:,1:1,:), &
        nodal(:,:,:,0:0,:)+real(3-2*sign_index,wp)*step*nodal(:,:,:,1:1,:), shifted(:,:,:,:,sign_index), &
        shifted_zeroth(:,:,:,:,:,sign_index), first_moment(:,:,:,:,0:0))
    end do
    gaps(2) = maxval(abs((shifted(1,1,:,0,1)-shifted(1,1,:,0,2))/(2._wp*step)-delta(1,1,:,1)))/maxval(abs(delta(1,1,:,1)))
    gaps(3) = maxval(abs((shifted_zeroth(1,1,1,:,0,1)-shifted_zeroth(1,1,1,:,0,2))/(2._wp*step)-zeroth(1,1,1,:,1)))/ &
      maxval(abs(zeroth(1,1,1,:,1)))
    write(*,'(A,2ES24.15)') 'SHARED_BODY lambda jets against central differences (rows, matter) ', gaps(2:3)
    call assert_true('surface_moment_rows lambda jets match central differences', max(gaps(2), gaps(3)) <= 1.e-7_wp)
    ! add_surface_matter: zeroth to jets 1..nj, dr/ds times the first moments of jets 1, 2, 3 to jets 2, 4, 5.
    block = (1._wp, 0._wp)
    scale = 3._wp
    call add_surface_matter(block, reshape([(1._wp,0._wp), (2._wp,0._wp), (3._wp,0._wp)], [1,1,3]), &
      reshape([(4._wp,0._wp), (5._wp,0._wp), (6._wp,0._wp)], [1,1,3]), scale)
    gaps(4) = maxval(abs(block(1,1,:)-[(2._wp,0._wp), (15._wp,0._wp), (4._wp,0._wp), (16._wp,0._wp), (19._wp,0._wp), &
      (1._wp,0._wp)]))
    block = (1._wp, 0._wp)
    call add_surface_matter(block, reshape([(1._wp,0._wp)], [1,1,1]), reshape([(4._wp,0._wp)], [1,1,1]), scale)
    gaps(4) = max(gaps(4), maxval(abs(block(1,1,:)-[(2._wp,0._wp), (13._wp,0._wp), (1._wp,0._wp), (1._wp,0._wp), &
      (1._wp,0._wp), (1._wp,0._wp)])))
    call assert_true('add_surface_matter maps value and first moments onto the node jets', gaps(4) == 0._wp)
  end subroutine shared_body_check

  ! c = (1-s) exp(-lambda phi) at the nodes and the points of shared_body_check.
  subroutine carried(lambda, factor, x_factor)
    complex(wp), intent(in) :: lambda
    complex(wp), intent(out) :: factor(:), x_factor(:)
    real(wp) :: s(21), xs(2)
    integer :: i

    s = [(0.04_wp*real(i-1,wp), i = 1, 21)]
    xs = [s(9)+0.3_wp*(s(10)-s(9)), s(10)+0.7_wp*(s(11)-s(10))]
    factor = (1._wp-s)*exp(-lambda*(2._wp*s+s**2))
    x_factor = (1._wp-xs)*exp(-lambda*(2._wp*xs+xs**2))
  end subroutine carried

  ! Rows across a node: the background's enthalpy profile whose surface sits offset cells from node 52 of 61 (outside
  ! the star, s = 0.69), background and cut moved together (place_zero), so the nodal fluid samples flip at the
  ! crossing. Shared-body rows D = f + delta of a density term (1+s per unit response) and an e+p term (1+s per unit
  ! e+p); the previous rows R_i = f_i + <f>_i - sum_d k(d) f_(i+d) (k the hat moments of the interp cardinals) as the
  ! wrong variant. Their nodal sample moves like offset**(1/(Gamma-1)-1), so the previous density rows jump for
  ! Gamma > 3/2.
  subroutine crossing_check(tail)
    character(*), intent(in) :: tail
    integer, parameter :: m = 61, crossed = 52
    type(surface_product_set) :: set
    real(wp), save :: profile(4,m,1)
    logical, save :: profiled = .false.
    real(wp) :: grid(m), spacing, f(m,2), shifted(m,2,2,2), crossing_gaps(2,2,3)
    real(wp) :: cardinal_kernel(-6:4), cardinal_nodes(-8:8), cardinal_unit(-8:8), kx(8), kw(8)
    real(wp) :: unit_kernel(-SURFACE_KERNEL_HALF_WIDTH:SURFACE_KERNEL_HALF_WIDTH)
    real(wp) :: y, cardinal, surface_cut, log_h, p, e, response, node_phase(m)
    real(wp), allocatable :: px(:), pw(:,:,:), pq(:,:,:), plog(:), pratio(:), point_phase(:)
    integer, allocatable :: pray(:), pcell(:)
    complex(wp) :: node_ones(m)
    complex(wp), allocatable :: density(:,:,:), sources(:,:,:,:), no_matter(:,:,:,:,:), no_nodal(:,:,:,:,:), &
      nodal(:,:,:,:), deltas(:,:,:,:), zeroth(:,:,:,:,:), first_moment(:,:,:,:,:), point_ones(:)
    integer :: pair, side, kind_index, variant, node_index, d, piece, g, lo, hi, set_status
    logical :: refused

    spacing = 0.8_wp/real(m-1,wp)
    grid = [(real(node_index-1,wp)*spacing, node_index = 1, m)]
    ! The profile on the grid is taken once, with the EOS of the solve; the cuts and the cells of the product sets lie
    ! outside the star, where the Green representation does not read the EOS.
    if (.not. profiled) call green_profile(grid, profile(:,:,1))
    profiled = .true.
    eos_file = tail
    call loadEos
    node_ones = (1._wp, 0._wp); node_phase = 0._wp
    unit_kernel = 0._wp; unit_kernel(0) = 1._wp
    cardinal_nodes = [(real(g,wp), g = -8, 8)]
    call gauss_legendre(8, kx, kw)
    cardinal_kernel = 0._wp
    do d = -6, 4
      cardinal_unit = 0._wp; cardinal_unit(d) = 1._wp
      do piece = 0, 3
        do g = 1, 8
          y = -1._wp+0.5_wp*(real(piece,wp)+kx(g))
          call interp(cardinal_nodes, cardinal_unit, 17, y, cardinal)
          cardinal_kernel(d) = cardinal_kernel(d)+0.5_wp*kw(g)*(1._wp-abs(y))*cardinal
        end do
      end do
    end do
    refused = .false.; shifted = 0._wp
    do pair = 1, 3
      do side = 1, 2
        surface_cut = grid(crossed)+offsets(2*pair+side-1)*spacing
        call place_zero(surface_cut)
        f = 0._wp
        do node_index = 2, m-1
          log_h = uniform_background_enthalpy(r_e*grid(node_index)/(1._wp-grid(node_index)), 0.5_wp, &
            profile(:,node_index,1))
          if (log_h <= enthalpy_min) cycle
          call pe_at_h(log_h, p, e, density_response=response)
          f(node_index,:) = [response, e+p]*(1._wp+grid(node_index))
        end do
        call surface_product_quadrature(grid, [0.5_wp], profile, [surface_cut], set_status, set)
        if (set_status /= NEUTRAL_OK) then
          refused = .true.
          cycle
        end if
        call surface_product_points(set, grid, [0.5_wp], r_e, px, pray, pcell, pw, pq, plog, pratio)
        lo = set%first(1); hi = set%last(1)
        allocate(density(1,1,size(px)), sources(1,1,0:0,size(px)), no_matter(1,0,1,0:0,size(px)), &
          no_nodal(1,0,1,0:0,lo:hi), nodal(1,1,0:0,lo:hi), deltas(1,1,lo:hi,0:0), zeroth(1,0,1,lo:hi,0:0), &
          first_moment(1,0,1,lo:hi,0:0), point_ones(size(px)), point_phase(size(px)))
        point_ones = (1._wp, 0._wp); point_phase = 0._wp
        do kind_index = 1, 2
          density = 0._wp; sources = 0._wp
          if (kind_index == 1) density(1,1,:) = 1._wp+px
          if (kind_index == 2) sources(1,1,0,:) = 1._wp+px
          nodal(1,1,0,:) = f(lo:hi,kind_index)
          call surface_moment_rows(set%kernel, lo, hi, set%first_weight(1), grid, node_ones, node_phase, pcell, px, pw, &
            point_ones, &
            point_phase, density, sources, no_matter, nodal, no_nodal, deltas, zeroth, first_moment)
          shifted(:,kind_index,side,1) = f(:,kind_index)
          shifted(lo:hi,kind_index,side,1) = f(lo:hi,kind_index)+real(deltas(1,1,:,0), wp)
          ! The previous rows from the hat moments (unit kernel, no nodal rows) and the cardinal kernel on f.
          nodal = 0._wp
          call surface_moment_rows(unit_kernel, lo, hi, set%first_weight(1), grid, node_ones, node_phase, pcell, px, pw, &
            point_ones, &
            point_phase, density, sources, no_matter, nodal, no_nodal, deltas, zeroth, first_moment)
          shifted(:,kind_index,side,2) = f(:,kind_index)
          do node_index = lo, hi
            shifted(node_index,kind_index,side,2) = f(node_index,kind_index)+real(deltas(1,1,node_index,0), wp)- &
              sum(cardinal_kernel*f(node_index-6:node_index+4,kind_index))
          end do
        end do
        deallocate(density, sources, no_matter, no_nodal, nodal, deltas, zeroth, first_moment, point_ones, point_phase)
      end do
      do kind_index = 1, 2
        do variant = 1, 2
          crossing_gaps(kind_index,variant,pair) = maxval(abs(shifted(:,kind_index,2,variant)- &
            shifted(:,kind_index,1,variant)))/maxval(abs(shifted(:,kind_index,2,variant)))
        end do
      end do
    end do
    write(*,'(3A,F9.6,A,6ES11.3,A,6ES11.3)') 'SURFACE_CROSSING ', tail, ' Gamma ', tail_gamma, &
      ' rows (density, e+p) at 1e-3, 1e-5, 1e-7 cells ', crossing_gaps(:,1,:), ' previous rows ', crossing_gaps(:,2,:)
    call assert_true('product sets across a node accepted ('//tail//')', .not. refused)
    call assert_true('rows continuous across a node, gap linear in the offset ('//tail//')', &
      all(crossing_gaps(:,1,2) <= 2.e-2_wp*crossing_gaps(:,1,1)) .and. &
      all(crossing_gaps(:,1,3) <= 2.e-4_wp*crossing_gaps(:,1,1)))
    if (tail_gamma > 1.5_wp) call assert_true('previous density rows jump across a node ('//tail//')', &
      crossing_gaps(1,2,3) > 2.e-4_wp*crossing_gaps(1,2,1))
  end subroutine crossing_check

  ! The cell-rule GR sphere of eos_file at e_c = 2e15 g/cm^3 on 241 x 41: the Green representation of the background.
  subroutine solve_sphere()
    SDIV = 241; MDIV = 41
    active_theory = THEORY_GR; solver_type = 'uniform'; angular_collocation = COLLOCATION_LEG
    shooting = SHOOT_FIX2_RP; r_ratio = 1._wp; Omega_e = 0._wp
    call initialize_theory()
    call loadEos
    e_center = 2.e15_wp*C*C*KSCALE
    p_center = p_at_e(e_center); h_center = h_at_p(p_center)
    call make_grid
    call GridTrig
    call sphere
    call rotation_solver
  end subroutine solve_sphere

  ! (gama, rho, alpha, ww) of the Green representation at (s, mu = 0.5), the order of the surface potentials.
  subroutine green_profile(s, profile_values)
    real(wp), intent(in) :: s(:)
    real(wp), intent(out) :: profile_values(:,:)
    real(wp) :: fields(size(s),4)
    integer :: evaluation_status

    call green_evaluate(s, spread(0.5_wp, 1, size(s)), fields, evaluation_status)
    if (evaluation_status /= 0) error stop 'test_qnm_surface_moments: Green evaluation refused'
    profile_values = transpose(fields(:,[2,1,3,4]))
  end subroutine green_profile

  ! h_center such that the first integral on mu = 0.5 reaches enthalpy_min at s0.
  subroutine place_zero(s0)
    real(wp), intent(in) :: s0
    real(wp) :: point(4,1)

    call green_profile([s0], point)
    h_center = h_center+enthalpy_min-uniform_background_enthalpy(r_e*s0/(1._wp-s0), 0.5_wp, point(:,1))
  end subroutine place_zero
end program test_qnm_surface_moments
