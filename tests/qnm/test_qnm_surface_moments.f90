program test_qnm_surface_moments
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use precision_mod, only: wp
  use para_mod, only: eos_file, r_e, Omega_e, h_center, gama, rho, enthalpy_min, SMAX
  use eos_mod, only: loadEos
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use perturbation_grid_mod, only: surface_density_moments, surface_power_moments, surface_product_set
  use toolkit_mod, only: interp_stencil
  use stationary_f_mode_mod, only: prepare_stationary_density_response
  use stationary_metric_mod, only: stationary_point, prepare_stationary_point, stationary_response
  use spectral_hub_mod, only: gauss_legendre
  use test_utils, only: assert_true, max_or_nan, test_summary
  implicit none

  integer, parameter :: ns = 9, aligned = 5
  real(wp), parameter :: rotation = 0.04_wp
  real(wp) :: h, angular_nodes(2), angular_weights(2), ray, flat(4,6), field(6), zero(6)
  real(wp) :: source_error(3), matrix_error, stress_factor, h_uu, trace_h, recovered(ns), expected_metric(ns)
  complex(wp) :: equations(4,4), vacuum_equations(4,4), velocity(4)
  type(stationary_point) :: points(ns,1), vacuum_point
  real(wp) :: nodes(ns), nodal(ns,1), potential(4,ns,1), cut, offsets(7), sly_gamma, moment_bar
  real(wp) :: q, b, max_error(3), got(ns), expected(ns), cell(2), wet(2), pref(2), m(2), nan, inf
  real(wp) :: depth(2), dmax, dmin, integral(0:2), gx(3), gw(3), x, t, delta
  real(wp) :: powers(0:7), beta, exact_power, power_error, gx12(12), gw12(12), kernel_error, slope_error
  real(wp) :: grid17(17), weights(11), slopes(11), plain(11), values(17), polynomial_slope, hat_moment
  real(wp), allocatable :: density_moment(:,:), other_moment(:,:)
  type(surface_product_set) :: products
  integer :: first, first_plain
  integer :: i, j, k, n, unit, status
  character(256) :: input
  namelist /surface_manufactured/ offsets, sly_gamma, moment_bar, eos_file

  call get_command_argument(1, input)
  open(newunit=unit, file=trim(input), status='old', action='read')
  read(unit, nml=surface_manufactured)
  close(unit)
  write(*, nml=surface_manufactured)
  h = SMAX/real(ns-1,wp)
  nodes = [(real(i-1,wp)*h,i=1,ns)]
  call gauss_legendre(2, angular_nodes, angular_weights)
  ray = 2._wp*angular_nodes(2)-1._wp
  flat = 0._wp; zero = 0._wp; field = zero; field(1) = 0.25_wp
  max_error = 0._wp
  source_error = 0._wp; matrix_error = 0._wp
  do n = 1, 3
    b = 0._wp; q = 1._wp
    if (n >= 2) b = 0.7_wp
    if (n == 3) q = 1._wp/(sly_gamma-1._wp)
    do j = 1, size(offsets)
      cut = nodes(aligned)+h*offsets(j)
      got = 0._wp; expected = 0._wp
      do i = 1, ns-1
        cell = nodes(i:i+1)
        wet = [cell(1),min(cell(2),cut)]
        if (wet(2) <= wet(1)) cycle
        depth = cut-wet
        pref = 1._wp+b*depth
        call surface_power_moments(cell, wet, cut, q, pref, m)
        got(i:i+1) = got(i:i+1)+m
        ! Analytic primitives in depth and the zeroth and first moments of the cell source.
        dmax = depth(1); dmin = depth(2)
        do k = 0, 2
          integral(k) = (dmax**(q+real(k,wp))-dmin**(q+real(k,wp)))/(q+real(k,wp))
        end do
        delta = (integral(0)+b*integral(1))/h
        t = (integral(1)+b*integral(2))/h
        m(2) = ((cut-cell(1))*delta-t)/h
        m(1) = delta-m(2)
        expected(i:i+1) = expected(i:i+1)+m
      end do
      max_error(n) = max_or_nan([max_error(n),abs(got-expected)/maxval(abs(expected))])
      call assert_true('fully dry rows have zero moment', all(pack(got,nodes > cut+h) == 0._wp))
      do i = 2, ns-1
        call prepare_stationary_point(nodes(i)/(1._wp-nodes(i)), ray, flat, rotation, 2, &
          0._wp, 0._wp, 0._wp, points(i,1), status)
        if (status /= NEUTRAL_OK) error stop 'manufactured stationary geometry refused'
      end do
      call prepare_stationary_density_response(points, reshape(got,[ns,1]), rotation, status)
      if (status /= NEUTRAL_OK) error stop 'manufactured stationary density moments refused'
      recovered = 0._wp; expected_metric = 0._wp
      do i = 2, ns-1
        associate (point => points(i,1))
          stress_factor = -8._wp*acos(-1._wp)*(point%uc(1)**2+0.5_wp*point%g(1,1))
          call stationary_response(point, 2, [1._wp,0._wp,0._wp], zero, zero, equations, velocity, h_uu, trace_h, status)
          if (status /= NEUTRAL_OK .or. point%fluid .or. any(velocity /= 0._wp)) &
            error stop 'manufactured density moment enabled fluid motion'
          if (aimag(equations(1,2)) /= 0._wp) error stop 'dry density entered tr RHS'
          recovered(i) = real(equations(1,1),wp)/stress_factor
          vacuum_point = point
          vacuum_point%density_response = 0._wp
          call stationary_response(vacuum_point, 2, zero(1:3), field, zero, vacuum_equations, velocity, h_uu, trace_h, status)
          if (status /= NEUTRAL_OK) error stop 'manufactured vacuum matrix row refused'
          call stationary_response(point, 2, zero(1:3), field, zero, equations, velocity, h_uu, trace_h, status)
          if (status /= NEUTRAL_OK .or. aimag(equations(1,2)) /= aimag(vacuum_equations(1,2))) &
            error stop 'dry density entered tr matrix'
          expected_metric(i) = 0.5_wp*h_uu*expected(i)
          recovered(i) = recovered(i)-expected(i)
          matrix_error = max_or_nan([matrix_error, abs(real(equations(1,1)-vacuum_equations(1,1),wp)/stress_factor &
            -expected_metric(i))/maxval(abs(expected(2:ns-1)))])
        end associate
      end do
      source_error(n) = max_or_nan([source_error(n),abs(recovered(2:ns-1))/maxval(abs(expected(2:ns-1)))])
    end do
  end do

  ! A thin partial interval far inside a tail has a quartic integrand at q=3.
  call gauss_legendre(3, gx, gw)
  cell = [0.125_wp,0.25_wp]; wet = [0.2_wp,0.20000001_wp]; cut = 0.5_wp
  pref = 1._wp+0.7_wp*(cut-wet)
  call surface_power_moments(cell, wet, cut, 3._wp, pref, m)
  expected(:2) = 0._wp
  do i = 1, 3
    x = wet(1)+gx(i)*(wet(2)-wet(1))
    t = (x-cell(1))/(cell(2)-cell(1))
    expected(:2) = expected(:2)+gw(i)*(cut-x)**2*(1._wp+0.7_wp*(cut-x))*[1._wp-t,t]
  end do
  expected(:2) = expected(:2)*(wet(2)-wet(1))/(cell(2)-cell(1))
  write(*,'(A,5ES24.15)') 'SURFACE_MANUFACTURED constant, affine, SLy, thin, q ', max_error, &
    maxval(abs(m-expected(:2)))/maxval(abs(expected(:2))), q
  call assert_true('manufactured moments match analytic integrals', max_or_nan([max_error]) <= moment_bar)
  write(*,'(A,4ES24.15)') 'STATIONARY_MANUFACTURED constant, affine, power, matrix ', source_error, matrix_error
  call assert_true('stationary tt RHS and matrix recover manufactured density moments', &
    max_or_nan([source_error,matrix_error]) <= moment_bar)
  call assert_true('thin tail panel matches quartic quadrature', max_or_nan([abs(m-expected(:2))]) <= moment_bar*maxval(abs(m)))
  call surface_power_moments(cell, [wet(1),wet(1)], cut, 1._wp, pref, m)
  call assert_true('zero width gives no deposition', all(m == 0._wp))

  ! Product-rule integrals: the cut cell (f = 1) against Beta(k+1,q) = k!/(q(q+1)..(q+k)), a thin panel (series)
  ! and a deep panel (primitives) against 12-point Gauss of the smooth integrand.
  call gauss_legendre(12, gx12, gw12)
  power_error = 0._wp
  do n = 1, 3
    q = 1._wp
    if (n == 2) q = 1.25_wp
    if (n == 3) q = 3._wp
    call surface_power_moments([0._wp,1._wp], [0.2_wp,0.5_wp], 0.5_wp, q, [1._wp,1._wp], m, integrals=powers)
    do k = 0, 7
      beta = 1._wp/q
      do i = 1, k
        beta = beta*real(i,wp)/(q+real(i,wp))
      end do
      power_error = max_or_nan([power_error, abs(powers(k)-beta)/beta])
    end do
    do j = 1, 2
      wet = [0.2_wp, merge(0.21_wp, 0.35_wp, j == 1)]
      call surface_power_moments([0._wp,1._wp], wet, 0.5_wp, q, [1._wp,1._wp], m, integrals=powers)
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

  allocate(gama(1,1), rho(1,1))
  gama = 0._wp; rho = 0._wp; r_e = 1._wp; Omega_e = 0._wp
  call loadEos
  h_center = enthalpy_min+nodes(aligned)
  potential = 0._wp; potential(1,:,1) = 2._wp*nodes
  nodal = 1._wp
  cut = nodes(aligned)+0.01_wp*h
  call surface_density_moments(nodes, [0.5_wp], potential, [cut], nodal, density_moment, status)
  call assert_true('finite shared EOS moment', status == NEUTRAL_OK)
  if (status == NEUTRAL_OK) then
    call assert_true('nodal bulk value is exact', density_moment(2,1) == nodal(2,1))
    call assert_true('dry receiving node carries density only', density_moment(aligned+1,1) > 0._wp)
    call assert_true('rows beyond the cut cell are zero', all(density_moment(aligned+2:,1) == 0._wp))
    ! Products leave the moments bitwise; the kernel integrates the hat exactly through degree 8.
    call surface_density_moments(nodes, [0.5_wp], potential, [cut], nodal, other_moment, status, products=products)
    call assert_true('products option keeps the moments bitwise', status == NEUTRAL_OK .and. &
      all(other_moment == density_moment))
    kernel_error = 0._wp
    do k = 0, 9
      hat_moment = 0._wp
      if (mod(k,2) == 0) hat_moment = 2._wp/real((k+1)*(k+2),wp)
      x = sum(products%kernel*real([(i, i = -6, 4)],wp)**k)
      ! Relative to the sum of absolute terms (rounding of the large powers of the far nodes).
      t = sum(abs(products%kernel*real([(i, i = -6, 4)],wp)**k))
      if (k <= 8) kernel_error = max_or_nan([kernel_error, abs(x-hat_moment)/t])
      if (k == 9) delta = abs(x-hat_moment)/t
    end do
    write(*,'(A,2ES24.15)') 'SURFACE_KERNEL degree <= 8 error, degree 9 gap ', kernel_error, delta
    call assert_true('corrected-moment kernel exact through degree 8 only', kernel_error <= 1.e-13_wp .and. &
      delta > 1.e-6_wp)
    call assert_true('support spans the cut cell', products%first(1) >= 2 .and. products%first(1) <= aligned .and. &
      products%last(1) >= aligned+1 .and. any(products%w(:,:,:,:,aligned,1) /= 0._wp))
    call assert_true('product nodes lie on the wet cell', all(products%x(:,2,aligned,1) > nodes(aligned) .and. &
      products%x(:,2,aligned,1) < cut) .or. all(products%x(:,1,aligned,1) > nodes(aligned)))
  end if
  nan = ieee_value(0._wp, ieee_quiet_nan); inf = ieee_value(0._wp, ieee_positive_inf)
  do j = 1, 5
    select case (j)
    case (1); cut = nodes(1)
    case (2); cut = nodes(ns-1)
    case (3); cut = nodes(ns)
    case (4); cut = nan
    case (5); cut = inf
    end select
    call surface_density_moments(nodes, [0.5_wp], potential, [cut], nodal, density_moment, status)
    call assert_true('invalid cutoff refused', status == NEUTRAL_BAD_INPUT)
  end do
  call surface_density_moments(nodes, [0.5_wp], potential, nodes(:0), nodal, density_moment, status)
  call assert_true('missing ray cutoff refused', status == NEUTRAL_BAD_INPUT)
  nodal(aligned,1) = inf
  call surface_density_moments(nodes, [0.5_wp], potential, [nodes(aligned)], nodal, density_moment, status)
  call assert_true('infinite response refused', status == NEUTRAL_BAD_INPUT)
  nodal(aligned,1) = -1._wp
  call surface_density_moments(nodes, [0.5_wp], potential, [nodes(aligned)], nodal, density_moment, status)
  call assert_true('negative response refused', status == NEUTRAL_BAD_INPUT)
  nodal(aligned,1) = 1._wp
  nodes(2) = nodes(1)
  call surface_density_moments(nodes, [0.5_wp], potential, [nodes(aligned)], nodal, density_moment, status)
  call assert_true('zero-width native cell refused', status == NEUTRAL_BAD_INPUT)
  nodes(2) = h
  potential = 0._wp
  call surface_density_moments(nodes, [0.5_wp], potential, [nodes(aligned)], nodal, density_moment, status)
  call assert_true('surface without a simple enthalpy zero refused', status == NEUTRAL_BAD_INPUT)
  potential(1,aligned,1) = nan
  call surface_density_moments(nodes, [0.5_wp], potential, [nodes(aligned)], nodal, density_moment, status)
  call assert_true('non-finite surface geometry refused', status == NEUTRAL_BAD_INPUT)
  potential(1,:,1) = 2._wp*nodes
  do i = 2, ns-1
    x = r_e*nodes(i)/(1._wp-nodes(i))
    potential(4,i,1) = 2._wp/(x*sqrt(0.75_wp))
    potential(1,i,1) = potential(1,i,1)-log(1.e-30_wp)
  end do
  call surface_density_moments(nodes, [0.5_wp], potential, [nodes(aligned)], nodal, density_moment, status)
  call assert_true('spacelike surface geometry refused', status == NEUTRAL_BAD_INPUT)
  call test_summary('qnm_surface_moments')
end program test_qnm_surface_moments
