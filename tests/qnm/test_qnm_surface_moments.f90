program test_qnm_surface_moments
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use precision_mod, only: wp
  use para_mod, only: eos_file, r_e, Omega_e, h_center, gama, rho, enthalpy_min
  use eos_mod, only: loadEos
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use perturbation_grid_mod, only: surface_density_moments, surface_power_moments
  use spectral_hub_mod, only: gauss_legendre
  use test_utils, only: assert_true, test_summary
  implicit none

  integer, parameter :: ns = 9, aligned = 5
  real(wp), parameter :: h = 0.125_wp
  real(wp) :: nodes(ns), nodal(ns,1), potential(4,ns,1), cut, offsets(7), sly_gamma, moment_bar
  real(wp) :: q, b, max_error(3), got(ns), expected(ns), cell(2), wet(2), pref(2), m(2), nan, inf
  real(wp) :: depth(2), dmax, dmin, integral(0:2), gx(3), gw(3), x, t, delta
  real(wp), allocatable :: density_moment(:,:)
  integer :: i, j, k, n, unit, status
  character(256) :: input
  namelist /surface_manufactured/ offsets, sly_gamma, moment_bar, eos_file

  call get_command_argument(1, input)
  open(newunit=unit, file=trim(input), status='old', action='read')
  read(unit, nml=surface_manufactured)
  close(unit)
  write(*, nml=surface_manufactured)
  nodes = [(real(i-1,wp)*h,i=1,ns)]
  max_error = 0._wp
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
      max_error(n) = max(max_error(n),maxval(abs(got-expected))/maxval(abs(expected)))
      call assert_true('fully dry rows have zero moment', all(pack(got,nodes > cut+h) == 0._wp))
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
    t = (x-cell(1))/h
    expected(:2) = expected(:2)+gw(i)*(cut-x)**2*(1._wp+0.7_wp*(cut-x))*[1._wp-t,t]
  end do
  expected(:2) = expected(:2)*(wet(2)-wet(1))/h
  write(*,'(A,5ES24.15)') 'SURFACE_MANUFACTURED constant, affine, SLy, thin, q ', max_error, &
    maxval(abs(m-expected(:2)))/maxval(abs(expected(:2))), q
  call assert_true('manufactured moments match analytic integrals', maxval(max_error) <= moment_bar)
  call assert_true('thin tail panel matches quartic quadrature', maxval(abs(m-expected(:2))) <= moment_bar*maxval(abs(m)))
  call surface_power_moments(cell, [wet(1),wet(1)], cut, 1._wp, pref, m)
  call assert_true('zero width gives no deposition', all(m == 0._wp))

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
