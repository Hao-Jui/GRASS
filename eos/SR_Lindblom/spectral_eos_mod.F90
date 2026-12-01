! ============================================================================
! Spectral EOS (Lindblom 2010, arXiv:1009.0738, pressure form, Eqs. (5)-(8))
! Gamma(x) = exp(sum_k gamma_k x^k), x = ln(p/p0); n = n0/mu(p)
! ============================================================================

module physical_constants
  implicit none
  private
  public :: clite, c2, MB

  real(8), parameter :: clite = 2.99792458d10      ! Speed of light [cm/s]
  real(8), parameter :: c2 = clite * clite
  real(8), parameter :: MB = 1.6749286d-24         ! Baryon mass [g]
end module physical_constants

! ============================================================================

module spectral_parameters
  implicit none
  private
  public :: eos_name, gamma_coeff, p0, e0, h0, gamma_start, x_end, num_points, n_gauss
  public :: setup_spectral_eos

  character(len=128) :: eos_name = "SLy"
  integer, parameter :: num_points = 5931
  integer, parameter :: n_gauss = 8

  ! Table is started where the spectral Gamma equals gamma_start (modelling choice, x < 0)
  real(8) :: gamma_start = 1.8d0
  real(8) :: x_end = 7.4d0

  real(8) :: gamma_coeff(0:3)
  real(8) :: p0                    ! reference pressure [dyn/cm^2]
  real(8) :: e0                    ! reference energy density / c^2 [g/cm^3]
  real(8) :: h0                    ! reference log-enthalpy, h = ln h_G

contains

  subroutine setup_spectral_eos(name, success)
    character(len=*), intent(in) :: name
    logical, intent(out) :: success

    success = .true.

    ! Rows of Tables I (gamma_0..3, p0 [dyn/cm^2], eps0/c^2 [g/cm^3]) and II (h0), in the paper's order
    select case (trim(adjustl(name)))
      case ('PAL6')
        gamma_coeff = [0.8622d0, -0.0677d0, 0.0181d0, -0.0017d0]; p0 = 3.01d33; e0 = 2.03d14; h0 = 0.0405d0
      case ('SLy')
        gamma_coeff = [0.9865d0, 0.1110d0, -0.0301d0, 0.0022d0]; p0 = 1.64d33; e0 = 2.05d14; h0 = 0.0314d0
      case ('AP1')
        gamma_coeff = [0.4132d0, 0.5594d0, -0.1270d0, 0.0085d0]; p0 = 1.16d33; e0 = 2.02d14; h0 = 0.0276d0
      case ('AP2')
        gamma_coeff = [0.7065d0, 0.2866d0, -0.0659d0, 0.0047d0]; p0 = 1.34d33; e0 = 2.02d14; h0 = 0.0287d0
      case ('AP3')
        gamma_coeff = [0.9214d0, 0.2097d0, -0.0383d0, 0.0019d0]; p0 = 1.51d33; e0 = 2.02d14; h0 = 0.0298d0
      case ('AP4')
        gamma_coeff = [0.8651d0, 0.1548d0, -0.0151d0, -0.0002d0]; p0 = 1.50d33; e0 = 2.02d14; h0 = 0.0297d0
      case ('FPS')
        gamma_coeff = [1.1561d0, -0.0468d0, 0.0081d0, -0.0010d0]; p0 = 1.19d33; e0 = 2.04d14; h0 = 0.0279d0
      case ('WFF1')
        gamma_coeff = [0.6785d0, 0.2626d0, -0.0215d0, -0.0008d0]; p0 = 1.14d33; e0 = 2.04d14; h0 = 0.0273d0
      case ('WFF2')
        gamma_coeff = [0.8079d0, 0.2680d0, -0.0558d0, 0.0039d0]; p0 = 1.32d33; e0 = 2.04d14; h0 = 0.0285d0
      case ('WFF3')
        gamma_coeff = [1.4126d0, -0.1797d0, 0.0389d0, -0.0035d0]; p0 = 0.81d33; e0 = 2.03d14; h0 = 0.0253d0
      case ('BBB2')
        gamma_coeff = [0.7390d0, 0.4555d0, -0.1406d0, 0.0121d0]; p0 = 1.37d33; e0 = 2.05d14; h0 = 0.0297d0
      case ('BPAL12')
        gamma_coeff = [1.1081d0, -0.3078d0, 0.0891d0, -0.0081d0]; p0 = 2.51d33; e0 = 2.05d14; h0 = 0.0373d0
      case ('ENG')
        gamma_coeff = [0.9820d0, 0.2716d0, -0.0862d0, 0.0075d0]; p0 = 1.33d33; e0 = 2.04d14; h0 = 0.0286d0
      case ('MPA1')
        gamma_coeff = [1.0215d0, 0.1653d0, -0.0235d0, -0.0004d0]; p0 = 1.51d33; e0 = 2.04d14; h0 = 0.0297d0
      case ('MS1')
        gamma_coeff = [0.9189d0, 0.1432d0, 0.0122d0, -0.0094d0]; p0 = 4.54d33; e0 = 2.04d14; h0 = 0.0485d0
      case ('MS2')
        gamma_coeff = [0.9598d0, -0.0527d0, 0.0091d0, -0.0035d0]; p0 = 4.10d33; e0 = 2.04d14; h0 = 0.0367d0
      case ('MS1b')
        gamma_coeff = [1.2132d0, -0.0648d0, 0.0561d0, -0.0111d0]; p0 = 3.18d33; e0 = 2.03d14; h0 = 0.0403d0
      case ('PS')
        gamma_coeff = [1.3896d0, -0.8472d0, 0.2636d0, -0.0218d0]; p0 = 5.49d33; e0 = 2.05d14; h0 = 0.0571d0
      case ('GS1')
        gamma_coeff = [1.8662d0, -1.4266d0, 0.4450d0, -0.0389d0]; p0 = 3.22d33; e0 = 2.04d14; h0 = 0.0265d0
      case ('GS2')
        gamma_coeff = [1.4580d0, -0.7219d0, 0.1828d0, -0.0117d0]; p0 = 4.06d33; e0 = 2.04d14; h0 = 0.0362d0
      case ('BGN1H1')
        gamma_coeff = [1.3450d0, -0.0996d0, -0.0833d0, 0.0161d0]; p0 = 2.30d33; e0 = 2.05d14; h0 = 0.0356d0
      case ('GNH3')
        gamma_coeff = [1.0366d0, -0.0044d0, -0.0440d0, 0.0075d0]; p0 = 3.77d33; e0 = 2.06d14; h0 = 0.0482d0
      case ('H1')
        gamma_coeff = [1.0653d0, 0.0362d0, -0.1098d0, 0.0179d0]; p0 = 3.17d33; e0 = 2.04d14; h0 = 0.0406d0
      case ('H2')
        gamma_coeff = [1.0743d0, 0.2250d0, -0.2029d0, 0.0290d0]; p0 = 2.96d33; e0 = 2.04d14; h0 = 0.0391d0
      case ('H3')
        gamma_coeff = [1.1340d0, 0.0925d0, -0.1303d0, 0.0190d0]; p0 = 3.12d33; e0 = 2.04d14; h0 = 0.0402d0
      case ('H4')
        gamma_coeff = [1.0526d0, 0.1695d0, -0.1200d0, 0.0150d0]; p0 = 3.16d33; e0 = 2.04d14; h0 = 0.0223d0
      case ('H5')
        gamma_coeff = [1.0106d0, 0.2765d0, -0.2011d0, 0.0270d0]; p0 = 2.97d33; e0 = 2.04d14; h0 = 0.0233d0
      case ('H6')
        gamma_coeff = [1.0650d0, -0.0196d0, -0.0474d0, 0.0077d0]; p0 = 3.35d33; e0 = 2.04d14; h0 = 0.0263d0
      case ('H7')
        gamma_coeff = [0.9582d0, 0.1619d0, -0.1294d0, 0.0177d0]; p0 = 3.19d33; e0 = 2.04d14; h0 = 0.0254d0
      case ('PCL2')
        gamma_coeff = [1.0410d0, 0.0173d0, -0.0904d0, 0.0150d0]; p0 = 2.90d33; e0 = 2.04d14; h0 = 0.0389d0
      case ('ALF1')
        gamma_coeff = [1.0143d0, -0.3102d0, 0.1809d0, -0.0248d0]; p0 = 1.50d33; e0 = 2.05d14; h0 = 0.0305d0
      case ('ALF2')
        gamma_coeff = [0.4613d0, 1.5237d0, -0.5817d0, 0.0571d0]; p0 = 1.50d33; e0 = 2.05d14; h0 = 0.0305d0
      case ('ALF3')
        gamma_coeff = [0.8536d0, 0.2405d0, -0.0743d0, 0.0041d0]; p0 = 1.50d33; e0 = 2.05d14; h0 = 0.0305d0
      case ('ALF4')
        gamma_coeff = [0.8806d0, 0.0656d0, 0.0765d0, -0.0177d0]; p0 = 1.50d33; e0 = 2.05d14; h0 = 0.0305d0
      case default
        success = .false.
    end select
  end subroutine setup_spectral_eos

end module spectral_parameters

! ============================================================================

module quadratic_surface_mod
  use iso_c_binding, only: c_double
  use ieee_arithmetic, only: ieee_is_finite
  use brent_mod, only: brent_core
  use cheb_mod, only: cheb_coeffs_dct1, cheb_get_val_point
  use spectral_hub_mod, only: chebyshev_lobatto_points
  use physical_constants, only: c2, MB
  use spectral_parameters, only: p0, e0
  implicit none
  private
  public :: quadratic_surface, setup_quadratic_surface, quadratic_gamma, surface_row, surface_excess_min

  integer, parameter :: degree = 32, panels = 2
  real(8), parameter :: surface_excess_min = 1.d-9

  type quadratic_surface
    real(8) :: join_h, join_excess, a0, gamma(0:2), mean(0:degree)
    real(8) :: amplitude(0:degree+1, panels), amplitude_at_join
  end type quadratic_surface

  interface
    pure function expm1(x) bind(C, name='expm1') result(value)
      import c_double
      real(c_double), value, intent(in) :: x
      real(c_double) :: value
    end function expm1
  end interface

contains

  subroutine setup_quadratic_surface(gs, g0, slope, surface)
    real(8), intent(in) :: gs, g0, slope
    type(quadratic_surface), intent(out) :: surface
    real(8) :: delta, q, upper, a_bound, depth, join_h, residual_at_join, width, left, right, mean, excess, s
    real(8) :: fraction(degree+1), values(degree+1), means(degree+1), primitive(0:degree+1)
    real(8) :: u, tu, h, f, divided_log, gam, rate
    integer :: i, j, panel

    if (.not. ieee_is_finite(gs) .or. gs <= 1.1d0 .or. gs >= 2.d0) &
      error stop 'quadratic_gamma_v1: gamma_surface must be in (1.1, 2) for the table tail'
    delta = g0 - gs
    if (.not. ieee_is_finite(delta) .or. delta <= 0.d0 .or. .not. ieee_is_finite(slope) .or. slope < 0.d0) &
      error stop 'quadratic_gamma_v1: join requires Gamma > gamma_surface and a nonnegative slope'
    surface%a0 = (gs - 1.d0) / gs
    q = p0 / (e0 * c2 + p0)
    call chebyshev_lobatto_points(degree+1, fraction)

    if (q < surface%a0) then
      upper = -2.d0 * atanh(-q / (2.d0 * surface%a0 - q))
    else
      a_bound = 0.5d0 * (q + (g0 - 1.d0) / g0)
      if (a_bound <= q) error stop 'quadratic_gamma_v1: vacuum join is unbracketed'
      depth = (g0 - 1.d0 / (1.d0 - a_bound)) / (2.d0 * delta)
      upper = -2.d0 * atanh(-q / (2.d0 * a_bound - q)) / depth
    end if
    upper = upper * (1.d0 + 16.d0 * epsilon(1.d0))
    if (slope > 0.d0) upper = min(upper, 2.d0 * delta / slope)
    if (.not. ieee_is_finite(upper) .or. upper <= 0.d0) error stop 'quadratic_gamma_v1: invalid vacuum bracket'
    call vacuum_residual(upper, residual_at_join)
    if (residual_at_join < 0.d0) error stop 'quadratic_gamma_v1: vacuum join is unbracketed on the monotone branch'
    call brent_core(upper, 1.d0, 2.d0, 0.d0, join_h, vacuum_residual, relative_tol=epsilon(1.d0))
    call vacuum_residual(join_h, residual_at_join)
    if (join_h <= 0.d0 .or. abs(residual_at_join) > 16.d0 * epsilon(1.d0)) &
      error stop 'quadratic_gamma_v1: vacuum join did not converge'
    surface%join_excess = expm1(surface%join_h)
    if (surface%join_excess <= surface_excess_min) error stop 'quadratic_gamma_v1: join below first table row'

    do i = 1, degree+1
      excess = surface%join_excess * fraction(i)
      do j = 1, degree+1
        u = fraction(j)
        tu = excess * u
        h = 2.d0 * atanh(tu / (2.d0 + tu))
        f = h / surface%join_h
        divided_log = 1.d0
        if (tu > 0.d0) divided_log = h / tu
        call quadratic_gamma(surface, h, gam, rate)
        values(j) = 0.5d0 * u * divided_log * (surface%gamma(1) + surface%gamma(2) * f) / &
          (surface%join_h * gs * gam)
      end do
      call integrate_primitive(values, 0.d0, 1.d0, primitive, means(i))
    end do
    call cheb_coeffs_dct1(degree, means(degree+1:1:-1), surface%mean)
    if (sum(abs(surface%mean(degree-1:degree))) > 8.d0 * epsilon(1.d0) * maxval(abs(means))) &
      error stop 'quadratic_gamma_v1: unresolved regular crust mean'

    left = 0.d0
    width = surface%join_excess / panels
    do panel = 1, panels
      do i = 1, degree+1
        s = (real(panel-1, 8) + fraction(i)) / panels
        excess = surface%join_excess * s
        mean = cheb_get_val_point(degree, surface%mean, 0.d0, 1.d0, s)
        values(i) = -0.5d0 * width * mean / (surface%a0 * (surface%a0 + excess * mean))
      end do
      call integrate_primitive(values, left, 1.d0, surface%amplitude(:, panel), right)
      left = right
    end do
    surface%amplitude_at_join = left

  contains

    subroutine vacuum_residual(join, residual)
      real(8), intent(in) :: join
      real(8), intent(out) :: residual
      real(8) :: samples(degree+1), series(0:degree+1), integral, gam, f, rate
      integer :: node

      surface%join_h = join
      surface%gamma = [gs, 2.d0 * delta - slope * join, slope * join - delta]
      do node = 1, degree+1
        f = fraction(node)
        call quadratic_gamma(surface, join * f, gam, rate)
        samples(node) = 0.5d0 * join * exp(join * (f-1.d0)) * ((gam-1.d0) / gam)
      end do
      call integrate_primitive(samples, 0.d0, q, series, integral)
      residual = integral / q - 1.d0
    end subroutine vacuum_residual
  end subroutine setup_quadratic_surface

  subroutine integrate_primitive(values, left, scale, primitive, right)
    real(8), intent(in) :: values(degree+1), left, scale
    real(8), intent(out) :: primitive(0:degree+1), right
    real(8) :: coefficients(0:degree+2)
    integer :: k

    call cheb_coeffs_dct1(degree, values(degree+1:1:-1), coefficients(0:degree))
    coefficients(0) = 2.d0 * coefficients(0)
    coefficients(degree+1:) = 0.d0
    primitive(0) = 0.d0
    do k = 1, degree+1
      primitive(k) = (coefficients(k-1) - coefficients(k+1)) / (2.d0 * k)
    end do
    primitive(0) = left - cheb_get_val_point(degree+1, primitive, -1.d0, 1.d0, -1.d0)
    right = cheb_get_val_point(degree+1, primitive, -1.d0, 1.d0, 1.d0)
    if (sum(abs(primitive(degree:degree+1))) > 4.d0 * epsilon(1.d0) * max(abs(left), abs(right), scale)) &
      error stop 'quadratic_gamma_v1: unresolved crust quadrature'
  end subroutine integrate_primitive

  pure subroutine quadratic_gamma(surface, h, gam, rate)
    type(quadratic_surface), intent(in) :: surface
    real(8), intent(in) :: h
    real(8), intent(out) :: gam, rate
    real(8) :: f

    f = h / surface%join_h
    gam = surface%gamma(0) + f * (surface%gamma(1) + f * surface%gamma(2))
    rate = (surface%gamma(1) + 2.d0 * f * surface%gamma(2)) / surface%join_h
  end subroutine quadratic_gamma

  pure subroutine surface_row(surface, excess, row)
    type(quadratic_surface), intent(in) :: surface
    real(8), intent(in) :: excess
    real(8), intent(out) :: row(5)
    real(8) :: fraction, s, mu, pressure, correction, density, gam, rate
    integer :: panel

    fraction = excess / surface%join_excess
    mu = excess * (surface%a0 + excess * cheb_get_val_point(degree, surface%mean, 0.d0, 1.d0, fraction))
    s = panels * fraction
    panel = min(panels, 1 + int(s))
    correction = cheb_get_val_point(degree+1, surface%amplitude(:, panel), 0.d0, 1.d0, s - (panel-1)) &
      - surface%amplitude_at_join
    pressure = p0 * exp(log(fraction) / surface%a0 + correction)
    density = (pressure / mu) / c2
    call quadratic_gamma(surface, 2.d0 * atanh(excess / (2.d0 + excess)), gam, rate)
    row = [density * (1.d0 + excess - mu), pressure, 1.d0 + excess, density / MB, gam * mu / (1.d0 + excess)]
  end subroutine surface_row
end module quadratic_surface_mod

! ============================================================================

module spectral_table
  use spectral_hub_mod, only: gauss_legendre, integrate_at_gauss_nodes
  use ieee_arithmetic, only: ieee_is_finite
  use physical_constants
  use spectral_parameters
  use quadratic_surface_mod, only: quadratic_surface, setup_quadratic_surface, surface_row, surface_excess_min
  implicit none
  private
  public :: adiabatic_index, solve_start, build_table, validate_table, write_table
  public :: build_quadratic_table, setup_surface, spectral_join_slope
  public :: exponential_polynomial, first_core_index, read_table, interpolate

contains

  ! Eq. (6)
  pure function adiabatic_index(x) result(gam)
    real(8), intent(in) :: x
    real(8) :: gam

    gam = exponential_polynomial(x, gamma_coeff)
  end function adiabatic_index

  pure function exponential_polynomial(x, coefficients) result(value)
    real(8), intent(in) :: x, coefficients(0:)
    real(8) :: value, s
    integer :: k

    s = 0.d0
    do k = ubound(coefficients, 1), 0, -1
      s = s * x + coefficients(k)
    end do
    value = exp(s)
  end function exponential_polynomial

  function inverse_adiabatic_index(x) result(inv)
    real(8), intent(in) :: x
    real(8) :: inv

    inv = 1.d0 / adiabatic_index(x)
  end function inverse_adiabatic_index

  ! first x < 0 below p0 where Gamma(x) = gamma_start (scan, then bisection)
  function solve_start(allow_zero) result(x_start)
    logical, intent(in), optional :: allow_zero
    real(8) :: x_start
    real(8) :: lo, hi, mid
    integer :: it
    logical :: fallback

    fallback = .false.
    if (present(allow_zero)) fallback = allow_zero
    hi = 0.d0
    if (adiabatic_index(hi) < gamma_start) then
      if (fallback) then
        x_start = 0.d0
        return
      end if
      error stop 'solve_start: Gamma(p0) is below gamma_start, no table start for x < 0'
    end if
    do it = 1, 1200                       ! first crossing below p0, scanned downward in steps of 0.01
      lo = -0.01d0 * real(it, 8)
      if (adiabatic_index(lo) <= gamma_start) exit
      hi = lo
    end do
    if (it > 1200) then
      if (fallback) then
        x_start = 0.d0
        return
      end if
      error stop 'solve_start: Gamma(x) does not fall to gamma_start on -12 <= x < 0'
    end if
    do it = 1, 200
      mid = 0.5d0 * (lo + hi)
      if (adiabatic_index(mid) > gamma_start) then
        hi = mid
      else
        lo = mid
      end if
    end do
    x_start = 0.5d0 * (lo + hi)
  end function solve_start

  ! L = int dx/Gamma = -ln mu, J = int e^(x-L)/Gamma dx over [xa,xb] (Eqs. (7), (8) in x = ln(p/p0))
  subroutine advance(xa, xb, la, ja, lb, jb)
    real(8), intent(in) :: xa, xb, la, ja
    real(8), intent(out) :: lb, jb
    real(8) :: xg(n_gauss), w(n_gauss), cum(n_gauss), xq(n_gauss), inv(n_gauss)
    integer :: q

    call gauss_legendre(n_gauss, xg, w)
    call integrate_at_gauss_nodes(inverse_adiabatic_index, xa, xb, n_gauss, cum)
    xq = xa + (xb - xa) * xg
    do q = 1, n_gauss
      inv(q) = inverse_adiabatic_index(xq(q))
    end do
    lb = la + (xb - xa) * sum(w * inv)
    jb = ja + (xb - xa) * sum(w * exp(xq - (la + cum)) * inv)
  end subroutine advance

  subroutine advance_span(xa, xb, max_step, la, ja, lb, jb)
    real(8), intent(in) :: xa, xb, max_step, la, ja
    real(8), intent(out) :: lb, jb
    integer :: nseg, s
    real(8) :: l, j, l_next, j_next, a, b

    nseg = max(1, ceiling(abs(xb - xa) / abs(max_step)))
    l = la
    j = ja
    do s = 1, nseg
      a = xa + (xb - xa) * real(s - 1, 8) / real(nseg, 8)
      b = xa + (xb - xa) * real(s, 8) / real(nseg, 8)
      call advance(a, b, l, j, l_next, j_next)
      l = l_next
      j = j_next
    end do
    lb = l
    jb = j
  end subroutine advance_span

  ! Columns: e [g/cm^3], p [dyn/cm^2], h_G, n [1/cm^3], c_s^2 [c^2]; rows uniform in x = ln(p/p0)
  subroutine build_table(nsub, x_start, table, first_core, join_h)
    integer, intent(in) :: nsub
    real(8), intent(in) :: x_start
    real(8), intent(out) :: table(:, :)
    integer, intent(in), optional :: first_core
    real(8), intent(in), optional :: join_h
    real(8) :: h_anchor, dx, x, x_prev, lt, jt, lt_next, jt_next, l0, j0, n0, eps, p, gam, n
    integer :: first, i, row

    dx = (x_end - x_start) / real(num_points - 1, 8)
    h_anchor = h0
    if (present(join_h)) h_anchor = join_h
    n0 = (e0 + p0 / c2) / (MB * exp(h_anchor))
    lt = 0.d0
    jt = 0.d0
    x = x_start
    first = 1
    if (present(first_core)) then
      first = first_core
      x = 0.d0
      l0 = 0.d0
      j0 = 0.d0
    else
      call advance_span(x_start, 0.d0, dx / nsub, 0.d0, 0.d0, l0, j0)
    end if
    do i = first, num_points
      x_prev = x
      x = x_start + dx * real(i - 1, 8)
      if (x /= x_prev) then
        call advance_span(x_prev, x, dx / nsub, lt, jt, lt_next, jt_next)
        lt = lt_next
        jt = jt_next
      end if
      p = p0 * exp(x)
      eps = exp(lt - l0) * e0 * c2 + p0 * exp(lt) * (jt - j0)
      n = n0 * exp(lt - l0)
      gam = adiabatic_index(x)
      row = i - first + 1
      table(row, 1) = eps / c2
      table(row, 2) = p
      table(row, 3) = (eps / c2 + p / c2) / (n * MB)
      table(row, 4) = n
      table(row, 5) = gam * p / (eps + p)
    end do
  end subroutine build_table

  real(8) function spectral_join_slope() result(slope)
    slope = adiabatic_index(0.d0) * gamma_coeff(1) * ((e0 * c2 + p0) / p0)
  end function spectral_join_slope

  subroutine setup_surface(gs, surface)
    real(8), intent(in) :: gs
    type(quadratic_surface), intent(out) :: surface

    call setup_quadratic_surface(gs, adiabatic_index(0.d0), spectral_join_slope(), surface)
  end subroutine setup_surface

  subroutine build_quadratic_table(nsub, x_start, surface, table)
    integer, intent(in) :: nsub
    real(8), intent(in) :: x_start
    type(quadratic_surface), intent(in) :: surface
    real(8), allocatable, intent(out) :: table(:, :)
    real(8) :: dx, log_min, log_step, gam, h_join
    integer :: first_core, i

    if (.not. ieee_is_finite(x_end) .or. x_end <= 0.d0) error stop 'quadratic_gamma_v1: x_end must be positive'
    dx = (x_end - x_start) / real(num_points-1, 8)
    first_core = first_core_index(x_start, dx)
    allocate(table(2*num_points-first_core+1, 5))
    log_min = log(surface_excess_min)
    log_step = (log(surface%join_excess) - log_min) / real(num_points-1, 8)
    do i = 1, num_points-1
      call surface_row(surface, exp(log_min + log_step * real(i-1, 8)), table(i, :))
    end do
    gam = adiabatic_index(0.d0)
    h_join = exp(surface%join_h)
    table(num_points, :) = [e0, p0, h_join, (e0 + p0 / c2) / (MB * h_join), gam * p0 / (e0 * c2 + p0)]
    call build_table(nsub, x_start, table(num_points+1:, :), first_core, surface%join_h)
  end subroutine build_quadratic_table

  pure integer function first_core_index(x_start, dx) result(first)
    real(8), intent(in) :: x_start, dx

    first = min(num_points, max(2, floor(-x_start/dx) + 2))
    if (x_start + dx * real(first-1, 8) <= 0.d0) first = first + 1
  end function first_core_index

  subroutine validate_table(table, gam)
    real(8), intent(in) :: table(:, :)
    real(8), intent(in) :: gam
    integer :: i, c

    if (.not. all(ieee_is_finite(table))) error stop 'validate_table: non-finite value in table, nothing written'
    do c = 1, 4
      do i = 2, size(table, 1)
        if (table(i, c) <= table(i-1, c)) then
          write(*,'(A,I0,A,I0)') 'validate_table: column ', c, ' not strictly increasing at row ', i
          error stop 'validate_table: non-monotone table, nothing written'
        end if
      end do
    end do
    if (any(table(:, 5) <= 0.d0)) error stop 'validate_table: c_s^2 <= 0, nothing written'
    if (table(1, 3) <= 1.d0) error stop 'validate_table: first-row enthalpy h <= 1, nothing written'
    if (gam <= 1.1d0 .or. gam > 2.d0) error stop 'validate_table: first-row Gamma outside (1.1, 2], nothing written'
  end subroutine validate_table

  subroutine write_table(table, filename, prefix)
    real(8), intent(in) :: table(:, :)
    character(len=*), intent(in) :: filename
    character(len=*), intent(in), optional :: prefix(:)
    integer :: unit, ios, i, first

    open(newunit=unit, file=filename, status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      write(*,'(A,I0)') 'ERROR: Cannot open output file. IOSTAT = ', ios
      error stop 'write_table: cannot open output file'
    end if
    write(unit,*) size(table, 1)
    first = 1
    if (present(prefix)) then
      do i = 1, size(prefix)
        write(unit,'(A,ES25.17)') trim(prefix(i)), table(i, 5)
      end do
      first = size(prefix) + 1
    end if
    do i = first, size(table, 1)
      write(unit,'(5ES25.17)') table(i, :)
    end do
    close(unit)
    write(*,'(A,A)') 'EOS table written to: ', trim(filename)
  end subroutine write_table

  ! Piecewise interpolation on ascending coordinates.
  function interpolate(xs, ys, m, xq) result(yq)
    real(8), intent(in) :: xs(:), ys(:), xq
    integer, intent(in) :: m
    real(8) :: yq
    integer :: lo, hi, mid

    lo = 1; hi = m
    do while (hi - lo > 1)
      mid = (lo + hi) / 2
      if (xs(mid) <= xq) then; lo = mid; else; hi = mid; end if
    end do
    yq = ys(lo) + (ys(hi) - ys(lo)) * (xq - xs(lo)) / (xs(hi) - xs(lo))
  end function interpolate

  subroutine read_table(path, ncol, m, tab, lines)
    character(len=*), intent(in) :: path
    integer, intent(in) :: ncol
    integer, intent(out) :: m
    real(8), allocatable, intent(out) :: tab(:, :)
    character(len=*), allocatable, intent(out), optional :: lines(:)
    integer :: unit, ios, j

    open(newunit=unit, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'read_table: cannot open EOS table'
    read(unit, *, iostat=ios) m
    if (ios /= 0) error stop 'read_table: cannot read row count'
    if (m < 1) error stop 'read_table: row count must be positive'
    allocate(tab(m, ncol))
    if (present(lines)) allocate(lines(m))
    do j = 1, m
      if (present(lines)) then
        read(unit, '(A)', iostat=ios) lines(j)
        if (ios == 0) read(lines(j), *, iostat=ios) tab(j, :)
      else
        read(unit, *, iostat=ios) tab(j, :)
      end if
      if (ios /= 0) error stop 'read_table: malformed row'
    end do
    close(unit)
  end subroutine read_table

end module spectral_table

! Causal pressure representation of Lindblom (2022), Sec. III, arXiv:2202.12285.
module causal_spectral_table
  use ieee_arithmetic, only: ieee_is_finite
  use ad_mod, only: dual, dual_var
  use eos_mod, only: pchip_slopes, hermite_eval, hermite_eval_dual, find_cell
  use lapack_interfaces_mod, only: dgels
  use spectral_hub_mod, only: gauss_legendre
  use physical_constants, only: c2
  use spectral_parameters, only: p0, x_end, n_gauss, num_points
  use spectral_table, only: exponential_polynomial, first_core_index, read_table, interpolate
  implicit none
  private
  public :: read_sly_crust, read_causal_fit_data, fit_causal, causal_sound_speed, build_causal_table

contains

  subroutine read_sly_crust(path, crust, join_row, prefix)
    character(len=*), intent(in) :: path
    real(8), allocatable, intent(out) :: crust(:, :)
    real(8), intent(out) :: join_row(5)
    character(len=*), allocatable, intent(out), optional :: prefix(:)
    real(8), allocatable :: source(:, :), log_p(:), log_column(:), slopes(:)
    character(len=256), allocatable :: lines(:)
    real(8) :: log_p0
    type(dual) :: log_e_join
    integer :: m, below, cell, col

    if (present(prefix)) then
      call read_table(path, 4, m, source, lines)
    else
      call read_table(path, 4, m, source)
    end if
    if (m < 3 .or. .not. all(ieee_is_finite(source)) .or. any(source <= 0.d0)) &
      error stop 'sly_causal: invalid SLy rows'
    if (any(source(2:, :) <= source(:m-1, :))) error stop 'sly_causal: SLy columns must increase'
    if (p0 <= source(1, 2) .or. p0 >= source(m, 2)) error stop 'sly_causal: SLy must bracket p0'
    below = count(source(:, 2) < p0)
    allocate(crust(below, 5), log_column(m), slopes(m))
    crust(:, 1:4) = source(:below, :)
    if (present(prefix)) prefix = lines(:below)

    log_p = log(source(:, 2))
    log_p0 = log(p0)
    cell = find_cell(log_p, log_p0)
    log_column = log(source(:, 1))
    call pchip_slopes(log_p, log_column, m, slopes)
    call hermite_eval_dual(log_p, log_column, slopes, cell, dual_var(log_p0), log_e_join)
    if (any(slopes(:below) <= 0.d0) .or. log_e_join%der <= 0.d0) error stop 'sly_causal: nonpositive SLy tangent'
    crust(:, 5) = (crust(:, 2) / c2) / (crust(:, 1) * slopes(:below))
    join_row(1) = exp(log_e_join%val)
    join_row(2) = p0
    join_row(5) = (p0 / c2) / (join_row(1) * log_e_join%der)
    do col = 3, 4
      log_column = log(source(:, col))
      call pchip_slopes(log_p, log_column, m, slopes)
      join_row(col) = exp(hermite_eval(log_p, log_column, slopes, cell, log_p0))
    end do
    if (.not. all(ieee_is_finite(join_row)) .or. join_row(5) <= 0.d0 .or. join_row(5) >= 1.d0) &
      error stop 'sly_causal: invalid SLy join'
  end subroutine read_sly_crust

  subroutine read_causal_fit_data(path, e_limit, pressure, energy, p_max, e_at_join)
    character(len=*), intent(in) :: path
    real(8), intent(in) :: e_limit
    real(8), allocatable, intent(out) :: pressure(:), energy(:)
    real(8), intent(out) :: p_max, e_at_join
    real(8), allocatable :: source(:, :), log_e(:), log_p(:)
    integer :: m, first, last

    call read_table(path, 4, m, source)
    if (m < 2 .or. .not. all(ieee_is_finite(source(:, 1:2))) .or. any(source(:, 1:2) <= 0.d0)) &
      error stop 'sly_causal: invalid fit rows'
    if (any(source(2:, 1:2) <= source(:m-1, 1:2))) error stop 'sly_causal: fit energy and pressure must increase'
    if (p0 <= source(1, 2) .or. p0 >= source(m, 2) .or. e_limit < source(1, 1) .or. e_limit > source(m, 1)) &
      error stop 'sly_causal: fit bounds outside the input EOS'
    log_e = log(source(:, 1))
    log_p = log(source(:, 2))
    p_max = exp(interpolate(log_e, log_p, m, log(e_limit)))
    first = count(source(:, 2) <= p0) + 1
    ! Compare to the original energy cutoff so a row exactly at e_limit survives exp(log(p)).
    last = count(source(:, 1) <= e_limit)
    if (last < first) error stop 'sly_causal: no fit samples above p0'
    pressure = source(first:last, 2)
    energy = source(first:last, 1)
    e_at_join = exp(interpolate(log_p, log_e, m, log(p0)))
  end subroutine read_causal_fit_data

  pure real(8) function causal_sound_speed(x, lambda) result(cs2)
    real(8), intent(in) :: x, lambda(0:)

    cs2 = 1.d0 / (1.d0 + exponential_polynomial(x, lambda))
  end function causal_sound_speed

  ! In x = ln(p/p0), d(e)/dx = (p/c^2)(1 + Upsilon), with e in g/cm^3.
  pure subroutine causal_integrals(a, b, lambda, nodes, weights, delta_e, partial)
    real(8), intent(in) :: a, b, lambda(0:), nodes(:), weights(:)
    real(8), intent(out) :: delta_e
    real(8), intent(out), optional :: partial(:)
    real(8) :: x, dp, upsilon, power
    integer :: q, k

    delta_e = 0.d0
    if (present(partial)) partial = 0.d0
    do q = 1, size(nodes)
      x = a + (b-a) * nodes(q)
      dp = (b-a) * weights(q) * (p0 / c2) * exp(x)
      upsilon = exponential_polynomial(x, lambda)
      delta_e = delta_e + dp * (1.d0 + upsilon)
      if (present(partial)) then
        power = x
        do k = 1, size(partial)
          partial(k) = partial(k) + dp * upsilon * power
          power = power * x
        end do
      end if
    end do
  end subroutine causal_integrals

  subroutine evaluate_causal_fit(x, energy, e_join, lambda, nodes, weights, residual, jacobian)
    real(8), intent(in) :: x(:), energy(:), e_join, lambda(0:), nodes(:), weights(:)
    real(8), intent(out) :: residual(:)
    real(8), intent(out), optional :: jacobian(:, :)
    real(8) :: a, e, delta_e, partial(size(lambda)-1), total(size(lambda)-1)
    integer :: i

    a = 0.d0
    e = e_join
    total = 0.d0
    do i = 1, size(x)
      if (present(jacobian)) then
        call causal_integrals(a, x(i), lambda, nodes, weights, delta_e, partial)
        total = total + partial
      else
        call causal_integrals(a, x(i), lambda, nodes, weights, delta_e)
      end if
      e = e + delta_e
      residual(i) = log(e / energy(i))
      if (present(jacobian)) jacobian(i, :) = total / e
      a = x(i)
    end do
  end subroutine evaluate_causal_fit

  subroutine fit_causal(pressure, energy, e_join, cs2_join, lambda, residual)
    real(8), intent(in) :: pressure(:), energy(:), e_join, cs2_join
    real(8), intent(out) :: lambda(0:), residual(:)
    real(8) :: x(size(pressure)), nodes(n_gauss), weights(n_gauss)
    real(8) :: jacobian(size(pressure), size(lambda)-1), rhs(size(pressure), 1)
    real(8) :: work(2*(size(lambda)-1)), trial(0:size(lambda)-1), step(size(lambda)-1)
    real(8) :: colnorm(size(lambda)-1), gradient(size(lambda)-1), trial_residual(size(pressure))
    real(8) :: merit, decrease, factor
    integer :: m, terms, it, backtrack, info

    m = size(pressure)
    terms = size(lambda)-1
    if (terms < 1 .or. m <= terms .or. size(energy) /= m .or. size(residual) /= m) &
      error stop 'sly_causal: insufficient fit rows or invalid term count'
    if (.not. all(ieee_is_finite(pressure)) .or. any(pressure <= p0) .or. &
        any(pressure(2:) <= pressure(:m-1))) error stop 'sly_causal: invalid fit pressure grid'
    if (.not. all(ieee_is_finite(energy)) .or. any(energy <= 0.d0) .or. &
        .not. ieee_is_finite(e_join) .or. e_join <= 0.d0 .or. &
        .not. ieee_is_finite(cs2_join) .or. cs2_join <= 0.d0 .or. cs2_join >= 1.d0) &
      error stop 'sly_causal: invalid fit energy or join'
    x = log(pressure / p0)
    call gauss_legendre(n_gauss, nodes, weights)
    lambda = 0.d0
    lambda(0) = log((1.d0 - cs2_join) / cs2_join)
    lambda(1) = -1.d0
    do it = 1, 200
      call evaluate_causal_fit(x, energy, e_join, lambda, nodes, weights, residual, jacobian)
      if (.not. all(ieee_is_finite(residual)) .or. .not. all(ieee_is_finite(jacobian))) &
        error stop 'sly_causal: nonfinite residual or Jacobian'
      colnorm = sqrt(sum(jacobian**2, dim=1))
      if (any(colnorm <= tiny(1.d0))) error stop 'sly_causal: zero Jacobian column'
      jacobian = jacobian / spread(colnorm, dim=1, ncopies=m)
      gradient = matmul(residual, jacobian)
      if (maxval(abs(gradient)) <= 1.d-11) return

      rhs(:, 1) = -residual
      call dgels('N', m, terms, 1, jacobian, m, rhs, m, work, size(work), info)
      if (info /= 0) error stop 'sly_causal: DGELS failed'
      step = rhs(:terms, 1) / colnorm
      if (.not. all(ieee_is_finite(step))) error stop 'sly_causal: nonfinite Gauss-Newton step'
      if (maxval(abs(step)) <= 1.d-11) return
      merit = dot_product(residual, residual)
      ! Propagate roundoff in log(e/e_ref) to the sum of squares.
      decrease = -2.d0 * dot_product(gradient, step * colnorm)
      if (decrease >= 0.d0 .and. decrease <= 8.d0 * epsilon(merit) * sum(abs(residual))) return
      factor = 1.d0
      trial(0) = lambda(0)
      do backtrack = 1, 40
        trial(1:) = lambda(1:) + factor * step
        call evaluate_causal_fit(x, energy, e_join, trial, nodes, weights, trial_residual)
        if (all(ieee_is_finite(trial_residual))) then
          if (dot_product(trial_residual, trial_residual) < merit) exit
        end if
        factor = factor * 0.5d0
      end do
      if (backtrack > 40) error stop 'sly_causal: fit line search failed to improve the residual'
      lambda = trial
    end do
    error stop 'sly_causal: fit did not converge'
  end subroutine fit_causal

  subroutine build_causal_table(crust, join_row, x_start, lambda, table)
    real(8), intent(in) :: crust(:, :), join_row(5), x_start, lambda(0:)
    real(8), allocatable, intent(out) :: table(:, :)
    real(8) :: nodes(n_gauss), weights(n_gauss), dx, a, x, xq, eps, p, p_q, delta_e, log_h, dh, h, n
    integer :: join, first, i, q, row

    if (.not. ieee_is_finite(x_end) .or. x_end <= 0.d0) error stop 'sly_causal: x_end must be positive'
    dx = (x_end - x_start) / real(num_points-1, 8)
    first = first_core_index(x_start, dx)
    join = size(crust, 1) + 1
    allocate(table(join+num_points-first+1, 5))
    table(:join-1, :) = crust
    table(join, :) = join_row
    call gauss_legendre(n_gauss, nodes, weights)
    a = 0.d0
    eps = join_row(1)
    log_h = 0.d0
    do i = first, num_points
      x = x_start + dx * real(i-1, 8)
      dh = 0.d0
      do q = 1, n_gauss
        xq = a + (x-a) * nodes(q)
        p_q = p0 * exp(xq)
        call causal_integrals(a, xq, lambda, nodes, weights, delta_e)
        dh = dh + weights(q) * p_q / ((eps+delta_e)*c2 + p_q)
      end do
      log_h = log_h + (x-a) * dh
      h = join_row(3) * exp(log_h)
      call causal_integrals(a, x, lambda, nodes, weights, delta_e)
      eps = eps + delta_e
      p = p0 * exp(x)
      ! d ln n = d ln(e + p/c^2) - d ln h; keep the independent SLy anchors.
      n = join_row(4) * ((eps + p/c2) / (join_row(1) + p0/c2)) * exp(-log_h)
      row = join + i - first + 1
      table(row, :) = [eps, p, h, n, causal_sound_speed(x, lambda)]
      a = x
    end do
  end subroutine build_causal_table

end module causal_spectral_table
