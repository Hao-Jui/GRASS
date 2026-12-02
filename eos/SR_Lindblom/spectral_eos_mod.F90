! ============================================================================
! Spectral EOS (Lindblom 2010, arXiv:1009.0738, pressure form, Eqs. (5)-(8))
! Gamma(x) = exp(sum_k gamma_k x^k), x = ln(p/p0); n = n0/mu(p); below p0 the HP04 SLy crust (potekhin_fit)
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
  public :: eos_name, gamma_coeff, p0, e0, h0, x_end, num_points, n_gauss
  public :: setup_spectral_eos, crust_window

  character(len=128) :: eos_name = "SLy"
  integer, parameter :: num_points = 5931
  integer, parameter :: n_gauss = 8

  ! Below p0, ln Gamma blends into the HP04 SLy crust's over -crust_window < x < 0 (pure crust below)
  real(8), parameter :: crust_window = 0.5d0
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

module spectral_table
  use spectral_hub_mod, only: gauss_legendre, integrate_at_gauss_nodes
  use ad_mod, only: dual
  use physical_constants
  use spectral_parameters
  use potekhin_fit, only: setup_fit, log_pressure, fit_rows, fit_density, xi_min, rows_per_decade, gamma_surface
  implicit none
  private
  public :: adiabatic_index, build_table, exponential_polynomial, attach_crust, carry_crust_down

  ! Core steps in x start at the crust's last d ln p and shrink by at most 1/grade per row to the uniform step:
  ! the loader's PCHIP node slopes kink at a spacing jump (~0.05 (ratio - 1) in d ln c_s^2/d ln p, kink floor 2e-2)
  real(8), parameter :: grade = 0.8d0
  real(8) :: crust_step = 0.d0

contains

  ! Eq. (6); x < 0 blends ln Gamma into the HP04 crust's (1 + p/(rho c^2)) d zeta/d xi (attach_crust sets the fit up)
  function adiabatic_index(x) result(gam)
    real(8), intent(in) :: x
    real(8) :: gam, p, xi
    type(dual) :: z

    if (x >= 0.d0) then
      gam = exponential_polynomial(x, gamma_coeff)
      return
    end if
    p = p0 * exp(x)
    xi = fit_density(log10(p))
    z = log_pressure(xi)
    gam = (1.d0 + p / (10.d0**xi * c2)) * z%der
    ! the cubic only inside the window: deep in the crust it overflows (x ~ -30)
    if (x > -crust_window) gam = gam * exp((1.d0 - crust_window_weight(-x / crust_window)) * &
      log(exponential_polynomial(x, gamma_coeff) / gam))
  end function adiabatic_index

  ! C-infinity switch: 0 for t <= 0, 1 for t >= 1, exp(-1/t)/(exp(-1/t) + exp(-1/(1-t))) between
  pure real(8) function crust_window_weight(t) result(w)
    real(8), intent(in) :: t

    w = merge(0.d0, 1.d0, t <= 0.d0)
    if (t > 0.d0 .and. t < 1.d0) w = 0.5d0 * (1.d0 - tanh(0.5d0 * (1.d0 / t - 1.d0 / (1.d0 - t))))
  end function crust_window_weight

  ! HP04 SLy crust rows below the window (rows_per_decade grid in log10 rho from xi_min) and x_start = ln(p/p0) of
  ! the last, where the core grid starts with the crust's step
  subroutine attach_crust(crust, x_start)
    real(8), allocatable, intent(out) :: crust(:, :)
    real(8), intent(out) :: x_start
    logical :: success

    call setup_fit('SLy', success)
    allocate(crust(ceiling((fit_density(log10(p0) - crust_window / log(10.d0)) - xi_min) * rows_per_decade), 5))
    call fit_rows(crust)
    x_start = log(crust(size(crust, 1), 2) / p0)
    crust_step = log(crust(size(crust, 1), 2) / crust(size(crust, 1) - 1, 2))
  end subroutine attach_crust

  ! Rows 1..k-1 hold crust pressures, rows k.. the core from build_table (published p0, e0). The first law carried
  ! down from row k (x_start) gives e, n and c_s^2 below it; n is then rescaled so the Gamma_s surface polytrope
  ! ends at h_s = 1, and h follows.
  subroutine carry_crust_down(full, k, x_start)
    real(8), intent(inout) :: full(:, :)
    integer, intent(in) :: k
    real(8), intent(in) :: x_start
    real(8) :: l, j, l_next, j_next, x, x_prev, n_scale
    integer :: i

    l = 0.d0
    j = 0.d0
    x = x_start
    do i = k - 1, 1, -1
      x_prev = x
      x = log(full(i, 2) / p0)
      call advance_span(x_prev, x, (x_end - x_start) / real(num_points - 1, 8), l, j, l_next, j_next)
      l = l_next
      j = j_next
      full(i, 1) = exp(l) * (full(k, 1) + (p0 / c2) * j)
      full(i, 4) = full(k, 4) * exp(l)
      full(i, 5) = adiabatic_index(x) * full(i, 2) / (full(i, 1) * c2 + full(i, 2))
    end do
    n_scale = (full(1, 1) - full(1, 2) / ((gamma_surface - 1.d0) * c2)) / MB / full(1, 4)
    full(:, 4) = full(:, 4) * n_scale
    full(:, 3) = (full(:, 1) + full(:, 2) / c2) / (full(:, 4) * MB)
  end subroutine carry_crust_down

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

  ! Columns: e [g/cm^3], p [dyn/cm^2], h_G, n [1/cm^3], c_s^2 [c^2]; rows in x = ln(p/p0), graded from the crust step
  subroutine build_table(nsub, x_start, table)
    integer, intent(in) :: nsub
    real(8), intent(in) :: x_start
    real(8), intent(out) :: table(:, :)
    real(8) :: dx, x, x_prev, lt, jt, lt_next, jt_next, l0, j0, n0, eps, p, gam, n, s
    integer :: i

    ! step i - 1 = dx + (crust_step - dx) grade^(i-2); their sum lands on x_end (grade^(num_points-1) underflows to 0)
    s = 1.d0 / (1.d0 - grade)
    dx = (x_end - x_start) / real(num_points - 1, 8)
    if (crust_step > dx) dx = (x_end - x_start - crust_step * s) / (real(num_points - 1, 8) - s)
    n0 = (e0 + p0 / c2) / (MB * exp(h0))
    lt = 0.d0
    jt = 0.d0
    x = x_start
    call advance_span(x_start, 0.d0, dx / nsub, 0.d0, 0.d0, l0, j0)
    do i = 1, num_points
      x_prev = x
      x = x_start + dx * real(i - 1, 8) + max(crust_step - dx, 0.d0) * (1.d0 - grade**(i - 1)) / (1.d0 - grade)
      if (x /= x_prev) then
        call advance_span(x_prev, x, dx / nsub, lt, jt, lt_next, jt_next)
        lt = lt_next
        jt = jt_next
      end if
      p = p0 * exp(x)
      eps = exp(lt - l0) * e0 * c2 + p0 * exp(lt) * (jt - j0)
      n = n0 * exp(lt - l0)
      gam = adiabatic_index(x)
      table(i, 1) = eps / c2
      table(i, 2) = p
      table(i, 3) = (eps / c2 + p / c2) / (n * MB)
      table(i, 4) = n
      table(i, 5) = gam * p / (eps + p)
    end do
  end subroutine build_table

end module spectral_table
