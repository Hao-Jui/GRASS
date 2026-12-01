! ============================================================================
! Analytic EOS of Haensel & Potekhin 2004 (A&A 428, 191; astro-ph/0408324):
! zeta = log10 P [dyn/cm^2] of xi = log10 rho [g/cm^3], Eq. (14), valid for 1e5 < rho < 1e16 g/cm^3;
! n from the first law, Eq. (3); below row 1 the Gamma_s = 1.58425 surface polytrope (Read et al. 2009), ending at h_s = 1.
! ============================================================================

module potekhin_fit
  use precision_mod, only: wp
  use ad_mod, only: dual
  use spectral_hub_mod, only: gauss_legendre
  use para_mod, only: C
  implicit none
  private
  public :: eos_name, xi_min, xi_max, rows_per_decade, setup_fit, log_pressure, first_law_step

  character(len=128) :: eos_name = 'SLy'
  real(wp), parameter :: xi_min = 5._wp, xi_max = 16._wp
  integer, parameter :: rows_per_decade = 433, n_gauss = 8

  ! Table 1, a_1 ... a_18
  real(wp), parameter :: sly(18) = [6.22_wp, 6.121_wp, 0.005925_wp, 0.16326_wp, 6.48_wp, 11.4971_wp, &
    19.105_wp, 0.8938_wp, 6.54_wp, 11.4950_wp, -22.775_wp, 1.5707_wp, 4.3_wp, 14.08_wp, 27.80_wp, -1.653_wp, &
    1.50_wp, 14.67_wp]

  real(wp) :: a(18), gauss_x(n_gauss), gauss_w(n_gauss)

contains

  subroutine setup_fit(name, success)
    character(len=*), intent(in) :: name
    logical, intent(out) :: success

    success = .true.
    select case (trim(adjustl(name)))
      case ('SLy'); a = sly
      case default; success = .false.
    end select
    call gauss_legendre(n_gauss, gauss_x, gauss_w)
  end subroutine setup_fit

  ! Eq. (14) and its exact xi-derivative d zeta/d xi
  pure function log_pressure(xi) result(z)
    real(wp), intent(in) :: xi
    type(dual) :: z
    real(wp) :: q, r, dr, f, df
    integer :: k

    q = 1._wp + a(4)*xi
    r = (a(1) + a(2)*xi + a(3)*xi**3)/q
    dr = (a(2) + 3._wp*a(3)*xi**2 - a(4)*r)/q
    call fermi(a(5)*(xi - a(6)), f, df)
    z%val = r*f
    z%der = dr*f + r*a(5)*df
    do k = 7, 15, 4
      call fermi(a(k+2)*(a(k+3) - xi), f, df)
      z%val = z%val + (a(k) + a(k+1)*xi)*f
      z%der = z%der + a(k+1)*f - (a(k) + a(k+1)*xi)*a(k+2)*df
    end do
  end function log_pressure

  ! Eq. (13), f0 = 1/(e^x+1), and df0/dx = -f0(x) f0(-x)
  pure subroutine fermi(x, f, df)
    real(wp), intent(in) :: x
    real(wp), intent(out) :: f, df

    f = 1._wp/(exp(x) + 1._wp)
    df = -f/(exp(-x) + 1._wp)
  end subroutine fermi

  ! Eq. (3) in xi: ln(n(xb)/n(xa)) = int ln10/(1 + P/(rho c^2)) dxi, Gauss-Legendre on [xa, xb]
  function first_law_step(xa, xb) result(step)
    real(wp), intent(in) :: xa, xb
    real(wp) :: step, xi, g(n_gauss)
    type(dual) :: z
    integer :: q

    do q = 1, n_gauss
      xi = xa + (xb - xa)*gauss_x(q)
      z = log_pressure(xi)
      g(q) = log(10._wp)/(1._wp + 10._wp**(z%val - xi)/C**2)
    end do
    step = (xb - xa)*dot_product(gauss_w, g)
  end function first_law_step

end module potekhin_fit

! ============================================================================

program potekhin
  use precision_mod, only: wp
  use ad_mod, only: dual
  use para_mod, only: MB, C
  use eos_mod, only: write_eos_table
  use potekhin_fit
  implicit none

  real(wp), parameter :: gamma_surface = 1.58425_wp
  integer, parameter :: num_points = nint((xi_max - xi_min)*rows_per_decade) + 1
  real(wp) :: rows(num_points, 5), xi, xi_prev, rho, p, log_n, n1
  type(dual) :: z
  character(len=256) :: arg
  integer :: k, eq, i, status
  logical :: success

  ! Command line: name=<EOS>
  do k = 1, command_argument_count()
    call get_command_argument(k, arg)
    eq = index(arg, '=')
    if (eq < 2) error stop 'potekhin: arguments are key=value'
    select case (arg(1:eq-1))
      case ('name'); eos_name = arg(eq+1:)
      case default; error stop 'potekhin: unknown argument key'
    end select
  end do
  call setup_fit(eos_name, success)
  if (.not. success) then
    write(*,'(A,A)') 'ERROR: Unknown EOS name: ', trim(eos_name)
    error stop
  end if

  ! Rows e [g/cm^3], p [dyn/cm^2], h, n [1/cm^3], c_s^2 uniform in xi; ln(n/n_1) accumulated in column 4
  log_n = 0._wp
  xi = xi_min
  do i = 1, num_points
    xi_prev = xi
    xi = xi_min + real(i - 1, wp)/rows_per_decade
    if (i > 1) log_n = log_n + first_law_step(xi_prev, xi)
    z = log_pressure(xi)
    rho = 10._wp**xi
    p = 10._wp**z%val
    rows(i,:) = [rho, p, 0._wp, log_n, p/(rho*C**2)*z%der]
  end do
  ! n_1 MB c^2 = e_1 - p_1/(Gamma_s - 1) puts the surface enthalpy of the Gamma_s polytrope at h_s = 1
  n1 = (rows(1,1) - rows(1,2)/((gamma_surface - 1._wp)*C**2))/MB
  rows(:,4) = n1*exp(rows(:,4))
  rows(:,3) = (rows(:,1) + rows(:,2)/C**2)/(rows(:,4)*MB)

  call write_eos_table(rows, '../' // trim(adjustl(eos_name)) // '_HP.dat', status, gamma_surface)
  if (status /= 0) error stop 'potekhin: table refused by write_eos_table'
end program potekhin
