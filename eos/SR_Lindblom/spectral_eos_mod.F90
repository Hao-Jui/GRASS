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

    select case (trim(adjustl(name)))
      case ('SLy')   ! Table I (gamma_k, p0, eps0/c^2) and Table II (h0), row SLy
        gamma_coeff = [0.9865d0, 0.1110d0, -0.0301d0, 0.0022d0]
        p0 = 1.64d33
        e0 = 2.05d14
        h0 = 0.0314d0
      case default
        success = .false.
    end select
  end subroutine setup_spectral_eos

end module spectral_parameters

! ============================================================================

module spectral_table
  use spectral_hub_mod, only: gauss_legendre, integrate_at_gauss_nodes
  use ieee_arithmetic, only: ieee_is_finite
  use physical_constants
  use spectral_parameters
  implicit none
  private
  public :: adiabatic_index, solve_start, build_table, validate_table, write_table

contains

  ! Eq. (6)
  pure function adiabatic_index(x) result(gam)
    real(8), intent(in) :: x
    real(8) :: gam
    integer :: k
    real(8) :: s

    s = 0.d0
    do k = ubound(gamma_coeff, 1), 0, -1
      s = s * x + gamma_coeff(k)
    end do
    gam = exp(s)
  end function adiabatic_index

  function inverse_adiabatic_index(x) result(inv)
    real(8), intent(in) :: x
    real(8) :: inv

    inv = 1.d0 / adiabatic_index(x)
  end function inverse_adiabatic_index

  ! x < 0 where Gamma(x) = gamma_start (bisection; Gamma is monotone for x <= 0)
  function solve_start() result(x_start)
    real(8) :: x_start
    real(8) :: lo, hi, mid
    integer :: it

    lo = -12.d0
    hi = 0.d0
    if (adiabatic_index(lo) > gamma_start .or. adiabatic_index(hi) < gamma_start) &
      error stop 'solve_start: gamma_start not bracketed on -12 <= x <= 0'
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
  subroutine build_table(nsub, x_start, table)
    integer, intent(in) :: nsub
    real(8), intent(in) :: x_start
    real(8), intent(out) :: table(num_points, 5)
    real(8) :: dx, x, x_prev, lt, jt, lt_next, jt_next, l0, j0, n0, eps, p, gam, n
    integer :: i

    dx = (x_end - x_start) / real(num_points - 1, 8)
    n0 = (e0 + p0 / c2) / (MB * exp(h0))          ! n at p0 from h_G(p0) = exp(h0)
    call advance_span(x_start, 0.d0, dx / nsub, 0.d0, 0.d0, l0, j0)
    lt = 0.d0
    jt = 0.d0
    x = x_start
    do i = 1, num_points
      x_prev = x
      x = x_start + dx * real(i - 1, 8)
      if (i > 1) then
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

  subroutine validate_table(table, x_start)
    real(8), intent(in) :: table(num_points, 5)
    real(8), intent(in) :: x_start
    integer :: i, c
    real(8) :: gam

    if (.not. all(ieee_is_finite(table))) error stop 'validate_table: non-finite value in table, nothing written'
    do c = 1, 4
      do i = 2, num_points
        if (table(i, c) <= table(i-1, c)) then
          write(*,'(A,I0,A,I0)') 'validate_table: column ', c, ' not strictly increasing at row ', i
          error stop 'validate_table: non-monotone table, nothing written'
        end if
      end do
    end do
    if (any(table(:, 5) <= 0.d0)) error stop 'validate_table: c_s^2 <= 0, nothing written'
    if (table(1, 3) <= 1.d0) error stop 'validate_table: first-row enthalpy h <= 1, nothing written'
    gam = adiabatic_index(x_start)
    if (gam <= 1.1d0 .or. gam > 2.d0) error stop 'validate_table: first-row Gamma outside (1.1, 2], nothing written'
  end subroutine validate_table

  subroutine write_table(table, filename)
    real(8), intent(in) :: table(num_points, 5)
    character(len=*), intent(in) :: filename
    integer :: unit, ios, i

    open(newunit=unit, file=filename, status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      write(*,'(A,I0)') 'ERROR: Cannot open output file. IOSTAT = ', ios
      error stop 'write_table: cannot open output file'
    end if
    write(unit,*) num_points
    do i = 1, num_points
      write(unit,'(5ES25.17)') table(i, :)
    end do
    close(unit)
    write(*,'(A,A)') 'EOS table written to: ', trim(filename)
  end subroutine write_table

end module spectral_table
