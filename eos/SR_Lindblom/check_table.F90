! ============================================================================
! Checks of a generated table (reads the written file): crust rows against the HP04 table (reference) at equal p
! (n up to the row-1 constant, Gamma; e reported), the first law over crust (xi grid), junction and core (x grid),
! Gamma = d ln p/d ln n from the rows against column 5 in each piece and against the published fit for p >= p0.
! usage: ./check_table <table> <HP04 table, ../SLy_HP.dat> [name=<EOS>]
! ============================================================================

program check_table
  use physical_constants
  use spectral_parameters
  use spectral_table, only: exponential_polynomial, attach_crust
  use eos_mod, only: read_eos_rows
  implicit none

  real(8), allocatable :: tab(:, :), crust(:, :), ref(:, :), lp(:), le(:), ln(:), lh(:), gam(:)
  real(8) :: x_start, err_n(2), err_h(2), against(3), sound(2), fit, exact, v, q
  character(len=256) :: tab_name, ref_name, arg
  integer :: k, m, j, piece
  logical :: success

  call get_command_argument(1, tab_name)
  call get_command_argument(2, ref_name)
  if (len_trim(tab_name) == 0 .or. len_trim(ref_name) == 0) &
    error stop 'usage: check_table <table> <HP04 table> [name=<EOS>]'
  do k = 3, command_argument_count()
    call get_command_argument(k, arg)
    if (arg(1:5) /= 'name=') error stop 'check_table: unknown argument'
    eos_name = arg(6:)
  end do
  call setup_spectral_eos(trim(eos_name), success)
  if (.not. success) error stop 'check_table: unknown EOS name'
  call read_table(trim(tab_name), tab)
  call read_table(trim(ref_name), ref)

  call attach_crust(crust, x_start)
  k = size(crust, 1)
  m = size(tab, 1)
  if (m /= k + num_points - 1 .or. size(ref, 1) < k) error stop 'check_table: row counts'
  gam = tab(:, 5) * (tab(:, 1) * c2 / tab(:, 2) + 1.d0)
  against = [maxval(abs(tab(:k, 2) / ref(:k, 2) - 1.d0)), &
    maxval(abs(tab(:k, 4) / ref(:k, 4) * (ref(1, 4) / tab(1, 4)) - 1.d0)), &
    maxval(abs(gam(:k) / (ref(:k, 5) * (ref(:k, 1) * c2 / ref(:k, 2) + 1.d0)) - 1.d0))]

  ! Derivatives in ln p, stencils across the junction too (row k ends the crust grid and starts the core grid):
  ! d ln e/d ln n = 1 + q, d ln h/d ln p = q/(1 + q), d ln p/d ln n = Gamma, q = p/(e c^2)
  lp = log(tab(:, 2)); le = log(tab(:, 1)); ln = log(tab(:, 4)); lh = log(tab(:, 3))
  err_n = 0.d0; err_h = 0.d0; sound = 0.d0; fit = 0.d0; exact = 0.d0
  do j = k, m
    if (tab(j, 2) >= p0) exact = max(exact, abs(gam(j) / exponential_polynomial(log(tab(j, 2) / p0), gamma_coeff) - 1.d0))
  end do
  do j = 3, m-2
    piece = merge(1, 2, j < k)
    q = tab(j, 2) / (tab(j, 1)*c2)
    err_n(piece) = max(err_n(piece), abs(stencil(le, j) / stencil(ln, j) / (1.d0 + q) - 1.d0))
    err_h(piece) = max(err_h(piece), abs(stencil(lh, j) / stencil(lp, j) * (1.d0 + q) / q - 1.d0))
    v = stencil(lp, j) / stencil(ln, j)
    sound(piece) = max(sound(piece), abs(v / gam(j) - 1.d0))
    if (tab(j, 2) >= p0) fit = max(fit, abs(v / exponential_polynomial(log(tab(j, 2) / p0), gamma_coeff) - 1.d0))
  end do

  write(*,'(A,I0,A,3ES12.4)') 'crust rows: ', k, ', against the reference, max relative p, n (after the row-1 factor), Gamma: ', &
    against
  write(*,'(A,ES24.16)') 'n factor, row 1: ', tab(1, 4) / ref(1, 4)
  write(*,'(A,4ES12.4)') 'e and c_s^2 against the reference, min and max relative: ', minval(tab(:k, 1) / ref(:k, 1)) - 1.d0, &
    maxval(tab(:k, 1) / ref(:k, 1)) - 1.d0, minval(tab(:k, 5) / ref(:k, 5)) - 1.d0, maxval(tab(:k, 5) / ref(:k, 5)) - 1.d0
  write(*,'(A,2ES12.4)') 'first law n, crust/core max relative residual: ', err_n
  write(*,'(A,2ES12.4)') 'first law h, crust/core max relative residual: ', err_h
  write(*,'(A,2ES12.4)') 'Gamma from the rows vs column 5, crust/core max relative: ', sound
  write(*,'(A,2ES12.4)') 'core Gamma, column 5 and from the rows, vs the published fit (p >= p0), max relative: ', &
    exact, fit
  if (maxval(against) > 1.d-12) error stop 'check_table: crust bar'
  ! The h form in the crust is rounding-limited where ln h ~ 2e-5 (rows near 1e5 g/cm^3; the n form holds to 2e-11).
  if (max(maxval(err_n), err_h(2)) > 1.d-9) error stop 'check_table: first-law bar'
  if (fit > 1.d-6) error stop 'check_table: core Gamma bar'

contains

  subroutine read_table(path, rows)
    character(len=*), intent(in) :: path
    real(8), allocatable, intent(out) :: rows(:, :)
    integer :: unit, ios, n

    open(newunit=unit, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'check_table: cannot open a table'
    read(unit, *, iostat=ios) n
    if (ios == 0) call read_eos_rows(unit, n, rows, ios)
    close(unit)
    if (ios /= 0 .or. size(rows, 2) /= 5) error stop 'check_table: malformed table'
  end subroutine read_table

  ! 4th-order derivative with respect to ln p at row i from rows i-2..i+2 (Lagrange weights: the core grid is graded)
  pure function stencil(f, i) result(d)
    real(8), intent(in) :: f(:)
    integer, intent(in) :: i
    real(8) :: d, w
    integer :: m, r

    d = 0.d0
    do m = i-2, i+2
      if (m == i) then
        w = sum(1.d0 / (lp(i) - lp([i-2, i-1, i+1, i+2])))
      else
        w = 1.d0 / (lp(m) - lp(i))
        do r = i-2, i+2
          if (r /= i .and. r /= m) w = w * (lp(i) - lp(r)) / (lp(m) - lp(r))
        end do
      end if
      d = d + w * f(m)
    end do
  end function stencil

end program check_table
