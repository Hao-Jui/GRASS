! ============================================================================
! Checks of a generated spectral EOS table (reads the written file)
! usage: ./check_table <table> [<reference table>|ref=none] [name=<EOS>] [gamma3=<v>]
! ============================================================================

program check_table
  use physical_constants
  use spectral_parameters
  use spectral_table, only: adiabatic_index
  implicit none

  real(8), parameter :: x_paper_max = 6.73d0        ! Table I xmax, SLy
  real(8), allocatable :: t(:, :), r(:, :)
  real(8), allocatable :: lnp(:), lne(:), lnn(:), dlnp(:), dlnn(:), de(:), dn(:), x(:)
  character(len=256) :: tab_name, ref_name, arg, eos_arg
  logical :: success, skip_ref
  integer :: n, nr, i, k, imax, ia, ib, ic, cnt, cnt_paper, cnt_below
  real(8) :: v, worst, s_all, s_paper, s_below, m_all, m_paper, m_below, dx, simpson, fa, fb, fc, dev
  real(8) :: lo_e, hi_e, sg, ln_ref

  call get_command_argument(1, tab_name)
  if (len_trim(tab_name) == 0) error stop 'usage: check_table <table> [<reference>|ref=none] [name=<EOS>] [gamma3=<v>]'
  ref_name = '../SLy_analytic_4000.dat'
  eos_arg = 'SLy'
  skip_ref = .false.
  do k = 2, command_argument_count()
    call get_command_argument(k, arg)
    if (arg(1:5) == 'name=') eos_arg = arg(6:)
  end do
  call setup_spectral_eos(trim(eos_arg), success)
  if (.not. success) error stop 'check_table: unknown EOS name'
  do k = 2, command_argument_count()
    call get_command_argument(k, arg)
    if (arg(1:7) == 'gamma3=') then
      read(arg(8:), *) gamma_coeff(3)
    else if (arg(1:5) == 'name=') then
      cycle
    else if (arg == 'ref=none') then
      skip_ref = .true.
    else
      ref_name = arg
    end if
  end do

  call read_table(trim(tab_name), 5, n, t)
  allocate(lnp(n), lne(n), lnn(n), dlnp(n), dlnn(n), de(n), dn(n), x(n))
  lnp = log(t(:, 2)); lne = log(t(:, 1)); lnn = log(t(:, 4)); x = lnp - log(p0)
  write(*,'(A,A,A,I0)') 'table ', trim(tab_name), ' rows ', n

  ! ---- check 1: identities (5-point index stencils, rows uniform in x)
  dev = maxval(abs(x(2:n) - x(1:n-1) - (x(n) - x(1)) / real(n - 1, 8))) / abs((x(n) - x(1)) / real(n - 1, 8))
  write(*,'(A,ES10.2)') 'check1 grid uniformity: max relative deviation of dx = ', dev
  do i = 3, n - 2
    dlnp(i) = stencil(lnp, i); dlnn(i) = stencil(lnn, i)
    de(i) = stencil(t(:, 1), i); dn(i) = stencil(t(:, 4), i)
  end do
  worst = 0.d0; imax = 0
  do i = 3, n - 2
    v = abs((dlnp(i) / dlnn(i)) / adiabatic_index(x(i)) - 1.d0)
    if (v > worst) then; worst = v; imax = i; end if
  end do
  write(*,'(A,ES10.2,A,I0)') 'check1a Gamma_table(5-pt)/Gamma_spectral - 1: max = ', worst, ' at row ', imax
  worst = 0.d0; imax = 0
  do i = 3, n - 2
    v = abs((de(i) / dn(i)) / ((t(i, 1) + t(i, 2) / c2) / t(i, 4)) - 1.d0)
    if (v > worst) then; worst = v; imax = i; end if
  end do
  write(*,'(A,ES10.2,A,I0)') 'check1b first law de/dn vs (e+p/c^2)/n: max rel = ', worst, ' at row ', imax
  worst = maxval(abs((t(:, 1) + t(:, 2) / c2) / (t(:, 4) * t(:, 3) * MB) - 1.d0))
  write(*,'(A,ES10.2)') 'check1c (e+p/c^2)/(n h MB) - 1: max over all rows = ', worst
  ! Eq. (13): ln h_G(i) - ln h_G(1) = int dp/(eps+p) = int p/(eps+p) dx, composite Simpson from row 1
  dx = (x(n) - x(1)) / real(n - 1, 8)
  worst = 0.d0; simpson = 0.d0
  do i = 3, n, 2
    ia = i - 2; ib = i - 1; ic = i
    fa = t(ia, 2) / (t(ia, 1) * c2 + t(ia, 2)); fb = t(ib, 2) / (t(ib, 1) * c2 + t(ib, 2))
    fc = t(ic, 2) / (t(ic, 1) * c2 + t(ic, 2))
    simpson = simpson + dx / 3.d0 * (fa + 4.d0 * fb + fc)
    worst = max(worst, abs(log(t(i, 3)) - log(t(1, 3)) - simpson))
  end do
  write(*,'(A,ES10.2)') 'check1d Eq.(13): max |ln h_G - ln h_G(1) - Simpson int dp/(eps+p)| = ', worst

  ! ---- check 2: smoothness of the secant dp/de
  worst = 0.d0; imax = 0
  do i = 1, n - 2
    v = abs(((t(i+2, 2) - t(i+1, 2)) / (t(i+2, 1) - t(i+1, 1))) / ((t(i+1, 2) - t(i, 2)) / (t(i+1, 1) - t(i, 1))) - 1.d0)
    if (v > worst) then; worst = v; imax = i + 1; end if
  end do
  write(*,'(A,ES10.2,A,I0,A,ES12.5)') 'check2 max change of secant dp/de between adjacent intervals = ', worst, &
    ' at row ', imax, ', e = ', t(imax, 1)

  ! ---- check 3: reproduction of the printed reference point, and comparison with the reference table (skipped with ref=none)
  v = interpolate(lnp, lne, n, log(p0)) - log(e0 * 1.d0)
  write(*,'(A,ES10.3)') '       ln(e_SR(p0)/e0_printed) = ', v
  v = interpolate(lnp, log(log(t(:, 3))), n, log(p0))
  write(*,'(A,ES12.5,A,ES12.5)') '       ln h_G(p0) = ', exp(v), ' printed h0 = ', h0
  if (.not. skip_ref) then
    call read_table(trim(ref_name), 4, nr, r)
    lo_e = max(t(1, 1), r(1, 1)); hi_e = min(t(n, 1), r(nr, 1))
    s_all = 0.d0; s_paper = 0.d0; s_below = 0.d0; m_all = 0.d0; m_paper = 0.d0; m_below = 0.d0
    cnt = 0; cnt_paper = 0; cnt_below = 0; sg = 0.d0; ln_ref = huge(1.d0)
    do i = 1, n
      if (t(i, 1) < lo_e .or. t(i, 1) > hi_e) cycle
      v = lnp(i) - interpolate(log(r(:, 1)), log(r(:, 2)), nr, lne(i))
      cnt = cnt + 1; s_all = s_all + v * v; m_all = max(m_all, abs(v))
      if (x(i) < 0.d0) then
        cnt_below = cnt_below + 1; s_below = s_below + v * v; m_below = max(m_below, abs(v))
      else if (x(i) <= x_paper_max) then
        cnt_paper = cnt_paper + 1; s_paper = s_paper + v * v; m_paper = max(m_paper, abs(v))
      end if
      if (abs(x(i)) < ln_ref) then; ln_ref = abs(x(i)); sg = v; end if
    end do
    write(*,'(A,ES10.3,A,ES10.3,A,I0,A)') 'check3 ln p_SR - ln p_ref at fixed e, common range: max|.| = ', m_all, &
      ' rms = ', sqrt(s_all / cnt), ' (', cnt, ' rows)'
    write(*,'(A,ES10.3,A,ES10.3,A,I0,A)') '       0 <= x <= 6.73 (paper range):          max|.| = ', m_paper, &
      ' rms = ', sqrt(s_paper / max(cnt_paper, 1)), ' (', cnt_paper, ' rows)'
    write(*,'(A,ES10.3,A,ES10.3,A,I0,A)') '       x < 0 (below p0, not the paper):       max|.| = ', m_below, &
      ' rms = ', sqrt(s_below / max(cnt_below, 1)), ' (', cnt_below, ' rows)'
    write(*,'(A,ES10.3)') '       signed ln p_SR - ln p_ref at the row nearest x = 0: ', sg
    s_all = 0.d0; m_all = 0.d0; cnt = 0
    do i = 1, nr
      if (r(i, 2) < p0 .or. r(i, 2) > p0 * exp(x_paper_max)) cycle
      v = interpolate(lnp, lne, n, log(r(i, 2))) - log(r(i, 1))
      cnt = cnt + 1; s_all = s_all + v * v; m_all = max(m_all, abs(v))
    end do
    write(*,'(A,ES10.3,A,ES10.3,A,I0,A)') 'check3 paper Eq.(20): ln(eps_SR/eps_ref) at fixed p, p0 <= p <= pmax: rms = ', &
      sqrt(s_all / cnt), ' max|.| = ', m_all, ' (', cnt, ' ref rows; paper Delta_S4 = 0.0010)'
    v = interpolate(log(r(:, 2)), log(r(:, 1)), nr, log(p0)) - log(e0)
    write(*,'(A,ES10.3)') '       ln(e_ref(p0)/e0_printed) = ', v
  end if

  ! ---- check 6: edges
  write(*,'(A,5ES22.14)') 'check6 first row e,p,h,n,cs2 = ', t(1, :)
  write(*,'(A,ES10.3,A,L1)') '       first-row h - 1 = ', t(1, 3) - 1.d0, ', h > 1: ', t(1, 3) > 1.d0
  v = (-25.d0 * lnp(1) + 48.d0 * lnp(2) - 36.d0 * lnp(3) + 16.d0 * lnp(4) - 3.d0 * lnp(5)) / &
      (-25.d0 * lnn(1) + 48.d0 * lnn(2) - 36.d0 * lnn(3) + 16.d0 * lnn(4) - 3.d0 * lnn(5))
  write(*,'(A,ES20.12,A,ES20.12,A,L1)') '       first-row Gamma: table forward 5-pt = ', v, ', spectral = ', &
    adiabatic_index(x(1)), ', in (1.1, 2]: ', v > 1.1d0 .and. v <= 2.d0
  write(*,'(A,5ES22.14)') '       last row e,p,h,n,cs2 = ', t(n, :)
  write(*,'(A,L1,A,L1)') '       last row e >= 4e15: ', t(n, 1) >= 4.d15, ', cs2 <= 1: ', t(n, 5) <= 1.d0
  do i = 1, n
    if (t(i, 5) >= 1.d0) exit
  end do
  if (i <= n .and. i > 1) then
    v = (1.d0 - t(i-1, 5)) / (t(i, 5) - t(i-1, 5))
    write(*,'(A,ES16.8,A,F9.5)') '       c_s^2 = 1 first crossed at e = ', t(i-1, 1) + v * (t(i, 1) - t(i-1, 1)), &
      ', x = ', x(i-1) + v * (x(i) - x(i-1))
  else
    write(*,'(A)') '       c_s^2 = 1 not crossed'
  end if

contains

  ! 4th-order centred derivative with respect to the row index
  pure function stencil(f, i) result(d)
    real(8), intent(in) :: f(:)
    integer, intent(in) :: i
    real(8) :: d

    d = (f(i-2) - 8.d0 * f(i-1) + 8.d0 * f(i+1) - f(i+2)) / 12.d0
  end function stencil

  ! piecewise-linear interpolation in ascending xs, no extrapolation beyond the end intervals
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

  subroutine read_table(path, ncol, m, tab)
    character(len=*), intent(in) :: path
    integer, intent(in) :: ncol
    integer, intent(out) :: m
    real(8), allocatable, intent(out) :: tab(:, :)
    integer :: unit, ios, j

    open(newunit=unit, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'check_table: cannot open table'
    read(unit, *, iostat=ios) m
    if (ios /= 0) error stop 'check_table: cannot read row count'
    allocate(tab(m, ncol))
    do j = 1, m
      read(unit, *, iostat=ios) tab(j, :)
      if (ios /= 0) error stop 'check_table: malformed row'
    end do
    close(unit)
  end subroutine read_table

end program check_table
