! ============================================================================
! Checks of a generated spectral EOS table (reads the written file)
! usage: ./check_table <table> [<reference table>|ref=none] [name=<EOS>] [gamma3=<v>]
!       [low_density=quadratic_gamma_v1 e_check=<g/cm^3> [gamma_surface=<decimal>]]
!       [name=MPA1 low_density=sly_causal lambda=<comma-separated coefficients> [crust=../SLy.dat]]
! ============================================================================

program check_table
  use ieee_arithmetic, only: ieee_is_finite
  use physical_constants
  use spectral_parameters
  use spectral_table, only: adiabatic_index, setup_surface, spectral_join_slope, interpolate, read_table
  use causal_spectral_table, only: read_sly_crust, causal_sound_speed
  use quadratic_surface_mod, only: quadratic_surface, quadratic_gamma, surface_row
  implicit none

  real(8), parameter :: x_paper_max = 6.73d0        ! Table I xmax, SLy
  real(8), allocatable :: t(:, :), r(:, :)
  real(8), allocatable :: lnp(:), lne(:), lnn(:), dlnp(:), dlnn(:), de(:), dn(:), x(:)
  character(len=256) :: tab_name, ref_name, arg, eos_arg, crust_path, coeff_arg
  logical :: success, skip_ref, use_quadratic, use_causal
  integer :: n, nr, i, k, imax, ia, ib, ic, cnt, cnt_paper, cnt_below
  real(8) :: v, worst, s_all, s_paper, s_below, m_all, m_paper, m_below, dx, simpson, fa, fb, fc, dev
  real(8) :: lo_e, hi_e, sg, ln_ref, gs, e_check

  call get_command_argument(1, tab_name)
  if (len_trim(tab_name) == 0) error stop 'usage: check_table <table> [<reference>|ref=none] [name=<EOS>] [gamma3=<v>]'
  ref_name = '../SLy_analytic_4000.dat'
  eos_arg = 'SLy'
  skip_ref = .false.
  use_quadratic = .false.
  use_causal = .false.
  crust_path = '../SLy.dat'
  coeff_arg = ''
  gs = 4.d0 / 3.d0
  e_check = 0.d0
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
    else if (arg == 'low_density=quadratic_gamma_v1') then
      use_quadratic = .true.
    else if (arg == 'low_density=sly_causal') then
      use_causal = .true.
    else if (arg(1:6) == 'crust=') then
      crust_path = arg(7:)
    else if (arg(1:7) == 'lambda=') then
      coeff_arg = arg(8:)
    else if (arg(1:14) == 'gamma_surface=') then
      read(arg(15:), *) gs
    else if (arg(1:8) == 'e_check=') then
      read(arg(9:), *) e_check
    else if (arg == 'ref=none') then
      skip_ref = .true.
    else
      ref_name = arg
    end if
  end do

  call read_table(trim(tab_name), 5, n, t)
  if (use_causal) then
    if (eos_arg /= 'MPA1' .or. use_quadratic) error stop 'check_table: sly_causal requires MPA1'
    call check_causal(t, trim(crust_path), trim(coeff_arg))
    stop
  end if
  if (use_quadratic) then
    call check_quadratic(t, gs, e_check, trim(ref_name), skip_ref)
    stop
  end if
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

  subroutine check_causal(tab, crust_file, coefficients)
    real(8), intent(in) :: tab(:, :)
    character(len=*), intent(in) :: crust_file, coefficients
    real(8), allocatable :: crust(:, :), lambda(:), lp(:), le(:), ln(:), lh(:)
    real(8) :: left(5), right(5), jump(4), err_n(2), err_h(2), q, sound_error
    integer :: m, join, j, piece, terms, ios

    terms = 0
    do j = 1, len(coefficients)
      if (coefficients(j:j) == ',') terms = terms + 1
    end do
    if (terms < 1) error stop 'check_table: supply lambda0 and fitted coefficients'
    allocate(lambda(0:terms))
    lambda = huge(1.d0)
    read(coefficients, *, iostat=ios) lambda
    if (ios /= 0 .or. .not. all(ieee_is_finite(lambda)) .or. any(lambda == huge(1.d0))) &
      error stop 'check_table: invalid causal coefficients'
    if (.not. all(ieee_is_finite(tab)) .or. any(tab <= 0.d0)) error stop 'check_table: invalid causal rows'
    m = size(tab, 1)
    if (any(tab(2:m, 1:4) <= tab(:m-1, 1:4))) error stop 'check_table: non-increasing causal table'
    if (any(tab(:, 5) >= 1.d0)) error stop 'check_table: causal sound-speed bar'

    call read_sly_crust(crust_file, crust, left)
    join = size(crust, 1) + 1
    if (join < 6 .or. m-join < 5) error stop 'check_table: insufficient rows on either side of p0'
    if (tab(join, 2) /= p0) error stop 'check_table: missing p0 row'
    if (any(tab(:join-1, 1:4) /= crust(:, 1:4))) error stop 'check_table: SLy rows differ'
    if (any(abs(tab(:join-1, 5)/crust(:, 5)-1.d0) > 1.d-12)) error stop 'check_table: SLy sound speed differs'
    right = tab(join, :)
    right(5) = causal_sound_speed(0.d0, lambda)
    jump = abs(right([1, 3, 4, 5])/left([1, 3, 4, 5])-1.d0)
    sound_error = 0.d0
    do j = join, m
      sound_error = max(sound_error, abs(tab(j, 5) / causal_sound_speed(log(tab(j, 2)/p0), lambda) - 1.d0))
    end do

    lp = log(tab(:, 2)); le = log(tab(:, 1)); ln = log(tab(:, 4)); lh = log(tab(:, 3))
    err_n = 0.d0; err_h = 0.d0
    ! Use ratios of derivatives in the row index, with each stencil wholly within one piece.
    do j = 3, m-2
      if (abs(j-join) <= 2) cycle
      piece = merge(1, 2, j < join)
      q = tab(j, 2) / (tab(j, 1)*c2)
      err_n(piece) = max(err_n(piece), abs(stencil(le, j) / stencil(ln, j) / (1.d0 + q) - 1.d0))
      err_h(piece) = max(err_h(piece), abs(stencil(lh, j) / stencil(lp, j) * (1.d0 + q) / q - 1.d0))
    end do
    write(*,'(A,I0,A,ES16.8)') 'SLy rows preserved: ', join-1, ', max c_s^2: ', maxval(tab(:, 5))
    write(*,'(A,4ES14.6)') 'join relative jumps e, h, n, c_s^2: ', jump
    write(*,'(A,ES14.6)') 'core c_s^2 vs 1/(1+Upsilon), max relative error: ', sound_error
    write(*,'(A,2ES14.6)') 'first law n, crust/core max relative residual: ', err_n
    write(*,'(A,2ES14.6)') 'first law h, crust/core max relative residual: ', err_h
    if (maxval(jump) > 1.d-12 .or. sound_error > 1.d-12) error stop 'check_table: join or sound-speed mismatch'
    if (max(err_n(2), err_h(2)) > 1.d-9) error stop 'check_table: causal core first-law bar'
  end subroutine check_causal

  subroutine check_quadratic(tab, gs, e_limit, reference, skip_reference)
    real(8), intent(in) :: tab(:, :), gs, e_limit
    character(len=*), intent(in) :: reference
    logical, intent(in) :: skip_reference
    type(quadratic_surface) :: surface
    real(8), allocatable :: energy(:), density(:), gam(:), old(:, :), old_energy(:), old_pressure(:), lx(:), ly(:)
    real(8) :: left(5), right_gamma, left_gamma, slope, delta(4), edge, err(2), fit, v, sound, core_error
    integer :: m, join, j, k, limit, decade, crossing, failed(2), old_n, old_join, first_decrease, last_decrease

    m = size(tab, 1)
    if (.not. all(ieee_is_finite(tab)) .or. any(tab <= 0.d0)) error stop 'check_table: invalid quadratic rows'
    if (any(tab(2:m, 1:4) <= tab(1:m-1, 1:4)) .or. any(tab(:, 3) <= 1.d0)) &
      error stop 'check_table: non-increasing quadratic table'
    join = count(tab(:, 2) < p0) + 1
    if (join < 5 .or. m-join < 5) error stop 'check_table: missing join or insufficient points'
    if (.not. (e_limit > tab(join, 1) .and. e_limit <= tab(m, 1))) error stop 'check_table: e_check outside core'

    energy = log(tab(:, 1))
    density = log(tab(:, 4))
    gam = tab(:, 5) * (tab(:, 1) * c2 / tab(:, 2) + 1.d0)
    err = 0.d0; failed = 0
    ! The crust has uniform log(h-1) nodes and the core has uniform log(p/p0) nodes.
    ! Keep each stencil in one piece. The exact join is off the core grid.
    do j = 3, m-2
      if (j > join-2 .and. j < join+3) cycle
      k = 1
      if (j > join) k = 2
      v = abs(stencil(energy, j) / stencil(density, j) / (1.d0 + tab(j, 2) / (tab(j, 1)*c2)) - 1.d0)
      if (v > err(k)) then
        err(k) = v
        failed(k) = j
      end if
    end do
    write(*,'(A,2(ES14.6,A,I0,1X))') 'first law crust/core: ', err(1), ' at row ', failed(1), err(2), ' at row ', failed(2)

    call setup_surface(gs, surface)
    call surface_row(surface, surface%join_excess, left)
    call quadratic_gamma(surface, surface%join_h, left_gamma, slope)
    right_gamma = adiabatic_index(0.d0)
    delta = abs([left(2) / p0, left(1) / e0, left_gamma / right_gamma, slope / spectral_join_slope()] - 1.d0)
    delta(1:3) = max(delta(1:3), abs([tab(join, 2) / p0, tab(join, 1) / e0, gam(join) / right_gamma] - 1.d0))
    write(*,'(A,4ES14.6)') 'join relative mismatch p, e, Gamma, dGamma/dH: ', delta
    write(*,'(A,I0,3(A,ES22.14))') 'join row ', join, ', e: ', tab(join, 1), ', rho: ', MB*tab(join, 4), &
      ', H: ', log(tab(join, 3))
    first_decrease = join; last_decrease = 0
    do j = 1, join-1
      if (gam(j+1) >= gam(j)) cycle
      first_decrease = min(first_decrease, j)
      last_decrease = j + 1
    end do
    if (last_decrease == 0) then
      write(*,'(A,2ES22.14)') 'Gamma increases on all crust intervals; endpoints: ', gam(1), gam(join)
    else
      write(*,'(A,2ES22.14)') 'Gamma decreases within H interval: ', log(tab(first_decrease, 3)), log(tab(last_decrease, 3))
    end if

    decade = count(tab(:, 3)-1.d0 <= 10.d0 * (tab(1, 3)-1.d0))
    if (decade < 2 .or. decade >= join) error stop 'check_table: unresolved surface decade'
    lx = log(tab(1:decade, 3)-1.d0); ly = density(1:decade)
    lx = lx - sum(lx) / real(decade, 8); ly = ly - sum(ly) / real(decade, 8)
    fit = dot_product(lx, ly) / dot_product(lx, lx)
    write(*,'(A,F15.11,A,I0,A)') 'surface density exponent: ', fit, ' (', decade, ' rows)'

    limit = count(tab(:, 1) <= e_limit)
    edge = interpolate(energy, tab(:, 5), m, log(e_limit))
    sound = max(maxval(tab(1:limit, 5)), edge)
    write(*,'(A,ES22.14,A,ES22.14)') 'max c_s^2 through e = ', e_limit, ': ', sound
    do crossing = 1, m
      if (tab(crossing, 5) >= 1.d0) exit
    end do
    if (crossing > 1 .and. crossing <= m) then
      j = crossing
      v = (1.d0 - tab(j-1, 5)) / (tab(j, 5) - tab(j-1, 5))
      edge = tab(j-1, 1) + v * (tab(j, 1) - tab(j-1, 1))
      write(*,'(A,ES16.8,A,F11.7)') 'first c_s^2 = 1 at e = ', edge, ', x = ', &
        log(tab(j-1, 2)/p0) + v * log(tab(j, 2)/tab(j-1, 2))
    end if

    core_error = 0.d0
    if (.not. skip_reference) then
      call read_table(reference, 5, old_n, old)
      old_join = count(old(:, 2) <= p0)
      if (old_n-old_join /= m-join) error stop 'check_table: differing core grids'
      if (any(abs(tab(join+1:, 2) / old(old_join+1:, 2) - 1.d0) > 8.d0 * epsilon(1.d0))) &
        error stop 'check_table: differing core pressures'
      old_energy = log(old(:, 1)); old_pressure = log(old(:, 2))
      do j = join+1, m
        v = log(tab(j, 2)) - interpolate(old_energy, old_pressure, old_n, energy(j))
        core_error = max(core_error, abs(v))
      end do
      write(*,'(A,ES14.6,A,I0,A)') 'core fixed-e |delta ln p|: ', core_error, ' (', m-join, ' shared pressure nodes)'
    end if

    if (maxval(err) > 1.d-9) error stop 'check_table: first-law bar'
    if (maxval(delta) > 1.d-10) error stop 'check_table: join continuity bar'
    if (sound >= 1.d0) error stop 'check_table: causality bar'
    if (abs(fit - 1.d0/(gs-1.d0)) > 1.d-3) error stop 'check_table: surface exponent bar'
    if (core_error > 1.d-12) error stop 'check_table: core reproduction bar'
  end subroutine check_quadratic

  ! 4th-order centred derivative with respect to the row index
  pure function stencil(f, i) result(d)
    real(8), intent(in) :: f(:)
    integer, intent(in) :: i
    real(8) :: d

    d = (f(i-2) - 8.d0 * f(i-1) + 8.d0 * f(i+1) - f(i+2)) / 12.d0
  end function stencil

end program check_table
