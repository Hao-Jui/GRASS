module eos_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod, only: log_e, log_p, log_h, log_n0, num_tab, n_PT, enthalpy_min, MB, C, KSCALE, RHO_UNI
  use brent_mod, only: brent_core
  use ad_mod, only: dual
  implicit none
  private

  ! ------------------------------------------------------------------
  ! Module state: log-space tables (in para_mod) + PCHIP slopes here.
  ! Slopes are precomputed once in loadEos for every direction used by
  ! the public API. Each array stores d(out)/d(in) at table nodes.
  ! ------------------------------------------------------------------
  real(wp), allocatable, save :: e_tab(:), p_tab(:)
  real(wp), allocatable, save :: m_p_of_e(:)    ! d log_p / d log_e
  real(wp), allocatable, save :: m_e_of_p(:)    ! d log_e / d log_p
  real(wp), allocatable, save :: m_n0_of_e(:)   ! d log_n0 / d log_e
  real(wp), allocatable, save :: m_n0_of_h(:)   ! d log_n0 / d log_h
  real(wp), allocatable, save :: m_e_of_h(:)    ! d log_e  / d log_h
  real(wp), allocatable, save :: m_p_of_h(:)    ! d log_p  / d log_h
  real(wp), allocatable, save :: m_h_of_p(:)    ! d log_h  / d log_p
  real(wp), allocatable, save :: deriv_coeffs_work(:,:)
  ! The single-threaded inverse lookup holds these references until Brent returns.
  real(wp), pointer, save :: ctx_t_in(:) => null(), ctx_t_out(:) => null(), ctx_slope(:) => null()
  real(wp), save :: ctx_log_in
  real(wp), public, parameter :: eos_energy_surface = 0._wp
  real(wp), public, protected :: eos_pressure_surface = 0._wp, tail_gamma = 0._wp
  character(*), parameter :: SURFACE_ROWS_TAG = 'surface_rows'
  real(wp), parameter :: number_density_scale = MB*C*C*KSCALE
  ! The constructor refuses a table whose surface enthalpy ln h_s lies this far below zero or more.
  real(wp), parameter :: SURFACE_ENTHALPY_FLOOR = 1.e-10_wp

  public :: e_at_p, p_at_e, p_at_e_dual, n0_at_e, n0_at_h, e_at_h, p_at_h, h_at_p
  public :: loadEos, pressure_derivative_n, pe_at_h, trace_at_e
  public :: write_eos_table, read_eos_rows, stiffness_jump
  public :: pchip_slopes, hermite_eval, hermite_eval_dual, find_cell

contains

  ! ==================================================================
  ! Section 1: EOS table loader (also precomputes PCHIP slopes) and the table constructor
  ! ------------------------------------------------------------------
  ! A table is the header 'num_tab gamma_surface n_transitions surface_rows' and num_tab rows of cgs e, p, h, n
  ! and optionally c_s^2. The marker certifies that write_eos_table prepared the rows for the vacuum cutoff.
  ! ==================================================================
  subroutine loadEos
    use iso_fortran_env, only: output_unit
    use para_mod, only: eos_file
    implicit none
    integer :: unit, ios
    real(wp), allocatable :: rows(:,:)
    character(len=256) :: header, marker

    if (allocated(log_e))   deallocate(log_e, log_p, log_h, log_n0)
    if (allocated(e_tab))   deallocate(e_tab, p_tab)
    if (allocated(m_p_of_e))  deallocate(m_p_of_e, m_e_of_p, m_n0_of_e, &
                                         m_n0_of_h, m_e_of_h, m_p_of_h, m_h_of_p)

    open(newunit=unit, file="./eos/" // trim(adjustl(eos_file)) // ".dat", &
         status="old", action="read", iostat=ios)
    if (ios /= 0) error stop "loadEos: failed to open EOS table"
    marker = ''
    read(unit, '(A)', iostat=ios) header
    if (ios == 0) read(header, *, iostat=ios) num_tab, tail_gamma, n_PT, marker
    if (ios /= 0 .or. marker /= SURFACE_ROWS_TAG) &
      error stop "loadEos: expected 'num_tab gamma_surface n_transitions surface_rows'; rebuild the EOS with its builder"
    call read_eos_rows(unit, num_tab, rows, ios)
    close(unit)
    if (ios /= 0) error stop "loadEos: malformed EOS row"
    if (.not. (ieee_is_finite(tail_gamma) .and. all(ieee_is_finite(rows)))) &
      error stop "loadEos: non-finite table value"

    allocate(log_e(num_tab), log_p(num_tab), log_h(num_tab), log_n0(num_tab))
    log_e  = log(rows(:,1) * C * C * KSCALE)
    log_p  = log(rows(:,2) * KSCALE)
    log_h  = log(log(rows(:,3)))
    log_n0 = log(rows(:,4))
    if (.not. (all(ieee_is_finite(log_e)) .and. all(ieee_is_finite(log_p)) .and. all(ieee_is_finite(log_h)) .and. &
        all(ieee_is_finite(log_n0)))) &
      error stop "loadEos: non-finite table value"
    allocate(e_tab(num_tab), p_tab(num_tab))
    e_tab = exp(log_e)
    p_tab = exp(log_p)
    enthalpy_min = exp(log_h(1))
    eos_pressure_surface = p_tab(1)

    ! PCHIP slopes for every (in, out) pair used by the public API.
    allocate(m_p_of_e(num_tab),  m_e_of_p(num_tab),  m_n0_of_e(num_tab), &
             m_n0_of_h(num_tab), m_e_of_h(num_tab),  m_p_of_h(num_tab), &
             m_h_of_p(num_tab))
    call pchip_slopes(log_e, log_p,  num_tab, m_p_of_e)
    call pchip_slopes(log_p, log_e,  num_tab, m_e_of_p)
    call pchip_slopes(log_e, log_n0, num_tab, m_n0_of_e)
    call pchip_slopes(log_h, log_n0, num_tab, m_n0_of_h)
    call pchip_slopes(log_h, log_e,  num_tab, m_e_of_h)
    call pchip_slopes(log_h, log_p,  num_tab, m_p_of_h)
    call pchip_slopes(log_p, log_h,  num_tab, m_h_of_p)

    write(output_unit, *) " "
    write(output_unit, *) "# EOS: ", eos_file
    write(output_unit, *) "EOS data is in with log(h_min) =", enthalpy_min
  end subroutine loadEos

  ! The rows of an EOS table after its header line: cgs e, p, h, n, and a fifth column (c_s^2) when row 1 has one.
  ! status: 0, or nonzero for a missing or short row.
  subroutine read_eos_rows(unit, n, rows, status)
    integer, intent(in) :: unit, n
    real(wp), allocatable, intent(out) :: rows(:,:)
    integer, intent(out) :: status
    character(len=1024) :: line
    real(wp) :: row(5)
    integer :: i, columns

    status = 1
    if (n < 1) return
    columns = 4
    do i = 1, n
      read(unit, '(A)', iostat=status) line
      if (status /= 0) return
      if (i == 1) then
        read(line, *, iostat=status) row
        if (status == 0) columns = 5
        allocate(rows(n,columns))
      end if
      read(line, *, iostat=status) row(:columns)
      if (status /= 0) return
      rows(i,:) = row(:columns)
    end do
  end subroutine read_eos_rows

  ! The table constructor. From cgs rows (e, p, h, n and an optional fifth column, c_s^2) it drops the soft leading
  ! rows, counts phase transitions, takes the surface Gamma (the builder's gamma_surface, else the PCHIP endpoint
  ! slope of ln p(ln n)), checks the table, extends it to the surface cutoff and writes it to target.
  ! status: 0 written, 1 refused (reason printed, nothing written).
  subroutine write_eos_table(source, target, status, gamma_surface)
    use iso_fortran_env, only: output_unit
    real(wp), intent(in) :: source(:,:)
    character(*), intent(in) :: target
    integer, intent(out) :: status
    real(wp), intent(in), optional :: gamma_surface
    real(wp), parameter :: GAMMA_PT = 6.e-2_wp  ! polytropic-index ceiling for a phase transition
    real(wp), parameter :: DLE_MIN  = 1.e-2_wp  ! minimum d(ln e) to count as sizable
    ! The surface joins at the first row whose Gamma = d ln p/d ln n exceeds this: softer leading rows
    ! give a surface polytropic index 1/(Gamma-1) too large to resolve.
    real(wp), parameter :: TAIL_GAMMA_MIN = 1.1_wp
    real(wp), parameter :: FLAT_DROP = 1.e-12_wp  ! relative drop of p and h kept on a transition row
    real(wp), parameter :: SURFACE_DEPTH = 1.e-12_wp
    real(wp), allocatable :: rows(:,:), surface(:,:), le(:), lp(:), lh(:), ln(:), m_p_of_n(:)
    real(wp) :: dle, dlp, gamma, n1, h1, a, k, dh1, h_s, depth, log_span, step, excess, p, e, density
    logical :: transition(size(source,1))
    integer :: i, n, skip, columns, unit, ios, n_surface
    character(len=32) :: row_format, value_text

    status = 1
    n = size(source,1)
    columns = min(size(source,2), 5)
    if (n < 3 .or. columns < 4) then
      call refuse('fewer than three rows or four columns')
      return
    end if
    if (.not. all(ieee_is_finite(source(:,:columns)))) then
      call refuse('non-finite value')
      return
    end if
    transition = .false.
    do i = 2, n
      dle = log(source(i,1) / source(i-1,1))
      dlp = log(source(i,2) / source(i-1,2))
      transition(i) = dle > DLE_MIN .and. abs(dlp / dle) < GAMMA_PT
    end do
    skip = 0
    do i = 1, n-1
      if (log(source(i+1,2)/source(i,2)) > TAIL_GAMMA_MIN*log(source(i+1,4)/source(i,4))) exit
      skip = i
    end do
    if (n-skip < 3) then
      call refuse('fewer than three rows with Gamma above 1.1')
      return
    end if
    if (skip > 0) write(output_unit,'(A,I0,A,ES12.4,A)') ' write_eos_table: surface joins after skipping ', skip, &
      ' leading rows (below ', source(skip+1,1), ' g/cm^3) with Gamma <= 1.1'
    rows = source(skip+1:,:columns)
    n = n-skip
    ! p and h (the chemical potential) are flat across a phase transition: a printed drop within rounding is kept.
    do i = 1, 4
      if (any(rows(2:,i) <= rows(:n-1,i) .and. .not. (transition(skip+2:) .and. (i == 2 .or. i == 3) .and. &
          rows(:n-1,i)-rows(2:,i) <= FLAT_DROP*rows(:n-1,i)))) then
        call refuse('columns e, p, h, n must increase strictly')
        return
      end if
    end do
    if (.not. (all(rows(1,1:4) > 0._wp) .and. rows(1,3) > 1._wp)) then
      call refuse('row 1 needs e, p, n > 0 and h > 1')
      return
    end if
    if (any(transition(skip+2:skip+3))) then
      call refuse('a phase transition in the first three rows')
      return
    end if

    le = log(rows(:,1) * C * C * KSCALE)
    lp = log(rows(:,2) * KSCALE)
    lh = log(log(rows(:,3)))
    ln = log(rows(:,4))
    if (present(gamma_surface)) then
      gamma = gamma_surface
    else
      allocate(m_p_of_n(n))
      call pchip_slopes(ln, lp, n, m_p_of_n)
      gamma = m_p_of_n(1)
    end if
    if (.not. ieee_is_finite(gamma) .or. gamma <= 1._wp .or. gamma > 2._wp) then
      call refuse('surface Gamma outside (1, 2]')
      return
    end if
    n1 = exp(ln(1))*number_density_scale
    h1 = exp(exp(lh(1)))
    dh1 = gamma/(gamma-1._wp)*exp(lp(1))/n1
    a = h1-dh1
    k = exp(lp(1))/n1**gamma
    ! Anchor the small enthalpy interval at the join.
    h_s = exp(lh(1))-2._wp*atanh(dh1/(2._wp*h1-dh1))
    if (.not. (ieee_is_finite(k) .and. ieee_is_finite(h_s) .and. a > 0._wp)) then
      call refuse('surface polytrope needs a > 0')
      return
    end if
    if (h_s+SURFACE_ENTHALPY_FLOOR <= 0._wp) then
      write(value_text,'(ES10.2)') h_s
      call refuse('surface enthalpy ln h_s = '//trim(adjustl(value_text))//' <= -1e-10: surface rows would need h < 1')
      return
    end if

    n_surface = 0
    depth = SURFACE_DEPTH-min(h_s,0._wp)
    if (exp(h_s+depth) < rows(1,3)) then
      log_span = log((exp(lh(1))-h_s)/depth)
      ! Match the first builder interval in log enthalpy excess, with at most one added row per input row.
      step = max(log((exp(lh(2))-h_s)/(exp(lh(1))-h_s)),log_span/n)
      n_surface = min(n,ceiling(log_span/step))
      allocate(surface(n_surface,columns))
      do i = 1, n_surface
        surface(i,3) = exp(h_s+depth*exp(log_span*(i-1)/n_surface))
        ! Use the value representable in the file for the first-law inversion.
        excess = log(surface(i,3))-h_s
        density = (a*2._wp*exp(excess/2._wp)*sinh(excess/2._wp)*(gamma-1._wp)/(gamma*k))**(1._wp/(gamma-1._wp))
        p = k*density**gamma
        e = a*density+p/(gamma-1._wp)
        surface(i,1) = e/(C*C*KSCALE)
        surface(i,2) = p/KSCALE
        surface(i,4) = density/number_density_scale
        if (columns == 5) surface(i,5) = gamma*p/(e+p)
      end do
      if (.not. all(ieee_is_finite(surface)) .or. any(surface(1,1:4) <= 0._wp) .or. &
          any(surface(2:,1:4) <= surface(:n_surface-1,1:4)) .or. any(surface(n_surface,1:4) >= rows(1,1:4))) then
        call refuse('surface rows must be finite and increase to the first builder row')
        return
      end if
    end if

    write(output_unit,'(A,ES12.4)') ' write_eos_table: largest adjacent change of ln(dp/de): ', &
      stiffness_jump(rows(:,1), rows(:,2))
    write(output_unit,'(A,4ES12.4)') ' Tail Gamma, a, K, printed energy mismatch:', &
      gamma, a, k, (n1*h1-exp(lp(1))-exp(le(1)))/exp(le(1))
    open(newunit=unit, file=target, status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      call refuse('cannot open '//target)
      return
    end if
    write(unit,'(I0,1X,ES25.17,1X,I0,1X,A)') n+n_surface, gamma, count(transition(skip+2:)), SURFACE_ROWS_TAG
    write(row_format,'(A,I0,A)') '(', columns, 'ES25.17)'
    do i = 1, n_surface
      write(unit,row_format) surface(i,:)
    end do
    do i = 1, n
      write(unit,row_format) rows(i,:)
    end do
    close(unit)
    write(output_unit,'(A,A)') 'EOS table written to: ', target
    status = 0

  contains

    subroutine refuse(reason)
      character(*), intent(in) :: reason
      write(output_unit,'(A,A)') ' write_eos_table: refused, ', reason
    end subroutine refuse
  end subroutine write_eos_table

  ! Largest change of ln(dp/de) between adjacent table intervals; huge where an interval has dp/de <= 0.
  pure real(wp) function stiffness_jump(e, p) result(jump)
    real(wp), intent(in) :: e(:), p(:)
    real(wp) :: ratio
    integer :: i

    jump = 0._wp
    do i = 2, size(e)-1
      ratio = (p(i+1)-p(i))/(e(i+1)-e(i))*(e(i)-e(i-1))/(p(i)-p(i-1))
      if (.not. ratio > 0._wp) then
        jump = huge(1._wp)
        return
      end if
      jump = max(jump, abs(log(ratio)))
    end do
  end function stiffness_jump

  ! ==================================================================
  ! Section 2: PCHIP slope kernel (Fritsch-Carlson, monotone)
  ! ------------------------------------------------------------------
  ! Interior slopes use the weighted harmonic mean of adjacent secants
  ! and collapse to zero when secants change sign or either is zero.
  ! That zero-slope branch is what handles flat phase-transition steps
  ! without needing a separate code path. Endpoints use the standard
  ! 3-point one-sided formula with monotonicity safeguards.
  ! ==================================================================
  pure subroutine pchip_slopes(x, y, n, m)
    integer, intent(in)  :: n
    real(wp), intent(in) :: x(n), y(n)
    real(wp), intent(out) :: m(n)
    integer :: i
    real(wp) :: h_a, h_b, d_a, d_b, w1, w2

    if (n <= 1) then
      m = 0._wp
      return
    end if
    if (n == 2) then
      m(1) = (y(2) - y(1)) / (x(2) - x(1))
      m(2) = m(1)
      return
    end if

    do i = 2, n - 1
      h_a = x(i)   - x(i-1)
      h_b = x(i+1) - x(i)
      d_a = (y(i)   - y(i-1)) / h_a
      d_b = (y(i+1) - y(i))   / h_b
      if (d_a * d_b <= 0._wp) then
        m(i) = 0._wp
      else
        w1 = 2._wp * h_b + h_a
        w2 = h_b + 2._wp * h_a
        m(i) = (w1 + w2) / (w1 / d_a + w2 / d_b)
      end if
    end do

    m(1) = endpoint_slope(x(2) - x(1), x(3) - x(2), &
                          (y(2) - y(1)) / (x(2) - x(1)), &
                          (y(3) - y(2)) / (x(3) - x(2)))
    m(n) = endpoint_slope(x(n) - x(n-1), x(n-1) - x(n-2), &
                          (y(n)   - y(n-1)) / (x(n)   - x(n-1)), &
                          (y(n-1) - y(n-2)) / (x(n-1) - x(n-2)))
  end subroutine pchip_slopes

  pure real(wp) function endpoint_slope(h_a, h_b, d_a, d_b) result(m_e)
    real(wp), intent(in) :: h_a, h_b, d_a, d_b
    m_e = ((2._wp * h_a + h_b) * d_a - h_a * d_b) / (h_a + h_b)
    if (m_e * d_a <= 0._wp) then
      m_e = 0._wp
    else if (d_a * d_b < 0._wp .and. abs(m_e) > 3._wp * abs(d_a)) then
      m_e = 3._wp * d_a
    end if
  end function endpoint_slope

  ! ==================================================================
  ! Section 3: cell finder (binary search with optional bracket walk)
  ! ==================================================================
  pure integer function find_cell(x, xb, idx_hint) result(i)
    real(wp), intent(in) :: x(:), xb
    integer,  intent(in), optional :: idx_hint
    integer :: lo, hi, mid, n, k, steps
    integer, parameter :: MAX_HINT_STEPS = 8

    n = size(x)
    if (n <= 1) then
      i = 1
      return
    end if
    if (xb <= x(1)) then
      i = 1
      return
    end if
    if (xb >= x(n)) then
      i = n - 1
      return
    end if

    if (present(idx_hint)) then
      k = min(n - 1, max(1, idx_hint))
      steps = 0
      do while (k > 1 .and. x(k) > xb .and. steps < MAX_HINT_STEPS)
        k = k - 1
        steps = steps + 1
      end do
      do while (k < n - 1 .and. x(k+1) <= xb .and. steps < MAX_HINT_STEPS)
        k = k + 1
        steps = steps + 1
      end do
      if (x(k) <= xb .and. xb < x(k+1)) then
        i = k
        return
      end if
    end if

    lo = 1
    hi = n
    do while (hi - lo > 1)
      mid = (lo + hi) / 2
      if (x(mid) <= xb) then
        lo = mid
      else
        hi = mid
      end if
    end do
    i = lo
  end function find_cell

  ! ==================================================================
  ! Section 4: Hermite basis + cell evaluators (scalar / pair / dual)
  ! ==================================================================
  pure subroutine hermite_basis(t, h00, h10, h01, h11)
    real(wp), intent(in)  :: t
    real(wp), intent(out) :: h00, h10, h01, h11
    real(wp) :: t2, t3
    t2 = t * t
    t3 = t2 * t
    h00 =  2._wp * t3 - 3._wp * t2 + 1._wp
    h10 =          t3 - 2._wp * t2 + t
    h01 = -2._wp * t3 + 3._wp * t2
    h11 =          t3 -          t2
  end subroutine hermite_basis

  pure subroutine hermite_basis_deriv(t, dh00, dh10, dh01, dh11)
    real(wp), intent(in)  :: t
    real(wp), intent(out) :: dh00, dh10, dh01, dh11
    real(wp) :: t2
    t2 = t * t
    dh00 =  6._wp * t2 - 6._wp * t
    dh10 =  3._wp * t2 - 4._wp * t + 1._wp
    dh01 = -6._wp * t2 + 6._wp * t
    dh11 =  3._wp * t2 - 2._wp * t
  end subroutine hermite_basis_deriv

  pure real(wp) function hermite_eval(x, y, m, i, xb) result(yb)
    real(wp), intent(in) :: x(:), y(:), m(:), xb
    integer,  intent(in) :: i
    call hermite_eval_real(x, y, m, i, xb, yb)
  end function hermite_eval

  pure real(wp) function hermite_value(y, m, i, h, h00, h10, h01, h11) result(yb)
    real(wp), intent(in) :: y(:), m(:), h, h00, h10, h01, h11
    integer,  intent(in) :: i
    yb = h00 * y(i) + h10 * h * m(i) + h01 * y(i+1) + h11 * h * m(i+1)
  end function hermite_value

  pure subroutine hermite_eval_pair(x, y1, y2, m1, m2, i, xb, yb1, yb2)
    real(wp), intent(in)  :: x(:), y1(:), y2(:), m1(:), m2(:), xb
    integer,  intent(in)  :: i
    real(wp), intent(out) :: yb1, yb2
    real(wp) :: h, t, h00, h10, h01, h11
    h = x(i+1) - x(i)
    t = (xb - x(i)) / h
    call hermite_basis(t, h00, h10, h01, h11)
    yb1 = hermite_value(y1, m1, i, h, h00, h10, h01, h11)
    yb2 = hermite_value(y2, m2, i, h, h00, h10, h01, h11)
  end subroutine hermite_eval_pair

  pure subroutine hermite_eval_real(x, y, m, i, xb, yb, dval_dxb)
    real(wp), intent(in)  :: x(:), y(:), m(:), xb
    integer,  intent(in)  :: i
    real(wp), intent(out) :: yb
    real(wp), intent(out), optional :: dval_dxb
    real(wp) :: h, t, h00, h10, h01, h11, dh00, dh10, dh01, dh11
    h = x(i+1) - x(i)
    t = (xb - x(i)) / h
    call hermite_basis(t, h00, h10, h01, h11)
    yb = hermite_value(y, m, i, h, h00, h10, h01, h11)
    if (present(dval_dxb)) then
      call hermite_basis_deriv(t, dh00, dh10, dh01, dh11)
      dval_dxb = (dh00 * y(i) + dh01 * y(i+1)) / h + dh10 * m(i) + dh11 * m(i+1)
    end if
  end subroutine hermite_eval_real

  pure subroutine hermite_eval_dual(x, y, m, i, xb, yb)
    real(wp),    intent(in)  :: x(:), y(:), m(:)
    integer,     intent(in)  :: i
    type(dual),  intent(in)  :: xb
    type(dual),  intent(out) :: yb
    real(wp) :: dval_dxb
    call hermite_eval_real(x, y, m, i, xb%val, yb%val, dval_dxb)
    yb%der = dval_dxb * xb%der
  end subroutine hermite_eval_dual

  ! ==================================================================
  ! Section 5: log-space wrappers (input/output through exp/log)
  ! ==================================================================
  real(wp) function interp_eos(val_in, t_in, t_out, slope, inverse) result(out)
    real(wp), intent(in) :: val_in
    real(wp), intent(in), target :: t_in(:), t_out(:), slope(:)
    logical, intent(in), optional :: inverse
    real(wp) :: log_in, log_out, guess
    integer  :: i
    log_in  = log(val_in)
    if (present(inverse)) then
      if (inverse) then
        if (log_in == t_out(1)) then
          out = exp(t_in(1))
          return
        else if (log_in == t_out(size(t_out))) then
          out = exp(t_in(size(t_in)))
          return
        end if
        i = find_cell(t_out, log_in)
        guess = exp(t_in(i)+(log_in-t_out(i))*(t_in(i+1)-t_in(i))/(t_out(i+1)-t_out(i)))
        ctx_t_in => t_in
        ctx_t_out => t_out
        ctx_slope => slope
        ctx_log_in = log_in
        call brent_core(guess, 1.01_wp, 1.01_wp, 0._wp, out, interpolation_residual, &
          relative_tol=epsilon(1._wp))
        nullify(ctx_t_in, ctx_t_out, ctx_slope)
        out = max(exp(t_in(1)),out)
        return
      end if
    end if
    i       = find_cell(t_in, log_in)
    log_out = hermite_eval(t_in, t_out, slope, i, log_in)
    out     = exp(log_out)
  end function interp_eos

  subroutine interpolation_residual(x, residual)
    real(wp), intent(in) :: x
    real(wp), intent(out) :: residual
    real(wp) :: log_x
    integer :: cell
    ! Keep Brent's bracket evaluations inside the tabulated fluid.
    log_x = max(ctx_t_in(1),log(x))
    cell = find_cell(ctx_t_in, log_x)
    residual = hermite_eval(ctx_t_in, ctx_t_out, ctx_slope, cell, log_x)-ctx_log_in
  end subroutine interpolation_residual

  subroutine interp_eos_pair(val_in, t_in, t_out1, t_out2, slope1, slope2, &
                             val_out1, val_out2, idx_hint)
    real(wp), intent(in)  :: val_in
    real(wp), intent(in)  :: t_in(:), t_out1(:), t_out2(:), slope1(:), slope2(:)
    real(wp), intent(out) :: val_out1, val_out2
    integer,  intent(inout), optional :: idx_hint
    real(wp) :: log_in, log_out1, log_out2
    integer  :: i

    log_in = log(val_in)
    if (present(idx_hint)) then
      i = find_cell(t_in, log_in, idx_hint)
      idx_hint = i
    else
      i = find_cell(t_in, log_in)
    end if
    call hermite_eval_pair(t_in, t_out1, t_out2, slope1, slope2, i, log_in, &
                           log_out1, log_out2)
    val_out1 = exp(log_out1)
    val_out2 = exp(log_out2)
  end subroutine interp_eos_pair

  type(dual) function interp_eos_dual(val_in, t_in, t_out, slope) result(out)
    type(dual), intent(in) :: val_in
    real(wp),   intent(in) :: t_in(:), t_out(:), slope(:)
    real(wp) :: log_in, log_out, dlog_out_dlog_in
    integer    :: i
    log_in = log(val_in%val)
    i = find_cell(t_in, log_in)
    call hermite_eval_real(t_in, t_out, slope, i, log_in, log_out, dlog_out_dlog_in)
    out%val = exp(log_out)
    out%der = (out%val / val_in%val) * dlog_out_dlog_in * val_in%der
  end function interp_eos_dual

  ! ==================================================================
  ! Section 6: Public API (thin wrappers over the log-space helpers)
  ! ==================================================================
  ! At the surface the lookups return the vacuum trace. The row gives the fluid-side limit.
  real(wp) function e_at_p(pp, density_response)
    real(wp), intent(in) :: pp
    real(wp), intent(out), optional :: density_response
    type(dual) :: ed

    if (.not. ieee_is_finite(pp)) then
      e_at_p = ieee_value(pp, ieee_quiet_nan)
      if (present(density_response)) density_response = e_at_p
    else if (pp <= eos_pressure_surface) then
      e_at_p = 0._wp
      if (present(density_response)) density_response = 0._wp
    else
      e_at_p = interp_eos(pp, log_p, log_e, m_e_of_p)
      if (present(density_response)) then
        ed = interp_eos_dual(dual(pp,1._wp), log_p, log_e, m_e_of_p)
        density_response = (e_at_p+pp)*ed%der
      end if
    end if
  end function e_at_p

  real(wp) function p_at_e(ee)
    real(wp), intent(in) :: ee

    if (.not. ieee_is_finite(ee)) then
      p_at_e = ieee_value(ee, ieee_quiet_nan)
    else if (ee <= e_tab(1)) then
      p_at_e = 0._wp
    else
      p_at_e = interp_eos(ee, log_p, log_e, m_e_of_p, inverse=.true.)
    end if
  end function p_at_e

  function p_at_e_dual(ee) result(res)
    type(dual), intent(in) :: ee
    type(dual) :: res
    type(dual) :: energy_dual

    res%val = p_at_e(ee%val)
    if (.not. ieee_is_finite(res%val) .or. ee%val <= e_tab(1)) then
      res%der = res%val
      return
    end if
    energy_dual = interp_eos_dual(dual(res%val,1._wp), log_p, log_e, m_e_of_p)
    res%der = ee%der/energy_dual%der
  end function p_at_e_dual

  real(wp) function n0_at_e(ee, dn_de)
    real(wp), intent(in) :: ee
    real(wp), intent(out), optional :: dn_de
    type(dual) :: n_dual

    if (.not. ieee_is_finite(ee)) then
      n0_at_e = ieee_value(ee, ieee_quiet_nan)
      if (present(dn_de)) dn_de = n0_at_e
    else if (ee <= e_tab(1)) then
      n0_at_e = 0._wp
      if (present(dn_de)) dn_de = 0._wp
    else
      n0_at_e = interp_eos(ee, log_e, log_n0, m_n0_of_e)
      if (present(dn_de)) then
        n_dual = interp_eos_dual(dual(ee,1._wp), log_e, log_n0, m_n0_of_e)
        dn_de = n_dual%der
      end if
    end if
  end function n0_at_e

  real(wp) function n0_at_h(hh)
    real(wp), intent(in) :: hh

    if (.not. ieee_is_finite(hh)) then
      n0_at_h = ieee_value(hh, ieee_quiet_nan)
    else if (hh <= enthalpy_min) then
      n0_at_h = 0._wp
    else
      n0_at_h = interp_eos(hh, log_h, log_n0, m_n0_of_h)
    end if
  end function n0_at_h

  real(wp) function e_at_h(hh)
    real(wp), intent(in) :: hh
    real(wp) :: p
    call pe_at_h(hh, p, e_at_h)
  end function e_at_h

  real(wp) function p_at_h(hh)
    real(wp), intent(in) :: hh
    real(wp) :: e
    call pe_at_h(hh, p_at_h, e)
  end function p_at_h

  ! 3p - e in km^-2: p and e share the code unit, so one factor converts both.
  real(wp) function trace_at_e(ee)
    real(wp), intent(in) :: ee

    if (.not. ieee_is_finite(ee)) then
      trace_at_e = ieee_value(ee, ieee_quiet_nan)
    else if (ee <= e_tab(1)) then
      trace_at_e = 0._wp
    else
      trace_at_e = (3._wp*p_at_e(ee) - ee) / (C*C*KSCALE) * RHO_UNI
    end if
  end function trace_at_e

  real(wp) function h_at_p(pp)
    real(wp), intent(in) :: pp

    if (.not. ieee_is_finite(pp)) then
      h_at_p = ieee_value(pp, ieee_quiet_nan)
    else if (pp <= eos_pressure_surface) then
      h_at_p = enthalpy_min
    else
      h_at_p = interp_eos(pp, log_h, log_p, m_p_of_h, inverse=.true.)
    end if
  end function h_at_p

  subroutine pe_at_h(hh, pp, ee, idx_hint, density_response, number_response)
    real(wp), intent(in)  :: hh
    real(wp), intent(out) :: pp, ee
    integer,  intent(inout), optional :: idx_hint
    real(wp), intent(out), optional :: density_response, number_response
    type(dual) :: pd
    real(wp) :: wet_energy

    if (.not. ieee_is_finite(hh) .or. hh <= enthalpy_min) then
      pp = 0._wp
      if (.not. ieee_is_finite(hh)) pp = ieee_value(hh, ieee_quiet_nan)
      ee = pp
      if (present(density_response)) density_response = pp
      if (present(number_response)) number_response = pp
      if (present(idx_hint)) idx_hint = 1
      return
    end if
    call interp_eos_pair(hh, log_h, log_p, log_e, m_p_of_h, m_e_of_h, &
                         pp, ee, idx_hint)
    if (present(density_response) .or. present(number_response)) then
      ! Rounding just inside the surface can still produce the row-1 energy.
      wet_energy = max(ee,nearest(e_tab(1),1._wp))
      pd = p_at_e_dual(dual(wet_energy,1._wp))
      if (present(density_response)) density_response = (ee+pp)/pd%der
      if (present(number_response)) number_response = n0_at_e(wet_energy)/pd%der
    end if
  end subroutine pe_at_h

  ! ==================================================================
  ! Section 7: Fornberg high-order pressure derivative (n>=1)
  ! ------------------------------------------------------------------
  ! Independent of PCHIP. Uses on-the-fly Fornberg weights on raw
  ! e_tab/p_tab samples. Status flags: 1=bad order, 2=no EOS,
  ! 3=bad energy, 4=small stencil, 5=clamped to range.
  ! ==================================================================
  subroutine pressure_derivative_n(ee, n, derivative, status, idx_hint)
    implicit none
    real(wp), intent(in)  :: ee
    integer,  intent(in)  :: n
    real(wp), intent(out) :: derivative
    integer,  intent(out), optional :: status
    integer,  intent(inout), optional :: idx_hint

    integer :: info, idx, half_width, left, right, n_points
    real(wp) :: x0, min_e, max_e, ee_clamped
    type(dual) :: pressure_dual
    logical :: fatal_error
    real(wp), parameter :: CLAMP_TOL = 1.e-12_wp

    info = 0
    fatal_error = .false.
    derivative = 0._wp

    if (.not. ieee_is_finite(ee)) then
      if (present(status)) status = 3
      return
    end if
    if (n == 0) then
      derivative = p_at_e(ee)
      if (present(status)) status = 0
      return
    else if (n == 1) then
      pressure_dual = p_at_e_dual(dual(ee, 1._wp))
      derivative = pressure_dual%der
      if (present(status)) status = 0
      return
    end if
    if (n < 0) then
      info = 1; fatal_error = .true.
    else if (.not. allocated(log_e) .or. .not. allocated(log_p) .or. &
             .not. allocated(e_tab) .or. .not. allocated(p_tab) .or. num_tab <= 0) then
      info = 2; fatal_error = .true.
    else if (n >= num_tab) then
      info = 4; fatal_error = .true.
    end if

    if (fatal_error) then
      if (present(status)) status = info
      derivative = 0._wp
      return
    end if

    min_e = e_tab(1)
    max_e = e_tab(num_tab)
    if (ee <= min_e) then
      if (present(status)) status = 0
      if (present(idx_hint)) idx_hint = 1
      return
    end if
    ee_clamped = max(min_e, min(max_e, ee))
    if (abs(ee_clamped - ee) > CLAMP_TOL * max(1._wp, abs(ee_clamped))) info = 5

    x0  = ee_clamped
    idx = find_cell(log_e, log(x0), idx_hint)
    if (present(idx_hint)) idx_hint = idx

    half_width = max(n, 4)
    half_width = min(half_width, num_tab - 1)
    left  = idx - half_width
    right = idx + half_width
    if (left < 1) then
      right = min(num_tab, right + (1 - left))
      left  = 1
    end if
    if (right > num_tab) then
      left  = max(1, left - (right - num_tab))
      right = num_tab
    end if
    if (n_points <= n) then
      info = 4
      if (present(status)) status = info
      derivative = 0._wp
      return
    end if

    if (.not. allocated(deriv_coeffs_work)) then
      allocate(deriv_coeffs_work(n_points, n+1))
    else if (size(deriv_coeffs_work, 1) < n_points .or. size(deriv_coeffs_work, 2) < n+1) then
      deallocate(deriv_coeffs_work)
      allocate(deriv_coeffs_work(n_points, n+1))
    end if

    call fornberg_weights(x0, e_tab(left:right), n_points, n, &
                          deriv_coeffs_work(1:n_points, 1:n+1))
    derivative = dot_product(deriv_coeffs_work(1:n_points, n+1), p_tab(left:right))

    if (present(status)) status = info

  contains

    subroutine fornberg_weights(x0_local, x, m_pts, n_deriv, c)
      implicit none
      integer,  intent(in)  :: m_pts, n_deriv
      real(wp), intent(in)  :: x0_local
      real(wp), intent(in)  :: x(m_pts)
      real(wp), intent(out) :: c(m_pts, n_deriv + 1)
      integer  :: i, j, k, max_k
      real(wp) :: c1, c2, c3, c4, c5

      c(:, :) = 0._wp
      c(1,1) = 1._wp
      c1 = 1._wp
      c4 = x(1) - x0_local

      do i = 2, m_pts
        c2 = 1._wp
        c5 = c4
        c4 = x(i) - x0_local
        max_k = min(i - 1, n_deriv)
        do j = 1, i - 1
          c3 = x(i) - x(j)
          c2 = c2 * c3
          if (j == i - 1) then
            do k = max_k, 1, -1
              c(i, k+1) = c1 * (k * c(i-1, k) - c5 * c(i-1, k+1)) / c2
            end do
            c(i, 1) = -c1 * c5 * c(i-1, 1) / c2
          end if
          do k = max_k, 1, -1
            c(j, k+1) = (c4 * c(j, k+1) - k * c(j, k)) / c3
          end do
          c(j, 1) = c4 * c(j, 1) / c3
        end do
        c1 = c2
      end do
    end subroutine fornberg_weights
  end subroutine pressure_derivative_n

end module eos_mod
