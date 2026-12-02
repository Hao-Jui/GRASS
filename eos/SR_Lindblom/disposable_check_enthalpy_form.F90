! ============================================================================
! DISPOSABLE transcription check (not a deliverable): per EOS, the enthalpy form
! (paper Eqs. 14, 17-19; Table II coefficients) against the pressure form
! (Eqs. 6-8; Table I coefficients, built by build_table) over p0 <= p <= the
! smaller of the two x_max ranges.
! build: gfortran -O3 -o disposable_check_enthalpy_form disposable_check_enthalpy_form.F90 \
!          precision_mod.o spectral_hub_mod.o lapack_interfaces_mod.o brent_mod.o ad_mod.o para_panel.o eos_mod.o \
!          potekhin_fit.o spectral_eos_mod.o -framework Accelerate     (after `make`)
! input: TSV, one row per EOS: name dS4(I) xmax(I) dS4(II) g0 g1 g2 g3 xmax(II)
! ============================================================================

program check_enthalpy_form
  use physical_constants
  use spectral_parameters
  use spectral_table, only: build_table
  implicit none

  integer, parameter :: m = 40000
  character(len=256) :: path
  character(len=32) :: name
  real(8) :: g2(0:3), d4_1, d4_2, xmax1, xmax2, dh, gam, v, s, worst, x, x_cap
  real(8) :: hh(m), mut(m), lnp_h(m), lne_h(m), f1, f2, f1_old, f2_old
  real(8), allocatable :: table(:, :)
  integer :: unit, ios, j, i, cnt
  logical :: success

  allocate(table(num_points, 5))
  call get_command_argument(1, path)
  open(newunit=unit, file=trim(path), status='old', action='read', iostat=ios)
  if (ios /= 0) error stop 'cannot open parameter file'
  write(*,'(A)') 'name       dS4(I)+dS4(II)  rms ln(eps_h/eps_p)   max|.|      rms/sum  rows  x range compared'
  do
    read(unit, *, iostat=ios) name, d4_1, xmax1, d4_2, g2, xmax2
    if (ios /= 0) exit
    call setup_spectral_eos(trim(name), success)
    if (.not. success) error stop 'name not in the database'
    x_end = xmax1
    call build_table(1, 0.d0, table)
    dh = h0 * (exp(xmax2) - 1.d0) / real(m - 1, 8)
    do j = 1, m
      hh(j) = h0 + dh * real(j - 1, 8)
    end do
    ! Eq.(19): mu~(h) = p0 e^h0/(eps0+p0) + int (Gamma-1)/Gamma e^h' dh', trapezoid
    ! Eq.(17): ln p(h)/p0 = int e^h'/mu~(h') dh', trapezoid; Eq.(18): eps = p (e^h - mu~)/mu~
    mut(1) = p0 * exp(h0) / (e0 * c2 + p0)
    lnp_h(1) = log(p0)
    f1_old = (gamma_h(hh(1)) - 1.d0) / gamma_h(hh(1)) * exp(hh(1))
    f2_old = exp(hh(1)) / mut(1)
    do j = 2, m
      f1 = (gamma_h(hh(j)) - 1.d0) / gamma_h(hh(j)) * exp(hh(j))
      mut(j) = mut(j-1) + 0.5d0 * dh * (f1 + f1_old)
      f2 = exp(hh(j)) / mut(j)
      lnp_h(j) = lnp_h(j-1) + 0.5d0 * dh * (f2 + f2_old)
      f1_old = f1; f2_old = f2
    end do
    do j = 1, m
      lne_h(j) = lnp_h(j) + log((exp(hh(j)) - mut(j)) / mut(j)) - log(c2)
    end do
    x_cap = min(xmax1, lnp_h(m) - log(p0))
    s = 0.d0; worst = 0.d0; cnt = 0
    do i = 1, num_points
      x = log(table(i, 2) / p0)
      if (x > x_cap) exit
      v = interpolate(lnp_h, lne_h, log(table(i, 2))) - log(table(i, 1))
      s = s + v * v; worst = max(worst, abs(v)); cnt = cnt + 1
    end do
    write(*,'(A10,F12.4,2ES16.4,F12.2,I7,A,F6.2)') name, d4_1 + d4_2, sqrt(s / cnt), worst, &
      sqrt(s / cnt) / (d4_1 + d4_2), cnt, '   0 .. ', x_cap
  end do
  close(unit)

contains

  ! Eq.(14), Table II coefficients
  function gamma_h(h) result(gam_h)
    real(8), intent(in) :: h
    real(8) :: gam_h
    gam_h = exp(g2(0) + log(h / h0) * (g2(1) + log(h / h0) * (g2(2) + log(h / h0) * g2(3))))
  end function gamma_h

  function interpolate(xs, ys, xq) result(yq)
    real(8), intent(in) :: xs(:), ys(:), xq
    real(8) :: yq
    integer :: lo, hi, mid

    lo = 1; hi = size(xs)
    do while (hi - lo > 1)
      mid = (lo + hi) / 2
      if (xs(mid) <= xq) then; lo = mid; else; hi = mid; end if
    end do
    yq = ys(lo) + (ys(hi) - ys(lo)) * (xq - xs(lo)) / (xs(hi) - xs(lo))
  end function interpolate

end program check_enthalpy_form
