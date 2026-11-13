module gh_moments_mod
  use iso_c_binding, only: c_long_double
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
  use precision_mod, only: wp
  implicit none
  private
  ! Match at least the former long-double accumulator and the working precision.
  ! c_long_double selects an intrinsic real kind; no foreign binding is needed.
  integer, parameter :: fit_wp = selected_real_kind( &
    max(precision(0._wp), precision(0._c_long_double)), &
    max(range(0._wp), range(0._c_long_double)))
  public :: extract_gh_moments, compute_gh_moments
contains
  subroutine extract_gh_moments(s, rho, omega, gamma)
    use para_mod, only: r_e, mass, G, C, KAPPA, s_pwr, sphi, M2, S3, M4, &
      gh_status, gh_nodes, gh_spread, gh_coefficients, gh_fit_rmin, gh_fit_rmax, gh_fit_degree
    real(wp), intent(in) :: s(:), rho(:,:), omega(:,:), gamma(:,:)
    real(wp) :: moments(3), spread(3), coefficients(7)
    integer :: status, nodes
    gh_status = 6
    gh_nodes = 0
    gh_spread = ieee_value(0._wp, ieee_quiet_nan)
    gh_coefficients = ieee_value(0._wp, ieee_quiet_nan)
    M2 = ieee_value(0._wp, ieee_quiet_nan)
    S3 = M2
    M4 = M2
    ! The conversion assumes a vacuum GR exterior; nonzero scalar fields need
    ! the corresponding scalar-tensor multipole identities.
    if (any(sphi /= 0._wp)) return
    status = compute_gh_moments(s, rho, omega, gamma, s_pwr, &
      r_e, G*mass/(C*C*sqrt(KAPPA)), gh_fit_rmin, gh_fit_rmax, gh_fit_degree, &
      moments, spread, coefficients, nodes)
    gh_status = status
    gh_nodes = nodes
    if (status /= 0) return
    M2 = moments(1)
    S3 = moments(2)
    M4 = moments(3)
    gh_spread = spread
    gh_coefficients = coefficients
  end subroutine extract_gh_moments

  ! Native Green coefficients include the stored r_e*omega. Status: 0 success,
  ! 1 invalid input, 2 insufficient nodes, 3 rank failure, 4 nonfinite data/result,
  ! 5 allocation failure. Outputs remain NaN on every failure.
  integer function compute_gh_moments(s, rho, omega, gamma, radial_power, re, mass, &
      rmin, rmax, degree, moments, spread, coefficients, nodes) result(status)
    real(wp), intent(in) :: s(:), rho(:,:), omega(:,:), gamma(:,:)
    integer, intent(in) :: radial_power, degree
    real(wp), intent(in) :: re, mass, rmin, rmax
    real(wp), intent(out) :: moments(3), spread(3), coefficients(7)
    integer, intent(out) :: nodes
    real(fit_wp), allocatable :: data(:,:)
    real(fit_wp) :: scale, pi, radius, rm, row(8), fitted(7), trial(7)
    real(fit_wp) :: base(3), higher(3), outer(3)
    real(wp) :: previous, base_out(3), spread_out(3)
    integer :: n, i, count, allocation_status, unused

    moments = ieee_value(0._wp, ieee_quiet_nan)
    spread = moments
    coefficients = ieee_value(0._wp, ieee_quiet_nan)
    nodes = 0
    status = 1
    n = size(s)
    if (n < 1 .or. radial_power < 1 .or. radial_power > 8 .or. degree < 1 .or. degree > 8) return
    if (size(rho,1) /= n .or. size(omega,1) /= n .or. size(gamma,1) /= n) return
    if (size(rho,2) < 3 .or. size(omega,2) < 3 .or. size(gamma,2) < 3) return
    if (.not. all(ieee_is_finite([re, mass, rmin, rmax]))) return
    if (re <= 0._wp .or. mass <= 0._wp .or. rmin <= 1._wp .or. rmax <= 2._wp*rmin) return
    allocate(data(8,n), stat=allocation_status)
    if (allocation_status /= 0) then
      status = 5
      return
    end if
    scale = real(re,fit_wp)/mass
    pi = acos(-1._fit_wp)
    previous = -1._wp
    count = 0
    do i = 1, n
      if (.not. ieee_is_finite(s(i))) return
      if (s(i) < 0._wp .or. s(i) > 1._wp .or. s(i) <= previous) return
      previous = s(i)
      if (s(i) == 0._wp .or. s(i) == 1._wp) cycle
      radius = (real(s(i),fit_wp)/(1._wp-s(i)))**radial_power
      if (radius < rmin .or. radius > rmax) cycle
      rm = radius*scale
      row = [1._fit_wp/radius, rho(i,1)*rm/2._fit_wp, &
        omega(i,2)*rm**3*mass/(4._wp*re), &
        -rho(i,2)*rm**3/2._fit_wp, -rho(i,3)*rm**5/2._fit_wp, &
        -2._fit_wp*gamma(i,2)*rm*rm/pi, &
        -2._fit_wp*gamma(i,3)*rm**4/(3._fit_wp*pi), &
        omega(i,3)*rm**5*mass/(12._wp*re)]
      if (.not. all(ieee_is_finite(row))) then
        status = 4
        return
      end if
      count = count+1
      data(:,count) = row
    end do
    call fit_coefficients(data(:,:count), rmin, rmax, degree, fitted, nodes, status)
    if (status /= 0) return
    base = convert_moments(fitted)
    call fit_coefficients(data(:,:count), rmin, rmax, degree+1, trial, unused, status)
    if (status /= 0) return
    higher = convert_moments(trial)
    call fit_coefficients(data(:,:count), 2._wp*rmin, rmax, degree, trial, unused, status)
    if (status /= 0) return
    outer = convert_moments(trial)
    base_out = real(base,wp)
    spread_out = real(max(abs(base-higher), abs(base-outer)),wp)
    if (.not. all(ieee_is_finite(base_out)) .or. .not. all(ieee_is_finite(spread_out))) then
      status = 4
      return
    end if
    moments = base_out
    spread = spread_out
    coefficients = real(fitted,wp)
  end function compute_gh_moments

  ! Least squares in a shifted Legendre basis with twice-reorthogonalised QR.
  ! Extrapolate to inverse radius zero without forming normal equations.
  subroutine fit_coefficients(data, lo, hi, degree, coefficients, nodes, status)
    real(fit_wp), intent(in) :: data(:,:)
    real(wp), intent(in) :: lo, hi
    integer, intent(in) :: degree
    real(fit_wp), intent(out) :: coefficients(7)
    integer, intent(out) :: nodes, status
    integer, allocatable :: selected(:)
    real(fit_wp), allocatable :: q(:,:), r(:,:), endpoint(:), a(:)
    real(fit_wp) :: xmin, xmax, z, dot, norm
    integer :: i, j, k, col, pass, p, allocation_status

    nodes = 0
    coefficients = 0._fit_wp
    allocate(selected(size(data,2)), stat=allocation_status)
    status = 5
    if (allocation_status /= 0) return
    do i = 1, size(data,2)
      if (data(1,i) >= 1._wp/hi .and. data(1,i) <= 1._wp/lo) then
        nodes = nodes+1
        selected(nodes) = i
      end if
    end do
    status = 2
    if (nodes < degree+3) return
    xmin = minval(data(1,selected(:nodes)))
    xmax = maxval(data(1,selected(:nodes)))
    status = 3
    if (.not. (xmax > xmin)) return
    p = degree+1
    allocate(q(nodes,p), r(p,p), endpoint(p), a(p), stat=allocation_status)
    status = 5
    if (allocation_status /= 0) return
    r = 0._fit_wp
    do i = 1, nodes
      z = (2._fit_wp*data(1,selected(i))-xmin-xmax)/(xmax-xmin)
      q(i,1) = 1._fit_wp
      if (p > 1) q(i,2) = z
      do k = 3, p
        q(i,k) = ((2*k-3)*z*q(i,k-1)-(k-2)*q(i,k-2))/(k-1)
      end do
    end do
    do k = 1, p
      do pass = 1, 2
        do j = 1, k-1
          dot = 0._fit_wp
          do i = 1, nodes
            dot = dot+q(i,j)*q(i,k)
          end do
          r(j,k) = r(j,k)+dot
          q(:,k) = q(:,k)-dot*q(:,j)
        end do
      end do
      norm = 0._fit_wp
      do i = 1, nodes
        norm = norm+q(i,k)*q(i,k)
      end do
      r(k,k) = sqrt(norm)
      status = 3
      if (r(k,k) < 1.e-14_fit_wp*sqrt(real(nodes,fit_wp))) return
      q(:,k) = q(:,k)/r(k,k)
    end do
    endpoint = 1._fit_wp
    z = (-xmin-xmax)/(xmax-xmin)
    if (p > 1) endpoint(2) = z
    do k = 3, p
      endpoint(k) = ((2*k-3)*z*endpoint(k-1)-(k-2)*endpoint(k-2))/(k-1)
    end do
    do col = 1, 7
      a = 0._fit_wp
      do k = 1, p
        do i = 1, nodes
          a(k) = a(k)+q(i,k)*data(col+1,selected(i))
        end do
      end do
      do k = p, 1, -1
        do j = k+1, p
          a(k) = a(k)-r(k,j)*a(j)
        end do
        a(k) = a(k)/r(k,k)
      end do
      do k = 1, p
        coefficients(col) = coefficients(col)+a(k)*endpoint(k)
      end do
      status = 4
      if (.not. ieee_is_finite(coefficients(col))) return
    end do
    if (.not. (coefficients(1) > 0._fit_wp)) return
    status = 0
  end subroutine fit_coefficients

  pure function convert_moments(coefficients) result(moments)
    real(fit_wp), intent(in) :: coefficients(7)
    real(fit_wp) :: moments(3), m, j, q2, q4, b0, b2, w2
    ! Yagi et al., arXiv:1403.6243v2, Eqs. (60)-(65), in one common mass unit.
    ! Use the fitted M,J inside the nonlinear identities.
    m = coefficients(1); j = coefficients(2)
    q2 = coefficients(3); q4 = coefficients(4)
    b0 = coefficients(5); b2 = coefficients(6); w2 = coefficients(7)
    moments = [-q2-4._fit_wp*b0*m/3._fit_wp-m*m*m/3._fit_wp, &
      3._fit_wp*w2/2._fit_wp-12._fit_wp*b0*j/5._fit_wp-3._fit_wp*m*m*j/5._fit_wp, &
      19._fit_wp*m**5/105._fit_wp-6._fit_wp*m*j*j/35._fit_wp+32._fit_wp*b0*m*m*m/21._fit_wp &
      +8._fit_wp*q2*m*m/7._fit_wp+16._fit_wp*b0*b0*m/5._fit_wp+24._fit_wp*b0*q2/7._fit_wp &
      -q4-64._fit_wp*b2*m/35._fit_wp]
  end function convert_moments
end module gh_moments_mod
