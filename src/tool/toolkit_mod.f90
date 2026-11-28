! toolkit_mod — numerical utilities for GRASS
!
! interp / interp_dual use barycentric Lagrange interpolation.
! For a uniform grid the stencil denominator products reduce to
!   prod_{k/=j}(x_j - x_k) = h^(2N) * (-1)^(j+N) * (N+j)! * (N-j)!
! where N = n_order and h is the grid spacing.
! The h^8 cancels in the ratio num/den, leaving the signed binomial coefficients:
!   bary_w(j) = (-1)^(j+4) / ((4+j)! * (4-j)!)  =  C(8, j+4) * (-1)^(j+4) / 8!
! whichi are independent of h and stencil position.
! Cost: O(2N+1) per evaluation vs O((2N+1)^2) for naive Lagrange.
! shortcut: on non-uniform nodes (TOV samples) bary_w is ~1e-5 accurate, not exact;
! compute per-stencil weights if a non-uniform caller needs more.
module toolkit_mod
  use precision_mod, only: wp
  use spectral_hub_mod, only: legendre_sequence
  implicit none
  private :: barycentric_terms

  integer, parameter :: n_order = 4
  integer, parameter :: pt_window = n_order + 1
  real(wp), parameter :: BARY_W(-n_order:n_order) = &
    [1.0_wp, -8.0_wp, 28.0_wp, -56.0_wp, 70.0_wp, -56.0_wp, 28.0_wp, -8.0_wp, 1.0_wp] / 40320.0_wp

  ! Keep the denominator separate so each component is divided after accumulation.
  type radial_interp_stencil
    private
    integer :: first, node
    real(wp) :: terms(2*n_order+1), den
  end type radial_interp_stencil

  real(wp), allocatable, save :: bessel_down_workspace(:)
  integer, save :: bessel_down_size = 0

contains

  ! ---------------------------------------------------------------------------
  ! Pure utilities
  ! ---------------------------------------------------------------------------

  ! For every maximum that a guard, a status, a reported residual or a check judges: max and maxval drop a NaN at
  ! run time. This returns NaN, which fails an upper and a lower bar alike, unless all values are finite and there
  ! is at least one. Flatten with [ ].
  pure real(wp) function max_or_nan(values)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    real(wp), intent(in) :: values(:)
    if (size(values) > 0 .and. all(ieee_is_finite(values))) then
      max_or_nan = maxval(values)
    else
      max_or_nan = ieee_value(max_or_nan, ieee_quiet_nan)
    end if
  end function max_or_nan

  pure elemental logical function same_abscissa(xa, xb) result(is_same)
    real(wp), intent(in) :: xa, xb
    real(wp) :: scale
    scale = max(1.0_wp, abs(xa), abs(xb))
    is_same = abs(xa - xb) <= 16.0_wp * epsilon(scale) * scale
  end function same_abscissa

  pure logical function same_grid(x, grid) result(is_same)
    real(wp), intent(in) :: x(:), grid(:)
    integer :: i
    is_same = size(x) == size(grid)
    if (.not. is_same) return
    do i = 1, size(x)
      if (.not. same_abscissa(x(i), grid(i))) then
        is_same = .false.; return
      end if
    end do
  end function same_grid

  pure function binary_search_index(arr, n, x) result(idx)
    integer, intent(in) :: n
    real(wp), intent(in) :: arr(n), x
    integer :: idx, left, right, mid
    left = 1; right = n - 1
    do while (left < right)
      mid = (left + right) / 2
      if (arr(mid) < x) then
        left = mid + 1
      else
        right = mid
      end if
    end do
    idx = left
  end function binary_search_index

  pure real(wp) function pow_int_real(x, n)
    real(wp), intent(in) :: x
    integer, intent(in) :: n
    integer :: k
    pow_int_real = 1.0_wp
    do k = 1, n
      pow_int_real = pow_int_real * x
    end do
  end function pow_int_real

  pure real(wp) function expm1_safe(x)
    real(wp), intent(in) :: x
    real(wp) :: term, sum
    integer :: k
    if (abs(x) > 1.e-4_wp) then
      expm1_safe = exp(x) - 1.0_wp; return
    end if
    term = x; sum = term
    do k = 2, 20
      term = term * x / real(k, wp)
      sum = sum + term
      if (abs(term) < 1.e-20_wp) exit
    end do
    expm1_safe = sum
  end function expm1_safe

  pure real(wp) function clip_bessel(val)
    real(wp), intent(in) :: val
    real(wp), parameter :: LIMIT = 1.e98_wp
    clip_bessel = min(limit, max(-limit, val))
  end function clip_bessel

  pure real(wp) function clip_besselk(val)
    real(wp), intent(in) :: val
    real(wp) :: tmp
    tmp = abs(clip_bessel(val))
    if (tmp < tiny(1.0_wp)) tmp = tiny(1.0_wp)
    clip_besselk = tmp
  end function clip_besselk

  ! ---------------------------------------------------------------------------
  ! Interpolation — barycentric Lagrange with phase-transition awareness
  ! ---------------------------------------------------------------------------

  pure subroutine interp_linear_segment(xp, yp, i_left, i_right, xb, yb)
    integer, intent(in) :: i_left, i_right
    real(wp), intent(in) :: xp(:), yp(:), xb
    real(wp), intent(out) :: yb
    if (i_left >= i_right .or. same_abscissa(xp(i_left), xp(i_right))) then
      yb = yp(i_left)
    elseif (same_abscissa(xb, xp(i_left))) then
      yb = yp(i_left)
    elseif (same_abscissa(xb, xp(i_right))) then
      yb = yp(i_right)
    else
      yb = yp(i_left) + (xb - xp(i_left)) * (yp(i_right) - yp(i_left)) / (xp(i_right) - xp(i_left))
    end if
  end subroutine interp_linear_segment

  pure subroutine interp_linear_segment_dual(xp, yp, i_left, i_right, xb, yb)
    use ad_mod, only: dual
    integer, intent(in) :: i_left, i_right
    real(wp), intent(in) :: xp(:), yp(:)
    type(dual), intent(in) :: xb
    type(dual), intent(out) :: yb
    call interp_linear_segment(xp, yp, i_left, i_right, xb%val, yb%val)
    yb%der = 0.0_wp
    if (i_left < i_right .and. .not. same_abscissa(xp(i_left), xp(i_right))) &
      yb%der = xb%der * (yp(i_right) - yp(i_left)) / (xp(i_right) - xp(i_left))
  end subroutine interp_linear_segment_dual

  integer function nearest_transition_point(n_nearest_pt) result(pt)
    use para_mod, only: p_at_PT, n_PT
    integer, intent(in) :: n_nearest_pt
    integer :: j_closest
    pt = 0
    if (n_PT <= 0) return
    j_closest = minloc(abs(p_at_PT - n_nearest_pt), 1)
    if (abs(p_at_PT(j_closest) - n_nearest_pt) <= pt_window) pt = p_at_PT(j_closest)
  end function nearest_transition_point

  ! action=0: full barycentric  action=1: linear segment  action=2: constant
  subroutine pt_interp_action(xp, np, xb_val, n_nearest_pt, action, il, ir)
    integer, intent(in) :: np, n_nearest_pt
    real(wp), intent(in) :: xp(np), xb_val
    integer, intent(out) :: action, il, ir
    integer :: pt

    pt = nearest_transition_point(n_nearest_pt)
    if (pt <= 0 .or. pt <= 1 .or. pt > np) then
      action = 0; return
    end if

    if (n_nearest_pt == pt .or. n_nearest_pt == pt - 1) then
      if (xb_val < xp(pt - 1)) then
        action = 1; il = max(1, pt - 2); ir = pt - 1
      elseif (xb_val > xp(pt)) then
        action = 1; il = pt; ir = min(np, pt + 1)
      else
        action = 2; il = pt - 1; ir = il
      end if
    else
      if (n_nearest_pt <= 1) then
        action = 2; il = 1; ir = 1
      elseif (n_nearest_pt >= np) then
        action = 2; il = np; ir = np
      elseif (xb_val < xp(n_nearest_pt)) then
        action = 1; il = n_nearest_pt - 1; ir = n_nearest_pt
      else
        action = 1; il = n_nearest_pt; ir = n_nearest_pt + 1
      end if
    end if
  end subroutine pt_interp_action

  pure subroutine barycentric_terms(xp, coefficients, xb, terms, den, node)
    real(wp), intent(in) :: xp(:), coefficients(size(xp)), xb
    real(wp), intent(out) :: terms(size(xp)), den
    integer, intent(out) :: node
    integer :: j
    real(wp) :: dx

    node = 0
    den = 0.0_wp
    do j = 1, size(xp)
      dx = xb - xp(j)
      if (abs(dx) < epsilon(dx)) then
        node = j
        terms = 0.0_wp
        terms(j) = 1.0_wp
        den = 1.0_wp
        return
      end if
      terms(j) = coefficients(j) / dx
      den = den + terms(j)
    end do
  end subroutine barycentric_terms

  pure subroutine prepare_radial_stencil(xp, np, xb, stencil)
    integer, intent(in) :: np
    real(wp), intent(in) :: xp(np), xb
    type(radial_interp_stencil), intent(out) :: stencil
    integer :: n_nearest_pt, ir
    real(wp) :: ds_uniform

    if (np >= 3) then
      ds_uniform = xp(2) - xp(1)
      if (abs((xp(3) - xp(2)) - ds_uniform) < epsilon(ds_uniform) * abs(ds_uniform) .and. &
          abs((xp(np) - xp(1)) - real(np - 1, wp) * ds_uniform) <= &
          4.0_wp * real(np, wp) * epsilon(ds_uniform) * abs(xp(np) - xp(1))) then
        n_nearest_pt = min(np, max(1, nint((xb - xp(1)) / ds_uniform) + 1))
      else
        n_nearest_pt = minloc(abs(xb - xp), 1)
      end if
    else
      n_nearest_pt = minloc(abs(xb - xp), 1)
    end if

    ir = min(np - n_order, max(1 + n_order, n_nearest_pt - 1))
    stencil%first = ir-n_order
    call barycentric_terms(xp(ir-n_order:ir+n_order), bary_w, xb, stencil%terms, stencil%den, stencil%node)
  end subroutine prepare_radial_stencil

  pure real(wp) function radial_stencil_value(stencil, values) result(y)
    type(radial_interp_stencil), intent(in) :: stencil
    real(wp), intent(in) :: values(:)
    integer :: k

    if (stencil%node /= 0) then
      y = values(stencil%first+stencil%node-1)
      return
    end if
    y = 0._wp
    do k = 1, size(stencil%terms)
      y = y+stencil%terms(k)*values(stencil%first+k-1)
    end do
    y = y/stencil%den
  end function radial_stencil_value

  pure complex(wp) function complex_radial_value(stencil, values) result(y)
    type(radial_interp_stencil), intent(in) :: stencil
    complex(wp), intent(in) :: values(:)
    integer :: lo, hi
    type(radial_interp_stencil) :: local

    lo = stencil%first
    hi = lo+size(stencil%terms)-1
    local = stencil
    local%first = 1
    y = cmplx(radial_stencil_value(local, real(values(lo:hi),wp)), &
      radial_stencil_value(local, aimag(values(lo:hi))), wp)
  end function complex_radial_value

  pure subroutine interp(xp, yp, np, xb, yb)
    integer, intent(in) :: np
    real(wp), intent(in) :: xp(np), yp(np), xb
    real(wp), intent(out) :: yb
    type(radial_interp_stencil) :: stencil

    call prepare_radial_stencil(xp, np, xb, stencil)
    yb = radial_stencil_value(stencil, yp)
  end subroutine interp

  ! Product weights on sin((2n-1) theta) dmu (gama) or, with cosine, on cos(2(n-1) theta) dtheta (psi, mean first). The fields are
  ! interpolated on all nodes, or on stencil nodes around each panel (uniform grids).
  subroutine gama_projection_weights(x, n_columns, weights, cosine, stencil)
    use spectral_hub_mod, only: gauss_legendre, barycentric_weights
    integer, intent(in) :: n_columns
    real(wp), intent(in) :: x(:)
    real(wp), intent(out) :: weights(size(x),n_columns)
    logical, intent(in), optional :: cosine
    integer, intent(in), optional :: stencil
    integer, parameter :: max_gauss_order = 12
    real(wp) :: x_gauss(max_gauss_order), w_gauss(max_gauss_order)
    real(wp) :: coefficients(size(x)), cardinals(size(x)), theta(size(x))
    real(wp) :: correction(size(x),n_columns), increment(size(x)), updated(size(x))
    real(wp) :: width, angle, den, measure, harmonic
    integer :: panel, q, n, node, gauss_order, n_local, first, last
    logical :: cosine_kernel

    if (size(x) < 2) error stop 'gama_projection_weights: at least two Lobatto nodes required'
    if (x(1) /= 0.0_wp .or. x(size(x)) /= 1.0_wp .or. any(.not. (x(2:) > x(:size(x)-1)))) &
      error stop 'gama_projection_weights: expected ascending Lobatto nodes on [0,1]'
    cosine_kernel = .false.
    if (present(cosine)) cosine_kernel = cosine
    n_local = size(x)
    if (present(stencil)) n_local = min(stencil, n_local)
    theta = acos(x)
    ! The wide polar panel of a uniform grid needs 12 points for cos(20 theta); gama keeps its 8.
    gauss_order = merge(max_gauss_order, 8, cosine_kernel)
    call gauss_legendre(gauss_order, x_gauss, w_gauss)

    ! The theta substitution smooths the measure. Panel boundaries follow the
    ! Lobatto nodes to resolve the narrow cardinals near the endpoints.
    weights = 0.0_wp
    correction = 0.0_wp
    do panel = 1, size(x)-1
      width = theta(panel) - theta(panel+1)
      first = min(max(panel + 1 - n_local/2, 1), size(x) - n_local + 1)
      last = first + n_local - 1
      call barycentric_weights(x(first:last), coefficients(first:last))
      cardinals = 0.0_wp
      do q = 1, gauss_order
        angle = theta(panel+1) + width*x_gauss(q)
        call barycentric_terms(x(first:last), coefficients(first:last), cos(angle), cardinals(first:last), den, node)
        cardinals = cardinals / den
        measure = width * w_gauss(q)
        if (.not. cosine_kernel) measure = measure * sin(angle)
        do n = 1, n_columns
          if (cosine_kernel) then
            harmonic = cos(real(2*(n-1),wp)*angle)
          else
            harmonic = sin(real(2*n-1,wp)*angle)
          end if
          ! Compensate the sum as individual cardinals and harmonics change sign.
          increment = (measure * harmonic) * cardinals - correction(:,n)
          updated = weights(:,n) + increment
          correction(:,n) = (updated - weights(:,n)) - increment
          weights(:,n) = updated
        end do
      end do
    end do
  end subroutine gama_projection_weights

  ! Weights of interp at xb on the nodes first, first+1, ... of xp, read by applying interp to unit columns near
  ! the target. A one-node margin on either side covers either choice of nearest point at a midpoint.
  ! derivative_weights: the same for d/dx of the interpolant (interp_dual; xb off the nodes).
  ! surface, power (uniform xp, given together): the interpolant I u becomes I u + A (F - I F), F = (surface-x)_+**power,
  ! A = D3 u / D3 F with D3 the third difference on the four nodes around the surface cell (two below, two at or beyond
  ! the surface) or, for a stencil inside the fluid, on its last four nodes. It interpolates the nodes and is exact for
  ! quadratics plus F. Around the surface cell -D3 F / h**power = (1+e)**power - 3 e**power >= 1 for power >= 2, e h the
  ! depth of the last wet node; inside the fluid D3 F = 0 only where F is a quadratic there, and then A = 0.
  pure subroutine interp_stencil(xp, xb, first, weights, derivative_weights, surface, power)
    use ad_mod, only: dual, dual_var
    real(wp), intent(in) :: xp(:), xb
    integer, intent(out) :: first
    real(wp), intent(out) :: weights(:)
    real(wp), intent(out), optional :: derivative_weights(:)
    real(wp), intent(in), optional :: surface, power
    real(wp), parameter :: third_difference(4) = [-1._wp, 3._wp, -3._wp, 1._wp]
    real(wp) :: basis(size(xp)), tail(size(weights)), d3, lift
    type(dual) :: slope
    integer :: nearest, offset, node, slots, d3_first

    nearest = minloc(abs(xb-xp), dim=1)
    first = max(1, min(size(xp)-2*n_order, nearest-n_order-2))
    weights = 0._wp
    if (present(derivative_weights)) derivative_weights = 0._wp
    basis = 0._wp
    slots = min(size(weights), size(xp)-first+1)
    do offset = 1, slots
      node = first+offset-1
      basis(node) = 1._wp
      call interp(xp, basis, size(xp), xb, weights(offset))
      if (present(derivative_weights)) then
        call interp_dual(xp, basis, size(xp), dual_var(xb), slope)
        derivative_weights(offset) = slope%der
      end if
      basis(node) = 0._wp
    end do
    if (.not. present(surface)) return
    tail(:slots) = max(surface-xp(first:first+slots-1), 0._wp)**power
    d3_first = count(xp < surface)-1
    if (d3_first < first .or. d3_first+3 > first+slots-1) d3_first = min(size(xp), max(2*n_order+1, nearest+n_order-1))-3
    d3_first = max(1, min(slots-3, d3_first-first+1))
    d3 = sum(third_difference*tail(d3_first:d3_first+3))
    if (abs(d3) <= 64._wp*epsilon(d3)*sum(abs(third_difference*tail(d3_first:d3_first+3)))) return
    lift = max(surface-xb, 0._wp)**power-sum(weights(:slots)*tail(:slots))
    weights(d3_first:d3_first+3) = weights(d3_first:d3_first+3)+lift*third_difference/d3
    if (.not. present(derivative_weights)) return
    lift = -power*max(surface-xb, 0._wp)**(power-1._wp)-sum(derivative_weights(:slots)*tail(:slots))
    derivative_weights(d3_first:d3_first+3) = derivative_weights(d3_first:d3_first+3)+lift*third_difference/d3
  end subroutine interp_stencil

  ! Value and slope of the interp polynomial, written about the stencil node k nearest to xb:
  !   p = y_k + d_k q/E,  q = sum_{i/=k} w_i (y_i-y_k)/d_i,  E = w_k + d_k sum_{i/=k} w_i/d_i,  d_i = xb - x_i.
  ! No quotient vanishes at a node, so the slope is the analytic derivative of this form on and beside nodes.
  pure subroutine interp_dual(xp, yp, np, xb, yb)
    use ad_mod, only: dual
    integer, intent(in)     :: np
    real(wp), intent(in)     :: xp(np), yp(np)
    type(dual), intent(in)  :: xb
    type(dual), intent(out) :: yb
    integer  :: n_nearest_pt, ir, ii, k
    real(wp) :: dk, di, term, q, dq, sum1, sum2, e, de

    n_nearest_pt = minloc(abs(xb%val - xp), 1)
    ir = min(np - n_order, max(1 + n_order, n_nearest_pt - 1))
    k = minloc(abs(xb%val - xp(ir-n_order:ir+n_order)), 1) - n_order - 1
    dk = xb%val - xp(ir + k)
    q = 0.0_wp; dq = 0.0_wp; sum1 = 0.0_wp; sum2 = 0.0_wp
    do ii = -n_order, n_order
      if (ii == k) cycle
      di = xb%val - xp(ir + ii)
      term = bary_w(ii) / di
      q = q + term * (yp(ir + ii) - yp(ir + k))
      dq = dq - term * (yp(ir + ii) - yp(ir + k)) / di
      sum1 = sum1 + term
      sum2 = sum2 + term / di
    end do
    e = bary_w(k) + dk * sum1
    de = sum1 - dk * sum2
    yb%val = yp(ir + k) + dk * q / e
    yb%der = xb%der * (q / e + dk * (dq * e - q * de) / e**2)
  end subroutine interp_dual

  subroutine interp_pt(xp, yp, np, xb, yb)
    integer, intent(in) :: np
    real(wp), intent(in) :: xp(np), yp(np), xb
    real(wp), intent(out) :: yb
    integer :: n_nearest_pt, action, il, ir

    n_nearest_pt = minloc(abs(xb - xp), 1)
    if (same_abscissa(xb, xp(n_nearest_pt))) then
      yb = yp(n_nearest_pt); return
    end if

    call pt_interp_action(xp, np, xb, n_nearest_pt, action, il, ir)
    select case (action)
    case (1); call interp_linear_segment(xp, yp, il, ir, xb, yb)
    case (2); yb = yp(il)
    case default; call interp(xp, yp, np, xb, yb)
    end select
  end subroutine interp_pt

  subroutine interp_pt_dual(xp, yp, np, xb, yb)
    use ad_mod, only: dual, dual_const
    integer, intent(in)    :: np
    real(wp), intent(in)   :: xp(np), yp(np)
    type(dual), intent(in) :: xb
    type(dual), intent(out) :: yb
    integer :: n_nearest_pt, action, il, ir

    n_nearest_pt = minloc(abs(xb%val - xp), 1)
    call pt_interp_action(xp, np, xb%val, n_nearest_pt, action, il, ir)
    select case (action)
    case (1); call interp_linear_segment_dual(xp, yp, il, ir, xb, yb)
    case (2); yb = dual_const(yp(il))
    case default; call interp_dual(xp, yp, np, xb, yb)
    end select
  end subroutine interp_pt_dual

  ! ---------------------------------------------------------------------------
  ! Integration
  ! ---------------------------------------------------------------------------

  subroutine integrate_profiles(x, values, results, err_estimates, ifails)
    use nag_compat_mod, only: d01gaf
    use para_mod, only: mu, w_mu, angular_collocation, COLLOCATION_UNI
    real(wp), intent(in) :: x(:), values(:, :)
    real(wp), intent(out) :: results(:)
    real(wp), intent(out), optional :: err_estimates(:)
    integer, intent(out), optional :: ifails(:)
    integer :: n_points, n_cols, i
    real(wp) :: err_local
    integer :: ifail_local

    n_points = size(x)
    n_cols = size(values, 2)

    if (angular_collocation /= COLLOCATION_UNI .and. same_grid(x, mu)) then
      results(1:n_cols) = matmul(w_mu, values(:,1:n_cols))
      if (present(err_estimates)) err_estimates(1:n_cols) = 0.0_wp
      if (present(ifails)) ifails(1:n_cols) = 0
      return
    end if

    do i = 1, n_cols
      err_local = 0.0_wp; ifail_local = 0
      call d01gaf(x, values(:, i), n_points, results(i), err_local, ifail_local)
      if (present(err_estimates)) err_estimates(i) = err_local
      if (present(ifails)) ifails(i) = ifail_local
    end do
  end subroutine integrate_profiles

  ! ---------------------------------------------------------------------------
  ! 1D derivative (4th-order finite difference)
  ! ---------------------------------------------------------------------------

  real(wp) function deriv_s_1d(f, s)
    use para_mod, only : ds, SDIV
    real(wp), intent(in) :: f(SDIV)
    integer, intent(in) :: s
    real(wp) :: inv_ds

    if (SDIV < 5) then
      if (s == 1) then
        deriv_s_1d = (f(2) - f(1)) / ds
      elseif (s == SDIV) then
        deriv_s_1d = (f(SDIV) - f(SDIV-1)) / ds
      else
        deriv_s_1d = (f(s+1) - f(s-1)) / (2.0_wp * ds)
      end if
      return
    end if

    inv_ds = 1.0_wp / (12.0_wp * ds)
    if (s == 1) then
      deriv_s_1d = (-25.0_wp*f(1) + 48.0_wp*f(2) - 36.0_wp*f(3) + 16.0_wp*f(4) - 3.0_wp*f(5)) * inv_ds
    elseif (s == 2) then
      deriv_s_1d = (-3.0_wp*f(1) - 10.0_wp*f(2) + 18.0_wp*f(3) - 6.0_wp*f(4) + f(5)) * inv_ds
    elseif (s == SDIV-1) then
      deriv_s_1d = (3.0_wp*f(SDIV) + 10.0_wp*f(SDIV-1) - 18.0_wp*f(SDIV-2) + 6.0_wp*f(SDIV-3) - f(SDIV-4)) * inv_ds
    elseif (s == SDIV) then
      deriv_s_1d = (25.0_wp*f(SDIV) - 48.0_wp*f(SDIV-1) + 36.0_wp*f(SDIV-2) - 16.0_wp*f(SDIV-3) + 3.0_wp*f(SDIV-4)) * inv_ds
    else
      deriv_s_1d = (-f(s+2) + 8.0_wp*f(s+1) - 8.0_wp*f(s-1) + f(s-2)) * inv_ds
    end if
  end function deriv_s_1d

  ! ---------------------------------------------------------------------------
  ! Legendre polynomials
  ! ---------------------------------------------------------------------------

  real(wp) function legendre(n, x)
    integer, intent(in) :: n
    real(wp), intent(in) :: x
    real(wp) :: pnm1
    call legendre_sequence(n, x, legendre, pnm1)
  end function legendre

  real(wp) function plgndr(l, m, x)
    integer, intent(in) :: l, m
    real(wp), intent(in) :: x
    integer :: ll
    real(wp) :: fact, pmm, pmmp1, somx2, pll

    if (m < 0 .or. m > l .or. abs(x) > 1.0_wp) then
      write(*,*) m, l, x
      error stop "Bad arguments in routine PLGNDR"
    endif

    pmm = 1.0_wp
    pll = 0.0_wp
    if (m > 0) then
      somx2 = sqrt((1.0_wp - x) * (1.0_wp + x))
      fact = 1.0_wp
      do ll = 1, m
        pmm = pmm * (-fact * somx2)
        fact = fact + 2.0_wp
      enddo
    endif

    if (l == m) then
      plgndr = pmm
    else
      pmmp1 = x * real(2*m + 1, wp) * pmm
      if (l == (m + 1)) then
        plgndr = pmmp1
      else
        do ll = (m + 2), l
          pll = (x * real(2*ll - 1, wp) * pmmp1 - real(ll + m - 1, wp) * pmm) / real(ll - m, wp)
          pmm = pmmp1
          pmmp1 = pll
        enddo
        plgndr = pll
      endif
    endif
  end function plgndr

  ! ---------------------------------------------------------------------------
  ! Modified spherical Bessel functions
  ! ---------------------------------------------------------------------------

  subroutine ensure_bessel_workspace(needed_size)
    integer, intent(in) :: needed_size
    real(wp), allocatable :: tmp(:)
    if (.not. allocated(bessel_down_workspace)) then
      allocate(bessel_down_workspace(0:needed_size-1))
      bessel_down_size = needed_size
    else if (bessel_down_size < needed_size) then
      allocate(tmp(0:needed_size-1))
      deallocate(bessel_down_workspace)
      call move_alloc(tmp, bessel_down_workspace)
      bessel_down_size = needed_size
    end if
  end subroutine ensure_bessel_workspace

  pure real(wp) function odd_double_factorial(m)
    integer, intent(in) :: m
    integer :: k
    odd_double_factorial = 1.0_wp
    do k = m, 1, -2
      odd_double_factorial = odd_double_factorial * real(k, wp)
    end do
  end function odd_double_factorial

  ! H_n(x) = (2n+1)!! i_n(x)/x**n = sum_k (x**2/2)**k/(k! (2n+3)(2n+5)...(2n+2k+1)): positive, 1 at x = 0; the
  ! terms rise up to k ~ x/2, so the cap covers x up to the cutoffs of spherical_i_transfer.
  pure real(wp) function spherical_i_power_series(n, x) result(sum_series)
    integer, intent(in) :: n
    real(wp), intent(in) :: x
    integer :: k
    real(wp) :: term_factor, x2

    x2 = x*x
    sum_series = 1.0_wp
    term_factor = 1.0_wp
    do k = 1, 1024
      term_factor = term_factor * x2 / (2.0_wp*real(k, wp)*(2.0_wp*real(n+k, wp)+1.0_wp))
      sum_series = sum_series + term_factor
      if (abs(term_factor) < max(1.e-18_wp, abs(sum_series)*1.e-16_wp)) exit
    end do
  end function spherical_i_power_series

  pure real(wp) function spherical_i_series(n, x)
    integer, intent(in) :: n
    real(wp), intent(in) :: x
    real(wp) :: sum_series, base

    if (n < 0) then
      spherical_i_series = 0.0_wp; return
    end if

    sum_series = spherical_i_power_series(n, x)

    if (n == 0) then
      base = 1.0_wp
    else
      base = pow_int_real(x, n) / odd_double_factorial(2*n+1)
    end if
    spherical_i_series = clip_bessel(base * sum_series)
  end function spherical_i_series

  real(wp) function spherical_i_value(n, x)
    integer, intent(in) :: n
    real(wp), intent(in) :: x
    integer :: ell_idx, Lrec, l_idx
    real(wp) :: i_prev, i_curr, i_next, scale
    real(wp) :: sinh_x, cosh_x
    real(wp), parameter :: EPS_SMALL = 1.e-3_wp
    real(wp), parameter :: SWITCH_DOWNWARD = 20.0_wp

    if (x < eps_small) then
      spherical_i_value = spherical_i_series(n, x); return
    end if

    if (x <= switch_downward) then
      Lrec = max(n + 40, 60)
      call ensure_bessel_workspace(Lrec + 2)
      bessel_down_workspace(Lrec+1) = 0.0_wp
      bessel_down_workspace(Lrec)   = 1.0_wp
      do l_idx = Lrec, 1, -1
        bessel_down_workspace(l_idx-1) = bessel_down_workspace(l_idx+1) + &
          ((2.0_wp*real(l_idx, wp)+1.0_wp)/x) * bessel_down_workspace(l_idx)
      end do
      scale = (sinh(x) / x) / bessel_down_workspace(0)
      spherical_i_value = scale * bessel_down_workspace(n)
      return
    end if

    if (x > 700.0_wp) then
      sinh_x = 0.5_wp * exp(x); cosh_x = sinh_x
    else
      sinh_x = sinh(x); cosh_x = cosh(x)
    end if

    i_prev = sinh_x / x
    if (n == 0) then
      spherical_i_value = i_prev; return
    end if
    i_curr = (x*cosh_x - sinh_x) / (x*x)
    if (n == 1) then
      spherical_i_value = i_curr; return
    end if
    do ell_idx = 1, n-1
      i_next = i_prev - (real(2*ell_idx + 1, wp)/x) * i_curr
      i_prev = i_curr; i_curr = i_next
    end do
    spherical_i_value = i_curr
  end function spherical_i_value

  real(wp) function spherical_k_value(n, x)
    integer, intent(in) :: n
    real(wp), intent(in) :: x
    integer :: ell
    real(wp) :: k_prev, k_curr, k_next, exp_neg
    real(wp), parameter :: EPS_SMALL = 1.e-3_wp

    if (x < epsilon(x)) then
      spherical_k_value = 0.0_wp; return
    end if

    if (x < eps_small) then
      exp_neg = 1.0_wp + expm1_safe(-x)
    else
      exp_neg = exp(-x)
    end if

    k_prev = clip_besselk(exp_neg / x)
    if (n == 0) then
      spherical_k_value = k_prev; return
    end if
    k_curr = clip_besselk(exp_neg * (1.0_wp + 1.0_wp/x) / x)
    if (n == 1) then
      spherical_k_value = k_curr; return
    end if
    do ell = 1, n-1
      k_next = k_prev + (real(2*ell + 1, wp)/x) * k_curr
      k_prev = k_curr; k_curr = clip_besselk(k_next)
    end do
    spherical_k_value = k_curr
  end function spherical_k_value

  real(wp) function besseli(n, x)
    integer, intent(in) :: n
    real(wp), intent(in) :: x
    real(wp) :: xx, sign_factor
    if (n < 0) stop "besseli expects n >= 0"
    xx = abs(x)
    sign_factor = merge(-1.0_wp, 1.0_wp, x < 0.0_wp .and. mod(n, 2) == 1)
    besseli = clip_bessel(sign_factor * spherical_i_value(n, xx))
  end function besseli

  real(wp) function besselk(n, x)
    integer, intent(in) :: n
    real(wp), intent(in) :: x
    if (n < 0) stop "besselk expects n >= 0"
    besselk = spherical_k_value(n, abs(x))
  end function besselk

  subroutine bessel_even_tables(x, lmax, ivec, kvec)
    real(wp), intent(in) :: x
    integer, intent(in) :: lmax
    real(wp), intent(out) :: ivec(0:lmax), kvec(0:lmax)
    integer :: nord, ell, n, lrec, l_idx
    real(wp) :: xx, prev, curr, nxt, scale
    real(wp) :: sinh_x, cosh_x, exp_neg
    real(wp), parameter :: EPS_SMALL = 1.e-3_wp
    real(wp), parameter :: SWITCH_DOWNWARD = 20.0_wp

    if (lmax < 0) return
    xx = abs(x)
    nord = 2 * lmax

    ! --- i_ell ---
    if (xx < eps_small) then
      do n = 0, lmax
        ivec(n) = clip_bessel(spherical_i_series(2*n, xx))
      end do
    else if (xx <= switch_downward) then
      lrec = max(nord + 40, 60)
      call ensure_bessel_workspace(lrec + 2)
      bessel_down_workspace(lrec+1) = 0.0_wp
      bessel_down_workspace(lrec) = 1.0_wp
      do l_idx = lrec, 1, -1
        bessel_down_workspace(l_idx-1) = bessel_down_workspace(l_idx+1) + &
          ((2.0_wp * real(l_idx, wp) + 1.0_wp) / xx) * bessel_down_workspace(l_idx)
      end do
      scale = (sinh(xx) / xx) / bessel_down_workspace(0)
      do n = 0, lmax
        ivec(n) = clip_bessel(scale * bessel_down_workspace(2*n))
      end do
    else
      if (xx > 700.0_wp) then
        sinh_x = 0.5_wp * exp(xx); cosh_x = sinh_x
      else
        sinh_x = sinh(xx); cosh_x = cosh(xx)
      end if
      prev = sinh_x / xx
      ivec(0) = clip_bessel(prev)
      if (nord >= 1) curr = (xx * cosh_x - sinh_x) / (xx * xx)
      if (lmax >= 1) ivec(1) = clip_bessel(curr)
      do ell = 1, nord - 1
        nxt = prev - (2.0_wp * ell + 1.0_wp) / xx * curr
        prev = curr; curr = nxt
        if (mod(ell + 1, 2) == 0) ivec((ell + 1) / 2) = clip_bessel(curr)
      end do
    end if

    ! --- k_ell ---
    if (xx < epsilon(xx)) then
      kvec = 0.0_wp; return
    end if
    if (xx < eps_small) then
      exp_neg = 1.0_wp + expm1_safe(-xx)
    else
      exp_neg = exp(-xx)
    end if
    prev = clip_besselk(exp_neg / xx)
    kvec(0) = prev
    if (nord >= 1) curr = clip_besselk(exp_neg * (1.0_wp + 1.0_wp / xx) / xx)
    if (lmax >= 1) kvec(1) = curr
    do ell = 1, nord - 1
      nxt = prev + (2.0_wp * ell + 1.0_wp) / xx * curr
      prev = curr; curr = clip_besselk(nxt)
      if (mod(ell + 1, 2) == 0) kvec((ell + 1) / 2) = curr
    end do
  end subroutine bessel_even_tables

  ! The coefficients of k_l(x) = exp(-x) C_l(1/x)/x, C_l(w) = sum_j c_j w**j, c_j = (l+j)!/(2**j j! (l-j)!).
  pure subroutine spherical_k_coefficients(l, c)
    integer, intent(in) :: l
    real(wp), intent(out) :: c(0:l)
    integer :: j

    c(0) = 1.0_wp
    do j = 0, l-1
      c(j+1) = c(j)*real((l+j+1)*(l-j), wp)/real(2*(j+1), wp)
    end do
  end subroutine spherical_k_coefficients

  ! The Yukawa kernel's decaying factor for the orders l = 2n, n = 0..n_max, between radii u <= v, with x = lambda u,
  ! ratio = u/v and delta = lambda (v-u) (the caller forms it from local offsets): transfer(n) = k_l(lambda v)/k_l(x)
  ! = exp(-delta) sum_j omega_j ratio**(j+1), with weights omega_j of c_j x**(-j) normalised to one (c_j x**(l-j) below
  ! x = 1), and slope(n) = -x k_l'(x)/k_l(x) = x + sum_j (j+1) omega_j. Both bounded at every x >= 0; at x = 0 they are
  ! ratio**(l+1) and l+1 (records/core/scalar_kernel_moments.md).
  pure subroutine spherical_k_transfer(n_max, x, ratio, delta, transfer, slope)
    integer, intent(in) :: n_max
    real(wp), intent(in) :: x, ratio, delta
    real(wp), intent(out), optional :: transfer(0:), slope(0:)
    real(wp) :: c(0:2*n_max), weights(0:2*n_max), power, total, decay, ratio_power, sum_transfer, sum_slope
    integer :: n, l, j

    decay = exp(-delta)
    do n = 0, n_max
      l = 2*n
      call spherical_k_coefficients(l, c(0:l))
      power = 1.0_wp
      if (x < 1.0_wp) then
        do j = l, 0, -1
          weights(j) = c(j)*power
          power = power*x
        end do
      else
        do j = 0, l
          weights(j) = c(j)*power
          power = power/x
        end do
      end if
      total = sum(weights(0:l))
      weights(0:l) = weights(0:l)/total
      sum_transfer = 0.0_wp
      sum_slope = 0.0_wp
      ratio_power = ratio
      do j = 0, l
        sum_transfer = sum_transfer+weights(j)*ratio_power
        sum_slope = sum_slope+real(j+1, wp)*weights(j)
        ratio_power = ratio_power*ratio
      end do
      if (present(transfer)) transfer(n) = decay*sum_transfer
      if (present(slope)) slope(n) = x+sum_slope
    end do
  end subroutine spherical_k_transfer

  ! The growing factor for l = 2n, n = 0..n_max, between radii u <= v with x_u = lambda u, x_v = lambda v, ratio = u/v
  ! and delta = lambda (v-u): transfer(n) = i_l(x_u)/i_l(x_v) and slope(n) = x_v i_l'(x_v)/i_l(x_v) = l + x_v
  ! i_(l+1)(x_v)/i_l(x_v). Up to x_v = 1 ratio**l H_l(x_u)/H_l(x_v) (spherical_i_power_series); from x_u = 1 on
  ! (1 + delta/x_u) exp(-delta) f_l(x_u)/f_l(x_v) with f_l = x exp(-x) i_l, so that the exponential growth is carried
  ! by delta alone (H_l(x) ~ exp(x) would turn the rounding of x into relative errors x eps); an interval across x = 1
  ! is split there. f_l is x**(l+1) exp(-x) H_l/(2l+1)!! below X_l = max(2, l(l+1)), above it the finite sum
  ! (C_l(-1/x) - (-1)**l exp(-2x) C_l(1/x))/2, whose corrections to its leading one stay below exp(1/2) - 1. Both
  ! bounded at every x >= 0; at x_v = 0 they are ratio**l and l (records/core/scalar_kernel_moments.md).
  pure subroutine spherical_i_transfer(n_max, x_u, x_v, ratio, delta, transfer, slope)
    integer, intent(in) :: n_max
    real(wp), intent(in) :: x_u, x_v, ratio, delta
    real(wp), intent(out), optional :: transfer(0:), slope(0:)
    real(wp) :: power, series_v, scaled_v
    integer :: n, l, j

    do n = 0, n_max
      l = 2*n
      ! H_l(x_v) and f_l(x_v), each formed once for the transfer and the slope.
      series_v = 0.0_wp
      if (x_v < real(max(2, (l+1)*(l+2)), wp)) series_v = spherical_i_power_series(l, x_v)
      scaled_v = 0.0_wp
      if (x_v > 1.0_wp) scaled_v = growing_scaled(l, x_v, series_v)
      if (present(transfer)) then
        if (x_v <= 1.0_wp) then
          power = 1.0_wp
          do j = 1, l
            power = power*ratio
          end do
          transfer(n) = power*spherical_i_power_series(l, x_u)/series_v
        else if (x_u >= 1.0_wp) then
          transfer(n) = (1.0_wp+delta/x_u)*exp(-delta)*growing_scaled(l, x_u)/scaled_v
        else
          power = 1.0_wp
          do j = 1, l
            power = power*x_u
          end do
          transfer(n) = power*spherical_i_power_series(l, x_u)/spherical_i_power_series(l, 1.0_wp) &
            *x_v*exp(-(delta-(1.0_wp-x_u)))*growing_scaled(l, 1.0_wp)/scaled_v
        end if
      end if
      if (present(slope)) then
        if (x_v < real(max(2, (l+1)*(l+2)), wp)) then
          slope(n) = real(l, wp)+x_v*x_v*spherical_i_power_series(l+1, x_v)/(real(2*l+3, wp)*series_v)
        else
          slope(n) = real(l, wp)+x_v*growing_scaled(l+1, x_v)/scaled_v
        end if
      end if
    end do

  contains

    ! f_l(x) = x exp(-x) i_l(x), x >= 1: below max(2, l(l+1)) from H_l (series, when given) with exp(-x) evaluated on
    ! its own (no combined exponent whose rounding is eps x), above it from the finite sum.
    pure real(wp) function growing_scaled(order, x, series) result(f)
      integer, intent(in) :: order
      real(wp), intent(in) :: x
      real(wp), intent(in), optional :: series
      real(wp) :: c(0:order), plus, minus, power, alternate
      integer :: k

      if (x < real(max(2, order*(order+1)), wp)) then
        power = x
        do k = 1, order
          power = power*x
        end do
        if (present(series)) then
          f = power*exp(-x)*series/odd_double_factorial(2*order+1)
        else
          f = power*exp(-x)*spherical_i_power_series(order, x)/odd_double_factorial(2*order+1)
        end if
        return
      end if
      call spherical_k_coefficients(order, c)
      plus = 0.0_wp
      minus = 0.0_wp
      power = 1.0_wp
      alternate = 1.0_wp
      do k = 0, order
        plus = plus+c(k)*power
        minus = minus+alternate*c(k)*power
        power = power/x
        alternate = -alternate
      end do
      alternate = merge(1.0_wp, -1.0_wp, mod(order, 2) == 0)
      f = 0.5_wp*(minus-alternate*exp(-2.0_wp*x)*plus)
    end function growing_scaled
  end subroutine spherical_i_transfer

  ! ---------------------------------------------------------------------------
  ! Lagrange bases and cell cubics
  ! ---------------------------------------------------------------------------

  ! Monomial coefficients of the Lagrange basis on the nodes: lagrange(k+1,n) multiplies t**k in L_n.
  subroutine lagrange_monomials(nodes, lagrange, info)
    use lapack_interfaces_mod, only: dgesv
    real(wp), intent(in) :: nodes(:)
    real(wp), intent(out) :: lagrange(:,:)
    integer, intent(out) :: info
    real(wp) :: vandermonde(size(nodes),size(nodes))
    integer :: pivots(size(nodes)), np, node, k

    np = size(nodes)
    lagrange = 0._wp
    do node = 1, np
      lagrange(node,node) = 1._wp
      do k = 0, np-1
        vandermonde(node,k+1) = nodes(node)**k
      end do
    end do
    call dgesv(np, np, vandermonde, np, pivots, lagrange, np, info)
  end subroutine lagrange_monomials

  ! Sign changes of the derivative of the cubic sum_k coeff(k+1) z**k strictly inside (0,1), ascending (stable
  ! quadratic roots); a double root of the derivative is no sign change.
  pure subroutine cubic_turning_points(coeff, z, n)
    real(wp), intent(in) :: coeff(4)
    real(wp), intent(out) :: z(2)
    integer, intent(out) :: n
    real(wp) :: a, b, c, disc, q, roots(2)
    integer :: k, m

    a = 3._wp*coeff(4)
    b = 2._wp*coeff(3)
    c = coeff(2)
    m = 0
    if (a == 0._wp) then
      if (b /= 0._wp) then
        m = 1
        roots(1) = -c/b
      end if
    else
      disc = b*b-4._wp*a*c
      if (disc > 0._wp) then
        q = -0.5_wp*(b+sign(sqrt(disc),b))
        m = 2
        roots = [min(q/a,c/q), max(q/a,c/q)]
      end if
    end if
    n = 0
    z = 0._wp
    do k = 1, m
      if (roots(k) > 0._wp .and. roots(k) < 1._wp) then
        n = n+1
        z(n) = roots(k)
      end if
    end do
  end subroutine cubic_turning_points

  ! Maximum of f between the nodes x around its nodal maximum f(k): the cubic of each cell beside k on the cell Green
  ! rule's stencil (the four nodes centred on the cell, one-sided at the ends), at its turning points in the cell.
  real(wp) function cell_cubic_maximum(x, f, k) result(f_max)
    real(wp), intent(in) :: x(:), f(:)
    integer, intent(in) :: k
    real(wp) :: cardinal(4,4), coeff(4), z(2)
    integer :: cell, first, info, n, j

    f_max = f(k)
    if (size(x) < 4) return
    do cell = max(1,k-1), min(k,size(x)-1)
      first = min(max(1,cell-1),size(x)-3)
      call lagrange_monomials((x(first:first+3)-x(cell))/(x(cell+1)-x(cell)), cardinal, info)
      if (info /= 0) error stop 'cell_cubic_maximum: singular cardinals'
      coeff = matmul(cardinal, f(first:first+3))
      call cubic_turning_points(coeff, z, n)
      do j = 1, n
        f_max = max(f_max, dot_product([1._wp,z(j),z(j)**2,z(j)**3], coeff))
      end do
    end do
  end function cell_cubic_maximum

  ! ---------------------------------------------------------------------------
  ! Debug / diagnostics
  ! ---------------------------------------------------------------------------

  subroutine debug_mod_bessel
    use para_mod, only : LMAX, SDIV, s_gp
    integer :: n, s, unit_id
    real(wp) :: xx, denom, val_i, val_k
    character(len=64) :: fname
    logical :: warned_large_x

    do n = 0, LMAX
      write(fname, "(A,I0,A)") "trig/spher_bessel_", 2*n, ".dat"
      open(newunit=unit_id, file=fname, status="replace", action="write")
      warned_large_x = .false.
      do s = 1, SDIV
        denom = 1.0_wp - s_gp(s)
        if (abs(denom) < 1.e-12_wp) denom = sign(1.e-12_wp, denom)
        xx = s_gp(s) / denom
        if (xx > 1.e3_wp) then
          if (.not. warned_large_x) warned_large_x = .true.
          val_k = 0.0_wp; val_i = 0.0_wp
        else
          val_k = besselk(2*n, xx); val_i = besseli(2*n, xx)
        end if
        write(unit_id, "(4es25.16)") s_gp(s), xx, val_k, val_i
      end do
      close(unit_id)
    end do
  end subroutine debug_mod_bessel

end module toolkit_mod
