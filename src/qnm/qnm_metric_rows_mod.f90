module qnm_metric_rows_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use stationary_metric_mod, only: stationary_point, linearized_ricci
  implicit none
  private
  public :: evaluate_qnm_metric_rows, pure_gauge_metric, PAIR_FIRST, PAIR_SECOND

  ! Ten independent components h_ab, a <= b, in (t, r, theta, phi).
  integer, parameter :: PAIR_FIRST(10) = [1, 1, 1, 1, 2, 2, 2, 3, 3, 4]
  integer, parameter :: PAIR_SECOND(10) = [1, 2, 3, 4, 2, 3, 4, 3, 4, 4]
  complex(wp), parameter :: ii = (0._wp, 1._wp)

contains

  ! Reduced metric rows dR_ab-grad_(a C_b) of h exp(lambda t+i m phi), C_b=grad^a(h_ab-g_ab h/2).
  ! jets(:,k) of component k: value, d_r, d_theta, d_rr, d_rtheta, d_thetatheta; d_t -> lambda,
  ! d_phi -> i m. metric_gradient(a,b,c)=grad_c h_ab. The matter source is the caller's.
  ! gradient_only computes metric_gradient and status, or validates the inputs when metric_gradient is absent.
  subroutine evaluate_qnm_metric_rows(point, lambda, m_mode, jets, rows, ricci, lorenz, lorenz_gradient, &
      metric_gradient, status, gradient_only)
    type(stationary_point), intent(in) :: point
    complex(wp), intent(in) :: lambda, jets(6,10)
    integer, intent(in) :: m_mode
    complex(wp), intent(out) :: rows(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4)
    complex(wp), intent(out), optional :: metric_gradient(4,4,4)
    integer, intent(out) :: status
    logical, intent(in), optional :: gradient_only
    complex(wp) :: h(4,4), dh(4,4,4), ddh(4,4,4,4), change(4,4,4), change_gradient(4,4,4,4)
    complex(wp) :: traced(4), traced_gradient(4,4), lorenz_partial(4,4), lowered(4,4,4)
    real(wp) :: nan
    integer :: a, b, c, k
    logical :: compute_rows

    nan = ieee_value(1._wp, ieee_quiet_nan)
    rows = cmplx(nan, nan, wp); ricci = rows; lorenz = rows(:,1); lorenz_gradient = rows
    if (present(metric_gradient)) metric_gradient = cmplx(nan, nan, wp)
    status = NEUTRAL_BAD_INPUT
    if (.not. geometry_finite(point)) return
    if (.not. all(ieee_is_finite([real(lambda,wp), aimag(lambda)]))) return
    if (.not. all(ieee_is_finite(real(jets,wp))) .or. .not. all(ieee_is_finite(aimag(jets)))) return
    compute_rows = .true.
    if (present(gradient_only)) compute_rows = .not. gradient_only
    if (.not. compute_rows .and. .not. present(metric_gradient)) then
      status = NEUTRAL_OK
      return
    end if
    do k = 1, 10
      a = PAIR_FIRST(k); b = PAIR_SECOND(k)
      if (compute_rows) then
        call complete_jets(lambda, m_mode, jets(:,k), h(a,b), dh(a,b,:), ddh(a,b,:,:))
        ddh(b,a,:,:) = ddh(a,b,:,:)
      else
        call complete_jets(lambda, m_mode, jets(:,k), h(a,b), dh(a,b,:))
      end if
      h(b,a) = h(a,b); dh(b,a,:) = dh(a,b,:)
    end do
    if (compute_rows) then
      call linearized_ricci(point, h, dh, ddh, ricci, change, change_gradient)
      ! C_b = g_bd g^ac dGamma^d_ac and its partial derivatives.
      do c = 1, 4
        traced(c) = sum(point%gi*change(c,:,:))
        do k = 1, 4
          traced_gradient(c,k) = sum(point%dgi(:,:,k)*change(c,:,:)+point%gi*change_gradient(c,:,:,k))
        end do
      end do
      lorenz = matmul(point%g, traced)
      do k = 1, 4
        lorenz_partial(:,k) = matmul(point%dg(:,:,k), traced)+matmul(point%g, traced_gradient(:,k))
      end do
      do a = 1, 4
        do b = 1, 4
          lorenz_gradient(a,b) = 0.5_wp*(lorenz_partial(b,a)+lorenz_partial(a,b))-sum(point%connection(:,a,b)*lorenz)
        end do
      end do
      rows = ricci-lorenz_gradient
    else
      call linearized_ricci(point, h, dh, ddh, ricci, change, connection_only=.true.)
    end if
    ! grad_c h_ab = dGamma_acb+dGamma_bca with the first index lowered.
    if (present(metric_gradient)) then
      do c = 1, 4
        lowered(:,:,c) = matmul(point%g, change(:,:,c))
      end do
      do c = 1, 4
        metric_gradient(:,:,c) = lowered(:,c,:)+transpose(lowered(:,c,:))
      end do
    end if
    status = NEUTRAL_OK
  end subroutine evaluate_qnm_metric_rows

  ! Pure-gauge perturbation h_ab = Lie_z g_ab = 2 grad_(a z_b) of z^a exp(lambda t+i m phi), from the
  ! jets of the contravariant z (same layout as the metric jets). Returns value, d_r and d_theta of
  ! the ten components only: second jets would need third background jets, which are not stored, so
  ! on this output evaluate_qnm_metric_rows gives valid lorenz and metric_gradient only.
  subroutine pure_gauge_metric(point, lambda, m_mode, vector_jets, jets, status)
    type(stationary_point), intent(in) :: point
    complex(wp), intent(in) :: lambda, vector_jets(6,4)
    integer, intent(in) :: m_mode
    complex(wp), intent(out) :: jets(3,10)
    integer, intent(out) :: status
    complex(wp) :: z(4), dz(4,4), ddz(4,4,4), value, first(2)
    real(wp) :: nan
    integer :: a, b, c, k, n

    nan = ieee_value(1._wp, ieee_quiet_nan)
    jets = cmplx(nan, nan, wp)
    status = NEUTRAL_BAD_INPUT
    if (.not. geometry_finite(point)) return
    if (.not. all(ieee_is_finite([real(lambda,wp), aimag(lambda)]))) return
    if (.not. all(ieee_is_finite(real(vector_jets,wp))) .or. .not. all(ieee_is_finite(aimag(vector_jets)))) return
    do c = 1, 4
      call complete_jets(lambda, m_mode, vector_jets(:,c), z(c), dz(c,:), ddz(c,:,:))
    end do
    do n = 1, 10
      a = PAIR_FIRST(n); b = PAIR_SECOND(n)
      value = 0._wp; first = 0._wp
      do c = 1, 4
        value = value+z(c)*point%dg(a,b,c)+point%g(c,b)*dz(c,a)+point%g(a,c)*dz(c,b)
        do k = 2, 3
          first(k-1) = first(k-1)+dz(c,k)*point%dg(a,b,c)+z(c)*point%ddg(a,b,c,k)+ &
            point%dg(c,b,k)*dz(c,a)+point%g(c,b)*ddz(c,a,k)+point%dg(a,c,k)*dz(c,b)+point%g(a,c)*ddz(c,b,k)
        end do
      end do
      jets(:,n) = [value, first]
    end do
    status = NEUTRAL_OK
  end subroutine pure_gauge_metric

  ! Value, four-gradient and Hessian of f exp(lambda t+i m phi) at t=phi=0 from its meridional jets.
  pure subroutine complete_jets(lambda, m_mode, jet, value, gradient, hessian)
    complex(wp), intent(in) :: lambda, jet(6)
    integer, intent(in) :: m_mode
    complex(wp), intent(out) :: value, gradient(4)
    complex(wp), intent(out), optional :: hessian(4,4)
    complex(wp) :: azimuth

    azimuth = ii*real(m_mode, wp)
    value = jet(1)
    gradient = [lambda*jet(1), jet(2), jet(3), azimuth*jet(1)]
    if (.not. present(hessian)) return
    hessian(2,2) = jet(4); hessian(2,3) = jet(5); hessian(3,2) = jet(5); hessian(3,3) = jet(6)
    hessian(:,1) = lambda*gradient
    hessian(1,:) = hessian(:,1)
    hessian(2:4,4) = azimuth*gradient(2:4)
    hessian(4,2:4) = hessian(2:4,4)
  end subroutine complete_jets

  logical function geometry_finite(point)
    type(stationary_point), intent(in) :: point

    geometry_finite = all(ieee_is_finite(point%g)) .and. all(ieee_is_finite(point%gi)) .and. &
      all(ieee_is_finite(point%dg)) .and. all(ieee_is_finite(point%dgi)) .and. &
      all(ieee_is_finite(point%ddg)) .and. all(ieee_is_finite(point%connection))
  end function geometry_finite
end module qnm_metric_rows_mod
