module trial_functions_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use toolkit_mod, only: plgndr
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_M0_DEFERRED
  implicit none
  private
  public :: make_trial_functions

contains

  ! With polar present and m_mode = 0, delta_U and polar return the radial and polar coordinate
  ! components (zeta^r/r_e, zeta^theta) of the regular even-parity axisymmetric displacements:
  ! (r^{2(j+k)+1} P_2k, 0) for k = 0..k_max, (0, r^{2(j+k)} P^1_2k) and the gradient leads
  ! (2k r^{2k-1} P_2k, r^{2k-2} P^1_2k) for k = 1..k_max, each a smooth Cartesian vector field;
  ! radial_slope and polar_slope return d(zeta^r/r_e)/d(r/r_e) and d(zeta^theta)/d(theta).
  subroutine make_trial_functions(m_mode, j_max, k_max, r_bar, mu, delta_U, status, polar, radial_slope, &
      polar_slope)
    integer, intent(in) :: m_mode, j_max, k_max
    real(wp), intent(in) :: r_bar(:), mu(:)
    real(wp), allocatable, intent(out) :: delta_U(:,:,:)
    integer, intent(out) :: status
    real(wp), allocatable, intent(out), optional :: polar(:,:,:), radial_slope(:,:,:), polar_slope(:,:,:)
    real(wp) :: harmonic(size(mu)), normalization
    integer :: i, j, k, n, l, degree, ios

    status = NEUTRAL_BAD_INPUT
    if (m_mode == 0 .and. present(polar)) then
      call make_displacement_trials()
      return
    end if
    if (m_mode == 0) then
      status = NEUTRAL_M0_DEFERRED
      return
    end if
    if (m_mode < 2 .or. m_mode > 5) return
    if (min(j_max, k_max) < 0) return
    if (max(j_max, k_max) > (huge(1) - m_mode)/4) return
    if (j_max + 1 > huge(1)/(k_max + 1)) return
    if (size(r_bar) == 0 .or. size(mu) == 0) return
    if (.not. all(ieee_is_finite(r_bar)) .or. .not. all(ieee_is_finite(mu))) return
    if (any(r_bar < 0._wp) .or. any(abs(mu) > 1._wp)) return

    n = (j_max + 1)*(k_max + 1)
    allocate(delta_U(size(r_bar),size(mu),n), stat=ios)
    if (ios /= 0) return
    normalization = plgndr(m_mode, m_mode, 0._wp)
    n = 0
    ! SF Eq. 94; r_bar=r/r_e and a common harmonic normalization rescale columns.
    do k = 0, k_max
      l = m_mode + 2*k
      do i = 1, size(mu)
        harmonic(i) = plgndr(l, m_mode, mu(i))/normalization
      end do
      do j = 0, j_max
        degree = m_mode + 2*(j + k)
        n = n + 1
        do i = 1, size(r_bar)
          delta_U(i,:,n) = r_bar(i)**degree * harmonic
        end do
      end do
    end do
    if (.not. all(ieee_is_finite(delta_U))) then
      deallocate(delta_U)
      return
    end if
    status = NEUTRAL_OK

  contains

    subroutine make_displacement_trials()
      real(wp), allocatable :: zonal(:,:), polar_basis(:,:), slope(:,:), dr(:,:,:), dt(:,:,:)
      real(wp) :: derivative

      if (min(j_max, k_max) < 0 .or. max(j_max, k_max) > huge(1)/8) return
      if (size(r_bar) == 0 .or. size(mu) == 0) return
      if (.not. all(ieee_is_finite(r_bar)) .or. .not. all(ieee_is_finite(mu))) return
      if (any(r_bar < 0._wp) .or. any(abs(mu) > 1._wp)) return
      n = (j_max+1)*(2*k_max+1)+k_max
      allocate(delta_U(size(r_bar),size(mu),n), polar(size(r_bar),size(mu),n), dr(size(r_bar),size(mu),n), &
        dt(size(r_bar),size(mu),n), zonal(size(mu),0:k_max), polar_basis(size(mu),0:k_max), &
        slope(size(mu),0:k_max), stat=ios)
      if (ios /= 0) return
      delta_U = 0._wp; polar = 0._wp; dr = 0._wp; dt = 0._wp; polar_basis = 0._wp; slope = 0._wp
      do k = 0, k_max
        l = 2*k
        do i = 1, size(mu)
          zonal(i,k) = plgndr(l, 0, mu(i))
          if (k == 0) cycle
          polar_basis(i,k) = plgndr(l, 1, mu(i))
          ! dP^1_l/dtheta = -l(l+1) P_l + mu P_l', with P_l' = -P^1_l/sin(theta) off the axis.
          if (1._wp-mu(i)**2 > 0._wp) then
            derivative = -polar_basis(i,k)/sqrt(1._wp-mu(i)**2)
          else
            derivative = mu(i)**(l+1)*0.5_wp*real(l*(l+1),wp)
          end if
          slope(i,k) = -real(l*(l+1),wp)*zonal(i,k)+mu(i)*derivative
        end do
      end do
      n = 0
      do k = 0, k_max
        do j = 0, j_max
          n = n+1
          degree = 2*(j+k)+1
          do i = 1, size(r_bar)
            delta_U(i,:,n) = r_bar(i)**degree*zonal(:,k)
            dr(i,:,n) = degree*r_bar(i)**(degree-1)*zonal(:,k)
          end do
        end do
      end do
      do k = 1, k_max
        do j = 0, j_max
          n = n+1
          do i = 1, size(r_bar)
            polar(i,:,n) = r_bar(i)**(2*(j+k))*polar_basis(:,k)
            dt(i,:,n) = r_bar(i)**(2*(j+k))*slope(:,k)
          end do
        end do
      end do
      do k = 1, k_max
        n = n+1
        do i = 1, size(r_bar)
          delta_U(i,:,n) = 2*k*r_bar(i)**(2*k-1)*zonal(:,k)
          dr(i,:,n) = 2*k*(2*k-1)*r_bar(i)**(2*k-2)*zonal(:,k)
          polar(i,:,n) = r_bar(i)**(2*k-2)*polar_basis(:,k)
          dt(i,:,n) = r_bar(i)**(2*k-2)*slope(:,k)
        end do
      end do
      if (.not. all(ieee_is_finite(delta_U)) .or. .not. all(ieee_is_finite(polar)) .or. &
          .not. all(ieee_is_finite(dr)) .or. .not. all(ieee_is_finite(dt))) then
        deallocate(delta_U, polar)
        return
      end if
      if (present(radial_slope)) call move_alloc(dr, radial_slope)
      if (present(polar_slope)) call move_alloc(dt, polar_slope)
      status = NEUTRAL_OK
    end subroutine make_displacement_trials
  end subroutine make_trial_functions
end module trial_functions_mod
