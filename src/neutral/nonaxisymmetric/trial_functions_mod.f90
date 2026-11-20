module trial_functions_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use toolkit_mod, only: plgndr
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_M0_DEFERRED
  implicit none
  private
  public :: make_trial_functions
  character(len=*), parameter, public :: M0_TRIAL_BASIS = '# trial basis: m=0 shifted Jacobi v1'

contains

  ! With polar present and m_mode = 0, delta_U and polar return the radial and polar coordinate
  ! components (zeta^r/r_e, zeta^theta) of the regular even-parity axisymmetric displacements:
  ! (r^{2k+1} q_j(r^2) P_2k, 0) for k = 0..k_max, (0, r^{2k} q_j(r^2) P^1_2k) and the gradient leads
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
      real(wp), allocatable :: jacobi(:,:), jacobi_slope(:,:)
      real(wp) :: derivative, radial_factor

      if (min(j_max, k_max) < 0 .or. max(j_max, k_max) > huge(1)/8) return
      if (size(r_bar) == 0 .or. size(mu) == 0) return
      if (.not. all(ieee_is_finite(r_bar)) .or. .not. all(ieee_is_finite(mu))) return
      if (any(r_bar < 0._wp) .or. any(abs(mu) > 1._wp)) return
      n = (j_max+1)*(2*k_max+1)+k_max
      allocate(delta_U(size(r_bar),size(mu),n), polar(size(r_bar),size(mu),n), dr(size(r_bar),size(mu),n), &
        dt(size(r_bar),size(mu),n), zonal(size(mu),0:k_max), polar_basis(size(mu),0:k_max), &
        slope(size(mu),0:k_max), jacobi(size(r_bar),0:j_max), jacobi_slope(size(r_bar),0:j_max), stat=ios)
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
        degree = 2*k+1
        call shifted_jacobi_sequence(r_bar, real(degree,wp)+0.5_wp, jacobi, jacobi_slope)
        do j = 0, j_max
          n = n+1
          do i = 1, size(r_bar)
            radial_factor = r_bar(i)**degree*jacobi(i,j)
            derivative = degree*r_bar(i)**(degree-1)*jacobi(i,j)
            if (j > 0) derivative = derivative+4._wp*r_bar(i)**(degree+1)*jacobi_slope(i,j)
            delta_U(i,:,n) = radial_factor*zonal(:,k)
            dr(i,:,n) = derivative*zonal(:,k)
          end do
        end do
      end do
      do k = 1, k_max
        degree = 2*k
        call shifted_jacobi_sequence(r_bar, real(degree,wp)+0.5_wp, jacobi, jacobi_slope)
        do j = 0, j_max
          n = n+1
          do i = 1, size(r_bar)
            radial_factor = r_bar(i)**degree*jacobi(i,j)
            polar(i,:,n) = radial_factor*polar_basis(:,k)
            dt(i,:,n) = radial_factor*slope(:,k)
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

  ! With z = 2*r^2-1, return the shifted P_j^(0,beta) and dP_j/dz in the same recurrence.
  ! If the radial prefactor is r^p, beta=p+1/2 and the squared norm in r^2 dr is 1/[2(2j+beta+1)].
  pure subroutine shifted_jacobi_sequence(r, beta, p, dp)
    real(wp), intent(in) :: r(:), beta
    real(wp), intent(out) :: p(:,0:), dp(:,0:)
    real(wp) :: z(size(r)), factor(size(r)), order, two_order, denominator, a, b, c, norm
    integer :: j, j_max

    j_max = ubound(p,2)
    p(:,0) = 1._wp; dp(:,0) = 0._wp
    if (j_max > 0) then
      z = 2._wp*r**2-1._wp
      p(:,1) = 0.5_wp*((beta+2._wp)*z-beta)
      dp(:,1) = 0.5_wp*(beta+2._wp)
    end if
    do j = 2, j_max
      order = real(j,wp)
      two_order = 2._wp*order+beta
      denominator = 2._wp*order*(order+beta)*(two_order-2._wp)
      a = (two_order-1._wp)*two_order*(two_order-2._wp)/denominator
      b = -(two_order-1._wp)*beta**2/denominator
      c = 2._wp*(order-1._wp)*(order+beta-1._wp)*two_order/denominator
      factor = a*z+b
      p(:,j) = factor*p(:,j-1)-c*p(:,j-2)
      dp(:,j) = a*p(:,j-1)+factor*dp(:,j-1)-c*dp(:,j-2)
    end do
    do j = 0, j_max
      norm = sqrt(2._wp*(2._wp*j+beta+1._wp))
      p(:,j) = norm*p(:,j)
      dp(:,j) = norm*dp(:,j)
    end do
  end subroutine shifted_jacobi_sequence
end module trial_functions_mod
