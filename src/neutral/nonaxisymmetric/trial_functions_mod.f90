module trial_functions_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use toolkit_mod, only: plgndr
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_M0_DEFERRED
  implicit none
  private
  public :: make_trial_functions

contains

  subroutine make_trial_functions(m_mode, j_max, k_max, r_bar, mu, delta_U, status)
    integer, intent(in) :: m_mode, j_max, k_max
    real(wp), intent(in) :: r_bar(:), mu(:)
    real(wp), allocatable, intent(out) :: delta_U(:,:,:)
    integer, intent(out) :: status
    real(wp) :: harmonic(size(mu)), normalization
    integer :: i, j, k, n, l, degree, ios

    status = NEUTRAL_BAD_INPUT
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
  end subroutine make_trial_functions
end module trial_functions_mod
