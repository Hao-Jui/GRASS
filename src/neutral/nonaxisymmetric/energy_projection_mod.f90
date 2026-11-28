module energy_projection_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_M0_DEFERRED
  implicit none
  private
  public :: project_energy_conservation

contains

  subroutine project_energy_conservation(m_mode, Omega, energy, pressure, dp_de, &
                                        ut, uphi, dV, delta_U, dU_dr, dU_dtheta, &
                                        delta_ur, delta_utheta, delta_uphi, &
                                        h_uu, h_trace, A, gram, status)
    integer, intent(in) :: m_mode
    real(wp), intent(in) :: Omega, energy(:), pressure(:), dp_de(:), ut(:), uphi(:), dV(:)
    real(wp), intent(in) :: delta_U(:,:), dU_dr(:,:), dU_dtheta(:,:)
    real(wp), intent(in) :: delta_ur(:,:), delta_utheta(:,:), delta_uphi(:,:)
    real(wp), intent(in) :: h_uu(:,:), h_trace(:,:)
    real(wp), allocatable, intent(out) :: A(:,:), gram(:,:)
    integer, intent(out) :: status
    real(wp) :: weight, inv_cs2, sigma_ut, compression, azimuth, source
    real(wp) :: weighted_U(size(delta_U,2))
    integer :: i, j, k, nr, n, ios

    status = NEUTRAL_BAD_INPUT
    if (m_mode == 0) then
      status = NEUTRAL_M0_DEFERRED
      return
    end if
    if (m_mode < 2 .or. m_mode > 5) return
    if (.not. ieee_is_finite(Omega)) return
    if (Omega <= 0._wp) return
    nr = size(energy)
    n = size(delta_U,2)
    if (nr == 0 .or. n == 0 .or. size(delta_U,1) /= nr) return
    if (size(pressure) /= nr .or. size(dp_de) /= nr .or. size(ut) /= nr) return
    if (size(uphi) /= nr .or. size(dV) /= nr) return
    if (any(shape(dU_dr) /= shape(delta_U))) return
    if (any(shape(dU_dtheta) /= shape(delta_U))) return
    if (any(shape(delta_ur) /= shape(delta_U))) return
    if (any(shape(delta_utheta) /= shape(delta_U))) return
    if (any(shape(delta_uphi) /= shape(delta_U))) return
    if (any(shape(h_uu) /= shape(delta_U)) .or. any(shape(h_trace) /= shape(delta_U))) return
    if (.not. all(ieee_is_finite(energy)) .or. .not. all(ieee_is_finite(pressure))) return
    if (.not. all(ieee_is_finite(dp_de)) .or. .not. all(ieee_is_finite(ut))) return
    if (.not. all(ieee_is_finite(uphi)) .or. .not. all(ieee_is_finite(dV))) return
    if (.not. all(ieee_is_finite(delta_U)) .or. .not. all(ieee_is_finite(dU_dr))) return
    if (.not. all(ieee_is_finite(dU_dtheta)) .or. .not. all(ieee_is_finite(delta_ur))) return
    if (.not. all(ieee_is_finite(delta_utheta)) .or. .not. all(ieee_is_finite(delta_uphi))) return
    if (.not. all(ieee_is_finite(h_uu)) .or. .not. all(ieee_is_finite(h_trace))) return
    if (any(energy < 0._wp) .or. any(pressure < 0._wp) .or. any(dV < 0._wp)) return
    if (any(ut <= 0._wp)) return
    if (.not. any((energy > 0._wp .or. pressure > 0._wp) .and. dV > 0._wp)) return
    do k = 1, nr
      if (energy(k) + pressure(k) == 0._wp .or. dV(k) == 0._wp) cycle
      if (dp_de(k) <= 0._wp) return
      sigma_ut = real(m_mode,wp)*Omega*ut(k)
      if (.not. ieee_is_finite(sigma_ut) .or. sigma_ut <= tiny(1._wp)) return
    end do

    allocate(A(n,n), gram(n,n), stat=ios)
    if (ios /= 0) return
    A = 0._wp
    gram = 0._wp
    ! SF C33: U*cos(m*phi), du^r=-delta_ur*sin(m*phi), similarly du^theta.
    ! du^phi=delta_uphi*cos(m*phi); radial/theta derivatives are coordinate ones.
    ! dV contains quadrature/Jacobian, pi from azimuth and equatorial reflection.
    do k = 1, nr
      weight = (energy(k) + pressure(k))*dV(k)
      if (weight == 0._wp) cycle
      inv_cs2 = 1._wp/dp_de(k)
      sigma_ut = real(m_mode,wp)*Omega*ut(k)
      weighted_U = weight*delta_U(k,:)
      do i = 1, n
        compression = delta_U(k,i)*inv_cs2 + &
          0.5_wp*((1._wp + inv_cs2)*h_uu(k,i) + h_trace(k,i))
        azimuth = real(m_mode,wp)*(delta_uphi(k,i) - 0.5_wp*h_uu(k,i)*uphi(k))/sigma_ut
        source = compression+azimuth
        do j = 1, n
          A(j,i) = A(j,i) + weight*(delta_U(k,j)*source - &
            (delta_ur(k,i)*dU_dr(k,j) + delta_utheta(k,i)*dU_dtheta(k,j))/sigma_ut)
          gram(j,i) = gram(j,i) + weighted_U(j)*delta_U(k,i)
        end do
      end do
    end do
    if (.not. all(ieee_is_finite(A)) .or. .not. all(ieee_is_finite(gram))) then
      deallocate(A, gram)
      return
    end if
    status = NEUTRAL_OK
  end subroutine project_energy_conservation
end module energy_projection_mod
