program test_neutral_energy_projection
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
  use precision_mod, only: wp
  use energy_projection_mod, only: project_energy_conservation
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_M0_DEFERRED
  use test_utils, only: assert_true, assert_near, max_or_nan, test_summary
  implicit none
  real(wp) :: e(3), p(3), cs2(3), ut(3), uphi(3), dV(3)
  real(wp) :: U(3,2), Ur(3,2), Utheta(3,2), vr(3,2), vtheta(3,2), vphi(3,2), H(3,2), tr(3,2)
  real(wp) :: expected(2,2), original(2,2), original_gram(2,2), b(2,2)
  real(wp) :: phase, compression, xi_r, xi_theta, xi_phi, sigma_ut
  real(wp), parameter :: pi = acos(-1._wp), Omega = 0.3_wp
  real(wp), allocatable :: A(:,:), gram(:,:)
  integer :: i, j, k, m, q, status

  e = [1._wp,0.8_wp,0.4_wp]
  p = e*0.2_wp
  cs2 = [0.3_wp,0.4_wp,0.5_wp]
  ut = [1.1_wp,1.2_wp,1.3_wp]
  uphi = Omega*ut
  dV = pi*[0.1_wp,0.2_wp,0.3_wp]
  U = reshape([1._wp,0.7_wp,0.2_wp,0.3_wp,0.5_wp,0.9_wp],[3,2])
  Ur = 0.2_wp + U*0.3_wp
  Utheta = 0.1_wp + U*0.4_wp
  vr = 0.2_wp - U*0.1_wp
  vtheta = 0.3_wp + U*0.2_wp
  vphi = 0.4_wp - U*0.2_wp
  H = U*0.03_wp
  tr = 0.05_wp - U*0.04_wp

  do m = 2, 5
    call project(m,Omega)
    call assert_true('projection status', status == NEUTRAL_OK)
    call assert_true('finite projection', all(ieee_is_finite(A)))
    expected = 0._wp
    ! Independent integration of real fields around phi; the phi derivative is -m*U*sin.
    do k = 1, 3
      sigma_ut = real(m,wp)*Omega*ut(k)
      do q = 0, 31
        phase = real(m*q,wp)*2._wp*pi/32._wp
        do i = 1, 2
          compression = (U(k,i)/cs2(k) + (1._wp + 1._wp/cs2(k))*H(k,i)/2._wp + tr(k,i)/2._wp)*cos(phase)
          xi_r = vr(k,i)*cos(phase)/sigma_ut
          xi_theta = vtheta(k,i)*cos(phase)/sigma_ut
          xi_phi = (vphi(k,i) - H(k,i)*uphi(k)/2._wp)*sin(phase)/sigma_ut
          do j = 1, 2
            expected(j,i) = expected(j,i) + (e(k)+p(k))*dV(k)*2._wp/32._wp * &
              (U(k,j)*cos(phase)*compression - xi_r*Ur(k,j)*cos(phase) - &
              xi_theta*Utheta(k,j)*cos(phase) + xi_phi*real(m,wp)*U(k,j)*sin(phase))
          end do
        end do
      end do
    end do
    call assert_near('direct Fourier integral', 0._wp, max_or_nan([abs(A-expected)]), 2.e-13_wp)
    call assert_true('nonsymmetry retained', abs(A(1,2)-A(2,1)) > 1.e-4_wp)
  end do
  original = A
  original_gram = gram
  b = reshape([2._wp,0._wp,1._wp,3._wp],[2,2])
  U = matmul(U,b); Ur = matmul(Ur,b); Utheta = matmul(Utheta,b)
  vr = matmul(vr,b); vtheta = matmul(vtheta,b); vphi = matmul(vphi,b)
  H = matmul(H,b); tr = matmul(tr,b)
  call project(5,Omega)
  call assert_true('changed basis status', status == NEUTRAL_OK)
  call assert_near('both matrix indices transform', 0._wp, max_or_nan([abs(A-matmul(transpose(b),matmul(original,b)))]), 2.e-13_wp)
  call assert_near('physical Gram transforms', 0._wp, max_or_nan([abs(gram-matmul(transpose(b),matmul(original_gram,b)))]), 2.e-13_wp)
  call project(0,Omega)
  call assert_true('m=0 deferred', status == NEUTRAL_M0_DEFERRED .and. .not. allocated(A))
  call project(2,0._wp)
  call assert_true('zero corotating frequency rejected', status == NEUTRAL_BAD_INPUT)
  call project(2,-Omega)
  call assert_true('negative rotation rejected', status == NEUTRAL_BAD_INPUT)
  cs2(1) = 0._wp
  call project(2,Omega)
  call assert_true('zero interior response rejected', status == NEUTRAL_BAD_INPUT)
  e(1) = 0._wp; p(1) = 0._wp
  call project(2,Omega)
  call assert_true('vacuum does not divide by zero response', status == NEUTRAL_OK .and. all(ieee_is_finite(A)))
  dV(1) = -1._wp
  call project(2,Omega)
  call assert_true('negative volume rejected', status == NEUTRAL_BAD_INPUT)
  dV(1) = 0._wp
  e(2) = ieee_value(0._wp,ieee_quiet_nan)
  call project(2,Omega)
  call assert_true('NaN background rejected', status == NEUTRAL_BAD_INPUT)
  call test_summary('test_neutral_energy_projection')

contains
  subroutine project(m_mode, rotation)
    integer, intent(in) :: m_mode
    real(wp), intent(in) :: rotation
    call project_energy_conservation(m_mode, rotation, e, p, cs2, ut, uphi, dV, &
      U, Ur, Utheta, vr, vtheta, vphi, H, tr, A, gram, status)
  end subroutine project
end program test_neutral_energy_projection
