program test_neutral_trial_functions
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite
  use precision_mod, only: wp, real128
  use spectral_hub_mod, only: gauss_legendre
  use toolkit_mod, only: plgndr
  use trial_functions_mod, only: make_trial_functions
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_M0_DEFERRED
  use test_utils, only: assert_true, assert_near, test_summary
  implicit none
  real(wp) :: r(3), mu(5), seed, expected
  real(wp), allocatable :: delta_U(:,:,:)
  integer :: m, i, j, status

  r = [0._wp,0.5_wp,1._wp]
  mu = [-1._wp,-0.5_wp,0._wp,0.5_wp,1._wp]
  do m = 2, 5
    call make_trial_functions(m, 1, 1, r, mu, delta_U, status)
    call assert_true('trial status', status == NEUTRAL_OK)
    call assert_true('trial shape', all(shape(delta_U) == [3,5,4]))
    call assert_true('finite trial functions', all(ieee_is_finite(delta_U)))
    do j = 1, 5
      do i = 1, 3
        seed = r(i)**m * (1._wp - mu(j)**2)**(0.5_wp*real(m,wp))
        call assert_near('sectoral seed', seed, delta_U(i,j,1), 1.e-13_wp)
        call assert_near('radial extension', seed*r(i)**2, delta_U(i,j,2), 1.e-13_wp)
        expected = seed*r(i)**2 * real(2*m+1,wp)/2._wp * (real(2*m+3,wp)*mu(j)**2 - 1._wp)
        call assert_near('angular extension', expected, delta_U(i,j,3), 1.e-13_wp)
      end do
    end do
    call assert_true('regular centre', all(delta_U(1,:,:) == 0._wp))
    call assert_true('regular axes', all(delta_U(:,[1,5],:) == 0._wp))
    call assert_true('even equatorial parity', all(delta_U(:,2,:) == delta_U(:,4,:)))
  end do
  call make_trial_functions(2, 0, 0, r(3:3), mu(3:3), delta_U, status)
  call assert_true('scalar grid', status == NEUTRAL_OK .and. size(delta_U) == 1)
  call assert_near('unit equatorial seed', 1._wp, delta_U(1,1,1), 1.e-14_wp)
  call make_trial_functions(0, 0, 0, r, mu, delta_U, status)
  call assert_true('m=0 deferred and stale output cleared', status == NEUTRAL_M0_DEFERRED .and. .not. allocated(delta_U))
  call make_trial_functions(1, 0, 0, r, mu, delta_U, status)
  call assert_true('unsupported branch', status == NEUTRAL_BAD_INPUT)
  call make_trial_functions(2, -1, 0, r, mu, delta_U, status)
  call assert_true('negative trial order', status == NEUTRAL_BAD_INPUT)
  call make_trial_functions(2, huge(1), 0, r, mu, delta_U, status)
  call assert_true('trial count overflow', status == NEUTRAL_BAD_INPUT)
  call make_trial_functions(2, 0, 0, r(:0), mu, delta_U, status)
  call assert_true('empty radial grid', status == NEUTRAL_BAD_INPUT)
  call make_trial_functions(2, 0, 0, r, mu(:0), delta_U, status)
  call assert_true('empty angular grid', status == NEUTRAL_BAD_INPUT)
  r(1) = -1._wp
  call make_trial_functions(2, 0, 0, r, mu, delta_U, status)
  call assert_true('negative radius', status == NEUTRAL_BAD_INPUT)
  r(1) = ieee_value(0._wp,ieee_quiet_nan)
  call make_trial_functions(2, 0, 0, r, mu, delta_U, status)
  call assert_true('NaN radius', status == NEUTRAL_BAD_INPUT)
  r(1) = ieee_value(0._wp,ieee_positive_inf)
  call make_trial_functions(2, 0, 0, r, mu, delta_U, status)
  call assert_true('infinite radius', status == NEUTRAL_BAD_INPUT)
  r(1) = 0._wp
  mu(1) = -1._wp - 1.e-12_wp
  call make_trial_functions(2, 0, 0, r, mu, delta_U, status)
  call assert_true('outside angular domain', status == NEUTRAL_BAD_INPUT)
  call check_displacement_trials()
  call test_summary('test_neutral_trial_functions')

contains

  subroutine check_displacement_trials()
    integer, parameter :: j_max = 16, k_max = 3, n_radial = 48, n_angular = 5, block_size = j_max+1
    integer, parameter :: n_trials = block_size*(2*k_max+1)+k_max
    real(wp), parameter :: step = 1.e-6_wp
    real(wp) :: radius(n_radial), weights(n_radial), angles(n_angular), harmonics(n_angular), angular(n_angular)
    real(wp), allocatable :: radial(:,:,:), polar(:,:,:), dr(:,:,:), dt(:,:,:), radial_hi(:,:,:), radial_lo(:,:,:)
    real(wp), allocatable :: polar_hi(:,:,:), polar_lo(:,:,:)
    real(wp) :: span_error(2), gram_error, slope_error(2)
    integer :: k, start, power, index, angle

    call gauss_legendre(n_radial, radius, weights)
    angles = [0.4_wp, 0.8_wp, 1.3_wp, 1.8_wp, 2.5_wp]
    angular = cos(angles)
    call make_trial_functions(0, j_max, k_max, radius, angular, radial, status, polar, dr, dt)
    call assert_true('displacement trials accepted', status == NEUTRAL_OK)
    if (status /= NEUTRAL_OK) return
    call assert_true('displacement trial layout', all(shape(radial) == [n_radial,n_angular,n_trials]) .and. &
      all(shape(radial) == shape(polar)))
    span_error = 0._wp; gram_error = 0._wp
    do k = 0, k_max
      start = k*block_size+1
      power = 2*k+1
      harmonics = [(plgndr(2*k,0,angular(angle)), angle=1,n_angular)]
      call check_family(radial(:,:,start:start+j_max), radius, weights, harmonics, power, span_error, gram_error)
      call assert_true('radial family has zero polar component', all(polar(:,:,start:start+j_max) == 0._wp))
      if (k == 0) cycle
      start = (k_max+k)*block_size+1
      power = 2*k
      harmonics = [(plgndr(2*k,1,angular(angle)), angle=1,n_angular)]
      call check_family(polar(:,:,start:start+j_max), radius, weights, harmonics, power, span_error, gram_error)
      call assert_true('polar family has zero radial component', all(radial(:,:,start:start+j_max) == 0._wp))
      index = (2*k_max+1)*block_size+k
      call assert_true('gradient lead has its original polar factor', &
        maxval(abs(polar(:,:,index)-spread(radius**(2*k-2),2,n_angular)*spread(harmonics,1,n_radial))) < 1.e-14_wp)
      harmonics = [(plgndr(2*k,0,angular(angle)), angle=1,n_angular)]
      call assert_true('gradient lead has its original radial factor', &
        maxval(abs(radial(:,:,index)-spread(2*k*radius**(2*k-1),2,n_angular)*spread(harmonics,1,n_radial))) < 1.e-14_wp)
    end do
    write(*,'(A,3ES14.6)') 'DISPLACEMENT_BASIS span errors (both ways), flat Gram error ', span_error, gram_error
    call assert_true('each new trial lies in the monomial span', span_error(1) <= 1.e-12_wp)
    call assert_true('each monomial lies in the new trial span', span_error(2) <= 1.e-12_wp)
    call assert_true('radial factors orthonormal under flat volume weight', gram_error <= 1.e-12_wp)

    call make_trial_functions(0, j_max, k_max, radius+step, angular, radial_hi, status, polar_hi)
    call assert_true('positive radial difference accepted', status == NEUTRAL_OK)
    call make_trial_functions(0, j_max, k_max, radius-step, angular, radial_lo, status, polar_lo)
    call assert_true('negative radial difference accepted', status == NEUTRAL_OK)
    if (.not. allocated(radial_hi) .or. .not. allocated(radial_lo)) return
    radial = (radial_hi-radial_lo)/(2*step)-dr
    slope_error(1) = maxval(maxval(maxval(abs(radial),dim=1),dim=1)/max(1._wp,maxval(maxval(abs(dr),dim=1),dim=1)))
    call make_trial_functions(0, j_max, k_max, radius, cos(angles+step), radial_hi, status, polar_hi)
    call assert_true('positive polar difference accepted', status == NEUTRAL_OK)
    call make_trial_functions(0, j_max, k_max, radius, cos(angles-step), radial_lo, status, polar_lo)
    call assert_true('negative polar difference accepted', status == NEUTRAL_OK)
    if (.not. allocated(polar_hi) .or. .not. allocated(polar_lo)) return
    polar = (polar_hi-polar_lo)/(2*step)-dt
    slope_error(2) = maxval(maxval(maxval(abs(polar),dim=1),dim=1)/max(1._wp,maxval(maxval(abs(dt),dim=1),dim=1)))
    write(*,'(A,2ES14.6)') 'DISPLACEMENT_BASIS centred radial and polar slope errors ', slope_error
    call assert_true('radial and polar slopes match centred differences', all(slope_error <= 1.e-7_wp))

    call make_trial_functions(0, j_max, 16, [0._wp,4._wp], [-1._wp,0._wp,1._wp], radial, status, polar, dr, dt)
    call assert_true('centre, axes and r=4 accepted at maximum order', status == NEUTRAL_OK)
    if (status == NEUTRAL_OK) then
      call assert_true('extreme-grid trials and slopes finite', all(ieee_is_finite(radial)) .and. &
        all(ieee_is_finite(polar)) .and. all(ieee_is_finite(dr)) .and. all(ieee_is_finite(dt)))
      call assert_true('radial centre derivative retains its regular limit', maxval(abs(dr(1,:,1)-sqrt(5._wp))) < 1.e-14_wp)
    end if
    call make_trial_functions(0, -1, 0, radius, angular, radial, status, polar)
    call assert_true('displacement negative order refused and output cleared', status == NEUTRAL_BAD_INPUT .and. &
      .not. allocated(radial) .and. .not. allocated(polar))
    call make_trial_functions(0, 0, huge(1), radius, angular, radial, status, polar)
    call assert_true('displacement excessive order refused', status == NEUTRAL_BAD_INPUT)
    call make_trial_functions(0, 0, 0, radius(:0), angular, radial, status, polar)
    call assert_true('displacement empty radius refused', status == NEUTRAL_BAD_INPUT)
    call make_trial_functions(0, 0, 0, radius, angular(:0), radial, status, polar)
    call assert_true('displacement empty angle refused', status == NEUTRAL_BAD_INPUT)
    call make_trial_functions(0, 0, 0, [-1._wp], angular, radial, status, polar)
    call assert_true('displacement negative radius refused', status == NEUTRAL_BAD_INPUT)
    call make_trial_functions(0, 0, 0, [ieee_value(0._wp,ieee_quiet_nan)], angular, radial, status, polar)
    call assert_true('displacement NaN refused', status == NEUTRAL_BAD_INPUT)
    call make_trial_functions(0, 0, 0, radius, [ieee_value(0._wp,ieee_positive_inf)], radial, status, polar)
    call assert_true('displacement infinity refused', status == NEUTRAL_BAD_INPUT)
    call make_trial_functions(0, 0, 0, radius, [1._wp+1.e-12_wp], radial, status, polar)
    call assert_true('displacement out-of-range angle refused', status == NEUTRAL_BAD_INPUT)
  end subroutine check_displacement_trials

  subroutine check_family(values, radius, weights, harmonics, power, span_error, gram_error)
    real(wp), intent(in) :: values(:,:,:), radius(:), weights(:), harmonics(:)
    integer, intent(in) :: power
    real(wp), intent(inout) :: span_error(2), gram_error
    integer :: n, nr, na, order, row, angle
    real(real128) :: transform(0:size(values,3)-1,0:size(values,3)-1)
    real(real128) :: inverse(0:size(values,3)-1,0:size(values,3)-1)
    real(real128) :: monomials(size(radius)*size(harmonics),size(values,3)), jacobi(size(radius)*size(harmonics),size(values,3))
    real(real128) :: new_from_old(size(radius)*size(harmonics),size(values,3))
    real(real128) :: old_from_new(size(radius)*size(harmonics),size(values,3))
    real(wp) :: factors(size(radius),size(values,3)), gram(size(values,3),size(values,3))

    n = size(values,3); nr = size(radius); na = size(harmonics)
    transform = jacobi_monomial_matrix(n-1, real(power,real128)+0.5_real128)
    inverse = 0._real128
    do order = 0, n-1
      monomials(:,order+1) = reshape(spread(real(radius,real128)**(power+2*order),2,na)* &
        spread(real(harmonics,real128),1,nr), [nr*na])
      do row = order, 0, -1
        inverse(row,order) = (merge(1._real128,0._real128,row == order)- &
          dot_product(transform(row,row+1:order), inverse(row+1:order,order)))/transform(row,row)
      end do
    end do
    jacobi = reshape(real(values,real128), [nr*na,n])
    new_from_old = matmul(monomials,transform)
    old_from_new = matmul(jacobi,inverse)
    span_error(1) = max(span_error(1),real(maxval(maxval(abs(jacobi-new_from_old),dim=1)/maxval(abs(jacobi),dim=1)),wp))
    span_error(2) = max(span_error(2),real(maxval(maxval(abs(monomials-old_from_new),dim=1)/maxval(abs(monomials),dim=1)),wp))

    angle = maxloc(abs(harmonics),dim=1)
    factors = values(:,angle,:)/harmonics(angle)
    gram = matmul(transpose(factors),factors*spread(weights*radius**2,2,n))
    do order = 1, n
      gram(order,order) = gram(order,order)-1._wp
    end do
    gram_error = max(gram_error,maxval(abs(gram)))
  end subroutine check_family

  ! Columns express the normalised shifted Jacobi polynomials in monomials of r^2.
  ! The terminating hypergeometric series gives this triangular matrix independently of the three-term recurrence.
  pure function jacobi_monomial_matrix(n, beta) result(coefficients)
    integer, intent(in) :: n
    real(real128), intent(in) :: beta
    real(real128) :: coefficients(0:n,0:n), constant
    integer :: order, degree

    coefficients = 0._real128
    constant = 1._real128
    do order = 0, n
      if (order > 0) constant = -constant*(beta+order)/order
      coefficients(0,order) = constant*sqrt(2._real128*(2*order+beta+1._real128))
      do degree = 1, order
        coefficients(degree,order) = -coefficients(degree-1,order)* &
          (order-degree+1)*(order+beta+degree)/(degree*(beta+degree))
      end do
    end do
  end function jacobi_monomial_matrix
end program test_neutral_trial_functions
