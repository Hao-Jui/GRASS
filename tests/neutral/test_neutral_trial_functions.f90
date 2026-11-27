program test_neutral_trial_functions
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite
  use precision_mod, only: wp, real128
  use spectral_hub_mod, only: gauss_legendre
  use toolkit_mod, only: plgndr
  use trial_functions_mod, only: make_trial_functions, orthonormal_trial_basis
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_M0_DEFERRED, NEUTRAL_DEGENERATE
  use test_utils, only: assert_true, assert_near, max_or_nan, test_summary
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
    ! q_0 = sqrt(2 beta+2), q_1(t) = sqrt(2 beta+6)((beta+2)t-(beta+1)), beta = m+1/2 (k = 0) and m+5/2 (k = 1).
    do j = 1, 5
      do i = 1, 3
        seed = r(i)**m * (1._wp - mu(j)**2)**(0.5_wp*real(m,wp))
        call assert_near('sectoral seed', sqrt(real(2*m+3,wp))*seed, delta_U(i,j,1), 1.e-13_wp)
        expected = sqrt(real(2*m+7,wp))*((m+2.5_wp)*r(i)**2-(m+1.5_wp))*seed
        call assert_near('radial extension', expected, delta_U(i,j,2), 1.e-13_wp)
        expected = sqrt(real(2*m+7,wp))*seed*r(i)**2 * real(2*m+1,wp)/2._wp * (real(2*m+3,wp)*mu(j)**2 - 1._wp)
        call assert_near('angular extension', expected, delta_U(i,j,3), 1.e-13_wp)
      end do
    end do
    call assert_true('regular centre', all(delta_U(1,:,:) == 0._wp))
    call assert_true('regular axes', all(delta_U(:,[1,5],:) == 0._wp))
    call assert_true('even equatorial parity', all(delta_U(:,2,:) == delta_U(:,4,:)))
  end do
  call make_trial_functions(2, 0, 0, r(3:3), mu(3:3), delta_U, status)
  call assert_true('scalar grid', status == NEUTRAL_OK .and. size(delta_U) == 1)
  call assert_near('normalised equatorial seed', sqrt(7._wp), delta_U(1,1,1), 1.e-14_wp)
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
  call check_scalar_trials()
  call report_finite_range()
  call check_orthonormal_basis()
  call test_summary('test_neutral_trial_functions')

contains

  ! Shared change of trial basis on monomials x^(c-1), c = 1..10, under the weight x^2 on [0,1] (Gram condition
  ! ~1e13): orthonormal samples, inverse, exact reconstruction, the nested span of the non-prefix leading columns
  ! (a whole-matrix SVD must lose it), the condition by both routes, and the refusals.
  subroutine check_orthonormal_basis()
    integer, parameter :: n_nodes = 40, n = 10, leading(5) = [1, 2, 3, 5, 7], others(5) = [4, 6, 8, 9, 10]
    real(wp) :: x(n_nodes), w(n_nodes), samples(n_nodes,n), a(n_nodes,n), y(n_nodes,n), identity(n,n)
    real(wp) :: span_error, plain_span_error, condition, plain_condition
    real(wp), allocatable :: transform(:,:), inverse(:,:), gram(:,:), plain(:,:)
    integer :: c

    call gauss_legendre(n_nodes, x, w)
    w = w*x**2
    samples = reshape([((x(i)**(c-1), i = 1, n_nodes), c = 1, n)], [n_nodes, n])
    a = spread(sqrt(w), 2, n)*samples
    identity = 0._wp
    do c = 1, n
      identity(c,c) = 1._wp
    end do
    call orthonormal_trial_basis(samples, w, transform, status, inverse, condition, gram, leading)
    call assert_true('nested basis accepted', status == NEUTRAL_OK)
    if (status /= NEUTRAL_OK) return
    y = matmul(a, transform)
    span_error = maxval(abs(a(:,leading)-matmul(y(:,leading), matmul(transpose(y(:,leading)), a(:,leading)))))/ &
      maxval(abs(a))
    call orthonormal_trial_basis(samples, w, plain, status, condition=plain_condition)
    call assert_true('whole basis accepted', status == NEUTRAL_OK)
    if (status /= NEUTRAL_OK) return
    y = matmul(a, plain)
    plain_span_error = maxval(abs(a(:,leading)-matmul(y(:,leading), matmul(transpose(y(:,leading)), a(:,leading)))))/ &
      maxval(abs(a))
    write(*,'(A,ES10.3,A,2ES10.3,A,ES10.3,A,2ES10.3)') 'ORTHONORMAL_BASIS condition ', condition, &
      '  span error nested, whole ', span_error, plain_span_error, '  gram defect ', maxval(abs(gram-identity)), &
      '  inverse, reconstruction ', maxval(abs(matmul(inverse, transform)-identity)), &
      maxval(abs(matmul(matmul(a, transform), inverse)-a))/maxval(abs(a))
    call assert_true('Gram condition beyond 1e12', condition > 1.e12_wp)
    call assert_near('condition by the nested and whole routes', condition/plain_condition, 1._wp, 1.e-6_wp)
    call assert_true('orthonormal samples', maxval(abs(gram-identity)) <= 1.e-8_wp)
    call assert_true('inverse of the transform', maxval(abs(matmul(inverse, transform)-identity)) <= 1.e-8_wp)
    call assert_true('samples reconstructed', maxval(abs(matmul(matmul(a, transform), inverse)-a)) <= &
      1.e-12_wp*maxval(abs(a)))
    call assert_true('others never enter the leading columns', all(transform(others,leading) == 0._wp))
    call assert_true('leading columns keep their span', span_error <= 1.e-8_wp)
    call assert_true('a whole-matrix basis loses the leading span', plain_span_error > 1.e-2_wp)
    samples(:,4) = samples(:,2)
    call orthonormal_trial_basis(samples, w, transform, status, condition=condition)
    call assert_true('dependent columns keep every direction, condition beyond the cutoff', status == NEUTRAL_OK .and. &
      size(transform,2) == n .and. condition > 1.e28_wp)
    call orthonormal_trial_basis(samples, w, transform, status, rank_tolerance=1.e-12_wp)
    call assert_true('rank tolerance drops the dependent direction', status == NEUTRAL_OK .and. size(transform,2) == n-1)
    samples(:,4) = x**3
    call orthonormal_trial_basis(samples, 0._wp*w, transform, status)
    call assert_true('zero samples refused, transform empty', status == NEUTRAL_DEGENERATE .and. size(transform,2) == 0)
    call orthonormal_trial_basis(samples, [-w(1), w(2:)], transform, status)
    call assert_true('negative weight refused', status == NEUTRAL_BAD_INPUT .and. size(transform,2) == 0)
    call orthonormal_trial_basis(samples, w, transform, status, leading=[1, 1])
    call assert_true('repeated leading column refused', status == NEUTRAL_BAD_INPUT)
    call orthonormal_trial_basis(samples, w, transform, status, leading=[n+1])
    call assert_true('leading column out of range refused', status == NEUTRAL_BAD_INPUT)
    call orthonormal_trial_basis(samples(:0,:), w(:0), transform, status)
    call assert_true('empty samples refused', status == NEUTRAL_BAD_INPUT)
    samples(1,1) = ieee_value(1._wp, ieee_quiet_nan)
    call orthonormal_trial_basis(samples, w, transform, status)
    call assert_true('non-finite sample refused', status == NEUTRAL_BAD_INPUT)
  end subroutine check_orthonormal_basis

  ! m = 2..5: each k family r^(m+2k) q_j(r^2) P^m_(m+2k) spans the monomials r^(m+2k+2j) P^m_(m+2k) both ways,
  ! with unit flat radial norm, and stays finite at r = 4 (the potential caller's cap) with orders (16,16).
  subroutine check_scalar_trials()
    integer, parameter :: j_max = 16, k_max = 3, n_radial = 48, block_size = j_max+1
    real(wp) :: radius(n_radial), weights(n_radial), angular(5), harmonics(5), span_error(2), gram_error
    real(wp), allocatable :: values(:,:,:)
    integer :: k, angle

    call gauss_legendre(n_radial, radius, weights)
    angular = cos([0.4_wp, 0.8_wp, 1.3_wp, 1.8_wp, 2.5_wp])
    span_error = 0._wp; gram_error = 0._wp
    do m = 2, 5
      call make_trial_functions(m, j_max, k_max, radius, angular, values, status)
      call assert_true('scalar trials accepted', status == NEUTRAL_OK)
      if (status /= NEUTRAL_OK) cycle
      do k = 0, k_max
        harmonics = [(plgndr(m+2*k,m,angular(angle))/plgndr(m,m,0._wp), angle=1,5)]
        call check_family(values(:,:,k*block_size+1:(k+1)*block_size), radius, weights, harmonics, m+2*k, &
          span_error, gram_error)
      end do
      call make_trial_functions(m, 16, 16, [0._wp,4._wp], [-1._wp,0._wp,1._wp], values, status)
      call assert_true('scalar trials finite at r=4 with orders (16,16)', status == NEUTRAL_OK)
      if (status == NEUTRAL_OK) call assert_true('scalar trials finite values', all(ieee_is_finite(values)))
    end do
    write(*,'(A,3ES14.6)') 'SCALAR_BASIS span errors (both ways), flat Gram error ', span_error, gram_error
    call assert_true('each scalar trial lies in the monomial span', span_error(1) <= 1.e-12_wp)
    call assert_true('each scalar monomial lies in the trial span', span_error(2) <= 1.e-12_wp)
    call assert_true('scalar radial factors orthonormal under flat volume weight', gram_error <= 1.e-12_wp)
  end subroutine check_scalar_trials

  ! Reported only. At the last stationary grid node r_bar = SMAX/(1-SMAX) (SMAX = 1-1e-9, uncapped callers
  ! stationary_f_mode_mod and axisymmetric_neutral_mod) and the 20 angular nodes of MDIV = 41: the largest D with
  ! every (j_max, k_max) split finite, D = m+2(j_max+k_max) (m = 0: 2(j_max+k_max)+1), for monomials (values;
  ! m = 0 radial family) and the Jacobi trials (m = 0 with slopes), and the first split finite only in monomials.
  subroutine report_finite_range()
    real(wp) :: gx(40), gw(40), mu_grid(20), smax, r_far
    real(wp), allocatable :: values(:,:,:), zt(:,:,:), dzr(:,:,:), dzt(:,:,:)
    integer :: total, j_max, k_max, k, degree, limit(2), refused(2)
    logical :: monomial_ok, all_ok(2)

    call gauss_legendre(40, gx, gw)
    mu_grid = 2._wp*gx(21:)-1._wp
    smax = 1._wp-(1.e-1_wp)**9._wp
    r_far = smax/(1._wp-smax)
    do m = 0, 5
      if (m == 1) cycle
      limit = -1; refused = -1
      do total = 0, 32
        all_ok = .true.
        do j_max = max(0, total-16), min(16, total)
          k_max = total-j_max
          monomial_ok = .true.
          do k = 0, k_max
            if (m == 0) then
              degree = 2*(k+j_max)+1
              monomial_ok = monomial_ok .and. all(ieee_is_finite(r_far**degree*[(plgndr(2*k,0,mu_grid(i)), i=1,20)]))
            else
              degree = m+2*(k+j_max)
              monomial_ok = monomial_ok .and. all(ieee_is_finite(r_far**degree* &
                [(plgndr(m+2*k,m,mu_grid(i))/plgndr(m,m,0._wp), i=1,20)]))
            end if
          end do
          if (m == 0) then
            call make_trial_functions(0, j_max, k_max, [r_far], mu_grid, values, status, zt, dzr, dzt)
          else
            call make_trial_functions(m, j_max, k_max, [r_far], mu_grid, values, status)
          end if
          if (monomial_ok .and. status /= NEUTRAL_OK .and. refused(1) < 0) refused = [j_max, k_max]
          all_ok = all_ok .and. [monomial_ok, status == NEUTRAL_OK]
        end do
        where (all_ok .and. limit == total-1) limit = total
      end do
      write(*,'(A,ES10.3,A,I2,A,2I4,A,2I3)') 'FINITE_RANGE r_bar ', r_far, ' m ', m, ' largest D (monomial, Jacobi) ', &
        merge(2*limit+1, m+2*limit, m == 0), '  first split refused only by Jacobi (j_max, k_max) ', refused
    end do
  end subroutine report_finite_range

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
        max_or_nan([abs(polar(:,:,index)-spread(radius**(2*k-2),2,n_angular)*spread(harmonics,1,n_radial))]) < 1.e-14_wp)
      harmonics = [(plgndr(2*k,0,angular(angle)), angle=1,n_angular)]
      call assert_true('gradient lead has its original radial factor', &
        max_or_nan([abs(radial(:,:,index)-spread(2*k*radius**(2*k-1),2,n_angular)*spread(harmonics,1,n_radial))]) < 1.e-14_wp)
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
    slope_error(1) = max_or_nan([(abs(radial(:,:,index))/max(1._wp,maxval(abs(dr(:,:,index)))), index=1,size(radial,3))])
    call make_trial_functions(0, j_max, k_max, radius, cos(angles+step), radial_hi, status, polar_hi)
    call assert_true('positive polar difference accepted', status == NEUTRAL_OK)
    call make_trial_functions(0, j_max, k_max, radius, cos(angles-step), radial_lo, status, polar_lo)
    call assert_true('negative polar difference accepted', status == NEUTRAL_OK)
    if (.not. allocated(polar_hi) .or. .not. allocated(polar_lo)) return
    polar = (polar_hi-polar_lo)/(2*step)-dt
    slope_error(2) = max_or_nan([(abs(polar(:,:,index))/max(1._wp,maxval(abs(dt(:,:,index)))), index=1,size(polar,3))])
    write(*,'(A,2ES14.6)') 'DISPLACEMENT_BASIS centred radial and polar slope errors ', slope_error
    call assert_true('radial and polar slopes match centred differences', all(slope_error <= 1.e-7_wp))

    call make_trial_functions(0, j_max, 16, [0._wp,4._wp], [-1._wp,0._wp,1._wp], radial, status, polar, dr, dt)
    call assert_true('centre, axes and r=4 accepted at maximum order', status == NEUTRAL_OK)
    if (status == NEUTRAL_OK) then
      call assert_true('extreme-grid trials and slopes finite', all(ieee_is_finite(radial)) .and. &
        all(ieee_is_finite(polar)) .and. all(ieee_is_finite(dr)) .and. all(ieee_is_finite(dt)))
      call assert_true('radial centre derivative retains its regular limit', max_or_nan([abs(dr(1,:,1)-sqrt(5._wp))]) < 1.e-14_wp)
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
    span_error(1) = max_or_nan([span_error(1), &
      (real(abs(jacobi(:,order)-new_from_old(:,order))/maxval(abs(jacobi(:,order))),wp), order=1,n)])
    span_error(2) = max_or_nan([span_error(2), &
      (real(abs(monomials(:,order)-old_from_new(:,order))/maxval(abs(monomials(:,order))),wp), order=1,n)])

    angle = maxloc(abs(harmonics),dim=1)
    factors = values(:,angle,:)/harmonics(angle)
    gram = matmul(transpose(factors),factors*spread(weights*radius**2,2,n))
    do order = 1, n
      gram(order,order) = gram(order,order)-1._wp
    end do
    gram_error = max_or_nan([gram_error,abs(gram)])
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
