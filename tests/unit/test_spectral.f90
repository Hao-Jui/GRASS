program test_spectral
  use precision_mod, only: wp
  use test_utils
  use spectral_hub_mod
  use toolkit_mod, only: gama_projection_weights
  implicit none

  integer, parameter :: NGL = 4, NLOB = 5
  real(wp) :: x_gl(NGL), w_gl(NGL)
  real(wp) :: x_lob(NLOB), w_lob(NLOB)
  real(wp) :: wsum, integral
  real(wp), parameter :: tol_sum  = 1.0e-14_wp
  real(wp), parameter :: tol_int  = 1.0e-13_wp
  real(wp), parameter :: tol_endp = 1.0e-14_wp
  integer :: i

  ! -----------------------------------------------------------------
  ! Test 1: Gauss-Legendre weights sum to 1 on [0,1]
  ! The module maps GL points from [-1,1] to [0,1] and halves weights.
  ! -----------------------------------------------------------------
  call gauss_legendre(NGL, x_gl, w_gl)
  wsum = sum(w_gl)
  call assert_near("GL weights sum = 1", 1.0_wp, wsum, tol_sum)

  ! -----------------------------------------------------------------
  ! Test 2: 4-point GL integrates x^7 exactly on [0,1]
  ! A 4-point rule is exact for polynomials up to degree 2*4-1 = 7.
  ! integral_0^1 x^7 dx = 1/8
  ! Since GL points are on [0,1] and weights sum to 1, we compute:
  !   sum_i w_i * f(x_i)
  ! -----------------------------------------------------------------
  integral = 0.0_wp
  do i = 1, NGL
    integral = integral + w_gl(i) * x_gl(i)**7
  end do
  call assert_near("GL 4-pt exactness x^7 = 1/8", 0.125_wp, integral, tol_int)

  ! -----------------------------------------------------------------
  ! Test 3: Gauss-Lobatto endpoints are 0 and 1 on [0,1]
  ! -----------------------------------------------------------------
  call gauss_lobatto(NLOB, x_lob, w_lob)
  call assert_near("Lobatto left endpoint = 0", 0.0_wp, x_lob(1),    tol_endp)
  call assert_near("Lobatto right endpoint = 1", 1.0_wp, x_lob(NLOB), tol_endp)

  ! -----------------------------------------------------------------
  ! Test 4: Gauss-Lobatto weights sum to 1 on [0,1]
  ! -----------------------------------------------------------------
  wsum = sum(w_lob)
  call assert_near("Lobatto weights sum = 1", 1.0_wp, wsum, tol_sum)

  call check_gama_weights()
  call check_psi_weights()
  call check_power_rule()
  call test_summary("spectral_hub_mod")

contains

  ! gauss_power_rule: positive weights, increasing nodes inside (0,1) and the moments int_0^1 t**k (1-f t)**alpha dt,
  ! k = 0..2n-1, against Beta(k+1,alpha+1) less the part over u = f t > f (f > 1/2) or 32-point Gauss of the smooth
  ! integrand (f <= 1/2); the rule for alpha+0.05 misses them.
  subroutine check_power_rule()
    use toolkit_mod, only: max_or_nan
    integer, parameter :: n = 4
    real(wp), parameter :: q_values(6) = [1.0_wp, 1.25_wp, 1.71_wp, 2.0_wp, 10.0_wp, 20.0_wp]
    real(wp), parameter :: f_values(5) = [1.0e-6_wp, 0.2_wp, 0.5_wp, 1.0_wp-1.0e-9_wp, 1.0_wp]
    real(wp) :: t(n), w(n), gx(32), gw(32), exact(0:2*n-1), alpha, f, remainder, beta, binomial
    real(wp) :: moment_error, wrong_gap, case_gap
    logical :: positive
    integer :: iq, jf, k, l, variant

    call gauss_legendre_refined(32, gx, gw)
    positive = .true.; moment_error = 0.0_wp; wrong_gap = huge(1.0_wp)
    do iq = 1, size(q_values)
      alpha = q_values(iq)-1.0_wp
      do jf = 1, size(f_values)
        f = f_values(jf)
        do k = 0, 2*n-1
          if (f > 0.5_wp) then
            beta = 1.0_wp/(alpha+1.0_wp)
            remainder = 0.0_wp
            binomial = 1.0_wp
            do l = 0, k
              if (l > 0) beta = beta*real(l,wp)/(alpha+1.0_wp+real(l,wp))
              remainder = remainder+binomial*(1.0_wp-f)**(alpha+real(l+1,wp))/(alpha+real(l+1,wp))
              binomial = -binomial*real(k-l,wp)/real(l+1,wp)
            end do
            exact(k) = (beta-remainder)/f**(k+1)
          else
            exact(k) = sum(gw*gx**k*(1.0_wp-f*gx)**alpha)
          end if
        end do
        do variant = 1, 2
          call gauss_power_rule(n, f, alpha+merge(0.0_wp, 0.05_wp, variant == 1), t, w)
          case_gap = 0.0_wp
          do k = 0, 2*n-1
            case_gap = max_or_nan([case_gap, abs(sum(w*t**k)-exact(k))/exact(k)])
          end do
          if (variant == 1) then
            positive = positive .and. all(w > 0.0_wp) .and. all(t > 0.0_wp) .and. all(t < 1.0_wp) .and. &
              all(t(2:) > t(:n-1))
            moment_error = max_or_nan([moment_error, case_gap])
          else
            wrong_gap = min(wrong_gap, case_gap)
          end if
        end do
      end do
    end do
    write(*,'(A,2ES12.4)') 'POWER_RULE moment error, smallest wrong-alpha gap ', moment_error, wrong_gap
    call assert_true("power rule: positive weights, increasing nodes inside (0,1)", positive)
    call assert_true("power rule: moments k < 2n within 1e-12", moment_error <= 1.0e-12_wp)
    call assert_true("power rule: a wrong alpha misses the moments", wrong_gap > 1.0e-9_wp)
  end subroutine check_power_rule

  subroutine check_gama_weights()
    use para_mod, only: LMAX
    integer, parameter :: max_nodes = 101
    integer, parameter :: ladder(4) = [41,61,81,max_nodes]
    real(wp), parameter :: pi = acos(-1.0_wp)
    real(wp) :: x(max_nodes), w(max_nodes), weights(max_nodes,LMAX), power(max_nodes)
    real(wp) :: beta(0:max_nodes-1), cos_power(0:max_nodes-1), integrals(LMAX), scales(LMAX)
    real(wp) :: exact, cosine_integral, beta_error, column_error, old_error
    integer :: m, grid, k, n, family
    character(len=4) :: name

    beta(0:1) = [pi/4.0_wp, 1.0_wp/3.0_wp]
    cos_power(0:1) = [pi/2.0_wp, 1.0_wp]
    do k = 2, max_nodes-1
      beta(k) = beta(k-2) * real(k-1,wp)/real(k+2,wp)
      cos_power(k) = cos_power(k-2) * real(k-1,wp)/real(k,wp)
    end do

    do family = 1, 2
      do grid = 1, size(ladder)
        m = ladder(grid)
        if (family == 1) then
          call gauss_lobatto(m, x(:m), w(:m))
          name = 'LEG'
        else
          call chebyshev_lobatto_points(m, x(:m))
          call clenshaw_curtis_weights(m, w(:m))
          name = 'CHEB'
        end if
        call gama_projection_weights(x(:m), LMAX, weights(:m,:))
        beta_error = 0.0_wp
        column_error = 0.0_wp
        do k = 0, m-1
          power(:m) = x(:m)**k
          integrals = matmul(power(:m), weights(:m,:))
          scales = matmul(power(:m), abs(weights(:m,:)))
          beta_error = max_or_nan([beta_error, abs(integrals(1)/beta(k)-1.0_wp)])
          ! I_u = integral cos(theta)^k cos(2u*theta) dtheta on [0,pi/2].
          ! The column moment is (I_(n-1)-I_n)/2 by product to sum.
          cosine_integral = cos_power(k)
          do n = 1, LMAX
            exact = cosine_integral * real(2*n-1,wp)/real(k+2*n,wp)
            column_error = max_or_nan([column_error, abs(integrals(n)-exact)/scales(n)])
            cosine_integral = cosine_integral * real(k-2*(n-1),wp)/real(k+2*n,wp)
          end do
        end do
        old_error = abs(dot_product(w(:m), sqrt(1.0_wp-x(:m)**2))/beta(0)-1.0_wp)
        write(*,'(A,1X,A,I5,3ES15.6)') 'GAMA_MOMENTS', trim(name), m, beta_error, column_error, old_error
        call assert_true('gama column 1 Beta moments', beta_error <= tol_sum)
        call assert_true('gama all columns closed-form moments', column_error <= tol_sum)
        call assert_true('plain angular weights fail gama constant moment', old_error > tol_sum)
      end do
    end do
  end subroutine check_gama_weights

  ! I_n(k) = integral cos(theta)^k cos(2n theta) dtheta on [0,pi/2], by recurrence from the Wallis integral.
  subroutine check_psi_weights()
    use para_mod, only: LMAX
    integer, parameter :: max_nodes = 81
    integer, parameter :: ladder(2) = [41,max_nodes]
    real(wp) :: x(max_nodes), w(max_nodes), weights(max_nodes,LMAX+1), integrals(LMAX+1), scales(LMAX+1)
    real(wp) :: cosine_integral, wallis(0:max_nodes-1), error
    integer :: m, grid, family, j, k, n, degree

    wallis(0:1) = [acos(-1.0_wp)/2.0_wp, 1.0_wp]
    do k = 2, max_nodes-1
      wallis(k) = wallis(k-2) * real(k-1,wp)/real(k,wp)
    end do
    do family = 1, 3
      do grid = 1, size(ladder)
        m = ladder(grid)
        degree = m-1
        select case (family)
        case (1)
          call gauss_lobatto(m, x(:m), w(:m))
          call gama_projection_weights(x(:m), LMAX+1, weights(:m,:), cosine=.true.)
        case (2)
          call chebyshev_lobatto_points(m, x(:m))
          call gama_projection_weights(x(:m), LMAX+1, weights(:m,:), cosine=.true.)
        case (3)
          x(:m) = [(real(j,wp)/real(m-1,wp), j=0, m-1)]
          call gama_projection_weights(x(:m), LMAX+1, weights(:m,:), cosine=.true., stencil=4)
          degree = 3 ! the local cubic
        end select
        error = 0.0_wp
        do k = 0, degree
          integrals = matmul(x(:m)**k, weights(:m,:))
          scales = matmul(x(:m)**k, abs(weights(:m,:)))
          cosine_integral = wallis(k)
          do n = 1, LMAX+1
            error = max_or_nan([error, abs(integrals(n)-cosine_integral)/scales(n)])
            cosine_integral = cosine_integral * real(k-2*(n-1),wp)/real(k+2*n,wp)
          end do
        end do
        write(*,'(A,2I5,ES15.6)') 'PSI_MOMENTS', family, m, error
        call assert_true('psi cosine product weights', error <= tol_int)
      end do
    end do
  end subroutine check_psi_weights
end program test_spectral
