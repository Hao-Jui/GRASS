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
  call test_summary("spectral_hub_mod")

contains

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
