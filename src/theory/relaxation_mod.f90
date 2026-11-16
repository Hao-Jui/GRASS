module anderson_optimized_mod
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV
  use lapack_interfaces_mod, only: dgemm, dgemv, dposv
  implicit none
contains

  subroutine anderson_accel_optimized(current_field, target_field, history_f, iter, m_hist)
    real(wp), dimension(SDIV,MDIV), intent(inout) :: current_field
    real(wp), dimension(SDIV,MDIV), intent(in)    :: target_field
    real(wp), dimension(SDIV,MDIV,m_hist), intent(inout), target :: history_f
    integer, intent(in) :: iter, m_hist

    real(wp), dimension(m_hist) :: gamma
    real(wp), dimension(m_hist, m_hist) :: F_mat
    real(wp) :: accel_field(SDIV,MDIV)
    real(wp), pointer, contiguous :: residual_vec(:), history_vec(:)
    integer :: k, i, info, idx_curr, idx, N
    real(wp), parameter :: BLEND = 0.3_wp, DAMPING = 0.3_wp
    integer, parameter :: conservative_steps = 3
    real(wp), allocatable, save :: delta(:,:)

    N = SDIV*MDIV

    ! Allocate/resize delta buffer (persists across calls, size N x m_hist)
    if (.not. allocated(delta)) then
      allocate(delta(N, m_hist))
    else if (size(delta,1) /= N .or. size(delta,2) /= m_hist) then
      deallocate(delta)
      allocate(delta(N, m_hist))
    end if

    idx_curr = modulo(iter - 1, m_hist) + 1
    history_f(:,:,idx_curr) = current_field - target_field
    residual_vec(1:N) => history_f(:,:,idx_curr)

    ! Early iterations: simple damping, but still seed valid history.
    if (iter < conservative_steps) then
      current_field = damping * current_field + (1.0_wp - damping) * target_field
      return
    end if

    ! Determine history depth
    k = min(iter - conservative_steps + 1, m_hist)

    ! Precompute delta(:,i) = residual - history_f(:,:,idx(i))
    ! Each history slice is read exactly once (vs k*(k+1)/2 times in the scalar loop)
    do i = 1, k
      idx = modulo(iter - i - 1, m_hist) + 1
      history_vec(1:N) => history_f(:,:,idx)
      delta(:,i) = residual_vec - history_vec
    end do

    ! F_mat(1:k,1:k) = delta(:,1:k)^T @ delta(:,1:k)  — all k^2 dot products in one DGEMM
    call dgemm('T', 'N', k, k, N, 1._wp, delta, N, delta, N, 0._wp, F_mat, m_hist)

    ! gamma(1:k) = delta(:,1:k)^T @ residual
    call dgemv('T', N, k, 1._wp, delta, N, residual_vec, 1, 0._wp, gamma, 1)

    call DPOSV('U', k, 1, F_mat, m_hist, gamma, m_hist, info)

    if (info == 0) then
      accel_field = target_field
      call dgemv('N', N, k, -1._wp, delta, N, gamma, 1, 1._wp, accel_field(1,1), 1)
      current_field = blend * current_field + (1.0_wp - blend) * accel_field
    else
      current_field = blend * current_field + (1.0_wp - blend) * target_field
    end if
    
  end subroutine anderson_accel_optimized

end module anderson_optimized_mod

module JFNK_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use para_mod,      only: SDIV, MDIV
  implicit none
  private

  public :: jfnk_options
  public :: jfnk_solve
  public :: apply_jacobian_fd
  public :: solve_gmres
  public :: pack_relaxation_fields
  public :: unpack_relaxation_fields
  public :: relaxation_vector_size

  ! ------------------------------------------------------------------
  type :: jfnk_options
    integer  :: gmres_restart   = 12
    integer  :: max_newton      = 8
    integer  :: max_line_search = 8
    real(wp) :: eta             = 5.e-2_wp
    real(wp) :: atol            = 1.e-10_wp
    real(wp) :: rtol            = 1.e-8_wp
    real(wp) :: fd_eps          = 1.e-7_wp
    real(wp) :: armijo_c1       = 1.e-4_wp
    real(wp) :: line_reduce     = 5.e-1_wp
    real(wp) :: min_alpha       = 1.e-4_wp
  end type jfnk_options

  abstract interface
    subroutine residual_operator(x, fx)
      import :: wp
      real(wp), intent(in)  :: x(:)
      real(wp), intent(out) :: fx(:)
    end subroutine residual_operator
    subroutine linear_operator(v, av)
      import :: wp
      real(wp), intent(in)  :: v(:)
      real(wp), intent(out) :: av(:)
    end subroutine linear_operator
  end interface

contains

  ! ------------------------------------------------------------------
  ! A field stack fields(SDIV,MDIV,k) occupies block k of the vector:
  ! x((k-1)*SDIV*MDIV+1 : k*SDIV*MDIV).
  pure integer function relaxation_vector_size(n_fields) result(n)
    integer, intent(in) :: n_fields
    n = n_fields * SDIV * MDIV
  end function relaxation_vector_size

  ! ------------------------------------------------------------------
  subroutine pack_relaxation_fields(fields, x)
    real(wp), intent(in),  contiguous :: fields(:,:,:)
    real(wp), intent(out), contiguous :: x(:)

    if (size(fields,1) /= SDIV .or. size(fields,2) /= MDIV .or. &
        size(x) /= relaxation_vector_size(size(fields,3))) &
      error stop "pack_relaxation_fields: size mismatch"
    x = reshape(fields, [size(x)])
  end subroutine pack_relaxation_fields

  ! ------------------------------------------------------------------
  subroutine unpack_relaxation_fields(x, fields)
    real(wp), intent(in),  contiguous :: x(:)
    real(wp), intent(out), contiguous :: fields(:,:,:)

    if (size(fields,1) /= SDIV .or. size(fields,2) /= MDIV .or. &
        size(x) /= relaxation_vector_size(size(fields,3))) &
      error stop "unpack_relaxation_fields: size mismatch"
    fields = reshape(x, shape(fields))
  end subroutine unpack_relaxation_fields

  ! ------------------------------------------------------------------
  subroutine jfnk_solve(x, evaluate_residual, opts, info, final_res_norm, n_newton)
    real(wp),             intent(inout) :: x(:)
    procedure(residual_operator)        :: evaluate_residual
    type(jfnk_options),  intent(in), optional :: opts
    integer,             intent(out)          :: info
    real(wp),            intent(out), optional :: final_res_norm
    integer,             intent(out), optional :: n_newton

    type(jfnk_options)  :: cfg
    real(wp), allocatable :: fx(:), step(:), x_trial(:), f_trial(:)
    real(wp) :: res0, res_norm, target_tol, alpha
    integer  :: iter, gmres_info
    logical  :: accepted

    cfg = jfnk_options()
    if (present(opts)) cfg = opts

    allocate( fx(size(x)), step(size(x)), x_trial(size(x)), f_trial(size(x)) )

    call evaluate_residual(x, fx)
    res0       = norm2(fx)
    res_norm   = res0
    target_tol = max(cfg%atol, cfg%rtol * max(1.0_wp, res0))

    info = 1  ! not converged unless proven otherwise
    do iter = 1, cfg%max_newton
      if (res_norm <= target_tol) then
        info = 0
        exit
      end if

      call gmres_jfnk_step(x, fx, evaluate_residual, cfg, step, gmres_info)
      if (gmres_info /= 0) then
        info = 2; exit
      end if

      call backtracking_update(x, fx, step, evaluate_residual, cfg, &
                              x_trial, f_trial, alpha, accepted)
      if (.not. accepted) then
        info = 3; exit
      end if

      x        = x_trial
      fx       = f_trial
      res_norm = norm2(fx)
    end do

    ! Final convergence check after last iteration
    if (info == 1 .and. res_norm <= target_tol) info = 0

    if (present(final_res_norm)) final_res_norm = res_norm
    if (present(n_newton))       n_newton = iter - 1   ! completed steps
  end subroutine jfnk_solve

  ! ------------------------------------------------------------------
  subroutine gmres_jfnk_step(x_base, f_base, evaluate_residual, cfg, step, info)
    real(wp),           intent(in),  contiguous :: x_base(:), f_base(:)
    type(jfnk_options), intent(in)              :: cfg
    real(wp),           intent(out), contiguous :: step(:)
    integer,            intent(out)             :: info
    procedure(residual_operator)                :: evaluate_residual

    integer :: n, gmres_info, iterations
    real(wp) :: beta, residual
    real(wp), allocatable :: dscale(:)

    n = size(x_base)
    beta = norm2(f_base)

    if (beta <= cfg%atol) then
      step = 0.0_wp;  info = 0;  return
    end if

    allocate(dscale(n))
    call build_block_variable_scaling(x_base, dscale)
    step = 0.0_wp
    ! One cycle of min(restart, n) Krylov vectors to the absolute tolerance max(atol, eta |f|).
    call solve_gmres(scaled_jacobian, -f_base, step, min(cfg%gmres_restart, n), 1, &
      max(cfg%atol, cfg%eta * beta), gmres_info, iterations, residual)
    if (gmres_info == 2) then
      step = 0.0_wp;  info = 1;  return
    end if
    info = 0

    ! Recover step in original (unscaled) space
    step = dscale * step

  contains

    ! Apply scaling in the FD direction only (right-preconditioning)
    subroutine scaled_jacobian(v, av)
      real(wp), intent(in)  :: v(:)
      real(wp), intent(out) :: av(:)
      call apply_jacobian_fd(x_base, f_base, dscale*v, evaluate_residual, cfg%fd_eps, av)
    end subroutine scaled_jacobian
  end subroutine gmres_jfnk_step

  ! ------------------------------------------------------------------
  ! Restarted GMRES (modified Gram-Schmidt, Givens rotations) for A x = rhs, A applied by
  ! apply_operator; x enters as the initial guess (no product is formed for x = 0).
  ! Stops when the implicit residual |rhs - A x|_2 <= tolerance (absolute). info: 0 converged,
  ! 1 not converged within max_cycles cycles of restart vectors, 2 singular triangle,
  ! 3 non-finite product. hessenberg returns the unrotated (k+1) x k matrix of the last cycle.
  subroutine solve_gmres(apply_operator, rhs, x, restart, max_cycles, tolerance, info, iterations, residual, &
      hessenberg)
    procedure(linear_operator)        :: apply_operator
    real(wp), intent(in),  contiguous :: rhs(:)
    real(wp), intent(inout), contiguous :: x(:)
    integer,  intent(in)              :: restart, max_cycles
    real(wp), intent(in)              :: tolerance
    integer,  intent(out)             :: info, iterations
    real(wp), intent(out)             :: residual
    real(wp), allocatable, intent(out), optional :: hessenberg(:,:)

    integer :: n, m, j, i, k, cycle_count
    real(wp) :: beta
    real(wp), allocatable :: v(:,:), h(:,:), raw(:,:), g(:), cs(:), sn(:), w(:), y(:)

    n = size(x)
    m = max(1, min(restart, n))
    allocate( v(n,m+1), source=0.0_wp )
    allocate( h(m+1,m), source=0.0_wp )
    allocate( raw(m+1,m), source=0.0_wp )
    allocate( g(m+1), cs(m), sn(m), w(n), y(m) )
    iterations = 0
    residual = huge(1.0_wp)
    info = 1

    cycles: do cycle_count = 1, max_cycles
      if (all(x == 0.0_wp)) then
        w = rhs
      else
        call apply_operator(x, w)
        iterations = iterations + 1
        if (.not. all(ieee_is_finite(w))) then
          info = 3;  exit cycles
        end if
        w = rhs - w
      end if
      beta = norm2(w)
      residual = beta
      if (beta <= tolerance) then
        info = 0;  exit cycles
      end if

      v = 0.0_wp;  h = 0.0_wp;  raw = 0.0_wp
      g = 0.0_wp;  cs = 0.0_wp;  sn = 0.0_wp
      v(:,1) = w / beta
      g(1)   = beta
      k      = 0

      krylov: do j = 1, m
        call apply_operator(v(:,j), w)
        iterations = iterations + 1
        if (.not. all(ieee_is_finite(w))) then
          info = 3;  exit cycles
        end if

        ! Modified Gram-Schmidt
        do i = 1, j
          h(i,j) = dot_product(w, v(:,i))
          w      = w - h(i,j) * v(:,i)
        end do

        h(j+1,j) = norm2(w)
        if (h(j+1,j) > epsilon(h(j+1,j))) v(:,j+1) = w / h(j+1,j)
        raw(1:j+1,j) = h(1:j+1,j)

        ! Apply previous Givens rotations
        do i = 1, j-1
          call apply_givens(cs(i), sn(i), h(i,j), h(i+1,j))
        end do

        ! Build and apply new Givens rotation
        call build_givens(h(j,j), h(j+1,j), cs(j), sn(j))
        call apply_givens(cs(j), sn(j), h(j,j), h(j+1,j))
        call apply_givens(cs(j), sn(j), g(j),   g(j+1))

        k        = j
        residual = abs(g(j+1))
        if (residual <= tolerance) exit krylov
      end do krylov

      y(1:k) = g(1:k)
      call solve_upper_triangular(h(1:k,1:k), y(1:k), i)
      if (i /= 0) then
        info = 2;  exit cycles
      end if
      x = x + matmul(v(:,1:k), y(1:k))
      if (present(hessenberg)) hessenberg = raw(1:k+1,1:k)
      if (residual <= tolerance) then
        info = 0;  exit cycles
      end if
    end do cycles
  end subroutine solve_gmres

  ! ------------------------------------------------------------------
  subroutine build_block_variable_scaling(x_base, dscale)
    real(wp), intent(in),  contiguous :: x_base(:)
    real(wp), intent(out), contiguous :: dscale(:)

    integer  :: n, nb
    real(wp) :: s

    n  = size(x_base)
    nb = SDIV * MDIV

    if (n /= 3*nb .and. n /= 4*nb) &
      error stop "build_block_variable_scaling: unexpected state size"

    associate( xr => x_base(     1:  nb), &
              xg => x_base(  nb+1:2*nb), &
              xw => x_base(2*nb+1:3*nb)  )
      dscale(     1:  nb) = 1.0_wp / max(1.0_wp, maxval(abs(xr)))
      dscale(  nb+1:2*nb) = 1.0_wp / max(1.0_wp, maxval(abs(xg)))
      dscale(2*nb+1:3*nb) = 1.0_wp / max(1.0_wp, maxval(abs(xw)))
    end associate

    if (n == 4*nb) then
      s = 1.0_wp / max(1.0_wp, maxval(abs(x_base(3*nb+1:4*nb))))
      dscale(3*nb+1:4*nb) = s
    end if
  end subroutine build_block_variable_scaling

  ! ------------------------------------------------------------------
  subroutine backtracking_update(x, fx, step, evaluate_residual, cfg, &
                                x_trial, f_trial, alpha, accepted)
    real(wp),           intent(in),  contiguous :: x(:), fx(:), step(:)
    type(jfnk_options), intent(in)              :: cfg
    real(wp),           intent(out), contiguous :: x_trial(:), f_trial(:)
    real(wp),           intent(out)             :: alpha
    logical,            intent(out)             :: accepted
    procedure(residual_operator)                :: evaluate_residual

    real(wp) :: phi0, phi_trial, slope0
    real(wp), allocatable :: jstep(:)
    integer  :: i

    phi0 = 0.5_wp * dot_product(fx, fx)

    allocate(jstep(size(step)))
    call apply_jacobian_fd(x, fx, step, evaluate_residual, cfg%fd_eps, jstep)
    slope0 = dot_product(fx, jstep)
    if (slope0 >= 0.0_wp) slope0 = -2.0_wp * phi0   ! ensure descent

    alpha    = 1.0_wp
    accepted = .false.

    do i = 1, cfg%max_line_search
      x_trial = x + alpha * step
      call evaluate_residual(x_trial, f_trial)
      phi_trial = 0.5_wp * dot_product(f_trial, f_trial)

      if (phi_trial <= phi0 + cfg%armijo_c1 * alpha * slope0) then
        accepted = .true.;  return
      end if

      alpha = alpha * cfg%line_reduce
      if (alpha < cfg%min_alpha) exit
    end do
  end subroutine backtracking_update

  ! ------------------------------------------------------------------
  ! Finite-difference J v, forward by default, central [R(x+h v)-R(x-h v)]/(2h) when
  ! central is true; the residual may be shorter than x. status: 0 ok,
  ! 1 non-finite x_base or v, 2 step below MIN_STEP_ULPS ulps of the state
  ! (fewer than about three digits survive), 3 non-finite residual. jv = NaN unless 0.
  subroutine apply_jacobian_fd(x_base, f_base, v, evaluate_residual, fd_eps, jv, status, central)
    real(wp), intent(in),  contiguous :: x_base(:), f_base(:), v(:)
    real(wp), intent(in)              :: fd_eps
    real(wp), intent(out), contiguous :: jv(:)
    procedure(residual_operator)      :: evaluate_residual
    integer,  intent(out), optional   :: status
    logical,  intent(in),  optional   :: central

    real(wp), parameter :: MIN_STEP_ULPS = 1.e3_wp
    real(wp), allocatable :: x_pert(:), f_pert(:), f_back(:)
    real(wp) :: eps_fd, v_norm, x_norm
    integer :: refusal
    logical :: two_sided

    refusal = 0
    v_norm = norm2(v)
    if (.not. ieee_is_finite(v_norm) .or. .not. all(ieee_is_finite(x_base))) then
      refusal = 1
    else if (v_norm <= epsilon(v_norm)) then
      jv = 0.0_wp
    else
      x_norm = norm2(x_base)
      ! Floor x_norm at 1 so the perturbation is sensible near the origin
      eps_fd = fd_eps * max(1.0_wp, x_norm) / v_norm
      if (eps_fd * maxval(abs(v)) < MIN_STEP_ULPS * epsilon(1.0_wp) * maxval(abs(x_base))) then
        refusal = 2
      else
        two_sided = .false.
        if (present(central)) two_sided = central
        allocate(x_pert(size(x_base)), f_pert(size(f_base)))
        x_pert = x_base + eps_fd * v
        call evaluate_residual(x_pert, f_pert)
        if (.not. all(ieee_is_finite(f_pert))) then
          refusal = 3
        else if (two_sided) then
          allocate(f_back(size(f_base)))
          x_pert = x_base - eps_fd * v
          call evaluate_residual(x_pert, f_back)
          if (all(ieee_is_finite(f_back))) then
            jv = (f_pert - f_back) / (2.0_wp * eps_fd)
          else
            refusal = 3
          end if
        else
          jv = (f_pert - f_base) / eps_fd
        end if
      end if
    end if
    if (refusal /= 0) jv = ieee_value(1.0_wp, ieee_quiet_nan)
    if (present(status)) status = refusal
  end subroutine apply_jacobian_fd

  ! ------------------------------------------------------------------
  subroutine solve_upper_triangular(rmat, rhs, info)
    real(wp), intent(in)    :: rmat(:,:)
    real(wp), intent(inout) :: rhs(:)
    integer,  intent(out)   :: info

    integer :: i, n
    n    = size(rhs)
    info = 0

    do i = n, 1, -1
      if (abs(rmat(i,i)) <= epsilon(rmat(i,i))) then
        info = 1;  return
      end if
      if (i < n) rhs(i) = rhs(i) - dot_product(rmat(i, i+1:n), rhs(i+1:n))
      rhs(i) = rhs(i) / rmat(i,i)
    end do
  end subroutine solve_upper_triangular

  ! ------------------------------------------------------------------
  subroutine build_givens(a, b, c, s)
    real(wp), intent(in)  :: a, b
    real(wp), intent(out) :: c, s
    real(wp) :: scale

    ! Use tiny() not epsilon(): epsilon tests relative magnitude,
    ! tiny() tests absolute underflow — correct zero guard before division
    if (abs(b) <= tiny(b)) then
      c = 1.0_wp;  s = 0.0_wp
    else if (abs(a) <= tiny(a)) then
      c = 0.0_wp;  s = 1.0_wp
    else
      scale = sqrt(a*a + b*b)
      c = a / scale
      s = b / scale
    end if
  end subroutine build_givens

  ! ------------------------------------------------------------------
  pure subroutine apply_givens(c, s, a, b)
    real(wp), intent(in)    :: c, s
    real(wp), intent(inout) :: a, b
    real(wp) :: tmp
    tmp = c*a + s*b
    b   = c*b - s*a     ! note: equivalent to -s*a + c*b
    a   = tmp
  end subroutine apply_givens

end module JFNK_mod

module aitken_mod
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV
  implicit none
  private
  public :: aitken_delta2, aitken_reset

  real(wp), allocatable, save :: aitk1_rho(:,:), aitk1_gama(:,:), aitk1_ww(:,:), aitk1_sphi(:,:)
  real(wp), allocatable, save :: aitk2_rho(:,:), aitk2_gama(:,:), aitk2_ww(:,:), aitk2_sphi(:,:)
  integer, save :: n_aitk_hist = 0

contains

  subroutine aitken_reset
    n_aitk_hist = 0
  end subroutine aitken_reset

  subroutine aitken_delta2(rho, gama, ww, sphi, prev_rho, prev_gama, prev_ww, prev_sphi, &
                          n_rho_locked, N_RHO_LOCK, has_scalar, fired)
    real(wp), intent(inout) :: rho(SDIV,MDIV), gama(SDIV,MDIV), ww(SDIV,MDIV), sphi(SDIV,MDIV)
    real(wp), intent(inout) :: prev_rho(SDIV,MDIV), prev_gama(SDIV,MDIV)
    real(wp), intent(inout) :: prev_ww(SDIV,MDIV), prev_sphi(SDIV,MDIV)
    integer,  intent(in)    :: n_rho_locked, N_RHO_LOCK
    logical,  intent(in)    :: has_scalar
    logical,  intent(out)   :: fired

    real(wp) :: denom, step_n, x_k, hist1_prev, candidate
    real(wp), parameter :: MAX_AITKEN_JUMP = 10._wp
    logical :: apply_aitken
    logical :: needs_allocation
    integer  :: s, m

    ! Allocate on first call or grid change
    if (allocated(aitk1_rho)) then
      needs_allocation = grid_changed()
    else
      needs_allocation = .true.
    end if
    if (needs_allocation) then
      if (allocated(aitk1_rho))  deallocate(aitk1_rho)
      if (allocated(aitk1_gama)) deallocate(aitk1_gama)
      if (allocated(aitk1_ww))   deallocate(aitk1_ww)
      if (allocated(aitk1_sphi)) deallocate(aitk1_sphi)
      if (allocated(aitk2_rho))  deallocate(aitk2_rho)
      if (allocated(aitk2_gama)) deallocate(aitk2_gama)
      if (allocated(aitk2_ww))   deallocate(aitk2_ww)
      if (allocated(aitk2_sphi)) deallocate(aitk2_sphi)
      allocate(aitk1_rho(SDIV,MDIV),  source=rho)
      allocate(aitk1_gama(SDIV,MDIV), source=gama)
      allocate(aitk1_ww(SDIV,MDIV),   source=ww)
      allocate(aitk1_sphi(SDIV,MDIV), source=sphi)
      allocate(aitk2_rho(SDIV,MDIV),  source=rho)
      allocate(aitk2_gama(SDIV,MDIV), source=gama)
      allocate(aitk2_ww(SDIV,MDIV),   source=ww)
      allocate(aitk2_sphi(SDIV,MDIV), source=sphi)
      n_aitk_hist = 0
    end if

    apply_aitken = (n_rho_locked >= N_RHO_LOCK .and. n_aitk_hist >= 2)
    fired = apply_aitken

    do m = 1, MDIV
      do s = 1, SDIV
        x_k = rho(s,m)
        if (apply_aitken) then
          step_n = x_k - aitk1_rho(s,m)
          denom  = x_k - 2._wp*aitk1_rho(s,m) + aitk2_rho(s,m)
          if (abs(denom) > 1.e-14_wp .and. abs(step_n) <= MAX_AITKEN_JUMP * abs(denom)) then
            candidate = x_k - step_n**2 / denom
            if (abs(candidate) <= 100._wp) rho(s,m) = candidate
          end if
        end if
        hist1_prev = aitk1_rho(s,m)
        aitk1_rho(s,m) = x_k
        aitk2_rho(s,m) = hist1_prev

        x_k = gama(s,m)
        if (apply_aitken) then
          step_n = x_k - aitk1_gama(s,m)
          denom  = x_k - 2._wp*aitk1_gama(s,m) + aitk2_gama(s,m)
          if (abs(denom) > 1.e-14_wp .and. abs(step_n) <= MAX_AITKEN_JUMP * abs(denom)) then
            candidate = x_k - step_n**2 / denom
            if (abs(candidate) <= 300._wp) gama(s,m) = candidate
          end if
        end if
        hist1_prev = aitk1_gama(s,m)
        aitk1_gama(s,m) = x_k
        aitk2_gama(s,m) = hist1_prev

        x_k = ww(s,m)
        if (apply_aitken) then
          step_n = x_k - aitk1_ww(s,m)
          denom  = x_k - 2._wp*aitk1_ww(s,m) + aitk2_ww(s,m)
          if (abs(denom) > 1.e-14_wp .and. abs(step_n) <= MAX_AITKEN_JUMP * abs(denom)) then
            candidate = x_k - step_n**2 / denom
            if (abs(candidate) <= 100._wp) ww(s,m) = candidate
          end if
        end if
        hist1_prev = aitk1_ww(s,m)
        aitk1_ww(s,m) = x_k
        aitk2_ww(s,m) = hist1_prev

        if (has_scalar) then
          x_k = sphi(s,m)
          if (apply_aitken) then
            step_n = x_k - aitk1_sphi(s,m)
            denom  = x_k - 2._wp*aitk1_sphi(s,m) + aitk2_sphi(s,m)
            if (abs(denom) > 1.e-14_wp .and. abs(step_n) <= MAX_AITKEN_JUMP * abs(denom)) then
              candidate = x_k - step_n**2 / denom
              if (abs(candidate) <= 10._wp) sphi(s,m) = candidate
            end if
          end if
          hist1_prev = aitk1_sphi(s,m)
          aitk1_sphi(s,m) = x_k
          aitk2_sphi(s,m) = hist1_prev
        end if
      end do
    end do

    if (fired) then
      prev_rho = rho;  prev_gama = gama;  prev_ww = ww
      if (has_scalar) prev_sphi = sphi

      n_aitk_hist = 0
    else
      n_aitk_hist = n_aitk_hist + 1
    end if

  end subroutine aitken_delta2

  logical function grid_changed()
    grid_changed = size(aitk1_rho, 1) /= SDIV .or. size(aitk1_rho, 2) /= MDIV
  end function grid_changed

end module aitken_mod
