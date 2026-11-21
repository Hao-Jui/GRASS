module il_bench_mod
  ! DISPOSABLE research module (IL QNM algorithm study, 2026-11-21). Not production.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use, intrinsic :: iso_fortran_env, only: int64
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE
  use perturbation_grid_mod, only: solve_block_system, block_row
  use qnm_metric_rows_mod, only: evaluate_qnm_metric_rows
  use qnm_tensor_grid_mod, only: helicity_components, outgoing_factor, qnm_node_block, qnm_unknown_index, &
    qnm_radial_blocks, assemble_qnm_metric_band
  use qnm_mode_mod, only: smallest_qnm_eigenvalue, helicity_field_jets, metric_jets_from_units
  use potential_closure_mod, only: potential_point, prepare_potential_point, evaluate_potential_closure
  use potential_qnm_mod, only: potential_qnm_setup, evaluate_potential_qnm
  implicit none
  complex(wp), parameter :: ii = (0._wp, 1._wp)
  character(len=24), parameter :: phase_names(16) = [character(len=24) :: 'admission', 'matter node_block', &
    'matter closure units', 'rhs closure', 'assembly', 'block solve', 'field jets', 'quad point', &
    'quad node_block', 'quad interp', 'quad jets+rows', 'quad closure+acc', 'zggev', 'other', '', '']

  ! Exact coefficient form of the IL evaluation (research prototype): metric operator with matter per row on
  ! [1, l, l^2, node poles]; rhs*chi per fluid node on [1, poles]; quadrature closure maps (u jets t = 1..3 and V
  ! jets -> term, flux_r, flux_theta) on [1, l, poles]; interpolation weights and banded Dr precomputed.
  type fast_il
    integer :: np = 0, L = 0, nb = 0, n = 0, nt = 0
    complex(wp) :: lambdas(6) = (0._wp, 0._wp)
    integer, allocatable :: block_first(:), dr_lo(:), dr_hi(:), q_ir(:,:)
    type(block_row), allocatable :: coef(:,:)
    complex(wp), allocatable :: g_sigma(:,:,:), g_slope(:,:), g_offset(:,:)
    complex(wp), allocatable :: rhs_coef(:,:,:,:,:)
    complex(wp), allocatable :: q_sigma(:,:,:), q_slope(:,:), q_offset(:,:)
    complex(wp), allocatable :: d_coef(:,:,:,:,:), c_coef(:,:,:,:,:)
    real(wp), allocatable :: q_w(:,:,:), Dt(:,:,:)
    real(wp) :: t_setup(4) = 0._wp
  end type fast_il

contains

  real(wp) function wall()
    integer(int64) :: c, rate
    call system_clock(c, rate)
    wall = real(c, wp)/real(rate, wp)
  end function wall

  subroutine report_times(times)
    real(wp), intent(in) :: times(16)
    integer :: k
    do k = 1, 14
      write(*,'(A,A24,F10.4,A,F6.1,A)') 'ILB_PHASE ', phase_names(k), times(k), ' s  ', 100*times(k)/sum(times), ' %'
    end do
    write(*,'(A,F10.4)') 'ILB_PHASE total s ', sum(times)
  end subroutine report_times

  ! Replica of evaluate_potential_qnm (potential_qnm_mod.f90:136-347, metric on, outgoing) with phase timers.
  subroutine timed_replica(setup, omega, value, status, times)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: omega
    complex(wp), intent(out) :: value
    integer, intent(out) :: status
    real(wp), intent(out) :: times(16)
    type(potential_point) :: point
    complex(wp), allocatable :: matter(:,:,:,:,:), solutions(:,:), u_jets(:,:,:,:,:), field(:,:,:,:), S(:,:)
    complex(wp), allocatable :: vector(:), rhs(:,:)
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    type(block_row), allocatable :: blocks(:)
    integer, allocatable :: block_first(:)
    complex(wp) :: lambda, block(10,10,6), unit_jets(6,10,10,6), unit_gradient(4,4,4,10,6)
    complex(wp) :: force(4), velocity(4), density, pressure, stress(4,4), flux(4), source(2), components(10)
    complex(wp) :: jets(6,10), gradient(4,4,4), rows(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4)
    complex(wp) :: chi, u_point(6,10), v_jets(3), term
    complex(wp), parameter :: zero_jets(6,10) = (0._wp, 0._wp), zero_gradient(4,4,4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero_potential(3) = (0._wp, 0._wp)
    real(wp) :: eight_pi, residual, local_rcond, local_isolation, t
    integer :: n_s, n_mu, nt, n, i, j, k, tt, kk, jj, b, band, factorizations

    times = 0._wp
    lambda = ii*omega
    eight_pi = 8._wp*acos(-1._wp)
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt
    n = qnm_unknown_index(n_mu, setup%powers, 10, n_s, n_mu)
    t = wall()
    do j = 1, n_mu
      do i = 1, n_s
        if (setup%fluid(i,j)) then
          call grid_point(i, j)
          if (status /= NEUTRAL_OK) return
        end if
        if (setup%quad_fluid(i,j)) then
          call quadrature_point(i, j)
          if (status /= NEUTRAL_OK) return
        end if
      end do
    end do
    times(1) = times(1)+wall()-t
    allocate(solutions(n,nt))
    solutions = 0._wp
    allocate(matter(10,10,6,n_s,n_mu), rhs(n,nt))
    matter = 0._wp; rhs = 0._wp
    do j = 1, n_mu
      do i = 2, n_s-1
        if (.not. setup%fluid(i,j)) cycle
        t = wall()
        call grid_point(i, j)
        times(1) = times(1)+wall()-t
        t = wall()
        call qnm_node_block(point%geometry, setup%grid%s(i), setup%grid%r_e, setup%mass, lambda, setup%m_mode, &
          block, status, unit_jets=unit_jets, unit_gradient=unit_gradient)
        times(2) = times(2)+wall()-t
        t = wall()
        do tt = 1, 6
          do k = 1, 10
            call evaluate_potential_closure(point, unit_jets(:,:,k,tt), unit_gradient(:,:,:,k,tt), zero_potential, &
              force, velocity, density, pressure, stress, flux, source, status)
            call helicity_components(setup%grid%r(i), setup%grid%mu(j), -eight_pi*stress, matter(:,k,tt,i,j))
          end do
        end do
        times(3) = times(3)+wall()-t
        t = wall()
        chi = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, lambda)
        do jj = 1, nt
          v_jets = cmplx(setup%trial_jets(1:3,i,j,jj), 0._wp, wp)
          call evaluate_potential_closure(point, zero_jets, zero_gradient, v_jets, force, velocity, density, &
            pressure, stress, flux, source, status)
          call helicity_components(setup%grid%r(i), setup%grid%mu(j), eight_pi*stress/chi, components)
          do kk = 1, 10
            rhs(qnm_unknown_index(n_mu, setup%powers, kk, i, j),jj) = components(kk)
          end do
        end do
        times(4) = times(4)+wall()-t
      end do
    end do
    t = wall()
    call qnm_radial_blocks(n_s, n_mu, setup%powers, block_first)
    call assemble_qnm_metric_band(setup%grid, lambda, setup%m_mode, setup%mass, setup%powers, matrix, row_scale, &
      band, status, matter_block=matter, block_first=block_first, blocks=blocks)
    deallocate(matter)
    times(5) = wall()-t
    t = wall()
    call solve_block_system(blocks, block_first, row_scale, rhs, residual, status, factorizations, local_rcond)
    times(6) = wall()-t
    deallocate(blocks)
    call move_alloc(rhs, solutions)
    t = wall()
    allocate(u_jets(6,n_s,n_mu,10,nt))
    do jj = 1, nt
      call helicity_field_jets(setup%grid, setup%powers, solutions(:,jj), field)
      u_jets(:,:,:,:,jj) = field
    end do
    times(7) = wall()-t
    allocate(S(nt,nt))
    S = 0._wp
    do j = 1, n_mu
      do i = 1, n_s
        if (.not. setup%quad_fluid(i,j)) cycle
        t = wall()
        call quadrature_point(i, j)
        times(8) = times(8)+wall()-t
        t = wall()
        call qnm_node_block(point%geometry, setup%x(i,j), setup%grid%r_e, setup%mass, lambda, setup%m_mode, &
          block, status, unit_jets=unit_jets)
        chi = outgoing_factor(setup%x(i,j), setup%grid%r_e, setup%mass, lambda)
        times(9) = times(9)+wall()-t
        do jj = 1, nt
          t = wall()
          do k = 1, 10
            do tt = 1, 6
              call interpolate_complex(u_jets(tt,:,j,k,jj), setup%x(i,j), u_point(tt,k))
            end do
          end do
          times(10) = times(10)+wall()-t
          t = wall()
          jets = chi*metric_jets_from_units(unit_jets, u_point)
          call evaluate_qnm_metric_rows(point%geometry, lambda, setup%m_mode, jets, rows, ricci, lorenz, &
            lorenz_gradient, gradient, status)
          times(11) = times(11)+wall()-t
          t = wall()
          v_jets = cmplx(setup%quad_trials(:,i,j,jj), 0._wp, wp)
          call evaluate_potential_closure(point, jets, gradient, v_jets, force, velocity, density, pressure, stress, &
            flux, source, status)
          term = lambda*flux(1)+ii*real(setup%m_mode, wp)*flux(4)+source(1)+source(2)
          do b = 1, nt
            S(b,jj) = S(b,jj)+setup%volume(i,j)*(setup%quad_trials(1,i,j,b)*term- &
              setup%quad_trials(2,i,j,b)*flux(2)-setup%quad_trials(3,i,j,b)*flux(3))
          end do
          times(12) = times(12)+wall()-t
        end do
      end do
    end do
    t = wall()
    allocate(vector(nt))
    call smallest_qnm_eigenvalue(S, setup%gram, value, vector, local_isolation, status)
    times(13) = wall()-t

  contains

    subroutine grid_point(i, j)
      integer, intent(in) :: i, j
      call prepare_potential_point(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), setup%Omega, &
        setup%m_mode, lambda, setup%e(i,j), setup%p(i,j), setup%cs2(i,j), point, status)
      point%geometry%density_response = setup%density_weight(i,j)*point%geometry%density_response
    end subroutine grid_point

    subroutine quadrature_point(i, j)
      integer, intent(in) :: i, j
      call prepare_potential_point(setup%grid%r_e*setup%x(i,j)/(1._wp-setup%x(i,j)), setup%grid%mu(j), &
        setup%q(:,:,i,j), setup%Omega, setup%m_mode, lambda, setup%qe(i,j), setup%qp(i,j), setup%qcs2(i,j), point, &
        status)
    end subroutine quadrature_point

    subroutine interpolate_complex(values, x, result)
      use toolkit_mod, only: interp
      complex(wp), intent(in) :: values(:)
      real(wp), intent(in) :: x
      complex(wp), intent(out) :: result
      real(wp) :: re_part, im_part
      call interp(setup%grid%s, real(values, wp), n_s, x, re_part)
      call interp(setup%grid%s, aimag(values), n_s, x, im_part)
      result = cmplx(re_part, im_part, wp)
    end subroutine interpolate_complex
  end subroutine timed_replica
  ! Matter block and right-hand sides as potential_qnm_mod.f90:204-235 (outgoing phase).
  subroutine build_matter_rhs(setup, lambda, matter, rhs, status)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: lambda
    complex(wp), allocatable, intent(out) :: matter(:,:,:,:,:), rhs(:,:)
    integer, intent(out) :: status
    type(potential_point) :: point
    complex(wp) :: block(10,10,6), unit_jets(6,10,10,6), unit_gradient(4,4,4,10,6)
    complex(wp) :: force(4), velocity(4), density, pressure, stress(4,4), flux(4), source(2), components(10)
    complex(wp) :: chi, v_jets(3)
    complex(wp), parameter :: zero_jets(6,10) = (0._wp, 0._wp), zero_gradient(4,4,4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero_potential(3) = (0._wp, 0._wp)
    real(wp) :: eight_pi
    integer :: n_s, n_mu, nt, n, i, j, k, tt, kk, jj

    eight_pi = 8._wp*acos(-1._wp)
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt
    n = qnm_unknown_index(n_mu, setup%powers, 10, n_s, n_mu)
    allocate(matter(10,10,6,n_s,n_mu), rhs(n,nt))
    matter = 0._wp; rhs = 0._wp
    do j = 1, n_mu
      do i = 2, n_s-1
        if (.not. setup%fluid(i,j)) cycle
        call prepare_potential_point(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), setup%Omega, &
          setup%m_mode, lambda, setup%e(i,j), setup%p(i,j), setup%cs2(i,j), point, status)
        if (status /= NEUTRAL_OK) return
        point%geometry%density_response = setup%density_weight(i,j)*point%geometry%density_response
        call qnm_node_block(point%geometry, setup%grid%s(i), setup%grid%r_e, setup%mass, lambda, setup%m_mode, &
          block, status, unit_jets=unit_jets, unit_gradient=unit_gradient)
        do tt = 1, 6
          do k = 1, 10
            call evaluate_potential_closure(point, unit_jets(:,:,k,tt), unit_gradient(:,:,:,k,tt), zero_potential, &
              force, velocity, density, pressure, stress, flux, source, status)
            call helicity_components(setup%grid%r(i), setup%grid%mu(j), -eight_pi*stress, matter(:,k,tt,i,j))
          end do
        end do
        chi = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, lambda)
        do jj = 1, nt
          v_jets = cmplx(setup%trial_jets(1:3,i,j,jj), 0._wp, wp)
          call evaluate_potential_closure(point, zero_jets, zero_gradient, v_jets, force, velocity, density, &
            pressure, stress, flux, source, status)
          call helicity_components(setup%grid%r(i), setup%grid%mu(j), eight_pi*stress/chi, components)
          do kk = 1, 10
            rhs(qnm_unknown_index(n_mu, setup%powers, kk, i, j),jj) = components(kk)
          end do
        end do
      end do
    end do
  end subroutine build_matter_rhs

  ! LU, condition estimate, residual and solve split of solve_block_system on the IL operator at omega.
  subroutine solve_split(setup, omega)
    use perturbation_grid_mod, only: block_sample_factor
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: omega
    complex(wp), allocatable :: matter(:,:,:,:,:), rhs(:,:), work_rhs(:,:)
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    type(block_row), allocatable :: blocks(:)
    type(block_sample_factor) :: factor
    integer, allocatable :: block_first(:)
    complex(wp) :: lambda
    real(wp) :: t, t_asm, t_solve, residual, rcond
    integer :: status, band, factorizations, variant

    lambda = ii*omega
    call build_matter_rhs(setup, lambda, matter, rhs, status)
    call qnm_radial_blocks(setup%grid%n_s, setup%grid%n_mu, setup%powers, block_first)
    do variant = 1, 4
      t = wall()
      call assemble_qnm_metric_band(setup%grid, lambda, setup%m_mode, setup%mass, setup%powers, matrix, row_scale, &
        band, status, matter_block=matter, block_first=block_first, blocks=blocks)
      t_asm = wall()-t
      work_rhs = rhs
      t = wall()
      select case (variant)
      case (1)
        call solve_block_system(blocks, block_first, row_scale, work_rhs, residual, status, factorizations, rcond)
      case (2)
        call solve_block_system(blocks, block_first, row_scale, work_rhs, residual, status, factorizations, rcond, &
          skip_rcond=.true.)
      case (3)
        call solve_block_system(blocks, block_first, row_scale, work_rhs, residual, status, factorizations, rcond, &
          skip_rcond=.true., skip_residual=.true.)
      case (4)
        call solve_block_system(blocks, block_first, row_scale, work_rhs, residual, status, factorizations, rcond, &
          skip_rcond=.true., sample_factor=factor, skip_residual=.true.)
        t_solve = wall()-t
        work_rhs = rhs
        t = wall()
        call solve_block_system(blocks, block_first, row_scale, work_rhs, residual, status, factorizations, rcond, &
          skip_rcond=.true., sample_factor=factor, skip_residual=.true.)
        write(*,'(A,F9.4,A,F9.4)') 'ILB_SPLIT factor+solve s ', t_solve, '  solve only s ', wall()-t
      end select
      write(*,'(A,I2,A,I3,A,F9.4,A,F9.4,A,ES11.3,A,ES11.3)') 'ILB_SPLIT variant ', variant, '  status ', status, &
        '  assembly s ', t_asm, '  solve_block_system s ', wall()-t, '  rcond ', rcond, '  residual ', residual
      deallocate(blocks)
    end do
    t = wall()
    call assemble_qnm_metric_band(setup%grid, lambda, setup%m_mode, setup%mass, setup%powers, matrix, row_scale, &
      band, status, block_first=block_first, blocks=blocks)
    write(*,'(A,F9.4,A,I8)') 'ILB_SPLIT vacuum assembly s ', wall()-t, '  N ', size(rhs,1)
  end subroutine solve_split
  ! Poles sigma_k (in s) and rank-one residues P_k of the rest-space inverse Q(s) = N(s)/(s^3 - c s) at a point,
  ! from three admitted samples (N quadratic in s). npole = 1 (c = 0) or 3. gap: reconstruction at a fourth sample.
  subroutine q_partial_fractions(r, mu, potentials, Omega, m_mode, e, p, cs2, lambdas, sigma, residues, npole, &
      slope, offset, gaps, status)
    real(wp), intent(in) :: r, mu, potentials(4,6), Omega, e, p, cs2
    integer, intent(in) :: m_mode
    complex(wp), intent(in) :: lambdas(4)
    complex(wp), intent(out) :: sigma(3), residues(4,4,3), slope, offset
    integer, intent(out) :: npole, status
    real(wp), intent(out) :: gaps(4)
    type(potential_point) :: pt(4)
    complex(wp) :: s(4), N(4,4,3), Nsig(4,4), model(4,4), c, proj(4,4)
    integer :: l, m, k
    do l = 1, 4
      call prepare_potential_point(r, mu, potentials, Omega, m_mode, lambdas(l), e, p, cs2, pt(l), status)
      if (status /= NEUTRAL_OK) return
      s(l) = pt(l)%s
    end do
    do l = 1, 3
      N(:,:,l) = pt(l)%inverse*pt(l)%determinant
    end do
    c = (s(1)**3-pt(1)%determinant)/s(1)
    ! s = slope*lambda + offset
    slope = (s(2)-s(1))/(lambdas(2)-lambdas(1)); offset = s(1)-slope*lambdas(1)
    if (abs(c) <= 1.e-300_wp) then
      npole = 1; sigma = 0._wp
    else
      npole = 3; sigma = [(0._wp, 0._wp), sqrt(c), -sqrt(c)]
    end if
    do k = 1, npole
      Nsig = 0._wp
      do l = 1, 3
        Nsig = Nsig+N(:,:,l)*lagrange(l, sigma(k))
      end do
      if (npole == 1) then
        ! Q = N(s)/s^3 with N = s^2 q: residue at s = 0 is the s^2 coefficient of N.
        residues(:,:,1) = 0._wp
        do l = 1, 3
          residues(:,:,1) = residues(:,:,1)+N(:,:,l)*second(l)
        end do
      else
        residues(:,:,k) = Nsig/(3._wp*sigma(k)**2-c)
      end if
    end do
    model = 0._wp
    do k = 1, npole
      model = model+residues(:,:,k)/(s(4)-sigma(k))
    end do
    gaps(1) = maxval(abs(model-pt(4)%inverse))/maxval(abs(pt(4)%inverse))
    gaps(2) = abs(real(c,wp)-pt(1)%kappa2)/max(pt(1)%kappa2, tiny(1._wp))
    if (npole == 1) gaps(2) = abs(c)
    ! Projector check P g P = P (largest over k), and sum of residues = s^2 coefficient (restricted metric).
    gaps(3) = 0._wp
    do k = 1, npole
      proj = matmul(residues(:,:,k), matmul(cmplx(pt(1)%geometry%g, 0._wp, wp), residues(:,:,k)))
      gaps(3) = max(gaps(3), maxval(abs(proj-residues(:,:,k)))/maxval(abs(residues(:,:,k))))
    end do
    model = sum(residues(:,:,1:npole), dim=3)
    Nsig = 0._wp
    do l = 1, 3
      Nsig = Nsig+N(:,:,l)*second(l)
    end do
    gaps(4) = maxval(abs(model-Nsig))/maxval(abs(Nsig))
  contains
    complex(wp) function lagrange(l, x)
      integer, intent(in) :: l
      complex(wp), intent(in) :: x
      lagrange = 1._wp
      do m = 1, 3
        if (m /= l) lagrange = lagrange*(x-s(m))/(s(l)-s(m))
      end do
    end function lagrange
    ! s^2 coefficient of the Lagrange basis polynomial l.
    complex(wp) function second(l)
      integer, intent(in) :: l
      second = 1._wp
      do m = 1, 3
        if (m /= l) second = second/(s(l)-s(m))
      end do
    end function second
  end subroutine q_partial_fractions

  ! Least-norm exact fit of samples f(l, :) on basis phi(l, k) with the first nb samples, error at the rest:
  ! returns the largest held-out |f - model| over the largest |f|.
  real(wp) function held_out_gap(phi, f, nb) result(gap)
    use lapack_interfaces_mod, only: zgetrf, zgetrs
    complex(wp), intent(in) :: phi(:,:), f(:,:)
    integer, intent(in) :: nb
    complex(wp) :: a(nb,nb), coef(nb,size(f,2))
    integer :: piv(nb), info, l
    a = phi(1:nb,1:nb); coef = f(1:nb,:)
    call zgetrf(nb, nb, a, nb, piv, info)
    call zgetrs('N', nb, size(f,2), a, nb, piv, coef, nb, info)
    gap = 0._wp
    do l = nb+1, size(f,1)
      gap = max(gap, maxval(abs(f(l,:)-matmul(phi(l,1:nb), coef))))
    end do
    gap = gap/max(maxval(abs(f)), tiny(1._wp))
  end function held_out_gap

  ! Exactness of the node-local frequency structure on every fluid grid and quadrature node: Q partial fractions;
  ! matter block (unit metric jets, t = 1..6) and rhs*chi on [1, poles]; quadrature outputs (term, flux_r,
  ! flux_theta) for unit u jets t = 1..3 and unit V jets on [1, lambda, poles]; vacuum node block on [1, lambda,
  ! lambda^2]. Fits use the first nb samples of omegas(1:8), held-out error on the rest.
  subroutine structure_check(setup, omegas)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: omegas(8)
    type(potential_point) :: point
    complex(wp) :: lambdas(8), sigma(3), residues(4,4,3), slope, offset, chi
    complex(wp) :: block(10,10,6), unit_jets(6,10,10,6), unit_gradient(4,4,4,10,6)
    complex(wp) :: force(4), velocity(4), density, pressure, stress(4,4), flux(4), source(2), components(10)
    complex(wp) :: jets(6,10), gradient(4,4,4), rows(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4)
    complex(wp) :: matter_f(8,600), rhs_f(8,10*64), quad_f(8,99), vac_f(8,600), phi(8,5), v_jets(3), sv
    complex(wp), parameter :: zero_jets(6,10) = (0._wp, 0._wp), zero_gradient(4,4,4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero_potential(3) = (0._wp, 0._wp)
    real(wp) :: gaps(4), worst_q(4), worst(6), eight_pi, r
    integer :: i, j, l, k, tt, jj, npole, status, nt, nodes(2), o, b
    eight_pi = 8._wp*acos(-1._wp)
    nt = setup%nt
    lambdas = ii*omegas
    worst_q = 0._wp; worst = 0._wp; nodes = 0
    do j = 1, setup%grid%n_mu
      do i = 2, setup%grid%n_s-1
        if (.not. setup%fluid(i,j)) cycle
        nodes(1) = nodes(1)+1
        call q_partial_fractions(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), setup%Omega, &
          setup%m_mode, setup%e(i,j), setup%p(i,j), setup%cs2(i,j), lambdas(1:4), sigma, residues, npole, slope, &
          offset, gaps, status)
        if (status /= NEUTRAL_OK) error stop 'structure_check: point refused'
        worst_q = max(worst_q, gaps)
        do l = 1, 8
          call prepare_potential_point(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), &
            setup%Omega, setup%m_mode, lambdas(l), setup%e(i,j), setup%p(i,j), setup%cs2(i,j), point, status)
          point%geometry%density_response = setup%density_weight(i,j)*point%geometry%density_response
          call qnm_node_block(point%geometry, setup%grid%s(i), setup%grid%r_e, setup%mass, lambdas(l), &
            setup%m_mode, block, status, unit_jets=unit_jets, unit_gradient=unit_gradient)
          vac_f(l,:) = reshape(block, [600])
          do tt = 1, 6
            do k = 1, 10
              call evaluate_potential_closure(point, unit_jets(:,:,k,tt), unit_gradient(:,:,:,k,tt), zero_potential, &
                force, velocity, density, pressure, stress, flux, source, status)
              call helicity_components(setup%grid%r(i), setup%grid%mu(j), -eight_pi*stress, components)
              matter_f(l,(tt-1)*100+(k-1)*10+1:(tt-1)*100+k*10) = components
            end do
          end do
          do jj = 1, nt
            v_jets = cmplx(setup%trial_jets(1:3,i,j,jj), 0._wp, wp)
            call evaluate_potential_closure(point, zero_jets, zero_gradient, v_jets, force, velocity, density, &
              pressure, stress, flux, source, status)
            call helicity_components(setup%grid%r(i), setup%grid%mu(j), eight_pi*stress, components)
            rhs_f(l,(jj-1)*10+1:jj*10) = components
          end do
          sv = slope*lambdas(l)+offset
          phi(l,1) = 1._wp
          do k = 1, npole
            phi(l,1+k) = 1._wp/(sv-sigma(k))
          end do
          phi(l,2+npole) = lambdas(l)
          phi(l,3) = lambdas(l)
        end do
        ! vacuum block on [1, lambda, lambda^2]
        do l = 1, 8
          phi(l,1:3) = [(1._wp, 0._wp), lambdas(l), lambdas(l)**2]
        end do
        worst(1) = max(worst(1), held_out_gap(phi(:,1:3), vac_f, 3))
        do l = 1, 8
          sv = slope*lambdas(l)+offset
          phi(l,1) = 1._wp
          do k = 1, npole
            phi(l,1+k) = 1._wp/(sv-sigma(k))
          end do
        end do
        worst(2) = max(worst(2), held_out_gap(phi(:,1:1+npole), matter_f, 1+npole))
        worst(3) = max(worst(3), held_out_gap(phi(:,1:1+npole), rhs_f(:,1:10*nt), 1+npole))
      end do
    end do
    do j = 1, setup%grid%n_mu
      do i = 1, setup%grid%n_s
        if (.not. setup%quad_fluid(i,j)) cycle
        nodes(2) = nodes(2)+1
        r = setup%grid%r_e*setup%x(i,j)/(1._wp-setup%x(i,j))
        call q_partial_fractions(r, setup%grid%mu(j), setup%q(:,:,i,j), setup%Omega, setup%m_mode, setup%qe(i,j), &
          setup%qp(i,j), setup%qcs2(i,j), lambdas(1:4), sigma, residues, npole, slope, offset, gaps, status)
        if (status /= NEUTRAL_OK) error stop 'structure_check: quadrature point refused'
        worst_q = max(worst_q, gaps)
        do l = 1, 8
          call prepare_potential_point(r, setup%grid%mu(j), setup%q(:,:,i,j), setup%Omega, setup%m_mode, lambdas(l), &
            setup%qe(i,j), setup%qp(i,j), setup%qcs2(i,j), point, status)
          call qnm_node_block(point%geometry, setup%x(i,j), setup%grid%r_e, setup%mass, lambdas(l), setup%m_mode, &
            block, status, unit_jets=unit_jets)
          o = 0
          do tt = 1, 3
            do k = 1, 10
              jets = unit_jets(:,:,k,tt)
              call evaluate_qnm_metric_rows(point%geometry, lambdas(l), setup%m_mode, jets, rows, ricci, lorenz, &
                lorenz_gradient, gradient, status)
              call evaluate_potential_closure(point, jets, gradient, zero_potential, force, velocity, density, &
                pressure, stress, flux, source, status)
              quad_f(l,o+1:o+3) = [lambdas(l)*flux(1)+ii*real(setup%m_mode, wp)*flux(4)+source(1)+source(2), &
                flux(2), flux(3)]
              o = o+3
            end do
          end do
          do b = 1, 3
            v_jets = 0._wp; v_jets(b) = 1._wp
            call evaluate_potential_closure(point, zero_jets, zero_gradient, v_jets, force, velocity, density, &
              pressure, stress, flux, source, status)
            quad_f(l,o+1:o+3) = [lambdas(l)*flux(1)+ii*real(setup%m_mode, wp)*flux(4)+source(1)+source(2), &
              flux(2), flux(3)]
            o = o+3
          end do
          sv = slope*lambdas(l)+offset
          phi(l,1) = 1._wp; phi(l,2) = lambdas(l)
          do k = 1, npole
            phi(l,2+k) = 1._wp/(sv-sigma(k))
          end do
        end do
        worst(4) = max(worst(4), held_out_gap(phi(:,1:2+npole), quad_f, 2+npole))
        ! flux outputs alone on [1, poles] (drop the lambda column)
        phi(:,2:1+npole) = phi(:,3:2+npole)
        worst(5) = max(worst(5), held_out_gap(phi(:,1:1+npole), quad_f(:,[(3*k-1, 3*k, k = 1, 33)]), 1+npole))
      end do
    end do
    write(*,'(A,2I7,A,I2)') 'ILB_STRUCT fluid grid nodes, quadrature nodes: ', nodes, '  poles in s: ', npole
    write(*,'(A,4ES11.3)') 'ILB_STRUCT Q partial fractions: reconstruction, |c-kappa^2|/kappa^2, projector PgP=P, '// &
      'sum P = q : ', worst_q
    write(*,'(A,ES11.3)') 'ILB_STRUCT vacuum node block on [1, l, l^2], held-out: ', worst(1)
    write(*,'(A,ES11.3)') 'ILB_STRUCT matter block on [1, poles], held-out: ', worst(2)
    write(*,'(A,ES11.3)') 'ILB_STRUCT rhs*chi on [1, poles], held-out: ', worst(3)
    write(*,'(A,ES11.3)') 'ILB_STRUCT quadrature outputs on [1, lambda, poles], held-out: ', worst(4)
    write(*,'(A,ES11.3)') 'ILB_STRUCT quadrature fluxes on [1, poles], held-out: ', worst(5)
  end subroutine structure_check
  ! Basis on a node: kind 1 [1, l, l^2, poles], kind 2 [1, poles], kind 3 [1, l, poles]; f_k = 1/(s(l)-sigma_k).
  pure subroutine node_basis(kind, lambda, np, sigma, slope, offset, phi, nphi)
    integer, intent(in) :: kind, np
    complex(wp), intent(in) :: lambda, sigma(3), slope, offset
    complex(wp), intent(out) :: phi(6)
    integer, intent(out) :: nphi
    complex(wp) :: sv
    integer :: k, base
    phi = 0._wp
    sv = slope*lambda+offset
    select case (kind)
    case (1)
      phi(1:3) = [(1._wp, 0._wp), lambda, lambda*lambda]; base = 3
    case (2)
      phi(1) = 1._wp; base = 1
    case default
      phi(1:2) = [(1._wp, 0._wp), lambda]; base = 2
    end select
    do k = 1, np
      phi(base+k) = 1._wp/(sv-sigma(k))
    end do
    nphi = base+np
  end subroutine node_basis

  ! Inverse of the basis matrix phi(l, c) on the first nphi samples: weights(c, l).
  subroutine basis_weights(phi, nphi, weights)
    use lapack_interfaces_mod, only: zgetrf, zgetrs
    complex(wp), intent(in) :: phi(:,:)
    integer, intent(in) :: nphi
    complex(wp), intent(out) :: weights(:,:)
    complex(wp) :: a(nphi,nphi), x(nphi,nphi)
    integer :: piv(nphi), info, l
    a = phi(1:nphi,1:nphi)
    x = 0._wp
    do l = 1, nphi
      x(l,l) = 1._wp
    end do
    call zgetrf(nphi, nphi, a, nphi, piv, info)
    if (info /= 0) error stop 'basis_weights: singular basis'
    call zgetrs('N', nphi, nphi, a, nphi, piv, x, nphi, info)
    weights = 0._wp
    weights(1:nphi,1:nphi) = x
  end subroutine basis_weights

  ! Poles and exact residues of Q at a point: base is the point at the admitted lambda_a (geometry, kappa^2);
  ! N(s) = det Q is sampled at s = c (i, -i, 2i), c = max(1, kappa), and evaluated at the poles.
  subroutine point_poles(r, mu, potentials, Omega, m_mode, e, p, cs2, lambda_a, base, sigma, residues, npole, &
      slope, offset)
    real(wp), intent(in) :: r, mu, potentials(4,6), Omega, e, p, cs2
    integer, intent(in) :: m_mode
    complex(wp), intent(in) :: lambda_a
    type(potential_point), intent(out) :: base
    complex(wp), intent(out) :: sigma(3), residues(4,4,3), slope, offset
    integer, intent(out) :: npole
    type(potential_point) :: pt
    complex(wp) :: s(3), N(4,4,3), weight
    real(wp) :: c, kappa
    integer :: l, m, k, status
    call prepare_potential_point(r, mu, potentials, Omega, m_mode, lambda_a, e, p, cs2, base, status)
    if (status /= NEUTRAL_OK) error stop 'point_poles: base point refused'
    slope = -ii*base%geometry%u(1); offset = base%geometry%u(1)*real(m_mode, wp)*Omega
    kappa = sqrt(base%kappa2)
    c = max(1._wp, kappa)
    s = c*[(0._wp, 1._wp), (0._wp, -1._wp), (0._wp, 2._wp)]
    do l = 1, 3
      call prepare_potential_point(r, mu, potentials, Omega, m_mode, (s(l)-offset)/slope, e, p, cs2, pt, status)
      if (status /= NEUTRAL_OK) error stop 'point_poles: sample refused'
      N(:,:,l) = pt%inverse*pt%determinant
    end do
    residues = 0._wp
    if (base%kappa2 == 0._wp) then
      npole = 1; sigma = 0._wp
      do l = 1, 3
        weight = 1._wp
        do m = 1, 3
          if (m /= l) weight = weight/(s(l)-s(m))
        end do
        residues(:,:,1) = residues(:,:,1)+N(:,:,l)*weight
      end do
    else
      npole = 3; sigma = [(0._wp, 0._wp), cmplx(kappa, 0._wp, wp), cmplx(-kappa, 0._wp, wp)]
      do k = 1, 3
        do l = 1, 3
          weight = 1._wp
          do m = 1, 3
            if (m /= l) weight = weight*(sigma(k)-s(m))/(s(l)-s(m))
          end do
          residues(:,:,k) = residues(:,:,k)+N(:,:,l)*weight
        end do
        residues(:,:,k) = residues(:,:,k)/(3._wp*sigma(k)**2-base%kappa2)
      end do
    end if
  end subroutine point_poles

  ! Adds the node blocks M(:,:,:,i,j) (layout of qnm_node_block) through the jet map of
  ! assemble_qnm_metric_band (qnm_tensor_grid_mod.f90:340-366) into block storage.
  subroutine scatter_node_blocks(setup, fast, M, blocks)
    use perturbation_grid_mod, only: angular_derivative_matrices
    type(potential_qnm_setup), intent(inout) :: setup
    type(fast_il), intent(in) :: fast
    complex(wp), intent(in) :: M(:,:,:,:,:)
    type(block_row), intent(inout) :: blocks(:)
    real(wp), allocatable :: Dt(:,:,:), Dtt(:,:,:), Dt0(:,:), Dtt0(:,:)
    integer, allocatable :: block_of(:)
    complex(wp) :: value
    real(wp) :: jet_map(6), same, delta
    integer :: n_s, n_mu, reach, i, j, i2, j2, k, kk, row, col, b, br, bc, rr, cc
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; reach = setup%grid%radial_reach
    allocate(Dt(n_mu,n_mu,10), Dtt(n_mu,n_mu,10), Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu), block_of(fast%n))
    do k = 1, 10
      call angular_derivative_matrices(setup%grid, setup%powers(1,k), setup%powers(2,k), Dt0, Dtt0, Dt(:,:,k), &
        Dtt(:,:,k))
    end do
    do b = 1, fast%nb
      block_of(fast%block_first(b):fast%block_first(b+1)-1) = b
    end do
    do i = 2, n_s-1
      do j = 1, n_mu
        if (.not. setup%fluid(i,j)) cycle
        do j2 = 1, n_mu
          same = merge(1._wp, 0._wp, j2 == j)
          do i2 = max(1, i-reach), min(n_s, i+reach)
            delta = merge(1._wp, 0._wp, i2 == i)
            do k = 1, 10
              col = qnm_unknown_index(n_mu, setup%powers, k, i2, j2)
              if (col == 0) cycle
              jet_map = [delta*same, setup%grid%Dr(i,i2)*same, delta*Dt(j,j2,k), setup%grid%Drr(i,i2)*same, &
                setup%grid%Dr(i,i2)*Dt(j,j2,k), delta*Dtt(j,j2,k)]
              if (all(jet_map == 0._wp)) cycle
              do kk = 1, 10
                row = qnm_unknown_index(n_mu, setup%powers, kk, i, j)
                value = sum(M(kk,k,:,i,j)*jet_map)
                br = block_of(row); bc = block_of(col)
                rr = row-fast%block_first(br)+1; cc = col-fast%block_first(bc)+1
                if (br == bc) then
                  blocks(br)%diagonal(rr,cc) = blocks(br)%diagonal(rr,cc)+value
                else if (br == bc+1) then
                  blocks(br)%lower(rr,cc) = blocks(br)%lower(rr,cc)+value
                else if (br == bc-1) then
                  blocks(br)%upper(rr,cc) = blocks(br)%upper(rr,cc)+value
                else if (value /= (0._wp, 0._wp)) then
                  error stop 'scatter_node_blocks: entry outside the block pattern'
                end if
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine scatter_node_blocks

  ! Structural coefficient form: vacuum operator by quadratic_block_terms (production), matter block, rhs*chi and
  ! quadrature maps as polynomial part + residues, each residue = closure at the pole frequency with Q replaced
  ! by the exact projector (minus the Q-free part); polynomial parts from admitted complex frequencies
  ! omegas(1:2), held-out check at omegas(3) (gaps: matter, rhs, quadrature).
  subroutine prepare_fast(setup, fast, omegas, gaps)
    use toolkit_mod, only: interp
    use perturbation_grid_mod, only: angular_derivative_matrices
    use qnm_tensor_grid_mod, only: quadratic_block_terms
    type(potential_qnm_setup), intent(inout) :: setup
    type(fast_il), intent(out) :: fast
    complex(wp), intent(in) :: omegas(6)
    real(wp), intent(out) :: gaps(3)
    type(potential_point) :: base, pt, pt0, full
    type(block_row), allocatable :: terms(:,:)
    complex(wp), allocatable :: Mc(:,:,:,:,:,:)
    real(wp), allocatable :: e(:), Dt0(:,:), Dtt0(:,:), Dtt(:,:)
    complex(wp) :: sigma(3), residues(4,4,3), slope, offset, chi, lam, lam_x(3), fk(3)
    complex(wp) :: block(10,10,6), unit_jets(6,10,10,6), unit_gradient(4,4,4,10,6), jets(6,10), gradient(4,4,4)
    complex(wp) :: rows(4,4), ricci(4,4), lorenz(4), lorenz_gradient(4,4), force(4), velocity(4), density, pressure
    complex(wp) :: stress(4,4), stress0(4,4), flux(4), flux0(4), source(2), source0(2), v_jets(3), comp(10)
    complex(wp) :: Mprod(10,10,6,3), Bprod(10,64,3), Qprod(3,33,3), Qres(3,33,3), poly(3,33,3), c1(3,33)
    complex(wp), parameter :: zero_jets(6,10) = (0._wp, 0._wp), zero_gradient(4,4,4) = (0._wp, 0._wp)
    complex(wp), parameter :: zero_potential(3) = (0._wp, 0._wp), zero_inverse(4,4) = (0._wp, 0._wp)
    real(wp) :: t, r, ds, xb, eight_pi, gap_vac
    integer :: n_s, n_mu, nt, i, j, l, c, b, k, k2, tt, npole, nearest, ir, iw, jj, status, x

    eight_pi = 8._wp*acos(-1._wp)
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt
    fast%nt = nt
    fast%lambdas = ii*omegas
    lam_x = fast%lambdas(1:3)
    fast%n = qnm_unknown_index(n_mu, setup%powers, 10, n_s, n_mu)
    call qnm_radial_blocks(n_s, n_mu, setup%powers, fast%block_first)
    fast%nb = size(fast%block_first)-1
    gaps = 0._wp
    t = wall()
    call quadratic_block_terms(vacuum_at, terms, gap_vac, status)
    if (status /= NEUTRAL_OK) error stop 'prepare_fast: vacuum operator not quadratic'
    fast%t_setup(4) = wall()-t
    t = wall()
    allocate(fast%g_sigma(3,n_s,n_mu), fast%g_slope(n_s,n_mu), fast%g_offset(n_s,n_mu))
    fast%g_sigma = 0._wp; fast%g_slope = 0._wp; fast%g_offset = 0._wp
    fast%np = -1
    do j = 1, n_mu
      do i = 2, n_s-1
        if (.not. setup%fluid(i,j)) cycle
        call point_poles(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), setup%Omega, &
          setup%m_mode, setup%e(i,j), setup%p(i,j), setup%cs2(i,j), lam_x(1), base, sigma, residues, npole, slope, &
          offset)
        if (fast%np < 0) then
          fast%np = npole
          allocate(Mc(10,10,6,n_s,n_mu,1+npole), fast%rhs_coef(10,nt,1+npole,n_s,n_mu))
          Mc = 0._wp; fast%rhs_coef = 0._wp
        end if
        if (npole /= fast%np) error stop 'prepare_fast: mixed pole counts'
        fast%g_sigma(:,i,j) = sigma; fast%g_slope(i,j) = slope; fast%g_offset(i,j) = offset
        base%geometry%density_response = setup%density_weight(i,j)*base%geometry%density_response
        ! Residues: closure at the pole frequency with Q = P_k minus the Q-free part.
        do k = 1, npole
          lam = (sigma(k)-offset)/slope
          pt = base; pt%lambda = lam; pt%s = sigma(k); pt%inverse = residues(:,:,k)
          pt0 = pt; pt0%inverse = zero_inverse
          call qnm_node_block(pt%geometry, setup%grid%s(i), setup%grid%r_e, setup%mass, lam, setup%m_mode, block, &
            status, unit_jets=unit_jets, unit_gradient=unit_gradient)
          do tt = 1, 3
            do k2 = 1, 10
              call evaluate_potential_closure(pt, unit_jets(:,:,k2,tt), unit_gradient(:,:,:,k2,tt), zero_potential, &
                force, velocity, density, pressure, stress, flux, source, status)
              call evaluate_potential_closure(pt0, unit_jets(:,:,k2,tt), unit_gradient(:,:,:,k2,tt), zero_potential, &
                force, velocity, density, pressure, stress0, flux, source, status)
              call helicity_components(setup%grid%r(i), setup%grid%mu(j), -eight_pi*(stress-stress0), &
                Mc(:,k2,tt,i,j,1+k))
            end do
          end do
          do jj = 1, nt
            v_jets = cmplx(setup%trial_jets(1:3,i,j,jj), 0._wp, wp)
            call evaluate_potential_closure(pt, zero_jets, zero_gradient, v_jets, force, velocity, density, &
              pressure, stress, flux, source, status)
            call evaluate_potential_closure(pt0, zero_jets, zero_gradient, v_jets, force, velocity, density, &
              pressure, stress0, flux, source, status)
            call helicity_components(setup%grid%r(i), setup%grid%mu(j), eight_pi*(stress-stress0), &
              fast%rhs_coef(:,jj,1+k,i,j))
          end do
        end do
        ! Constant parts at omegas(1), held-out at omegas(3).
        do x = 1, 3, 2
          call prepare_potential_point(setup%grid%r(i), setup%grid%mu(j), setup%grid%potentials(:,:,i,j), &
            setup%Omega, setup%m_mode, lam_x(x), setup%e(i,j), setup%p(i,j), setup%cs2(i,j), full, status)
          full%geometry%density_response = setup%density_weight(i,j)*full%geometry%density_response
          call qnm_node_block(full%geometry, setup%grid%s(i), setup%grid%r_e, setup%mass, lam_x(x), setup%m_mode, &
            block, status, unit_jets=unit_jets, unit_gradient=unit_gradient)
          Mprod(:,:,:,x) = 0._wp
          do tt = 1, 3
            do k2 = 1, 10
              call evaluate_potential_closure(full, unit_jets(:,:,k2,tt), unit_gradient(:,:,:,k2,tt), zero_potential, &
                force, velocity, density, pressure, stress, flux, source, status)
              call helicity_components(setup%grid%r(i), setup%grid%mu(j), -eight_pi*stress, Mprod(:,k2,tt,x))
            end do
          end do
          do jj = 1, nt
            v_jets = cmplx(setup%trial_jets(1:3,i,j,jj), 0._wp, wp)
            call evaluate_potential_closure(full, zero_jets, zero_gradient, v_jets, force, velocity, density, &
              pressure, stress, flux, source, status)
            call helicity_components(setup%grid%r(i), setup%grid%mu(j), eight_pi*stress, Bprod(:,jj,x))
          end do
          fk(1:npole) = 1._wp/(slope*lam_x(x)+offset-sigma(1:npole))
          do k = 1, npole
            Mprod(:,:,:,x) = Mprod(:,:,:,x)-fk(k)*Mc(:,:,:,i,j,1+k)
            Bprod(:,1:nt,x) = Bprod(:,1:nt,x)-fk(k)*fast%rhs_coef(:,:,1+k,i,j)
          end do
        end do
        Mc(:,:,:,i,j,1) = Mprod(:,:,:,1)
        fast%rhs_coef(:,:,1,i,j) = Bprod(:,1:nt,1)
        gaps(1) = max(gaps(1), maxval(abs(Mprod(:,:,:,3)-Mprod(:,:,:,1)))/maxval(abs(Mprod(:,:,:,1))))
        gaps(2) = max(gaps(2), maxval(abs(Bprod(:,1:nt,3)-Bprod(:,1:nt,1)))/maxval(abs(Bprod(:,1:nt,1))))
      end do
    end do
    fast%L = 3+fast%np
    allocate(fast%coef(fast%nb,fast%L))
    do b = 1, fast%nb
      do c = 1, fast%L
        if (c <= 3) then
          call move_alloc(terms(b,c-1)%diagonal, fast%coef(b,c)%diagonal)
          if (b > 1) call move_alloc(terms(b,c-1)%lower, fast%coef(b,c)%lower)
          if (b < fast%nb) call move_alloc(terms(b,c-1)%upper, fast%coef(b,c)%upper)
        else
          fast%coef(b,c)%diagonal = 0._wp*fast%coef(b,1)%diagonal
          if (b > 1) fast%coef(b,c)%lower = 0._wp*fast%coef(b,1)%lower
          if (b < fast%nb) fast%coef(b,c)%upper = 0._wp*fast%coef(b,1)%upper
        end if
      end do
    end do
    call scatter_node_blocks(setup, fast, Mc(:,:,:,:,:,1), fast%coef(:,1))
    do k = 1, fast%np
      call scatter_node_blocks(setup, fast, Mc(:,:,:,:,:,1+k), fast%coef(:,3+k))
    end do
    deallocate(Mc)
    fast%t_setup(1) = wall()-t
    t = wall()
    ! Quadrature closure maps: outputs (term, flux_r, flux_theta) for 30 unit u jets and 3 unit V jets.
    allocate(fast%q_sigma(3,n_s,n_mu), fast%q_slope(n_s,n_mu), fast%q_offset(n_s,n_mu))
    allocate(fast%c_coef(3,30,2+fast%np,n_s,n_mu), fast%d_coef(3,3,2+fast%np,n_s,n_mu))
    fast%c_coef = 0._wp; fast%d_coef = 0._wp; fast%q_sigma = 0._wp
    do j = 1, n_mu
      do i = 1, n_s
        if (.not. setup%quad_fluid(i,j)) cycle
        r = setup%grid%r_e*setup%x(i,j)/(1._wp-setup%x(i,j))
        call point_poles(r, setup%grid%mu(j), setup%q(:,:,i,j), setup%Omega, setup%m_mode, setup%qe(i,j), &
          setup%qp(i,j), setup%qcs2(i,j), lam_x(1), base, sigma, residues, npole, slope, offset)
        fast%q_sigma(:,i,j) = sigma; fast%q_slope(i,j) = slope; fast%q_offset(i,j) = offset
        do k = 1, npole
          lam = (sigma(k)-offset)/slope
          pt = base; pt%lambda = lam; pt%s = sigma(k); pt%inverse = residues(:,:,k)
          pt0 = pt; pt0%inverse = zero_inverse
          call quadrature_outputs(pt, lam, Qres(:,:,k))
          call quadrature_outputs(pt0, lam, Qprod(:,:,1))
          Qres(:,:,k) = Qres(:,:,k)-Qprod(:,:,1)
        end do
        do x = 1, 3
          call prepare_potential_point(r, setup%grid%mu(j), setup%q(:,:,i,j), setup%Omega, setup%m_mode, lam_x(x), &
            setup%qe(i,j), setup%qp(i,j), setup%qcs2(i,j), full, status)
          call quadrature_outputs(full, lam_x(x), Qprod(:,:,x))
          poly(:,:,x) = Qprod(:,:,x)
          do k = 1, npole
            poly(:,:,x) = poly(:,:,x)-Qres(:,:,k)/(slope*lam_x(x)+offset-sigma(k))
          end do
        end do
        c1 = (poly(:,:,2)-poly(:,:,1))/(lam_x(2)-lam_x(1))
        fast%c_coef(:,:,1,i,j) = poly(:,1:30,1)-c1(:,1:30)*lam_x(1)
        fast%c_coef(:,:,2,i,j) = c1(:,1:30)
        fast%d_coef(:,:,1,i,j) = poly(:,31:33,1)-c1(:,31:33)*lam_x(1)
        fast%d_coef(:,:,2,i,j) = c1(:,31:33)
        do k = 1, npole
          fast%c_coef(:,:,2+k,i,j) = Qres(:,1:30,k)
          fast%d_coef(:,:,2+k,i,j) = Qres(:,31:33,k)
        end do
        gaps(3) = max(gaps(3), maxval(abs(poly(:,:,3)-(poly(:,:,1)+c1*(lam_x(3)-lam_x(1)))))/maxval(abs(Qprod(:,:,3))))
      end do
    end do
    fast%t_setup(2) = wall()-t
    t = wall()
    ! Interpolation weights (toolkit interp on unit vectors, its stencil rule) and banded Dr.
    allocate(fast%q_ir(n_s,n_mu), fast%q_w(-4:4,n_s,n_mu), e(n_s))
    ds = setup%grid%s(2)-setup%grid%s(1)
    do j = 1, n_mu
      do i = 1, n_s
        xb = setup%x(i,j)
        nearest = min(n_s, max(1, nint((xb-setup%grid%s(1))/ds)+1))
        ir = min(n_s-4, max(5, nearest-1))
        fast%q_ir(i,j) = ir
        do iw = -4, 4
          e = 0._wp; e(ir+iw) = 1._wp
          call interp(setup%grid%s, e, n_s, xb, fast%q_w(iw,i,j))
        end do
      end do
    end do
    allocate(fast%dr_lo(n_s), fast%dr_hi(n_s))
    do i = 1, n_s
      fast%dr_lo(i) = findloc(setup%grid%Dr(i,:) /= 0._wp, .true., dim=1)
      fast%dr_hi(i) = findloc(setup%grid%Dr(i,:) /= 0._wp, .true., dim=1, back=.true.)
    end do
    allocate(fast%Dt(n_mu,n_mu,10), Dt0(n_mu,n_mu), Dtt0(n_mu,n_mu), Dtt(n_mu,n_mu))
    do k = 1, 10
      call angular_derivative_matrices(setup%grid, setup%powers(1,k), setup%powers(2,k), Dt0, Dtt0, &
        fast%Dt(:,:,k), Dtt)
    end do
    fast%t_setup(3) = wall()-t
  contains
    subroutine vacuum_at(lambda, blocks, status)
      complex(wp), intent(in) :: lambda
      type(block_row), allocatable, intent(out) :: blocks(:)
      integer, intent(out) :: status
      real(wp), allocatable :: matrix(:,:), row_scale(:)
      integer :: band
      call assemble_qnm_metric_band(setup%grid, lambda, setup%m_mode, setup%mass, setup%powers, matrix, row_scale, &
        band, status, block_first=fast%block_first, blocks=blocks)
    end subroutine vacuum_at
    ! (term, flux_r, flux_theta) for the 30 unit u jets (t = 1..3) and the 3 unit V jets at a quadrature point.
    subroutine quadrature_outputs(point, lambda, outputs)
      type(potential_point), intent(in) :: point
      complex(wp), intent(in) :: lambda
      complex(wp), intent(out) :: outputs(3,33)
      integer :: tq, kq, bq, oq
      call qnm_node_block(point%geometry, setup%x(i,j), setup%grid%r_e, setup%mass, lambda, setup%m_mode, block, &
        status, unit_jets=unit_jets)
      oq = 0
      do tq = 1, 3
        do kq = 1, 10
          oq = oq+1
          jets = unit_jets(:,:,kq,tq)
          call evaluate_qnm_metric_rows(point%geometry, lambda, setup%m_mode, jets, rows, ricci, lorenz, &
            lorenz_gradient, gradient, status)
          call evaluate_potential_closure(point, jets, gradient, zero_potential, force, velocity, density, pressure, &
            stress, flux, source, status)
          outputs(:,oq) = [lambda*flux(1)+ii*real(setup%m_mode, wp)*flux(4)+source(1)+source(2), flux(2), flux(3)]
        end do
      end do
      do bq = 1, 3
        v_jets = 0._wp; v_jets(bq) = 1._wp
        call evaluate_potential_closure(point, zero_jets, zero_gradient, v_jets, force, velocity, density, pressure, &
          stress, flux, source, status)
        outputs(:,30+bq) = [lambda*flux(1)+ii*real(setup%m_mode, wp)*flux(4)+source(1)+source(2), flux(2), flux(3)]
      end do
    end subroutine quadrature_outputs
  end subroutine prepare_fast

  ! S(omega) from the coefficient form; times(1:5) = operator, LU+solve, jets+interp, quadrature, zggev.
  subroutine evaluate_fast(setup, fast, omega, S, value, status, times)
    use perturbation_grid_mod, only: block_row
    use qnm_tensor_grid_mod, only: block_row_scale
    type(potential_qnm_setup), intent(inout) :: setup
    type(fast_il), intent(in) :: fast
    complex(wp), intent(in) :: omega
    complex(wp), allocatable, intent(out) :: S(:,:)
    complex(wp), intent(out) :: value
    integer, intent(out) :: status
    real(wp), intent(out) :: times(5)
    type(block_row), allocatable :: blocks(:)
    real(wp), allocatable :: row_scale(:)
    complex(wp), allocatable :: rhs(:,:), u3(:,:,:,:,:), vector(:), wts(:,:)
    complex(wp) :: lambda, phi(6), chi, Cq(3,30), Dq(3,3), Y(30,fast%nt), outq(3,fast%nt), sigma0(3)
    real(wp) :: t, residual, rcond, isolation, sx, vol
    integer :: n_s, n_mu, nt, b, first, last, row, c, nphi, i, j, k, tt, jj, ir, ii, index, factorizations, npole
    logical :: finite

    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = fast%nt
    lambda = ii_unit()*omega
    sigma0 = 0._wp
    times = 0._wp
    t = wall()
    allocate(blocks(fast%nb), wts(6,fast%n))
    do row = 1, fast%n
      call row_weights(row, wts(:,row))
    end do
    do b = 1, fast%nb
      first = fast%block_first(b); last = fast%block_first(b+1)-1
      blocks(b)%diagonal = fast%coef(b,1)%diagonal
      if (b > 1) blocks(b)%lower = fast%coef(b,1)%lower
      if (b < fast%nb) blocks(b)%upper = fast%coef(b,1)%upper
      do row = first, last
        do c = 2, fast%L
          if (wts(c,row) == (0._wp, 0._wp)) cycle
          blocks(b)%diagonal(row-first+1,:) = blocks(b)%diagonal(row-first+1,:)+wts(c,row)* &
            fast%coef(b,c)%diagonal(row-first+1,:)
          if (b > 1) blocks(b)%lower(row-first+1,:) = blocks(b)%lower(row-first+1,:)+wts(c,row)* &
            fast%coef(b,c)%lower(row-first+1,:)
          if (b < fast%nb) blocks(b)%upper(row-first+1,:) = blocks(b)%upper(row-first+1,:)+wts(c,row)* &
            fast%coef(b,c)%upper(row-first+1,:)
        end do
      end do
    end do
    call block_row_scale(blocks, fast%block_first, row_scale, finite)
    allocate(rhs(fast%n,nt))
    rhs = 0._wp
    do j = 1, n_mu
      do i = 2, n_s-1
        if (.not. setup%fluid(i,j)) cycle
        call node_basis(2, lambda, fast%np, fast%g_sigma(:,i,j), fast%g_slope(i,j), fast%g_offset(i,j), phi, nphi)
        chi = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, lambda)
        do k = 1, 10
          row = qnm_unknown_index(n_mu, setup%powers, k, i, j)
          do c = 1, nphi
            rhs(row,:) = rhs(row,:)+phi(c)*fast%rhs_coef(k,:,c,i,j)
          end do
          rhs(row,:) = rhs(row,:)/chi
        end do
      end do
    end do
    times(1) = wall()-t
    t = wall()
    call solve_block_system(blocks, fast%block_first, row_scale, rhs, residual, status, factorizations, rcond, &
      skip_rcond=.true., skip_residual=.true.)
    times(2) = wall()-t
    if (status /= NEUTRAL_OK) return
    t = wall()
    ! u jets t = 1..3 on the grid (banded Dr, angular Dt per component).
    allocate(u3(n_s,n_mu,3,10,nt))
    u3 = 0._wp
    do k = 1, 10
      do j = 1, n_mu
        do i = 1, n_s
          index = qnm_unknown_index(n_mu, setup%powers, k, i, j)
          if (index > 0) u3(i,j,1,k,:) = rhs(index,:)
        end do
      end do
      do j = 1, n_mu
        do i = 1, n_s
          u3(i,j,2,k,:) = matmul(setup%grid%Dr(i,fast%dr_lo(i):fast%dr_hi(i)), u3(fast%dr_lo(i):fast%dr_hi(i),j,1,k,:))
        end do
      end do
      do i = 1, n_s
        u3(i,:,3,k,:) = matmul(fast%Dt(:,:,k), u3(i,:,1,k,:))
      end do
    end do
    times(3) = wall()-t
    t = wall()
    allocate(S(nt,nt))
    S = 0._wp
    do j = 1, n_mu
      do i = 1, n_s
        if (.not. setup%quad_fluid(i,j)) cycle
        sx = setup%x(i,j)
        ir = fast%q_ir(i,j)
        do tt = 1, 3
          do k = 1, 10
            Y((tt-1)*10+k,:) = matmul(fast%q_w(:,i,j), u3(ir-4:ir+4,j,tt,k,:))
          end do
        end do
        call node_basis(3, lambda, fast%np, fast%q_sigma(:,i,j), fast%q_slope(i,j), fast%q_offset(i,j), phi, nphi)
        Cq = 0._wp; Dq = 0._wp
        do c = 1, nphi
          Cq = Cq+phi(c)*fast%c_coef(:,:,c,i,j)
          Dq = Dq+phi(c)*fast%d_coef(:,:,c,i,j)
        end do
        chi = outgoing_factor(sx, setup%grid%r_e, setup%mass, lambda)
        outq = chi*matmul(Cq, Y)+matmul(Dq, cmplx(setup%quad_trials(:,i,j,:), 0._wp, wp))
        vol = setup%volume(i,j)
        do jj = 1, nt
          S(:,jj) = S(:,jj)+vol*(setup%quad_trials(1,i,j,:)*outq(1,jj)-setup%quad_trials(2,i,j,:)*outq(2,jj)- &
            setup%quad_trials(3,i,j,:)*outq(3,jj))
        end do
      end do
    end do
    times(4) = wall()-t
    t = wall()
    allocate(vector(nt))
    call smallest_qnm_eigenvalue(S, setup%gram, value, vector, isolation, status)
    times(5) = wall()-t
  contains
    complex(wp) function ii_unit()
      ii_unit = (0._wp, 1._wp)
    end function ii_unit
    subroutine row_weights(row, w)
      integer, intent(in) :: row
      complex(wp), intent(out) :: w(6)
      integer :: nc, rr, i, j, nphi
      nc = count(sum(setup%powers, dim=1) == 0)
      i = 1; j = 1
      if (row > nc) then
        rr = row-nc-1
        i = 2+rr/(10*n_mu)
        j = 1+mod(rr/10, n_mu)
      end if
      npole = 0
      if (i >= 2 .and. i <= n_s-1) then
        if (setup%fluid(i,j)) npole = fast%np
      end if
      if (npole > 0) then
        call node_basis(1, lambda, npole, fast%g_sigma(:,i,j), fast%g_slope(i,j), fast%g_offset(i,j), w, nphi)
      else
        call node_basis(1, lambda, 0, sigma0, (0._wp, 0._wp), (0._wp, 0._wp), w, nphi)
      end if
    end subroutine row_weights
  end subroutine evaluate_fast

  ! Fast evaluation against production at test frequencies.
  subroutine fast_check(setup, omega0, omegas, tests)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: omega0, omegas(6), tests(:)
    type(fast_il) :: fast
    complex(wp), allocatable :: S(:,:), S_prod(:,:)
    complex(wp) :: value, value_prod
    real(wp) :: times(5), t, tp, gap, gaps(3)
    integer :: status, k, c, b, nnz(6)
    real(wp) :: largest
    t = wall()
    call prepare_fast(setup, fast, omega0*omegas, gaps)
    write(*,'(A,4F9.3,A,F9.3,A,I2,A,I2)') 'ILB_FAST setup s (matter+rhs+scatter, quadrature maps, weights, vacuum terms): ', &
      fast%t_setup, '  total ', wall()-t, '  poles ', fast%np, '  L ', fast%L
    write(*,'(A,3ES11.3)') 'ILB_FAST held-out gaps of the structural form (matter, rhs, quadrature): ', gaps
    ! sparsity of the non-constant coefficient terms (entries above 1e-14 of the block's largest constant entry)
    nnz = 0
    do b = 1, fast%nb
      largest = maxval(abs(fast%coef(b,1)%diagonal))
      do c = 1, fast%L
        nnz(c) = nnz(c)+count(abs(fast%coef(b,c)%diagonal) > 1.e-14_wp*largest)
        if (b > 1) nnz(c) = nnz(c)+count(abs(fast%coef(b,c)%lower) > 1.e-14_wp*largest)
        if (b < fast%nb) nnz(c) = nnz(c)+count(abs(fast%coef(b,c)%upper) > 1.e-14_wp*largest)
      end do
    end do
    write(*,'(A,6I11)') 'ILB_FAST block-storage entries above 1e-14 per term [1, l, l^2, poles]: ', nnz(1:fast%L)
    do k = 1, size(tests)
      call evaluate_fast(setup, fast, tests(k), S, value, status, times)
      tp = wall()
      call evaluate_potential_qnm(setup, tests(k), value_prod, status, pencil=S_prod)
      tp = wall()-tp
      gap = sqrt(sum(abs(S-S_prod)**2))/sqrt(sum(abs(S_prod)**2))
      write(*,'(A,2ES12.4,A,ES10.3,A,2ES12.4,A,2ES12.4)') 'ILB_FAST omega ', tests(k), '  |S-S_prod|_F/|S_prod|_F ', &
        gap, '  mu ', value, '  mu_prod ', value_prod
      write(*,'(A,5F8.4,A,F8.4,A,F8.3)') 'ILB_FAST times (operator, LU+solve, jets, quadrature, zggev) ', times, &
        '  total ', sum(times), '  production ', tp
    end do
  end subroutine fast_check
  ! Row weights of the operator terms [1, l, l^2, f_k] (deriv: their lambda derivatives) on every complex row.
  subroutine operator_weights(setup, fast, lambda, deriv, wts)
    type(potential_qnm_setup), intent(in) :: setup
    type(fast_il), intent(in) :: fast
    complex(wp), intent(in) :: lambda
    logical, intent(in) :: deriv
    complex(wp), intent(out) :: wts(:,:)
    complex(wp) :: f
    integer :: nc, row, rr, i, j, k, n_s, n_mu
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu
    nc = count(sum(setup%powers, dim=1) == 0)
    wts = 0._wp
    do row = 1, fast%n
      if (deriv) then
        wts(1:3,row) = [(0._wp, 0._wp), (1._wp, 0._wp), 2._wp*lambda]
      else
        wts(1:3,row) = [(1._wp, 0._wp), lambda, lambda*lambda]
      end if
      if (row <= nc) cycle
      rr = row-nc-1
      i = 2+rr/(10*n_mu); j = 1+mod(rr/10, n_mu)
      if (i > n_s-1) cycle
      if (.not. setup%fluid(i,j)) cycle
      do k = 1, fast%np
        f = 1._wp/(fast%g_slope(i,j)*lambda+fast%g_offset(i,j)-fast%g_sigma(k,i,j))
        wts(3+k,row) = merge(-fast%g_slope(i,j)*f*f, f, deriv)
      end do
    end do
  end subroutine operator_weights

  subroutine operator_blocks(setup, fast, lambda, deriv, blocks)
    type(potential_qnm_setup), intent(in) :: setup
    type(fast_il), intent(in) :: fast
    complex(wp), intent(in) :: lambda
    logical, intent(in) :: deriv
    type(block_row), allocatable, intent(out) :: blocks(:)
    complex(wp), allocatable :: wts(:,:)
    integer :: b, first, last, row, c, r
    allocate(blocks(fast%nb), wts(6,fast%n))
    call operator_weights(setup, fast, lambda, deriv, wts)
    do b = 1, fast%nb
      first = fast%block_first(b); last = fast%block_first(b+1)-1
      blocks(b)%diagonal = 0._wp*fast%coef(b,1)%diagonal
      if (b > 1) blocks(b)%lower = 0._wp*fast%coef(b,1)%lower
      if (b < fast%nb) blocks(b)%upper = 0._wp*fast%coef(b,1)%upper
      do row = first, last
        r = row-first+1
        do c = 1, fast%L
          if (wts(c,row) == (0._wp, 0._wp)) cycle
          blocks(b)%diagonal(r,:) = blocks(b)%diagonal(r,:)+wts(c,row)*fast%coef(b,c)%diagonal(r,:)
          if (b > 1) blocks(b)%lower(r,:) = blocks(b)%lower(r,:)+wts(c,row)*fast%coef(b,c)%lower(r,:)
          if (b < fast%nb) blocks(b)%upper(r,:) = blocks(b)%upper(r,:)+wts(c,row)*fast%coef(b,c)%upper(r,:)
        end do
      end do
    end do
  end subroutine operator_blocks

  ! y = A x for unfactored block-tridiagonal blocks.
  subroutine block_matvec(fast, blocks, x, y)
    use lapack_interfaces_mod, only: zgemm
    type(fast_il), intent(in) :: fast
    type(block_row), intent(in) :: blocks(:)
    complex(wp), intent(in) :: x(:,:)
    complex(wp), allocatable, intent(out) :: y(:,:)
    complex(wp), parameter :: one = (1._wp, 0._wp)
    integer :: b, f0, l0, nrhs, sb
    nrhs = size(x,2)
    allocate(y(size(x,1),nrhs))
    y = 0._wp
    do b = 1, fast%nb
      f0 = fast%block_first(b); l0 = fast%block_first(b+1)-1; sb = l0-f0+1
      call zgemm('N', 'N', sb, nrhs, sb, one, blocks(b)%diagonal, sb, x(f0:l0,:), sb, one, y(f0:l0,:), sb)
      if (b > 1) call zgemm('N', 'N', sb, nrhs, f0-fast%block_first(b-1), one, blocks(b)%lower, sb, &
        x(fast%block_first(b-1):f0-1,:), f0-fast%block_first(b-1), one, y(f0:l0,:), sb)
      if (b < fast%nb) call zgemm('N', 'N', sb, nrhs, fast%block_first(b+2)-l0-1, one, blocks(b)%upper, sb, &
        x(l0+1:fast%block_first(b+2)-1,:), fast%block_first(b+2)-l0-1, one, y(f0:l0,:), sb)
    end do
  end subroutine block_matvec

  ! rhs(lambda) = B(lambda)/chi and its lambda derivative.
  subroutine rhs_at(setup, fast, lambda, rhs, drhs)
    type(potential_qnm_setup), intent(in) :: setup
    type(fast_il), intent(in) :: fast
    complex(wp), intent(in) :: lambda
    complex(wp), allocatable, intent(out) :: rhs(:,:), drhs(:,:)
    complex(wp) :: f, chi, db(fast%nt), bv(fast%nt)
    real(wp) :: phase
    integer :: i, j, k, c, row
    allocate(rhs(fast%n,fast%nt), drhs(fast%n,fast%nt))
    rhs = 0._wp; drhs = 0._wp
    do j = 1, setup%grid%n_mu
      do i = 2, setup%grid%n_s-1
        if (.not. setup%fluid(i,j)) cycle
        chi = outgoing_factor(setup%grid%s(i), setup%grid%r_e, setup%mass, lambda)
        phase = setup%grid%r_e*setup%grid%s(i)/(1._wp-setup%grid%s(i))-2._wp*setup%mass*log(1._wp-setup%grid%s(i))
        do k = 1, 10
          row = qnm_unknown_index(setup%grid%n_mu, setup%powers, k, i, j)
          bv = fast%rhs_coef(k,:,1,i,j); db = 0._wp
          do c = 1, fast%np
            f = 1._wp/(fast%g_slope(i,j)*lambda+fast%g_offset(i,j)-fast%g_sigma(c,i,j))
            bv = bv+f*fast%rhs_coef(k,:,1+c,i,j)
            db = db-fast%g_slope(i,j)*f*f*fast%rhs_coef(k,:,1+c,i,j)
          end do
          rhs(row,:) = bv/chi
          drhs(row,:) = db/chi+phase*bv/chi
        end do
      end do
    end do
  end subroutine rhs_at

  ! S = D + C U and, with dU, dS/dlambda.
  subroutine project_s(setup, fast, lambda, U, S, dU, dS)
    type(potential_qnm_setup), intent(in) :: setup
    type(fast_il), intent(in) :: fast
    complex(wp), intent(in) :: lambda, U(:,:)
    complex(wp), allocatable, intent(out) :: S(:,:)
    complex(wp), intent(in), optional :: dU(:,:)
    complex(wp), allocatable, intent(out), optional :: dS(:,:)
    complex(wp), allocatable :: u3(:,:,:,:,:), du3(:,:,:,:,:)
    complex(wp) :: phi(6), dphi(6), chi, Cq(3,30), Dq(3,3), dCq(3,30), dDq(3,3), Y(30,fast%nt), dY(30,fast%nt)
    complex(wp) :: outq(3,fast%nt), doutq(3,fast%nt), f, V(3,fast%nt)
    real(wp) :: sx, vol, phase
    integer :: n_s, n_mu, nt, i, j, k, tt, jj, ir, c
    logical :: with_d
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = fast%nt
    with_d = present(dU) .and. present(dS)
    call jets3(U, u3)
    if (with_d) call jets3(dU, du3)
    allocate(S(nt,nt))
    S = 0._wp
    if (with_d) then
      allocate(dS(nt,nt))
      dS = 0._wp
    end if
    do j = 1, n_mu
      do i = 1, n_s
        if (.not. setup%quad_fluid(i,j)) cycle
        sx = setup%x(i,j)
        ir = fast%q_ir(i,j)
        do tt = 1, 3
          do k = 1, 10
            Y((tt-1)*10+k,:) = matmul(fast%q_w(:,i,j), u3(ir-4:ir+4,j,tt,k,:))
            if (with_d) dY((tt-1)*10+k,:) = matmul(fast%q_w(:,i,j), du3(ir-4:ir+4,j,tt,k,:))
          end do
        end do
        phi = 0._wp; dphi = 0._wp
        phi(1:2) = [(1._wp, 0._wp), lambda]; dphi(2) = 1._wp
        do c = 1, fast%np
          f = 1._wp/(fast%q_slope(i,j)*lambda+fast%q_offset(i,j)-fast%q_sigma(c,i,j))
          phi(2+c) = f; dphi(2+c) = -fast%q_slope(i,j)*f*f
        end do
        Cq = 0._wp; Dq = 0._wp; dCq = 0._wp; dDq = 0._wp
        do c = 1, 2+fast%np
          Cq = Cq+phi(c)*fast%c_coef(:,:,c,i,j); Dq = Dq+phi(c)*fast%d_coef(:,:,c,i,j)
          dCq = dCq+dphi(c)*fast%c_coef(:,:,c,i,j); dDq = dDq+dphi(c)*fast%d_coef(:,:,c,i,j)
        end do
        chi = outgoing_factor(sx, setup%grid%r_e, setup%mass, lambda)
        phase = setup%grid%r_e*sx/(1._wp-sx)-2._wp*setup%mass*log(1._wp-sx)
        V = cmplx(setup%quad_trials(:,i,j,:), 0._wp, wp)
        outq = chi*matmul(Cq, Y)+matmul(Dq, V)
        vol = setup%volume(i,j)
        do jj = 1, nt
          S(:,jj) = S(:,jj)+vol*(setup%quad_trials(1,i,j,:)*outq(1,jj)-setup%quad_trials(2,i,j,:)*outq(2,jj)- &
            setup%quad_trials(3,i,j,:)*outq(3,jj))
        end do
        if (with_d) then
          doutq = chi*(matmul(dCq, Y)+matmul(Cq, dY)-phase*matmul(Cq, Y))+matmul(dDq, V)
          do jj = 1, nt
            dS(:,jj) = dS(:,jj)+vol*(setup%quad_trials(1,i,j,:)*doutq(1,jj)-setup%quad_trials(2,i,j,:)*doutq(2,jj)- &
              setup%quad_trials(3,i,j,:)*doutq(3,jj))
          end do
        end if
      end do
    end do
  contains
    subroutine jets3(sol, w3)
      complex(wp), intent(in) :: sol(:,:)
      complex(wp), allocatable, intent(out) :: w3(:,:,:,:,:)
      integer :: i, j, k, index
      allocate(w3(n_s,n_mu,3,10,nt))
      w3 = 0._wp
      do k = 1, 10
        do j = 1, n_mu
          do i = 1, n_s
            index = qnm_unknown_index(n_mu, setup%powers, k, i, j)
            if (index > 0) w3(i,j,1,k,:) = sol(index,:)
          end do
        end do
        do j = 1, n_mu
          do i = 1, n_s
            w3(i,j,2,k,:) = matmul(setup%grid%Dr(i,fast%dr_lo(i):fast%dr_hi(i)), &
              w3(fast%dr_lo(i):fast%dr_hi(i),j,1,k,:))
          end do
        end do
        do i = 1, n_s
          w3(i,:,3,k,:) = matmul(fast%Dt(:,:,k), w3(i,:,1,k,:))
        end do
      end do
    end subroutine jets3
  end subroutine project_s

  ! Smallest eigenvalue mu of (S, G), with d mu/d lambda = y^H dS x / (y^H G x) (left and right eigenvectors).
  subroutine mu_and_slope(S, dS, G, mu, dmu, status)
    use lapack_interfaces_mod, only: zggev
    complex(wp), intent(in) :: S(:,:), dS(:,:)
    real(wp), intent(in) :: G(:,:)
    complex(wp), intent(out) :: mu, dmu
    integer, intent(out) :: status
    complex(wp), allocatable :: a(:,:), b(:,:), alpha(:), beta(:), vl(:,:), vr(:,:), work(:)
    real(wp), allocatable :: rwork(:), modulus(:)
    integer :: n, info, best, i
    n = size(S,1)
    allocate(a(n,n), b(n,n), alpha(n), beta(n), vl(n,n), vr(n,n), work(8*n), rwork(8*n), modulus(n))
    a = S; b = cmplx(G, 0._wp, wp)
    call zggev('V', 'V', n, a, n, b, n, alpha, beta, vl, n, vr, n, work, size(work), rwork, info)
    status = info
    modulus = huge(1._wp)
    do i = 1, n
      if (abs(beta(i)) > tiny(1._wp)) modulus(i) = abs(alpha(i)/beta(i))
    end do
    best = minloc(modulus, dim=1)
    mu = alpha(best)/beta(best)
    dmu = dot_product(vl(:,best), matmul(dS, vr(:,best)))/dot_product(vl(:,best), matmul(cmplx(G, 0._wp, wp), vr(:,best)))
  end subroutine mu_and_slope

  ! One exact evaluation with derivative: S, dS/dlambda, U, dU; keeps the factored blocks for re-use.
  subroutine evaluate_fast_d(setup, fast, omega, S, dS, U, dU, blocks, row_scale, factor, status, times)
    use perturbation_grid_mod, only: block_sample_factor
    use qnm_tensor_grid_mod, only: block_row_scale
    type(potential_qnm_setup), intent(in) :: setup
    type(fast_il), intent(in) :: fast
    complex(wp), intent(in) :: omega
    complex(wp), allocatable, intent(out) :: S(:,:), dS(:,:), U(:,:), dU(:,:)
    type(block_row), allocatable, intent(out) :: blocks(:)
    real(wp), allocatable, intent(out) :: row_scale(:)
    type(block_sample_factor), intent(out) :: factor
    integer, intent(out) :: status
    real(wp), intent(out) :: times(5)
    type(block_row), allocatable :: dblocks(:)
    complex(wp), allocatable :: drhs(:,:), w(:,:)
    complex(wp) :: lambda
    real(wp) :: t, residual, rcond
    integer :: factorizations
    logical :: finite
    lambda = (0._wp, 1._wp)*omega
    times = 0._wp
    t = wall()
    call operator_blocks(setup, fast, lambda, .false., blocks)
    call block_row_scale(blocks, fast%block_first, row_scale, finite)
    call rhs_at(setup, fast, lambda, U, drhs)
    times(1) = wall()-t
    t = wall()
    call solve_block_system(blocks, fast%block_first, row_scale, U, residual, status, factorizations, rcond, &
      skip_rcond=.true., sample_factor=factor, skip_residual=.true.)
    times(2) = wall()-t
    if (status /= NEUTRAL_OK) return
    t = wall()
    call operator_blocks(setup, fast, lambda, .true., dblocks)
    call block_matvec(fast, dblocks, U, w)
    dU = drhs-w
    times(3) = wall()-t
    t = wall()
    call solve_block_system(blocks, fast%block_first, row_scale, dU, residual, status, factorizations, rcond, &
      skip_rcond=.true., sample_factor=factor, skip_residual=.true.)
    times(4) = wall()-t
    t = wall()
    call project_s(setup, fast, lambda, U, S, dU, dS)
    times(5) = wall()-t
  end subroutine evaluate_fast_d

  ! Newton with the exact derivative against Muller (production driver) on the same fast evaluation, from
  ! predictors offset from the root; then frozen-factor refinement near a factored frequency.
  subroutine newton_check(setup, omega0, offsets)
    use perturbation_grid_mod, only: block_sample_factor
    use qnm_mode_mod, only: muller_qnm_root
    use qnm_tensor_grid_mod, only: block_row_scale
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: omega0
    real(wp), intent(in) :: offsets(:)
    type(fast_il) :: fast
    type(block_row), allocatable :: blocks(:), blocks1(:)
    type(block_sample_factor) :: factor
    real(wp), allocatable :: row_scale(:)
    complex(wp), allocatable :: S(:,:), dS(:,:), U(:,:), dU(:,:), S2(:,:), U1(:,:), rhs1(:,:), drhs1(:,:), r(:,:)
    complex(wp), allocatable :: S_fd(:,:), Sp(:,:), Sm(:,:), Sx(:,:)
    complex(wp) :: omega, mu, dmu, root, value, start, step, lam0, lam1, root_muller
    real(wp) :: times(5), gaps(3), t, residual, rcond, h, t_newton, t_muller, rnorm, bnorm
    integer :: status, k, it, evaluations, iterations, factorizations, n_eval_muller, d
    logical :: finite
    real(wp), parameter :: deltas(5) = [1.e-4_wp, 1.e-3_wp, 1.e-2_wp, 5.e-2_wp, 2.e-1_wp]

    call prepare_fast(setup, fast, omega0*[(1._wp,0.7_wp), (0.4_wp,-0.9_wp), (1.6_wp,0.3_wp), (1._wp,0._wp), &
      (1._wp,0._wp), (1._wp,0._wp)], gaps)
    ! Reference root: Newton to stagnation from omega0.
    omega = omega0
    do it = 1, 12
      call evaluate_fast_d(setup, fast, omega, S, dS, U, dU, blocks, row_scale, factor, status, times)
      call mu_and_slope(S, dS, setup%gram, mu, dmu, status)
      step = -mu/((0._wp, 1._wp)*dmu)
      omega = omega+step
      if (abs(step) <= 1.e-13_wp*abs(omega)) exit
    end do
    root = omega
    write(*,'(A,2ES24.15,A,I3)') 'ILB_NEWTON reference root ', root, '  Newton steps ', it
    ! Derivative check by central difference of S (h = 1e-5 relative).
    h = 1.e-5_wp*abs(root)
    call evaluate_fast_d(setup, fast, root, S, dS, U, dU, blocks, row_scale, factor, status, times)
    write(*,'(A,5F8.4,A,F8.4)') 'ILB_NEWTON times (operator+rhs, LU+solve, A''U, dU solve, S and dS) ', times, &
      '  total ', sum(times)
    call plain_s(root+h, Sp); call plain_s(root-h, Sm)
    S_fd = (Sp-Sm)/(2._wp*h*(0._wp, 1._wp))
    write(*,'(A,ES11.3)') 'ILB_NEWTON |dS - central difference|_F/|dS|_F: ', sqrt(sum(abs(dS-S_fd)**2))/sqrt(sum(abs(dS)**2))
    do k = 1, size(offsets)
      start = root*(1._wp+offsets(k))
      ! Newton from the predictor.
      omega = start
      t = wall()
      do it = 1, 30
        call evaluate_fast_d(setup, fast, omega, S, dS, U, dU, blocks, row_scale, factor, status, times)
        call mu_and_slope(S, dS, setup%gram, mu, dmu, status)
        step = -mu/((0._wp, 1._wp)*dmu)
        omega = omega+step
        if (abs(step) <= 1.e-10_wp*abs(omega)) exit
      end do
      t_newton = wall()-t
      evaluations = 0
      t = wall()
      call muller_qnm_root(mu_fast, start*[(1._wp, 0._wp), (1.001_wp, 0._wp), (0.999_wp, 0._wp)], 1.e-10_wp, 30, &
        root_muller, value, iterations, status)
      t_muller = wall()-t
      n_eval_muller = evaluations
      write(*,'(A,ES9.1,A,I3,A,ES10.2,A,F7.2,A,I3,A,I3,A,ES10.2,A,F7.2)') 'ILB_NEWTON predictor offset ', offsets(k), &
        '  Newton LUs ', it, '  |root gap| ', abs(omega-root)/abs(root), '  s ', t_newton, '  Muller evaluations ', &
        n_eval_muller, ' status ', status, '  |root gap| ', abs(root_muller-root)/abs(root), '  s ', t_muller
    end do
    ! Frozen-factor refinement: factor at omega_0 = root (1 + 1e-3), evaluate at omega_0 (1 + delta).
    omega = root*(1._wp+1.e-3_wp)
    call evaluate_fast_d(setup, fast, omega, S, dS, U, dU, blocks, row_scale, factor, status, times)
    lam0 = (0._wp, 1._wp)*omega
    do d = 1, size(deltas)
      lam1 = lam0*(1._wp+deltas(d))
      call plain_s(lam1/(0._wp, 1._wp), Sx)
      call operator_blocks(setup, fast, lam1, .false., blocks1)
      call rhs_at(setup, fast, lam1, rhs1, drhs1)
      bnorm = sqrt(sum(abs(rhs1)**2))
      U1 = U+(lam1-lam0)*dU
      t = wall()
      do it = 1, 40
        call block_matvec(fast, blocks1, U1, r)
        r = rhs1-r
        rnorm = sqrt(sum(abs(r)**2))/bnorm
        if (rnorm <= 1.e-13_wp) exit
        call solve_block_system(blocks, fast%block_first, row_scale, r, residual, status, factorizations, rcond, &
          skip_rcond=.true., sample_factor=factor, skip_residual=.true.)
        U1 = U1+r
        if (it <= 3) write(*,'(A,ES9.1,A,I3,A,ES10.2)') 'ILB_FROZEN delta ', deltas(d), '  iteration ', it, &
          '  relative residual before the correction ', rnorm
      end do
      t = wall()-t
      call project_s(setup, fast, lam1, U1, S2)
      write(*,'(A,ES9.1,A,I3,A,ES10.2,A,ES10.2,A,F7.3)') 'ILB_FROZEN delta ', deltas(d), '  corrections ', it-1, &
        '  final residual ', rnorm, '  |S-S_fresh|_F/|S|_F ', sqrt(sum(abs(S2-Sx)**2))/sqrt(sum(abs(Sx)**2)), '  s ', t
      deallocate(blocks1)
    end do
  contains
    subroutine plain_s(om, Sout)
      complex(wp), intent(in) :: om
      complex(wp), allocatable, intent(out) :: Sout(:,:)
      complex(wp) :: val
      real(wp) :: tm(5)
      integer :: st
      call evaluate_fast(setup, fast, om, Sout, val, st, tm)
    end subroutine plain_s
    subroutine mu_fast(om, val, st)
      complex(wp), intent(in) :: om
      complex(wp), intent(out) :: val
      integer, intent(out) :: st
      complex(wp), allocatable :: Sloc(:,:)
      real(wp) :: tm(5)
      call evaluate_fast(setup, fast, om, Sloc, val, st, tm)
      evaluations = evaluations+1
    end subroutine mu_fast
  end subroutine newton_check
  ! Reduced-basis model of the metric response on a real window: V = orth[U(l_i), dU/dl(l_i)] at K Chebyshev
  ! samples (hermite) or V = orth[U(l_i)]; at a test frequency the row-scaled least-squares solution of
  ! A(l) V y = B(l), S_model = D(l) + C(l) V y, with the closure exact. Compared with entrywise Chebyshev
  ! interpolation of S through n_c true samples. Errors: largest |S_model - S|_F/|S|_F over the test frequencies.
  subroutine model_check(setup, lo, hi, damping)
    use perturbation_grid_mod, only: block_sample_factor
    use qnm_tensor_grid_mod, only: block_row_scale
    type(potential_qnm_setup), intent(inout) :: setup
    real(wp), intent(in) :: lo, hi, damping
    integer, parameter :: n_test = 15, k_max = 8
    type(fast_il) :: fast
    type(block_row), allocatable :: blocks(:)
    type(block_sample_factor) :: factor
    real(wp), allocatable :: row_scale(:), rwork(:)
    complex(wp), allocatable :: S(:,:), dS(:,:), U(:,:), dU(:,:), V(:,:), AV(:,:), rhs(:,:), drhs(:,:), Sm(:,:)
    complex(wp), allocatable :: Strue(:,:,:), basis(:,:,:), dbasis(:,:,:), tau(:), work(:), y(:,:), Ssamp(:,:,:)
    complex(wp), allocatable :: Scheb(:,:), Um(:,:)
    complex(wp) :: tests(n_test), omega, lambda, mu, mu_true(n_test), mu_m
    real(wp) :: gaps(3), times(5), t, err(3), nodes(4*k_max), w, t_sample, isolation, err_g(2), band(2), edge
    complex(wp), allocatable :: red(:,:), redb(:,:), AVs(:,:), rhss(:,:)
    integer, allocatable :: piv(:)
    integer :: status, k, kk, i, j, nt, n, r, info, variant, nc, lwork
    logical :: finite
    external :: zgeqrf, zungqr, zgels, zgesv

    nt = setup%nt
    omega = cmplx(0.5_wp*(lo+hi), 0._wp, wp)
    call prepare_fast(setup, fast, omega*[(1._wp,0.7_wp), (0.4_wp,-0.9_wp), (1.6_wp,0.3_wp), (1._wp,0._wp), &
      (1._wp,0._wp), (1._wp,0._wp)], gaps)
    n = fast%n
    ! Refused band in omega: s = +-kappa at any fluid grid or quadrature node.
    band = [huge(1._wp), -huge(1._wp)]
    if (fast%np == 3) then
      do j = 1, setup%grid%n_mu
        do i = 1, setup%grid%n_s
          if (setup%quad_fluid(i,j)) then
            do kk = 2, 3
              edge = real((fast%q_sigma(kk,i,j)-fast%q_offset(i,j))/fast%q_slope(i,j)/(0._wp, 1._wp), wp)
              band = [min(band(1), edge), max(band(2), edge)]
            end do
          end if
          if (i >= 2 .and. i <= setup%grid%n_s-1) then
            if (setup%fluid(i,j)) then
              do kk = 2, 3
                edge = real((fast%g_sigma(kk,i,j)-fast%g_offset(i,j))/fast%g_slope(i,j)/(0._wp, 1._wp), wp)
                band = [min(band(1), edge), max(band(2), edge)]
              end do
            end if
          end if
        end do
      end do
      write(*,'(A,2F12.6,A,F12.6)') 'ILB_MODEL node poles span omega in ', band, '  corotation ', &
        -real(setup%m_mode, wp)*setup%Omega
    end if
    allocate(Strue(nt,nt,n_test), basis(n,nt,k_max), dbasis(n,nt,k_max), Ssamp(nt,nt,4*k_max), Scheb(nt,nt))
    do i = 1, n_test
      tests(i) = cmplx(lo+(hi-lo)*(real(i, wp)-0.37_wp)/real(n_test, wp), damping, wp)
      call evaluate_fast(setup, fast, tests(i), S, mu_true(i), status, times)
      Strue(:,:,i) = S
    end do
    do k = 2, k_max
      t = wall()
      do kk = 1, k
        nodes(kk) = 0.5_wp*(lo+hi)+0.5_wp*(hi-lo)*cos(acos(-1._wp)*(real(kk, wp)-0.5_wp)/real(k, wp))
        call evaluate_fast_d(setup, fast, cmplx(nodes(kk), damping, wp), S, dS, U, dU, blocks, row_scale, factor, &
          status, times)
        if (status /= NEUTRAL_OK) error stop 'model_check: sample refused'
        basis(:,:,kk) = U; dbasis(:,:,kk) = dU
        deallocate(blocks)
      end do
      t_sample = wall()-t
      do variant = 1, 2
        r = variant*nt*k
        if (allocated(V)) deallocate(V, tau, work)
        allocate(V(n,r), tau(r), work(64*r))
        do kk = 1, k
          V(:,(kk-1)*variant*nt+1:(kk-1)*variant*nt+nt) = basis(:,:,kk)
          if (variant == 2) V(:,(kk-1)*2*nt+nt+1:kk*2*nt) = dbasis(:,:,kk)
        end do
        do j = 1, r
          V(:,j) = V(:,j)/sqrt(sum(abs(V(:,j))**2))
        end do
        call zgeqrf(n, r, V, n, tau, work, size(work), info)
        call zungqr(n, r, r, V, n, tau, work, size(work), info)
        err(variant) = 0._wp; err_g(variant) = 0._wp
        do i = 1, n_test
          lambda = (0._wp, 1._wp)*tests(i)
          call operator_blocks(setup, fast, lambda, .false., blocks)
          call block_row_scale(blocks, fast%block_first, row_scale, finite)
          call block_matvec(fast, blocks, V, AV)
          call rhs_at(setup, fast, lambda, rhs, drhs)
          do j = 1, n
            AV(j,:) = AV(j,:)/row_scale(j); rhs(j,:) = rhs(j,:)/row_scale(j)
          end do
          if (allocated(work)) deallocate(work)
          lwork = 64*r+n
          allocate(work(lwork))
          ! Galerkin with the same basis on the row-scaled system: V^H A V y = V^H b.
          red = matmul(conjg(transpose(V)), AV); redb = matmul(conjg(transpose(V)), rhs)
          if (allocated(piv)) deallocate(piv)
          allocate(piv(r))
          call zgesv(r, nt, red, r, piv, redb, r, info)
          if (info /= 0) error stop 'model_check: zgesv failed'
          Um = matmul(V, redb)
          call project_s(setup, fast, lambda, Um, Sm)
          err_g(variant) = max(err_g(variant), sqrt(sum(abs(Sm-Strue(:,:,i))**2))/sqrt(sum(abs(Strue(:,:,i))**2)))
          call zgels('N', n, r, nt, AV, n, rhs, n, work, lwork, info)
          if (info /= 0) error stop 'model_check: zgels failed'
          Um = matmul(V, rhs(1:r,:))
          call project_s(setup, fast, lambda, Um, Sm)
          err(variant) = max(err(variant), sqrt(sum(abs(Sm-Strue(:,:,i))**2))/sqrt(sum(abs(Strue(:,:,i))**2)))
          deallocate(blocks)
        end do
      end do
      write(*,'(A,I3,A,ES10.2,A,ES10.2,A,ES10.2,A,ES10.2,A,F7.2)') 'ILB_MODEL factorizations ', k, &
        '  least squares, values: ', err(1), '  values + derivatives: ', err(2), '  Galerkin, values: ', err_g(1), &
        '  values + derivatives: ', err_g(2), '   sampling s ', t_sample
    end do
    ! Entrywise Chebyshev interpolation of S through n_c true samples (first-kind nodes, barycentric form).
    do nc = 4, 4*k_max, 4
      do kk = 1, nc
        nodes(kk) = 0.5_wp*(lo+hi)+0.5_wp*(hi-lo)*cos(acos(-1._wp)*(real(kk, wp)-0.5_wp)/real(nc, wp))
        call evaluate_fast(setup, fast, cmplx(nodes(kk), damping, wp), S, mu, status, times)
        Ssamp(:,:,kk) = S
      end do
      err(3) = 0._wp
      do i = 1, n_test
        Scheb = 0._wp; mu = 0._wp
        do kk = 1, nc
          w = (-1._wp)**(kk-1)*sin(acos(-1._wp)*(real(kk, wp)-0.5_wp)/real(nc, wp))/(real(tests(i), wp)-nodes(kk))
          Scheb = Scheb+w*Ssamp(:,:,kk); mu = mu+w
        end do
        Scheb = Scheb/mu
        err(3) = max(err(3), sqrt(sum(abs(Scheb-Strue(:,:,i))**2))/sqrt(sum(abs(Strue(:,:,i))**2)))
      end do
      write(*,'(A,I3,A,ES10.2)') 'ILB_MODEL Chebyshev interpolation of S, true samples ', nc, '  error: ', err(3)
    end do
  end subroutine model_check
end module il_bench_mod
