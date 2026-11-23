! Scratch generalization of potential_qnm_mod's evaluate_potential_form at 72a9020.
! Taylor coefficients are divided by k!, in lambda = i omega. The unmodified library
! supplies setup, vacuum evaluation, assembly, block solves, phase and field jets.
module il_jet_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT, NEUTRAL_DEGENERATE
  use toolkit_mod, only: n_order
  use perturbation_grid_mod, only: block_row, block_sample_factor, solve_block_system
  use qnm_tensor_grid_mod, only: quadratic_block_value, qnm_unknown_index, &
    outgoing_factor, outgoing_phase_argument, outgoing_phase, assemble_qnm_field_band, helicity_field_jets
  use potential_closure_mod, only: rigid_admission
  use potential_qnm_mod, only: potential_qnm_setup
  implicit none
  private
  public :: evaluate_il_jet, nearest_il_pole

  complex(wp), parameter :: ii = (0._wp, 1._wp)

contains

  subroutine evaluate_il_jet(setup, omega, order, S, status, factorizations)
    type(potential_qnm_setup), intent(inout) :: setup
    complex(wp), intent(in) :: omega
    integer, intent(in) :: order
    complex(wp), allocatable, intent(out) :: S(:,:,:)
    integer, intent(out) :: status, factorizations
    type(block_row), allocatable :: vacuum(:), blocks(:)
    type(block_sample_factor) :: factor
    complex(wp), allocatable :: nodes(:,:,:,:,:), solutions(:,:,:), u_jets(:,:,:,:,:,:), field(:,:,:,:)
    complex(wp), allocatable :: surface_dmatter(:,:,:,:,:,:), grid_f(:,:,:,:), sources(:,:,:)
    complex(wp), allocatable :: y(:,:,:), outputs(:,:,:), jet_columns(:,:)
    real(wp), allocatable :: matrix(:,:), row_scale(:)
    complex(wp) :: lambda, shifted_lambda, slope, s_node, transform(6,6), dnode(600)
    complex(wp) :: f(setup%poles,0:order), maps(3,33,0:order), phase(0:order), phased_maps(3,30,0:order)
    real(wp) :: residual, margin, centre_slope, stencil(2*n_order+3,3), x
    integer :: n_s, n_mu, nt, n, np, i, j, k, t, a, b, o, jj, first, last, row, band, count, jet_of(3)
    logical :: one_sided
    logical :: mixed_nodes(setup%grid%n_s,setup%grid%n_mu)

    status = NEUTRAL_BAD_INPUT
    factorizations = 0
    if (order < 0 .or. order > 6 .or. setup%status /= NEUTRAL_OK .or. .not. setup%coefficient_form) return
    if (.not. ieee_is_finite(real(omega,wp)) .or. .not. ieee_is_finite(aimag(omega))) return
    lambda = ii*omega
    status = NEUTRAL_DEGENERATE
    if (lambda == (0._wp, 0._wp)) return
    shifted_lambda = lambda+ii*real(setup%m_mode,wp)*setup%Omega
    n_s = setup%grid%n_s; n_mu = setup%grid%n_mu; nt = setup%nt; np = setup%poles
    n = qnm_unknown_index(n_mu, setup%powers, 10, n_s, n_mu)
    ! Same grid and quadrature admission as evaluate_potential_qnm.
    do j = 1, n_mu
      do i = 1, n_s
        if (setup%fluid(i,j)) then
          slope = -ii*setup%grid_admission(1,i,j)
          call rigid_admission(slope*shifted_lambda, setup%grid_admission(2,i,j), status, margin)
          if (status /= NEUTRAL_OK) return
        end if
        if (setup%quad_fluid(i,j)) then
          slope = -ii*setup%quad_admission(1,i,j)
          call rigid_admission(slope*shifted_lambda, setup%quad_admission(2,i,j), status, margin)
          if (status /= NEUTRAL_OK) return
        end if
      end do
    end do

    call quadratic_block_value(setup%vacuum_terms, lambda, vacuum)
    nodes = reshape(vacuum(1)%diagonal, [10, 10, 6, n_s, n_mu])
    deallocate(vacuum)
    allocate(solutions(n,nt,0:order), sources(10,nt,0:order), grid_f(np,0:order,n_s,n_mu))
    solutions = 0._wp
    status = NEUTRAL_BAD_INPUT
    do j = 1, n_mu
      do i = 2, n_s-1
        if (.not. setup%fluid(i,j) .and. all(setup%density_rhs(:,:,i,j) == 0._wp)) cycle
        sources = 0._wp
        if (setup%fluid(i,j)) then
          slope = -ii*setup%grid_admission(1,i,j)
          s_node = slope*shifted_lambda
          f = pole_series(s_node, slope, setup%grid_poles(:np,i,j), order)
          if (.not. all(ieee_is_finite(real(f,wp))) .or. .not. all(ieee_is_finite(aimag(f)))) return
          grid_f(:,:,i,j) = f
          nodes(:,:,1:3,i,j) = nodes(:,:,1:3,i,j)+setup%matter_terms(:,:,:,1,i,j)
          sources(:,:,0) = setup%rhs_terms(:,:,1,i,j)
          do k = 1, np
            nodes(:,:,1:3,i,j) = nodes(:,:,1:3,i,j)+f(k,0)*setup%matter_terms(:,:,:,1+k,i,j)
            do o = 0, order
              sources(:,:,o) = sources(:,:,o)+f(k,o)*setup%rhs_terms(:,:,1+k,i,j)
            end do
          end do
        end if
        x = setup%grid%s(i)
        sources(:,:,0) = sources(:,:,0)+setup%density_rhs(:,:,i,j)
        phase = phase_series(1._wp/outgoing_factor(x,setup%grid%r_e,setup%mass,lambda), &
          outgoing_phase_argument(x,setup%grid%r_e,setup%mass), order)
        row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
        do o = 0, order
          do a = 0, o
            solutions(row:row+9,:,o) = solutions(row:row+9,:,o)+phase(a)*sources(:,:,o-a)
          end do
        end do
      end do
    end do

    mixed_nodes = .false.
    if (allocated(setup%point_matter)) then
      call surface_rows_form()
      if (status /= NEUTRAL_OK) return
    end if
    call assemble_qnm_field_band(setup%grid, lambda, setup%m_mode, setup%mass, setup%powers, matrix, row_scale, &
      band, status, matter_block=nodes, block_first=setup%block_first, blocks=blocks, node_blocks_given=.true., &
      mixed_nodes=mixed_nodes)
    if (status /= NEUTRAL_OK) return
    deallocate(nodes)

    allocate(u_jets(6,n_s,n_mu,10,nt,0:order), jet_columns(60,nt))
    call outgoing_phase(0._wp, setup%grid%r_e, setup%mass, lambda, transform, log_slope_dlambda=centre_slope)
    do o = 0, order
      if (o > 0) then
        do k = 1, 10
          row = qnm_unknown_index(n_mu, setup%powers, k, 1, 1)
          if (row > 0) solutions(row,:,o) = -centre_slope*solutions(row,:,o-1)
        end do
        do a = 1, o
          call subtract_metric_derivative(solutions(:,:,o), u_jets(:,:,:,:,:,o-a), a)
        end do
      end if
      call solve_block_system(blocks, setup%block_first, row_scale, solutions(:,:,o), residual, status, count, &
        skip_rcond=.true., sample_factor=factor, skip_residual=.true.)
      factorizations = factorizations+count
      if (status /= NEUTRAL_OK) return
      do jj = 1, nt
        call helicity_field_jets(setup%grid, setup%powers, solutions(:,jj,o), field, first_order_only=o == order, &
          radial_reach=setup%grid%radial_reach)
        u_jets(:,:,:,:,jj,o) = field
      end do
    end do
    deallocate(blocks)

    allocate(y(30,nt,0:order), outputs(3,nt,0:order), S(nt,nt,0:order))
    S = 0._wp
    status = NEUTRAL_BAD_INPUT
    do j = 1, n_mu
      do i = 1, n_s
        if (.not. setup%quad_fluid(i,j)) cycle
        slope = -ii*setup%quad_admission(1,i,j)
        f = pole_series(slope*shifted_lambda, slope, setup%quad_poles(:np,i,j), order)
        if (.not. all(ieee_is_finite(real(f,wp))) .or. .not. all(ieee_is_finite(aimag(f)))) return
        maps = 0._wp
        maps(:,:,0) = setup%weak_terms(:,:,1,i,j)+lambda*setup%weak_terms(:,:,2,i,j)
        if (order >= 1) maps(:,:,1) = setup%weak_terms(:,:,2,i,j)
        do o = 0, order
          do k = 1, np
            maps(:,:,o) = maps(:,:,o)+f(k,o)*setup%weak_terms(:,:,2+k,i,j)
          end do
          outputs(:,:,o) = matmul(maps(:,31:33,o), setup%quad_trials(:,i,j,:))
        end do
        ! The same one-sided and ordinary interpolation as evaluate_potential_form.
        one_sided = .false.
        if (allocated(setup%one_sided)) one_sided = setup%one_sided(i,j)
        if (one_sided) then
          first = setup%one_sided_first(i,j)
          stencil(:,1) = setup%one_sided_weights(:,i,j); stencil(:,2) = setup%one_sided_slopes(:,i,j)
          stencil(:,3) = setup%one_sided_weights(:,i,j)
          jet_of = [1, 1, 3]
        else
          first = setup%stencil_first(i,j)
          do t = 1, 3
            stencil(:,t) = setup%stencil_weights(:,i,j)
          end do
          jet_of = [1, 2, 3]
        end if
        last = min(n_s, first+size(stencil,1)-1)
        do o = 0, order
          do jj = 1, nt
            do t = 1, 3
              do k = 1, 10
                y((t-1)*10+k,jj,o) = sum(stencil(1:last-first+1,t)*u_jets(jet_of(t),first:last,j,k,jj,o))
              end do
            end do
          end do
        end do
        x = setup%x(i,j)
        phase = phase_series(outgoing_factor(x,setup%grid%r_e,setup%mass,lambda), &
          -outgoing_phase_argument(x,setup%grid%r_e,setup%mass), order)
        phased_maps = 0._wp
        do o = 0, order
          do a = 0, o
            phased_maps(:,:,o) = phased_maps(:,:,o)+phase(a)*maps(:,1:30,o-a)
          end do
          do b = 0, o
            outputs(:,:,o) = outputs(:,:,o)+matmul(phased_maps(:,:,b), y(:,:,o-b))
          end do
          do jj = 1, nt
            S(:,jj,o) = S(:,jj,o)+setup%volume(i,j)*(setup%quad_trials(1,i,j,:)*outputs(1,jj,o)- &
              setup%quad_trials(2,i,j,:)*outputs(2,jj,o)-setup%quad_trials(3,i,j,:)*outputs(3,jj,o))
          end do
        end do
      end do
    end do
    if (all(ieee_is_finite(real(S,wp))) .and. all(ieee_is_finite(aimag(S)))) status = NEUTRAL_OK

  contains

    subroutine subtract_metric_derivative(rhs, jets, operator_order)
      complex(wp), intent(inout) :: rhs(:,:)
      complex(wp), intent(in) :: jets(:,:,:,:,:)
      integer, intent(in) :: operator_order
      integer :: i, j, k, t, node, row

      do j = 1, n_mu
        do i = 2, n_s-1
          node = i+(j-1)*n_s
          select case (operator_order)
          case (1)
            dnode = setup%vacuum_terms(1,1)%diagonal(:,node)+2._wp*lambda*setup%vacuum_terms(1,2)%diagonal(:,node)
          case (2)
            dnode = setup%vacuum_terms(1,2)%diagonal(:,node)
          case default
            if (.not. setup%fluid(i,j) .and. .not. mixed_nodes(i,j)) cycle
            dnode = 0._wp
          end select
          if (setup%fluid(i,j)) then
            do k = 1, np
              dnode(1:300) = dnode(1:300)+grid_f(k,operator_order,i,j)*reshape(setup%matter_terms(:,:,:,k+1,i,j), [300])
            end do
          end if
          if (mixed_nodes(i,j)) dnode(1:500) = dnode(1:500)+ &
            reshape(surface_dmatter(:,:,:,i-setup%surface_first(j)+1,j,operator_order), [500])
          do t = 1, 6
            do k = 1, 10
              jet_columns((t-1)*10+k,:) = jets(t,i,j,k,:)
            end do
          end do
          row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
          rhs(row:row+9,:) = rhs(row:row+9,:)-matmul(reshape(dnode,[10,60]),jet_columns)
        end do
      end do
    end subroutine subtract_metric_derivative

    subroutine surface_rows_form()
      complex(wp), allocatable :: delta(:,:,:,:), zeroth(:,:,:,:,:), first_moment(:,:,:,:,:)
      complex(wp) :: matter_point(10,10,3,0:order), sources_point(10,nt,0:order), source(10,nt,0:order)
      complex(wp) :: pf(np,0:order), slope, nodal_matter(10,10,3,0:order), rho(0:order)
      real(wp) :: x, target, scale
      integer :: j, i, index, d, node, endpoint, row, lo, hi, k, o, a

      allocate(surface_dmatter(10,10,5,maxval(setup%surface_last-setup%surface_first)+1,n_mu,1:order))
      surface_dmatter = 0._wp
      do j = 1, n_mu
        lo = setup%surface_first(j); hi = setup%surface_last(j)
        if (hi < lo) cycle
        mixed_nodes(lo:hi,j) = .true.
        allocate(delta(10,nt,lo:hi,0:order), zeroth(10,10,3,lo:hi,0:order), first_moment(10,10,3,lo:hi,0:order))
        delta = 0._wp; zeroth = 0._wp; first_moment = 0._wp
        do index = 1, size(setup%point_x)
          if (setup%point_ray(index) /= j) cycle
          x = setup%point_x(index)
          slope = -ii*setup%point_admission(1,index)
          pf = pole_series(slope*shifted_lambda, slope, setup%point_poles(:np,index), order)
          if (.not. all(ieee_is_finite(real(pf,wp))) .or. .not. all(ieee_is_finite(aimag(pf)))) return
          matter_point = 0._wp; sources_point = 0._wp
          matter_point(:,:,:,0) = setup%point_matter(:,:,:,1,index)
          sources_point(:,:,0) = setup%point_rhs(:,:,1,index)
          do o = 0, order
            do k = 1, np
              matter_point(:,:,:,o) = matter_point(:,:,:,o)+pf(k,o)*setup%point_matter(:,:,:,1+k,index)
              sources_point(:,:,o) = sources_point(:,:,o)+pf(k,o)*setup%point_rhs(:,:,1+k,index)
            end do
          end do
          do endpoint = 1, 2
            node = setup%point_cell(index)+endpoint-1
            if (node < lo .or. node > hi) cycle
            target = setup%grid%s(node)
            rho = phase_series(1._wp/outgoing_factor(target,setup%grid%r_e,setup%mass,lambda), &
              outgoing_phase_argument(target,setup%grid%r_e,setup%mass), order)
            source = setup%point_w(endpoint,2,index)*sources_point
            source(:,:,0) = source(:,:,0)+setup%point_w(endpoint,1,index)*setup%point_density(:,:,index)
            do o = 0, order
              do a = 0, o
                delta(:,:,node,o) = delta(:,:,node,o)+rho(a)*source(:,:,o-a)
              end do
            end do
            rho = setup%point_w(endpoint,2,index)*phase_ratio(x, target)
            call add_phased(zeroth(:,:,:,node,:), rho, matter_point)
            call add_phased(first_moment(:,:,:,node,:), (x-target)*rho, matter_point)
          end do
        end do
        do i = lo, hi
          target = setup%grid%s(i)
          do d = -6, 4
            node = i+d
            if (node < 2 .or. node > n_s-1) cycle
            x = setup%grid%s(node)
            rho = -setup%surface_kernel(d)*phase_ratio(x, target)
            row = qnm_unknown_index(n_mu, setup%powers, 1, node, j)
            do o = 0, order
              do a = 0, o
                delta(:,:,i,o) = delta(:,:,i,o)+rho(a)*solutions(row:row+9,:,o-a)
              end do
            end do
            if (.not. setup%fluid(node,j)) cycle
            nodal_matter = 0._wp
            nodal_matter(:,:,:,0) = setup%matter_terms(:,:,:,1,node,j)
            do o = 0, order
              do k = 1, np
                nodal_matter(:,:,:,o) = nodal_matter(:,:,:,o)+ &
                  grid_f(k,o,node,j)*setup%matter_terms(:,:,:,1+k,node,j)
              end do
            end do
            call add_phased(zeroth(:,:,:,i,:), rho, nodal_matter)
            call add_phased(first_moment(:,:,:,i,:), (x-target)*rho, nodal_matter)
          end do
        end do
        do i = lo, hi
          row = qnm_unknown_index(n_mu, setup%powers, 1, i, j)
          solutions(row:row+9,:,:) = solutions(row:row+9,:,:)+delta(:,:,i,:)
          scale = setup%grid%r_e/(1._wp-setup%grid%s(i))**2
          nodes(:,:,1:3,i,j) = nodes(:,:,1:3,i,j)+zeroth(:,:,:,i,0)
          nodes(:,:,2,i,j) = nodes(:,:,2,i,j)+scale*first_moment(:,:,1,i,0)
          nodes(:,:,4,i,j) = nodes(:,:,4,i,j)+scale*first_moment(:,:,2,i,0)
          nodes(:,:,5,i,j) = nodes(:,:,5,i,j)+scale*first_moment(:,:,3,i,0)
          do o = 1, order
            surface_dmatter(:,:,1:3,i-lo+1,j,o) = zeroth(:,:,:,i,o)
            surface_dmatter(:,:,2,i-lo+1,j,o) = surface_dmatter(:,:,2,i-lo+1,j,o)+scale*first_moment(:,:,1,i,o)
            surface_dmatter(:,:,4,i-lo+1,j,o) = scale*first_moment(:,:,2,i,o)
            surface_dmatter(:,:,5,i-lo+1,j,o) = scale*first_moment(:,:,3,i,o)
          end do
        end do
        deallocate(delta, zeroth, first_moment)
      end do
      status = NEUTRAL_OK
    end subroutine surface_rows_form

    function phase_ratio(y, target) result(ratio)
      real(wp), intent(in) :: y, target
      complex(wp) :: ratio(0:order)
      real(wp) :: shift

      shift = outgoing_phase_argument(target, setup%grid%r_e, setup%mass)- &
        outgoing_phase_argument(y, setup%grid%r_e, setup%mass)
      ratio = phase_series(outgoing_factor(y,setup%grid%r_e,setup%mass,lambda)/ &
        outgoing_factor(target,setup%grid%r_e,setup%mass,lambda), shift, order)
    end function phase_ratio

    subroutine add_phased(target, ratio, block_terms)
      complex(wp), intent(inout) :: target(:,:,:,0:)
      complex(wp), intent(in) :: ratio(0:order), block_terms(:,:,:,0:)
      integer :: o, a

      do o = 0, order
        do a = 0, o
          target(:,:,:,o) = target(:,:,:,o)+ratio(a)*block_terms(:,:,:,o-a)
        end do
      end do
    end subroutine add_phased
  end subroutine evaluate_il_jet

  pure function pole_series(s, slope, poles, order) result(f)
    complex(wp), intent(in) :: s, slope
    real(wp), intent(in) :: poles(:)
    integer, intent(in) :: order
    complex(wp) :: f(size(poles),0:order)
    integer :: o

    f(:,0) = 1._wp/(s-poles)
    do o = 1, order
      f(:,o) = (-slope*f(:,0))*f(:,o-1)
    end do
  end function pole_series

  pure function phase_series(value, rate, order) result(series)
    complex(wp), intent(in) :: value
    real(wp), intent(in) :: rate
    integer, intent(in) :: order
    complex(wp) :: series(0:order)
    integer :: o

    series(0) = value
    do o = 1, order
      series(o) = (rate/real(o,wp))*series(o-1)
    end do
  end function phase_series

  ! Active grid, all-active quadrature, surface products, and the production guard's direct quadrature subset.
  subroutine nearest_il_pole(setup, omega, poles, distances)
    type(potential_qnm_setup), intent(in) :: setup
    complex(wp), intent(in) :: omega
    real(wp), intent(out) :: poles(4), distances(4)
    integer :: i, j, k, point, endpoint, node
    logical :: active

    poles = huge(1._wp); distances = huge(1._wp)
    do j = 1, setup%grid%n_mu
      do i = 1, setup%grid%n_s
        do k = 1, setup%poles
          if (i > 1 .and. i < setup%grid%n_s .and. setup%fluid(i,j)) then
            if (any(setup%matter_terms(:,:,:,1+k,i,j) /= 0._wp) .or. any(setup%rhs_terms(:,:,1+k,i,j) /= 0._wp)) &
              call consider(1, setup%grid_poles(k,i,j), setup%grid_admission(1,i,j))
          end if
          if (setup%quad_fluid(i,j)) then
            if (any(setup%weak_terms(:,:,2+k,i,j) /= 0._wp)) &
              call consider(2, setup%quad_poles(k,i,j), setup%quad_admission(1,i,j))
            if (any(setup%weak_terms(:,31:33,2+k,i,j) /= 0._wp)) &
              call consider(4, setup%quad_poles(k,i,j), setup%quad_admission(1,i,j))
          end if
        end do
      end do
    end do
    if (.not. allocated(setup%point_matter)) return
    do point = 1, size(setup%point_x)
      j = setup%point_ray(point)
      active = .false.
      do endpoint = 1, 2
        node = setup%point_cell(point)+endpoint-1
        if (node < setup%surface_first(j) .or. node > setup%surface_last(j)) cycle
        active = active .or. setup%point_w(endpoint,2,point) /= 0._wp
      end do
      if (.not. active) cycle
      do k = 1, setup%poles
        if (any(setup%point_matter(:,:,:,1+k,point) /= 0._wp) .or. any(setup%point_rhs(:,:,1+k,point) /= 0._wp)) &
          call consider(3, setup%point_poles(k,point), setup%point_admission(1,point))
      end do
    end do

  contains

    subroutine consider(kind, pole, slope)
      integer, intent(in) :: kind
      real(wp), intent(in) :: pole, slope
      real(wp) :: omega_pole, distance

      if (slope == 0._wp) return
      omega_pole = pole/slope-real(setup%m_mode,wp)*setup%Omega
      distance = abs(omega-omega_pole)
      if (distance >= distances(kind)) return
      poles(kind) = omega_pole
      distances(kind) = distance
    end subroutine consider
  end subroutine nearest_il_pole
end module il_jet_mod
