! Disposable interposer. The Release production entry points are renamed at link time.
module observe_mod
  use, intrinsic :: iso_fortran_env, only: int64, output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use precision_mod, only: wp
  use perturbation_grid_mod, only: block_row, block_sample_factor, subtract_block_product
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_LINEAR_FAILURE
  use lapack_interfaces_mod, only: dlacn2
  use landed_kernels_mod, only: factor_block_tridiagonal, apply_block_inverse
  use node_blocks_mod, only: node_row, repack_nodes, factor_nodes, apply_nodes
  implicit none
  private
  public :: observe_solve, observe_eigen, reset_observer, layout, verify, dirac, wrong, captured_a, captured_b
  public :: census, production_calls, production_lus, production_checks, wall
  integer :: layout = 0, set_number = 0, node_width
  logical :: verify = .false., dirac = .false., wrong = .false.
  logical :: census = .false.
  integer :: production_calls = 0, production_lus = 0, production_checks = 0
  real(wp), allocatable :: captured_a(:,:), captured_b(:,:), scales(:)
  type(block_row), allocatable :: scaled(:), three_factors(:)
  type(node_row), allocatable :: one_input(:), one_factors(:)
  integer, allocatable :: node_first(:)
  integer :: errors(2), failure_node
  real(wp) :: estimates(2)
  interface
    subroutine grass_solve_original(rows, block_first, row_scale, rhs, metric_residual, status, factorizations, &
        rcond, min_rcond, skip_rcond, sample_factor, skip_residual)
      import :: wp, block_row, block_sample_factor
      type(block_row), intent(inout) :: rows(:)
      integer, intent(in) :: block_first(:)
      real(wp), intent(in) :: row_scale(:)
      complex(wp), intent(inout) :: rhs(:,:)
      real(wp), intent(out) :: metric_residual
      integer, intent(out) :: status, factorizations
      real(wp), intent(out), optional :: rcond
      real(wp), intent(in), optional :: min_rcond
      logical, intent(in), optional :: skip_rcond, skip_residual
      type(block_sample_factor), intent(inout), target, optional :: sample_factor
    end subroutine
    subroutine grass_pairs_original(a,b,values,vr,info,vl)
      import :: wp
      real(wp), intent(inout) :: a(:,:), b(:,:)
      real(wp), intent(out) :: values(:), vr(:,:)
      integer, intent(out) :: info
      real(wp), intent(out), optional :: vl(:,:)
    end subroutine
  end interface

contains

  subroutine reset_observer(which, width)
    integer, intent(in) :: which, width

    layout = which
    node_width = width
    set_number = 0
    if (allocated(captured_a)) deallocate(captured_a,captured_b)
    if (layout == 2) return
    if (allocated(node_first)) deallocate(node_first, scales, scaled)
    if (allocated(three_factors)) deallocate(three_factors)
    if (allocated(one_input)) deallocate(one_input)
    if (allocated(one_factors)) deallocate(one_factors)
    errors = 0
    estimates = -1._wp
  end subroutine

  subroutine observe_eigen(a,b,values,vr,info,vl)
    real(wp), intent(inout) :: a(:,:), b(:,:)
    real(wp), intent(out) :: values(:), vr(:,:)
    integer, intent(out) :: info
    real(wp), intent(out), optional :: vl(:,:)

    if (dirac .and. set_number == 1) then
      captured_a = a
      captured_b = b
    end if
    call grass_pairs_original(a,b,values,vr,info,vl)
  end subroutine

  subroutine observe_solve(rows, block_first, row_scale, rhs, metric_residual, status, factorizations, &
      rcond, min_rcond, skip_rcond, sample_factor, skip_residual)
    type(block_row), intent(inout) :: rows(:)
    integer, intent(in) :: block_first(:)
    real(wp), intent(in) :: row_scale(:)
    complex(wp), intent(inout) :: rhs(:,:)
    real(wp), intent(out) :: metric_residual
    integer, intent(out) :: status, factorizations
    real(wp), intent(out), optional :: rcond
    real(wp), intent(in), optional :: min_rcond
    logical, intent(in), optional :: skip_rcond, skip_residual
    type(block_sample_factor), intent(inout), target, optional :: sample_factor
    complex(wp), allocatable :: source(:,:)
    logical :: want_condition, want_residual

    set_number = set_number+1
    if (layout == 0) then
      call grass_solve_original(rows,block_first,row_scale,rhs,metric_residual,status,factorizations, &
        rcond,min_rcond,skip_rcond,sample_factor,skip_residual)
      if (census) then
        production_calls = production_calls+1
        production_lus = production_lus+factorizations
        want_condition = present(rcond)
        if (present(skip_rcond)) want_condition = want_condition .and. .not. skip_rcond
        if (want_condition .and. factorizations == 1) production_checks = production_checks+1
      end if
      return
    end if
    status = NEUTRAL_LINEAR_FAILURE
    factorizations = 0
    metric_residual = huge(1._wp)
    want_condition = present(rcond)
    if (present(skip_rcond)) want_condition = want_condition .and. .not. skip_rcond
    if (present(rcond)) rcond = -1._wp
    want_residual = .true.
    if (present(skip_residual)) want_residual = .not. skip_residual
    if (size(rhs,2) < 1 .or. any(row_scale <= tiny(1._wp))) error stop 'invalid captured inputs'
    source = rhs
    call scale_rhs(source, row_scale)
    if (set_number == 1) then
      factorizations = 1
      if (layout == 1) then
        call save_operator(rows,block_first,row_scale)
      else
        call check_replay(rows,block_first,row_scale)
      end if
    end if
    if (layout == 1) then
      call compare_layouts(block_first,source,rhs,want_condition)
    else
      if (errors(2) /= 0) return
      rhs = source
      call apply_nodes(one_factors,node_first,rhs,.false.)
    end if
    if (errors(layout) /= 0 .or. .not. all(ieee_is_finite(abs(rhs)))) return
    if (want_condition) then
      rcond = estimates(layout)
      if (.not. ieee_is_finite(rcond) .or. rcond < 64._wp*epsilon(1._wp)) return
      if (present(min_rcond)) then
        if (rcond < min_rcond) return
      end if
    end if
    if (want_residual) metric_residual = relative_residual(block_first,rhs,source)
    status = NEUTRAL_OK
  end subroutine

  subroutine scale_rhs(rhs,row_scale)
    complex(wp), intent(inout) :: rhs(:,:)
    real(wp), intent(in) :: row_scale(:)
    integer :: row

    do row = 1,size(rhs,1)
      rhs(row,:) = rhs(row,:)/row_scale(row)
    end do
  end subroutine

  subroutine save_operator(rows,block_first,row_scale)
    type(block_row), intent(in) :: rows(:)
    integer, intent(in) :: block_first(:)
    real(wp), intent(in) :: row_scale(:)
    integer :: b, row, j, center

    if (allocated(scaled)) error stop 'fresh operator already captured'
    scaled = rows
    scales = row_scale
    do b = 1,size(rows)
      do row = block_first(b),block_first(b+1)-1
        j = row-block_first(b)+1
        scaled(b)%diagonal(j,:) = scaled(b)%diagonal(j,:)/row_scale(row)
        if (b > 1) scaled(b)%lower(j,:) = scaled(b)%lower(j,:)/row_scale(row)
        if (b < size(rows)) scaled(b)%upper(j,:) = scaled(b)%upper(j,:)/row_scale(row)
      end do
    end do
    center = size(row_scale)-400*node_width
    if (center < 1 .or. center > node_width) error stop 'bad centre width'
    allocate(node_first(402))
    node_first(1) = 1
    do b = 2,402
      node_first(b) = center+(b-2)*node_width+1
    end do
    if (.not. verify) then
      call repack_nodes(scaled,block_first,node_first,one_input)
      write(*,'(A,6I7)') 'OPERATOR n nodes centre width lower upper ',size(row_scale),401,center,node_width, &
        maxval([(b-one_input(b)%low,b=1,401)]),maxval([(one_input(b)%high-b,b=1,401)])
    end if
  end subroutine

  subroutine check_replay(rows,block_first,row_scale)
    type(block_row), intent(in) :: rows(:)
    integer, intent(in) :: block_first(:)
    real(wp), intent(in) :: row_scale(:)
    integer :: b, row, j

    if (size(row_scale) /= size(scales)) error stop 'replay row size'
    if (any(row_scale /= scales)) error stop 'replay scales differ'
    do b = 1,size(rows)
      do row = block_first(b),block_first(b+1)-1
        j = row-block_first(b)+1
        if (any(rows(b)%diagonal(j,:)/row_scale(row) /= scaled(b)%diagonal(j,:))) error stop 'replay diagonal differs'
        if (b > 1) then
          if (any(rows(b)%lower(j,:)/row_scale(row) /= scaled(b)%lower(j,:))) error stop 'replay lower differs'
        end if
        if (b < size(rows)) then
          if (any(rows(b)%upper(j,:)/row_scale(row) /= scaled(b)%upper(j,:))) error stop 'replay upper differs'
        end if
      end do
    end do
  end subroutine

  subroutine compare_layouts(block_first,source,rhs,want_condition)
    integer, intent(in) :: block_first(:)
    complex(wp), intent(in) :: source(:,:)
    complex(wp), intent(out) :: rhs(:,:)
    logical, intent(in) :: want_condition
    complex(wp), allocatable :: x(:,:), y(:,:)
    type(node_row), allocatable :: bad(:)
    real(wp) :: elapsed(3,2,5), norm, t, norm_time, r3, r1, gap, nan
    integer :: rep, count, k, variant, nvariants, n_apply(2), bad_info, bad_node

    nvariants = merge(1,2,verify)
    count = merge(1,5,verify)
    elapsed = 0._wp
    nan = ieee_value(0._wp,ieee_quiet_nan)
    norm = 0._wp
    norm_time = 0._wp
    n_apply = 0
    if (set_number == 1 .and. (want_condition .or. .not. verify)) then
      t = wall()
      norm = embedded_norm(block_first)
      norm_time = wall()-t
    end if
    do rep = 1,count
      do k = 1,nvariants
        variant = k
        if (mod(rep,2) == 0) variant = nvariants+1-k
        x = source
        if (set_number == 1) then
          if (variant == 1) then
            if (allocated(three_factors)) deallocate(three_factors)
            three_factors = scaled
            t = wall()
            call factor_block_tridiagonal(three_factors,block_first,errors(1))
          else
            if (allocated(one_factors)) deallocate(one_factors)
            one_factors = one_input
            t = wall()
            call factor_nodes(one_factors,node_first,errors(2),.true.,failure_node)
          end if
          elapsed(1,variant,rep) = wall()-t
        end if
        if (errors(variant) /= 0) cycle
        t = wall()
        call inverse(variant,block_first,x,.false.)
        elapsed(2,variant,rep) = wall()-t
        if (variant == 1) rhs = x
        if (variant == 2) y = x
        if (norm > 0._wp) then
          t = wall()
          call estimate_condition(variant,block_first,norm,estimates(variant),n_apply(variant))
          elapsed(3,variant,rep) = wall()-t
        end if
      end do
    end do
    if (verify) return
    do variant = 1,2
      write(*,'(A,4I5,15ES15.7)') 'TIMES set/layout/status/inverse_calls ',set_number,variant,errors(variant), &
        n_apply(variant),elapsed(:,variant,:)
    end do
    r3 = nan
    r1 = nan
    gap = nan
    if (errors(1) == 0) r3 = relative_residual(block_first,rhs,source)
    if (allocated(y)) r1 = relative_residual(block_first,y,source)
    if (errors(1) == 0 .and. allocated(y)) gap = maxval(abs(y-rhs))/max(maxval(abs(rhs)),tiny(1._wp))
    write(*,'(A,I4,3ES24.15)') 'SOLUTIONS set/res3/res1/gap ',set_number,r3,r1,gap
    if (set_number == 1) then
      write(*,'(A,4ES24.15,I7)') 'CONDITION norm/norm_s/rcond3/rcond1/failed_node ',norm,norm_time,estimates,failure_node
      if (wrong) then
        bad = one_input
        call factor_nodes(bad,node_first,bad_info,.false.,bad_node)
        r1 = nan
        gap = nan
        if (bad_info == 0) then
          x = source
          call apply_nodes(bad,node_first,x,.false.)
          r1 = relative_residual(block_first,x,source)
          gap = maxval(abs(x-rhs))/max(maxval(abs(rhs)),tiny(1._wp))
        end if
        write(*,'(A,2I6,2ES24.15)') 'NO_PIVOT info/node/res/gap ',bad_info,bad_node,r1,gap
      end if
      deallocate(one_input)
    end if
    flush(output_unit)
  end subroutine

  function embedded_norm(first) result(anorm)
    integer, intent(in) :: first(:)
    real(wp) :: anorm
    real(wp), allocatable :: column_sums(:)
    integer :: b, f, l, nb

    nb = size(scaled)
    allocate(column_sums(first(nb+1)-1))
    column_sums = 0._wp
    do b = 1,nb
      f = first(b); l = first(b+1)-1
      column_sums(f:l) = column_sums(f:l)+sum(abs(real(scaled(b)%diagonal,wp))+abs(aimag(scaled(b)%diagonal)),dim=1)
      if (b > 1) column_sums(first(b-1):f-1) = column_sums(first(b-1):f-1)+ &
        sum(abs(real(scaled(b)%lower,wp))+abs(aimag(scaled(b)%lower)),dim=1)
      if (b < nb) column_sums(l+1:first(b+2)-1) = column_sums(l+1:first(b+2)-1)+ &
        sum(abs(real(scaled(b)%upper,wp))+abs(aimag(scaled(b)%upper)),dim=1)
    end do
    anorm = maxval(column_sums)
  end function

  subroutine estimate_condition(which,first,anorm,rcond,n_apply)
    integer, intent(in) :: which, first(:)
    real(wp), intent(in) :: anorm
    real(wp), intent(out) :: rcond
    integer, intent(out) :: n_apply
    complex(wp), allocatable :: solution(:,:)
    real(wp), allocatable :: work(:), estimate_vector(:)
    integer, allocatable :: signs(:)
    real(wp) :: inverse_norm
    integer :: n, kase, isave(3)

    n = first(size(first))-1
    allocate(solution(n,1),work(2*n),estimate_vector(2*n),signs(2*n))
    inverse_norm = 0._wp
    kase = 0
    n_apply = 0
    do
      call dlacn2(2*n,estimate_vector,work,signs,inverse_norm,kase,isave)
      if (kase == 0) exit
      solution(:,1) = cmplx(work(1::2),work(2::2),wp)
      call inverse(which,first,solution,kase == 2)
      n_apply = n_apply+1
      work(1::2) = real(solution(:,1),wp); work(2::2) = aimag(solution(:,1))
    end do
    rcond = 0._wp
    if (inverse_norm /= 0._wp) rcond = (1._wp/inverse_norm)/anorm
  end subroutine

  subroutine inverse(which,first,x,adjoint)
    integer, intent(in) :: which, first(:)
    complex(wp), intent(inout) :: x(:,:)
    logical, intent(in) :: adjoint

    if (which == 1) then
      call apply_block_inverse(three_factors,first,x,adjoint)
    else
      call apply_nodes(one_factors,node_first,x,adjoint)
    end if
  end subroutine

  function relative_residual(first,x,source) result(res)
    integer, intent(in) :: first(:)
    complex(wp), intent(in) :: x(:,:), source(:,:)
    real(wp) :: res, rhs_norm
    complex(wp), allocatable :: difference(:,:)

    difference = source
    call subtract_block_product(scaled,first,x,difference,(1._wp,0._wp))
    rhs_norm = norm2([norm2(real(source,wp)),norm2(aimag(source))])
    res = norm2([norm2(real(difference,wp)),norm2(aimag(difference))])/max(rhs_norm,tiny(1._wp))
  end function

  real(wp) function wall()
    integer(int64) :: ticks, rate

    call system_clock(ticks,rate)
    wall = real(ticks,wp)/real(rate,wp)
  end function
end module
