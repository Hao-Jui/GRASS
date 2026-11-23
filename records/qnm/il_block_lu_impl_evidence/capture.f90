module capture_mod
  use precision_mod, only: wp
  use perturbation_grid_mod, only: block_row, block_sample_factor
  implicit none
  integer :: stream = 0, calls = 0, width
  logical :: is_dirac = .false., captured_pencil = .false.
  real(wp), allocatable :: stiffness(:,:), inertia(:,:)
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
  subroutine begin_capture(path, node_width)
    character(*), intent(in) :: path
    integer, intent(in) :: node_width
    calls = 0
    width = node_width
    captured_pencil = .false.
#ifdef BASE_LAYOUT
    open(newunit=stream,file=path,form='unformatted',access='stream',status='replace',action='write')
#endif
  end subroutine

  subroutine finish_capture()
#ifdef BASE_LAYOUT
    write(stream) 0
    close(stream)
#endif
  end subroutine

  subroutine observe_eigen(a,b,values,vr,info,vl)
    real(wp), intent(inout) :: a(:,:), b(:,:)
    real(wp), intent(out) :: values(:), vr(:,:)
    integer, intent(out) :: info
    real(wp), intent(out), optional :: vl(:,:)

    if (is_dirac .and. calls == 1 .and. .not. captured_pencil) then
      stiffness = a
      inertia = b
      captured_pencil = .true.
    end if
    call grass_pairs_original(a,b,values,vr,info,vl)
  end subroutine

  subroutine observe_solve(rows,block_first,row_scale,rhs,metric_residual,status,factorizations, &
      rcond,min_rcond,skip_rcond,sample_factor,skip_residual)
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
    real(wp) :: estimate

    calls = calls+1
#ifdef BASE_LAYOUT
    if (calls == 1) call write_operator(rows,block_first,row_scale)
    write(stream) size(rhs,2), rhs
#endif
    call grass_solve_original(rows,block_first,row_scale,rhs,metric_residual,status,factorizations, &
      rcond,min_rcond,skip_rcond,sample_factor,skip_residual)
    estimate = -1._wp
    if (present(rcond)) estimate = rcond
    write(*,'(A,4I6,2ES24.15)') 'NATIVE_SET call/rhs/status/lu/rcond/residual ', &
      calls,size(rhs,2),status,factorizations,estimate,metric_residual
#ifdef BASE_LAYOUT
    write(stream) status, estimate, rhs
#endif
  end subroutine

#ifdef BASE_LAYOUT
  subroutine write_operator(rows,block_first,scales)
    type(block_row), intent(in) :: rows(:)
    integer, intent(in) :: block_first(:)
    real(wp), intent(in) :: scales(:)
    integer :: first(402), owner(401), n, centre, i, j, b, group, low, high, start, last, c, d, nr, nc
    complex(wp), allocatable :: slab(:,:), tile(:,:)

    n = size(scales)
    centre = n-400*width
    if (centre < 1 .or. centre > width) error stop 'centre width'
    first(1) = 1
    first(2:) = [(centre+(i-2)*width+1,i=2,402)]
    do b = 1,size(rows)
      start = findloc(first,block_first(b),dim=1)
      last = findloc(first,block_first(b+1),dim=1)
      if (start == 0 .or. last <= start) error stop 'base block not aligned to nodes'
      owner(start:last-1) = b
    end do
    write(stream) n, first, scales
    do i = 1,401
      low = max(1,i-3)
      high = min(401,i+3)
      if (i <= 3) high = 7
      if (i > 398) low = 395
      b = owner(i)
      start = first(i)-block_first(b)+1
      nr = first(i+1)-first(i)
      allocate(slab(nr,first(high+1)-first(low)))
      slab = (0._wp,0._wp)
      do j = 1,401
        group = owner(j)
        if (abs(group-b) > 1) then
          if (j >= low .and. j <= high) error stop 'old partition missing new tile'
          cycle
        end if
        c = first(j)-block_first(group)+1
        nc = first(j+1)-first(j)
        select case (group-b)
        case (-1)
          tile = rows(b)%lower(start:start+nr-1,c:c+nc-1)
        case (0)
          tile = rows(b)%diagonal(start:start+nr-1,c:c+nc-1)
        case (1)
          tile = rows(b)%upper(start:start+nr-1,c:c+nc-1)
        end select
        if (j >= low .and. j <= high) then
          d = first(j)-first(low)+1
          slab(:,d:d+nc-1) = tile
        else if (any(tile /= (0._wp,0._wp))) then
          error stop 'nonzero tile discarded'
        end if
      end do
      write(stream) low, high, slab
      deallocate(slab)
    end do
  end subroutine
#endif
end module
