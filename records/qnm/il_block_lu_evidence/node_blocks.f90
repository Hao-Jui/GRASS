! Disposable real-pencil experiment. The reach-3 body extends block_kernel_bench.f90:60–94
! to clipped/unequal node widths and the actual one-sided boundary reach.
module node_blocks_mod
  use precision_mod, only: wp
  use perturbation_grid_mod, only: block_row
  use lapack_interfaces_mod, only: zgetrf, zgetrs, zgemm
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: node_row, repack_nodes, factor_nodes, apply_nodes
  complex(wp), parameter :: one = (1._wp,0._wp), zero = (0._wp,0._wp)

  type node_row
    integer :: low, high
    complex(wp), allocatable :: values(:,:)
    integer, allocatable :: piv(:)
  end type

contains

  subroutine repack_nodes(three, block_first, first, rows)
    type(block_row), intent(in) :: three(:)
    integer, intent(in) :: block_first(:), first(:)
    type(node_row), allocatable, intent(out) :: rows(:)
    integer, allocatable :: owner(:), first_node(:)
    integer :: n, b, i, j, k, pass, lo, hi
    complex(wp), allocatable :: tile(:,:)

    n = size(first)-1
    if (any(first(2:) <= first(:n))) error stop 'empty node in partition'
    allocate(rows(n), owner(n), first_node(size(block_first)))
    do b = 1, size(block_first)
      k = findloc(first, block_first(b), dim=1)
      if (k == 0) error stop 'node split crosses production block'
      first_node(b) = k
      if (b > 1) owner(first_node(b-1):k-1) = b-1
    end do
    do i = 1, n
      rows(i)%low = max(1, i-3)
      rows(i)%high = min(n, i+3)
    end do
    do pass = 1, 2
      if (pass == 2) then
        ! Symbolic elimination within the radial envelope. A row below the pivot can
        ! acquire every column to its right covered by that pivot.
        do i = 1, n
          do j = i+1, min(n,i+6)
            if (rows(j)%low <= i) rows(j)%high = max(rows(j)%high, rows(i)%high)
          end do
        end do
        do i = 1, n
          if (max(i-rows(i)%low, rows(i)%high-i) > 6) error stop 'fill exceeded the reach-6 envelope'
          allocate(rows(i)%values(first(i+1)-first(i), first(rows(i)%high+1)-first(rows(i)%low)))
          rows(i)%values = zero
        end do
      end if
      do i = 1, n
        b = owner(i)
        do j = first_node(max(1,b-1)), first_node(min(size(three),b+1)+1)-1
          if (pass == 1 .and. j >= rows(i)%low .and. j <= rows(i)%high) cycle
          if (pass == 2 .and. (j < rows(i)%low .or. j > rows(i)%high)) cycle
          k = owner(j)
          lo = first(i)-block_first(b)+1
          hi = first(j)-block_first(k)+1
          select case (k-b)
          case (-1)
            tile = three(b)%lower(lo:lo+first(i+1)-first(i)-1,hi:hi+first(j+1)-first(j)-1)
          case (0)
            tile = three(b)%diagonal(lo:lo+first(i+1)-first(i)-1,hi:hi+first(j+1)-first(j)-1)
          case (1)
            tile = three(b)%upper(lo:lo+first(i+1)-first(i)-1,hi:hi+first(j+1)-first(j)-1)
          end select
          if (pass == 1) then
            if (.not. any(tile /= zero)) cycle
            if (abs(i-j) > 6) error stop 'original coupling exceeds reach 6'
            rows(i)%low = min(rows(i)%low,j)
            rows(i)%high = max(rows(i)%high,j)
          else
            lo = first(j)-first(rows(i)%low)+1
            rows(i)%values(:,lo:lo+size(tile,2)-1) = tile
          end if
        end do
      end do
    end do
    if (owner(n) /= size(three)) error stop 'bad final node'
  end subroutine

  subroutine factor_nodes(rows, first, info, pivoting, failed_node)
    type(node_row), intent(inout) :: rows(:)
    integer, intent(in) :: first(:)
    integer, intent(out) :: info
    logical, intent(in) :: pivoting
    integer, intent(out) :: failed_node
    integer :: i, j, k, n, w, other, d, lower, target, upper_width

    n = size(rows)
    info = 0
    failed_node = 0
    do i = 1, n
      w = first(i+1)-first(i)
      d = first(i)-first(rows(i)%low)+1
      allocate(rows(i)%piv(w))
      if (pivoting) then
        call zgetrf(w,w,rows(i)%values(:,d:d+w-1),w,rows(i)%piv,info)
      else
        do k = 1,w
          rows(i)%piv(k) = k
          if (rows(i)%values(k,d+k-1) == zero .or. .not. ieee_is_finite(abs(rows(i)%values(k,d+k-1)))) then
            info = k
            exit
          end if
          if (k == w) cycle
          rows(i)%values(k+1:w,d+k-1) = rows(i)%values(k+1:w,d+k-1)/rows(i)%values(k,d+k-1)
          call zgemm('N','N',w-k,w-k,1,-one,rows(i)%values(k+1:w,d+k-1:d+k-1),w-k, &
            rows(i)%values(k:k,d+k:d+w-1),1,one,rows(i)%values(k+1:w,d+k:d+w-1),w-k)
        end do
      end if
      if (info /= 0) then
        failed_node = i
        return
      end if
      upper_width = first(rows(i)%high+1)-first(i+1)
      if (upper_width == 0) cycle
      call zgetrs('N',w,upper_width,rows(i)%values(:,d:d+w-1),w,rows(i)%piv, &
        rows(i)%values(:,d+w:d+w+upper_width-1),w,info)
      if (info /= 0) then
        failed_node = i
        return
      end if
      do j = i+1,min(n,i+6)
        if (rows(j)%low > i) cycle
        other = first(j+1)-first(j)
        lower = first(i)-first(rows(j)%low)+1
        target = lower+w
        call zgemm('N','N',other,upper_width,w,-one,rows(j)%values(:,lower:target-1),other, &
          rows(i)%values(:,d+w:d+w+upper_width-1),w,one,rows(j)%values(:,target:target+upper_width-1),other)
      end do
    end do
  end subroutine

  subroutine apply_nodes(rows, first, x, adjoint)
    type(node_row), intent(in) :: rows(:)
    integer, intent(in) :: first(:)
    complex(wp), intent(inout) :: x(:,:)
    logical, intent(in) :: adjoint
    complex(wp), allocatable :: part(:,:), neighbour(:,:)
    integer :: n, nrhs, i, j, w, other, d, c, info

    n = size(rows)
    nrhs = size(x,2)
    if (.not. adjoint) then
      do i = 1,n
        w = first(i+1)-first(i)
        part = x(first(i):first(i+1)-1,:)
        do j = rows(i)%low,i-1
          other = first(j+1)-first(j)
          c = first(j)-first(rows(i)%low)+1
          neighbour = x(first(j):first(j+1)-1,:)
          call zgemm('N','N',w,nrhs,other,-one,rows(i)%values(:,c:c+other-1),w,neighbour,other,one,part,w)
        end do
        d = first(i)-first(rows(i)%low)+1
        call zgetrs('N',w,nrhs,rows(i)%values(:,d:d+w-1),w,rows(i)%piv,part,w,info)
        if (info /= 0) error stop 'one-node forward solve'
        x(first(i):first(i+1)-1,:) = part
      end do
      do i = n-1,1,-1
        w = first(i+1)-first(i)
        part = x(first(i):first(i+1)-1,:)
        do j = i+1,rows(i)%high
          other = first(j+1)-first(j)
          c = first(j)-first(rows(i)%low)+1
          neighbour = x(first(j):first(j+1)-1,:)
          call zgemm('N','N',w,nrhs,other,-one,rows(i)%values(:,c:c+other-1),w,neighbour,other,one,part,w)
        end do
        x(first(i):first(i+1)-1,:) = part
      end do
    else
      do i = 1,n
        w = first(i+1)-first(i)
        part = x(first(i):first(i+1)-1,:)
        do j = max(1,i-6),i-1
          if (rows(j)%high < i) cycle
          other = first(j+1)-first(j)
          c = first(i)-first(rows(j)%low)+1
          neighbour = x(first(j):first(j+1)-1,:)
          call zgemm('C','N',w,nrhs,other,-one,rows(j)%values(:,c:c+w-1),other,neighbour,other,one,part,w)
        end do
        x(first(i):first(i+1)-1,:) = part
      end do
      do i = n,1,-1
        w = first(i+1)-first(i)
        part = x(first(i):first(i+1)-1,:)
        do j = i+1,min(n,i+6)
          if (rows(j)%low > i) cycle
          other = first(j+1)-first(j)
          c = first(i)-first(rows(j)%low)+1
          neighbour = x(first(j):first(j+1)-1,:)
          call zgemm('C','N',w,nrhs,other,-one,rows(j)%values(:,c:c+w-1),other,neighbour,other,one,part,w)
        end do
        d = first(i)-first(rows(i)%low)+1
        call zgetrs('C',w,nrhs,rows(i)%values(:,d:d+w-1),w,rows(i)%piv,part,w,info)
        if (info /= 0) error stop 'one-node adjoint solve'
        x(first(i):first(i+1)-1,:) = part
      end do
    end if
  end subroutine
end module
