! Sensitivity of the residual screen to losing a reach-six outer block.
program corrupt
  use precision_mod, only: wp
  use perturbation_grid_mod, only: block_row, solve_block_system, subtract_block_product
  implicit none
  integer, parameter :: nb = 401
  type(block_row), allocatable :: rows(:), damaged(:)
  integer :: first(nb+1), n, u, b, low, high, i, columns, status, lu
  real(wp), allocatable :: scales(:)
  complex(wp), allocatable :: rhs(:,:), original_rhs(:,:)
  character(512) :: filename
  real(wp) :: denominator, residual, ignored, lost

  call get_command_argument(1,filename)
  open(newunit=u,file=filename,form='unformatted',access='stream',status='old',action='read')
  read(u) n,first
  allocate(scales(n),rows(nb))
  read(u) scales
  do b = 1,nb
    read(u) low,high
    rows(b)%low = low
    rows(b)%high = high
    allocate(rows(b)%diagonal(first(b+1)-first(b),first(high+1)-first(low)))
    read(u) rows(b)%diagonal
  end do
  read(u) columns
  allocate(rhs(n,columns),original_rhs(n,columns))
  read(u) rhs
  close(u)
  original_rhs = rhs
  if (rows(nb)%low /= nb-6) error stop 'outer span'
  b = first(nb-5)-first(nb-6)
  lost = maxval(abs(rows(nb)%diagonal(:,:b)))
  if (lost == 0._wp) error stop 'selected tile is already empty'
  damaged = rows
  damaged(nb)%diagonal(:,:b) = 0._wp
  call solve_block_system(damaged,first,scales,rhs,ignored,status,lu,skip_residual=.true.)
  if (status /= 0 .or. lu /= 1) then
    print '(A,2I5,ES25.16)', 'CORRUPT status/LU/dropped tile max entry ',status,lu,lost
    stop
  end if
  do i = 1,n
    original_rhs(i,:) = original_rhs(i,:)/scales(i)
  end do
  denominator = norm2([norm2(real(original_rhs,wp)),norm2(aimag(original_rhs))])
  do b = 1,nb
    do i = first(b),first(b+1)-1
      rows(b)%diagonal(i-first(b)+1,:) = rows(b)%diagonal(i-first(b)+1,:)/scales(i)
    end do
  end do
  call subtract_block_product(rows,first,rhs,original_rhs,(1._wp,0._wp))
  residual = norm2([norm2(real(original_rhs,wp)),norm2(aimag(original_rhs))])/denominator
  print '(A,2I5,2ES25.16)', 'CORRUPT status/LU/dropped tile max entry/residual ',status,lu,lost,residual
end program
