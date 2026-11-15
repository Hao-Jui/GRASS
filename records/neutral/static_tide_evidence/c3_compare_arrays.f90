program compare_grid_arrays
  use iso_fortran_env, only: real64, int64
  implicit none
  integer, parameter :: sizes(13) = [401,40,40,401,401*401,401*401,401*401, &
    40*40,40*40,40*40,40*40,401,4*6*401*40]
  character(len=12), parameter :: names(13) = [character(len=12) :: &
    'r','mu','wm','ws','identity','Dr','Drr','Dt','Dtt','Dt0','Dtt0','radial_scale','potentials']
  real(real64), allocatable :: x(:), y(:)
  integer(int64), allocatable :: bx(:), by(:)
  integer :: a, b, k, j, shown
  open(newunit=a,file='Cont/c3-grid-base.bin',form='unformatted',access='stream',status='old')
  open(newunit=b,file='Cont/c3-grid-extracted.bin',form='unformatted',access='stream',status='old')
  do k = 1, size(sizes)
    allocate(x(sizes(k)),y(sizes(k)),bx(sizes(k)),by(sizes(k)))
    read(a) x
    read(b) y
    bx = transfer(x,bx); by = transfer(y,by)
    write(*,'(A,1X,I9,ES24.15)') trim(names(k)),count(bx /= by),maxval(abs(x-y))
    shown = 0
    do j = 1, sizes(k)
      if (bx(j) == by(j)) cycle
      write(*,'(A,I9,2ES24.15,2Z18.16)') 'FIRST ',j,x(j),y(j),bx(j),by(j)
      shown = shown+1
      if (shown == 4) exit
    end do
    deallocate(x,y,bx,by)
  end do
  close(a); close(b)
end program compare_grid_arrays
