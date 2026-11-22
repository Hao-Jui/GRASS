! Disposable kernel benchmark of the IL math study: block-tridiagonal LU with 3-node blocks (size 240, the present
! partition of factor_block_tridiagonal, perturbation_grid_mod.f90:883) against a block-banded LU with one-node
! blocks (size 80, block half-bandwidth 3) on the same random diagonally dominant operator pattern. Pivoting inside
! diagonal blocks only in both. Reports factor wall and the residual of one solve by each.
program block_kernel_bench
  implicit none
  integer, parameter :: wp = kind(1.d0), m = 80, p = 3, nodes = 120, nb = nodes/3, n3 = 3*m, n = m*nodes
  complex(wp), parameter :: one = (1._wp, 0._wp)
  complex(wp), allocatable :: a(:,:), band(:,:,:), dg(:,:,:), lo(:,:,:), up(:,:,:), x(:), b(:), y(:)
  real(wp), allocatable :: re(:,:), im(:,:)
  integer, allocatable :: piv3(:,:), piv1(:,:)
  integer(8) :: t0, t1, rate
  integer :: i, j, r, info, rep, cols
  real(wp) :: t_tri, t_band, t_parts(3)

  allocate(a(n,n), re(n,n), im(n,n), x(n), b(n), y(n))
  call random_number(re); call random_number(im)
  a = 0._wp
  do i = 1, nodes
    do j = max(1, i-p), min(nodes, i+p)
      a((i-1)*m+1:i*m,(j-1)*m+1:j*m) = cmplx(re((i-1)*m+1:i*m,(j-1)*m+1:j*m)-0.5_wp, im((i-1)*m+1:i*m,(j-1)*m+1:j*m)-0.5_wp, wp)
    end do
  end do
  do i = 1, n
    a(i,i) = a(i,i)+40._wp
  end do
  call random_number(re(:,1)); b = cmplx(re(:,1), 0._wp, wp)

  ! Present partition: blocks of three nodes.
  allocate(dg(n3,n3,nb), lo(n3,n3,nb), up(n3,n3,nb), piv3(n3,nb))
  t_tri = huge(1._wp)
  do rep = 1, 3
    do i = 1, nb
      dg(:,:,i) = a((i-1)*n3+1:i*n3,(i-1)*n3+1:i*n3)
      if (i > 1) lo(:,:,i) = a((i-1)*n3+1:i*n3,(i-2)*n3+1:(i-1)*n3)
      if (i < nb) up(:,:,i) = a((i-1)*n3+1:i*n3,i*n3+1:(i+1)*n3)
    end do
    t_parts = 0._wp
    call system_clock(t0, rate)
    do i = 1, nb
      if (i > 1) call zgemm('N', 'N', n3, n3, n3, -one, lo(:,:,i), n3, up(:,:,i-1), n3, one, dg(:,:,i), n3)
      call zgetrf(n3, n3, dg(:,:,i), n3, piv3(:,i), info)
      if (i < nb) call zgetrs('N', n3, n3, dg(:,:,i), n3, piv3(:,i), up(:,:,i), n3, info)
    end do
    call system_clock(t1)
    t_tri = min(t_tri, real(t1-t0, wp)/real(rate, wp))
  end do
  y = b
  do i = 1, nb
    if (i > 1) call zgemv('N', n3, n3, -one, lo(:,:,i), n3, y((i-2)*n3+1:(i-1)*n3), 1, one, y((i-1)*n3+1:i*n3), 1)
    call zgetrs('N', n3, 1, dg(:,:,i), n3, piv3(:,i), y((i-1)*n3+1:i*n3), n3, info)
  end do
  do i = nb-1, 1, -1
    call zgemv('N', n3, n3, -one, up(:,:,i), n3, y(i*n3+1:(i+1)*n3), 1, one, y((i-1)*n3+1:i*n3), 1)
  end do
  write(*,'(A,F9.4,A,ES10.2)') 'BENCH tridiagonal 3-node blocks: factor s ', t_tri, '  residual ', &
    maxval(abs(matmul(a, y)-b))/maxval(abs(b))
  x = y

  ! One-node blocks, block half-bandwidth p: band(:, (d+p)*m+1:(d+p+1)*m, i) holds block (i, i+d).
  allocate(band(m,(2*p+1)*m,nodes), piv1(m,nodes))
  t_band = huge(1._wp)
  do rep = 1, 3
    band = 0._wp
    do i = 1, nodes
      do j = max(1, i-p), min(nodes, i+p)
        band(:,(j-i+p)*m+1:(j-i+p+1)*m,i) = a((i-1)*m+1:i*m,(j-1)*m+1:j*m)
      end do
    end do
    call system_clock(t0, rate)
    do i = 1, nodes
      call zgetrf(m, m, band(:,p*m+1:(p+1)*m,i), m, piv1(:,i), info)
      cols = min(p, nodes-i)*m
      if (cols == 0) cycle
      call zgetrs('N', m, cols, band(:,p*m+1:(p+1)*m,i), m, piv1(:,i), band(:,(p+1)*m+1:(p+1)*m+cols,i), m, info)
      do r = 1, min(p, nodes-i)
        call zgemm('N', 'N', m, cols, m, -one, band(:,(p-r)*m+1:(p-r+1)*m,i+r), m, band(:,(p+1)*m+1:(p+1)*m+cols,i), m, &
          one, band(:,(p-r+1)*m+1:(p-r+1)*m+cols,i+r), m)
      end do
    end do
    call system_clock(t1)
    t_band = min(t_band, real(t1-t0, wp)/real(rate, wp))
  end do
  y = b
  do i = 1, nodes
    do r = 1, min(p, i-1)
      call zgemv('N', m, m, -one, band(:,(p-r)*m+1:(p-r+1)*m,i), m, y((i-r-1)*m+1:(i-r)*m), 1, one, y((i-1)*m+1:i*m), 1)
    end do
    call zgetrs('N', m, 1, band(:,p*m+1:(p+1)*m,i), m, piv1(:,i), y((i-1)*m+1:i*m), m, info)
  end do
  do i = nodes-1, 1, -1
    do r = 1, min(p, nodes-i)
      call zgemv('N', m, m, -one, band(:,(p+r)*m+1:(p+r+1)*m,i), m, y((i+r-1)*m+1:(i+r)*m), 1, one, y((i-1)*m+1:i*m), 1)
    end do
  end do
  write(*,'(A,F9.4,A,ES10.2,A,ES10.2)') 'BENCH banded 1-node blocks:     factor s ', t_band, '  residual ', &
    maxval(abs(matmul(a, y)-b))/maxval(abs(b)), '  solution gap ', maxval(abs(x-y))/maxval(abs(x))
  write(*,'(A,F7.3)') 'BENCH ratio tridiagonal/banded ', t_tri/t_band
end program block_kernel_bench
