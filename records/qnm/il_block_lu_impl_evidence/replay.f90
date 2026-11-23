! Read one original Release operator and give identical input to the final sweep and the CI band reference.
program replay
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use lapack_interfaces_mod, only: dgbmv
  use neutral_result_mod, only: NEUTRAL_OK
  use perturbation_grid_mod, only: block_row, block_sample_factor, solve_block_system, solve_band_system, subtract_block_product
  use wrong_sweep_mod, only: factor_block_banded, apply_block_inverse
  implicit none
  complex(wp), parameter :: one = (1._wp,0._wp)
  integer, parameter :: nb = 401
  integer :: n, u, first(nb+1), set_count, set_offsets(0:3), columns, total
  integer :: b, i, j, r, c, low, high, band, k, status, original_status, lu, wrong_status, band_status
  real(wp) :: ignored, base_rcond, final_rcond, band_rcond, gap_base, gap_final, ratio, gap_wrong, ratio_wrong
  real(wp) :: res_base, res_final, res_band, res_wrong
  real(wp), allocatable :: scales(:), embedded_scale(:), matrix(:,:), band_x(:,:)
  complex(wp) :: entry
  complex(wp), allocatable :: source(:,:), base_x(:,:), final_x(:,:), wrong_x(:,:), reference(:,:)
  type(block_row), allocatable :: rows(:), factor_rows(:), wrong_rows(:)
  type(block_sample_factor) :: saved
  character(512) :: path
  logical :: wrong, passed, wrong_passed

  call get_command_argument(1,path)
  wrong = command_argument_count() == 2
  open(newunit=u,file=path,form='unformatted',access='stream',status='old',action='read')
  read(u) n,first
  allocate(scales(n),embedded_scale(2*n),rows(nb))
  read(u) scales
  embedded_scale(1::2) = scales
  embedded_scale(2::2) = scales
  band = 0
  do b = 1,nb
    read(u) low, high
    rows(b)%low = low
    rows(b)%high = high
    allocate(rows(b)%diagonal(first(b+1)-first(b),first(high+1)-first(low)))
    read(u) rows(b)%diagonal
    do j = 1,size(rows(b)%diagonal,2)
      c = first(low)+j-1
      do i = 1,size(rows(b)%diagonal,1)
        if (rows(b)%diagonal(i,j) == 0._wp) cycle
        r = first(b)+i-1
        band = max(band,2*abs(r-c)+1)
      end do
    end do
  end do
  allocate(source(n,3*47),base_x(n,3*47),final_x(n,3*47))
  factor_rows = rows
  if (wrong) then
    wrong_rows = rows
    do b = 1,nb
      do i = first(b),first(b+1)-1
        wrong_rows(b)%diagonal(i-first(b)+1,:) = wrong_rows(b)%diagonal(i-first(b)+1,:)/scales(i)
      end do
    end do
    call factor_block_banded(wrong_rows,first,wrong_status)
    if (wrong_status == 0) allocate(wrong_x(n,3*47))
  end if
  set_count = 0
  set_offsets = 0
  do
    read(u) columns
    if (columns == 0) exit
    if (columns > 47 .or. set_count >= 3) error stop 'unsupported RHS census'
    low = set_offsets(set_count)+1
    set_count = set_count+1
    high = low+columns-1
    set_offsets(set_count) = high
    read(u) source(:,low:high)
    read(u) original_status,base_rcond,base_x(:,low:high)
    if (original_status /= NEUTRAL_OK) error stop 'base solver status'
    if (set_count == 1) print '(A,ES24.15)', 'BASE_RCOND ',base_rcond
    final_x(:,low:high) = source(:,low:high)
    if (set_count == 1) then
      call solve_block_system(factor_rows,first,scales,final_x(:,low:high),ignored,status,lu,rcond=final_rcond, &
        sample_factor=saved,skip_residual=.true.)
    else
      call solve_block_system(factor_rows,first,scales,final_x(:,low:high),ignored,status,lu, &
        sample_factor=saved,skip_rcond=.true.,skip_residual=.true.)
    end if
    if (status /= NEUTRAL_OK .or. lu /= merge(1,0,set_count == 1)) error stop 'final solver status'
    if (allocated(wrong_x)) then
      do i = 1,n
        wrong_x(i,low:high) = source(i,low:high)/scales(i)
      end do
      call apply_block_inverse(wrong_rows,first,wrong_x(:,low:high),.false.)
    end if
  end do
  close(u)
  if (set_count == 0) error stop 'empty capture'
  deallocate(factor_rows)
  if (wrong) deallocate(wrong_rows)
  total = set_offsets(set_count)

  allocate(matrix(2*band+1,2*n),band_x(2*n,total))
  matrix = 0._wp
  do b = 1,nb
    low = rows(b)%low
    do j = 1,size(rows(b)%diagonal,2)
      c = 2*(first(low)+j-1)-1
      do i = 1,size(rows(b)%diagonal,1)
        entry = rows(b)%diagonal(i,j)
        if (entry == 0._wp) cycle
        r = 2*(first(b)+i-1)-1
        matrix(band+1+r-c,c) = real(entry,wp)
        matrix(band+r-c,c+1) = -aimag(entry)
        matrix(band+2+r-c,c) = aimag(entry)
        matrix(band+1+r-c,c+1) = real(entry,wp)
      end do
    end do
  end do
  band_x(1::2,:) = real(source(:,:total),wp)
  band_x(2::2,:) = aimag(source(:,:total))
  do b = 1,nb
    do i = first(b),first(b+1)-1
      rows(b)%diagonal(i-first(b)+1,:) = rows(b)%diagonal(i-first(b)+1,:)/scales(i)
    end do
  end do
  print '(A,4I8)', 'OPERATOR nodes/complex-DOF/scalar-bandwidth/RHS ',nb,n,band,total
  flush(6)
  call solve_band_system(matrix,embedded_scale,band,band_x,ignored,band_status,lu,rcond=band_rcond)
  print '(A,2I6,2ES24.15)', 'REFERENCE status/LU/final-rcond/band-rcond ',band_status,lu,final_rcond,band_rcond
  if (band_status /= NEUTRAL_OK .or. lu /= 1) error stop 'band reference failed'
  reference = cmplx(band_x(1::2,:),band_x(2::2,:),wp)
  if (wrong) print '(A,I6)', 'NO_PIVOT factor status ',wrong_status
  do k = 1,set_count
    low = set_offsets(k-1)+1
    high = set_offsets(k)
    gap_base = gap(base_x(:,low:high),reference(:,low:high))
    gap_final = gap(final_x(:,low:high),reference(:,low:high))
    ratio = gap_final/max(gap_base,tiny(1._wp))
    res_band = residual(reference(:,low:high),source(:,low:high))
    res_base = residual(base_x(:,low:high),source(:,low:high))
    res_final = residual(final_x(:,low:high),source(:,low:high))
    passed = gap_final <= 1.e-9_wp .and. gap_final <= 10._wp*gap_base
    print '(A,I2,6ES23.14,2L3)', 'SET set/res-band/base/final/gap-base/final/ratio/G1/screen ', k, &
      res_band,res_base,res_final,gap_base,gap_final,ratio,passed,res_final <= 2._wp*res_band+1.e-14_wp
    if (wrong) then
      gap_wrong = huge(1._wp)
      res_wrong = huge(1._wp)
      if (allocated(wrong_x)) then
        if (all(ieee_is_finite(abs(wrong_x(:,low:high))))) then
          gap_wrong = gap(wrong_x(:,low:high),reference(:,low:high))
          res_wrong = residual(wrong_x(:,low:high),source(:,low:high))
        end if
      end if
      ratio_wrong = gap_wrong/max(gap_base,tiny(1._wp))
      wrong_passed = gap_wrong <= 1.e-9_wp .and. gap_wrong <= 10._wp*gap_base
      print '(A,I2,3ES23.14,2L3)', 'NO_PIVOT set/res/gap/ratio/G1/screen ',k, &
        res_wrong,gap_wrong,ratio_wrong,wrong_passed,res_wrong <= 2._wp*res_band+1.e-14_wp
    end if
  end do
  print '(A)', 'REPLAY_COMPLETE'

contains
  real(wp) function gap(x,y)
    complex(wp), intent(in) :: x(:,:), y(:,:)

    gap = maxval(abs(x-y))/max(maxval(abs(y)),tiny(1._wp))
  end function

  real(wp) function residual(x,rhs)
    complex(wp), intent(in) :: x(:,:), rhs(:,:)
    complex(wp) :: difference(size(rhs,1),size(rhs,2))
    real(wp) :: denominator
    integer :: row

    do row = 1,n
      difference(row,:) = rhs(row,:)/scales(row)
    end do
    denominator = norm2([norm2(real(difference,wp)),norm2(aimag(difference))])
    call subtract_block_product(rows,first,x,difference,one)
    residual = norm2([norm2(real(difference,wp)),norm2(aimag(difference))])/max(denominator,tiny(1._wp))
  end function
end program
