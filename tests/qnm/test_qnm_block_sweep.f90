program test_qnm_block_sweep
  ! Block-banded assembly and solve (assemble_qnm_metric_band with blocks, solve_block_system) against the band
  ! route on the vacuum QNM operator (flat background, 201 x 6, m = 2): agreement for three, one and zero
  ! right-hand sides, the structure guard of the entry writer, and windowed against full block assembly.
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, SMAX, DS, DM, r_e, allocate_fields
  use grid_mod, only: make_grid
  use neutral_result_mod, only: NEUTRAL_OK
  use perturbation_grid_mod, only: solve_band_system, solve_block_system, block_row
  use qnm_tensor_grid_mod, only: qnm_grid, prepare_qnm_grid, helicity_powers, qnm_unknown_index, qnm_radial_blocks, &
    assemble_qnm_metric_band, assemble_qnm_field_band
  use lapack_interfaces_mod, only: dgbmv
  use test_utils, only: assert_true, max_or_nan, test_summary, save_vacuum_green_state
  implicit none
  integer, parameter :: n_s = 201, n_mu = 6
  complex(wp), parameter :: omega = (0.9_wp, 0.1_wp)
  type(qnm_grid) :: grid
  type(block_row), allocatable :: blocks(:), work_blocks(:)
  real(wp), allocatable :: matrix(:,:), row_scale(:), block_scale(:), work(:,:), expected(:,:), rhs(:,:), &
    band_solution(:,:), unused(:,:)
  complex(wp), allocatable :: block_rhs(:,:)
  integer, allocatable :: first(:), pairs(:), short_first(:)
  real(wp) :: residual(2), rcond(2), gap, form_gap, form_scale
  integer :: powers(2,10), band, status(2), factorizations, n, k, i, columns, b, diagonal_start, window(2), window_size

  SDIV = n_s; MDIV = 5
  DS = SMAX/(real(SDIV, wp)-1._wp); DM = 1._wp/(real(MDIV, wp)-1._wp)
  call allocate_fields()
  call make_grid
  r_e = 1._wp
  call save_vacuum_green_state()
  call prepare_qnm_grid(n_s, n_mu, grid)
  call helicity_powers(2, 1, powers)
  call assemble_qnm_metric_band(grid, (0._wp, 1._wp)*omega, 2, 0._wp, powers, matrix, row_scale, band, status(1))
  call qnm_radial_blocks(n_s, n_mu, powers, first)
  call assemble_qnm_metric_band(grid, (0._wp, 1._wp)*omega, 2, 0._wp, powers, unused, block_scale, band, status(2), &
    block_first=first, blocks=blocks)
  call assert_true('band and block assembly', all(status == NEUTRAL_OK))
  call assert_true('no band array or row scale on the block route', .not. (allocated(unused) .or. allocated(block_scale)))
  n = size(matrix, 2)
  allocate(expected(n,3))
  do k = 1, 3
    do i = 1, n
      expected(i,k) = sin(0.37_wp*real(i*k, wp))+0.5_wp*cos(0.011_wp*real(i, wp)+real(k, wp))
    end do
  end do
  do columns = 3, 0, -1
    if (columns == 2) cycle
    allocate(rhs(n,columns))
    do k = 1, columns
      call dgbmv('N', n, n, band, band, 1._wp, matrix, 2*band+1, expected(:,k), 1, 0._wp, rhs(:,k), 1)
    end do
    work = matrix; band_solution = rhs
    call solve_band_system(work, row_scale, band, band_solution, residual(1), status(1), factorizations, rcond(1))
    block_rhs = cmplx(rhs(1::2,:), rhs(2::2,:), wp)
    call solve_block_system(first, block_rhs, residual(2), status(2), factorizations, rcond(2), &
      assemble_original=original_operator_window)
    rhs(1::2,:) = real(block_rhs, wp); rhs(2::2,:) = aimag(block_rhs)
    gap = 0._wp
    if (columns > 0) gap = max_or_nan([abs(rhs-band_solution)])/maxval(abs(band_solution))
    write(*,'(A,I2,A,2I3,A,2ES11.3,A,2ES11.3,A,ES11.3)') 'SWEEP columns ', columns, ' status band, sweep ', status, &
      ' residual ', residual, ' rcond ', rcond, ' solution gap ', gap
    call assert_true('same status as the band route', status(2) == status(1) .and. status(1) == NEUTRAL_OK)
    call assert_true('one factorisation', factorizations == 1)
    call assert_true('solution agrees with the band route', gap <= 1.e-9_wp)
    call assert_true('residual within twice the band route', residual(2) <= 2._wp*residual(1)+1.e-14_wp)
    call assert_true('rcond estimated and within 10x of the band route', all(rcond >= 0._wp) .and. &
      rcond(2) <= 10._wp*rcond(1) .and. rcond(1) <= 10._wp*rcond(2))
    if (columns > 0) call assert_true('recovers the manufactured vectors', &
      max_or_nan([abs(rhs-expected(:,:columns))])/maxval(abs(expected)) <= 1.e-8_wp)
    deallocate(rhs)
  end do
  ! Wrong partition: two radial nodes per middle block.
  allocate(pairs((n_s-14)/2+3))
  pairs(1) = 1
  do b = 0, (n_s-14)/2
    pairs(2+b) = qnm_unknown_index(n_mu, powers, 1, 8+2*b, 1)
  end do
  pairs(size(pairs)) = n/2+1
  call assemble_qnm_metric_band(grid, (0._wp, 1._wp)*omega, 2, 0._wp, powers, unused, block_scale, band, status(2), &
    block_first=pairs, blocks=work_blocks)
  write(*,'(A,I3)') 'SWEEP two-node partition: status ', status(2)
  call assert_true('two-node partition refused by the entry writer', status(2) /= NEUTRAL_OK)
  ! Wrong partition: group only nodes 2..4, leaving the centre and the rest of the grid in separate blocks.
  short_first = [first(:2), first(5:)]
  call assemble_qnm_metric_band(grid, (0._wp, 1._wp)*omega, 2, 0._wp, powers, unused, block_scale, band, status(2), &
    block_first=short_first, blocks=work_blocks)
  write(*,'(A,I3)') 'SWEEP short first block: status ', status(2)
  call assert_true('entry outside the pattern refused by the entry writer', status(2) /= NEUTRAL_OK)

  ! Compare direct assembly of two windows with the corresponding rows of the full assembly.
  form_gap = 0._wp; form_scale = 0._wp
  window_size = (size(blocks)+1)/2
  do i = 1, size(blocks), window_size
    window = [i, min(size(blocks), i+window_size-1)]
    if (allocated(work_blocks)) deallocate(work_blocks)
    call assemble_qnm_field_band(grid, (0._wp, 1._wp)*omega, 2, 0._wp, powers, unused, block_scale, band, status(2), &
      block_first=first, blocks=work_blocks, block_window=window)
    if (status(2) /= NEUTRAL_OK) exit
    do b = window(1), window(2)
      form_gap = max_or_nan([form_gap, abs(work_blocks(b-i+1)%diagonal-blocks(b)%diagonal)])
      diagonal_start = first(b)-first(blocks(b)%low)+1
      form_scale = max(form_scale, maxval(abs(blocks(b)%diagonal(:,diagonal_start:diagonal_start+first(b+1)-first(b)-1))))
    end do
  end do
  if (status(2) == NEUTRAL_OK) form_gap = form_gap/form_scale
  write(*,'(A,I3,A,ES11.3)') 'SWEEP direct block windows: status ', status(2), '  gap at i omega ', form_gap
  call assert_true('direct block windows agree with the full assembly at i omega', &
    status(2) == NEUTRAL_OK .and. form_gap <= 1.e-12_wp)
  call test_summary('qnm_block_sweep')

contains

  subroutine original_operator_window(window_rows, window_status, window)
    type(block_row), allocatable, intent(inout) :: window_rows(:)
    integer, intent(out) :: window_status
    integer, intent(in) :: window(2)

    window_rows = blocks(window(1):window(2))
    window_status = NEUTRAL_OK
  end subroutine original_operator_window
end program test_qnm_block_sweep
