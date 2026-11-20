program test_qnm_block_sweep
  ! Block-tridiagonal route of solve_band_system against its band route on the vacuum QNM operator (flat
  ! background, 201 x 6, m = 2): agreement for three, one and zero right-hand sides, and the structure guard.
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, SMAX, DS, DM, r_e, allocate_fields
  use grid_mod, only: make_grid
  use neutral_result_mod, only: NEUTRAL_OK
  use perturbation_grid_mod, only: solve_band_system
  use qnm_tensor_grid_mod, only: qnm_grid, prepare_qnm_grid, helicity_powers, qnm_unknown_index, qnm_radial_blocks, &
    assemble_qnm_metric_band
  use lapack_interfaces_mod, only: dgbmv
  use test_utils, only: assert_true, test_summary
  implicit none
  integer, parameter :: n_s = 201, n_mu = 6
  complex(wp), parameter :: omega = (0.9_wp, 0.1_wp)
  type(qnm_grid) :: grid
  real(wp), allocatable :: matrix(:,:), row_scale(:), work(:,:), expected(:,:), rhs(:,:), band_solution(:,:)
  integer, allocatable :: first(:), pairs(:)
  real(wp) :: residual(2), rcond(2), gap
  integer :: powers(2,10), band, status(2), factorizations, n, k, i, columns, b

  SDIV = n_s; MDIV = 5
  DS = SMAX/(real(SDIV, wp)-1._wp); DM = 1._wp/(real(MDIV, wp)-1._wp)
  call allocate_fields()
  call make_grid
  r_e = 1._wp
  call prepare_qnm_grid(n_s, n_mu, grid)
  call helicity_powers(2, 1, powers)
  call assemble_qnm_metric_band(grid, (0._wp, 1._wp)*omega, 2, 0._wp, powers, matrix, row_scale, band, status(1))
  call assert_true('assembly', status(1) == NEUTRAL_OK)
  n = size(matrix, 2)
  call qnm_radial_blocks(n_s, n_mu, powers, first)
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
    work = matrix
    call solve_band_system(work, row_scale, band, rhs, residual(2), status(2), factorizations, rcond(2), &
      block_first=first)
    gap = 0._wp
    if (columns > 0) gap = maxval(abs(rhs-band_solution))/maxval(abs(band_solution))
    write(*,'(A,I2,A,2I3,A,2ES11.3,A,2ES11.3,A,ES11.3)') 'SWEEP columns ', columns, ' status band, sweep ', status, &
      ' residual ', residual, ' rcond ', rcond, ' solution gap ', gap
    call assert_true('same status as the band route', status(2) == status(1) .and. status(1) == NEUTRAL_OK)
    call assert_true('one factorisation', factorizations == 1)
    call assert_true('solution agrees with the band route', gap <= 1.e-9_wp)
    call assert_true('residual within twice the band route', residual(2) <= 2._wp*residual(1)+1.e-14_wp)
    call assert_true('rcond within 10x of the band route', rcond(2) <= 10._wp*rcond(1) .and. rcond(1) <= 10._wp*rcond(2))
    if (columns > 0) call assert_true('recovers the manufactured vectors', &
      maxval(abs(rhs-expected(:,:columns)))/maxval(abs(expected)) <= 1.e-8_wp)
    deallocate(rhs)
  end do
  ! Wrong partition: two radial nodes per middle block leaves the centred reach 3 outside the pattern.
  allocate(pairs((n_s-14)/2+3))
  pairs(1) = 1
  do b = 0, (n_s-14)/2
    pairs(2+b) = qnm_unknown_index(n_mu, powers, 1, 8+2*b, 1)
  end do
  pairs(size(pairs)) = n/2+1
  allocate(rhs(n,1))
  rhs(:,1) = expected(:,1)
  work = matrix
  call solve_band_system(work, row_scale, band, rhs, residual(2), status(2), factorizations, rcond(2), &
    block_first=pairs)
  write(*,'(A,I3,A,I2)') 'SWEEP two-node partition: status ', status(2), ' factorizations ', factorizations
  call assert_true('two-node partition refused', status(2) /= NEUTRAL_OK .and. factorizations == 0)
  ! A 2x2 block that is not [Re,-Im;Im,Re] is refused.
  work = matrix
  work(band+1,2) = work(band+1,2)*(1._wp+1.e-8_wp)
  rhs(:,1) = expected(:,1)
  call solve_band_system(work, row_scale, band, rhs, residual(2), status(2), factorizations, rcond(2), &
    block_first=first)
  call assert_true('broken complex embedding refused', status(2) /= NEUTRAL_OK .and. factorizations == 0)
  call test_summary('qnm_block_sweep')
end program test_qnm_block_sweep
