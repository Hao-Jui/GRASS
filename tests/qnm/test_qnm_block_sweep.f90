program test_qnm_block_sweep
  ! Block-tridiagonal assembly and solve (assemble_qnm_metric_band with blocks, solve_block_system) against the band
  ! route on the vacuum QNM operator (flat background, 201 x 6, m = 2): agreement for three, one and zero
  ! right-hand sides, the structure guard of the entry writer, and the coefficient form A0 + lambda A1 + lambda^2 A2
  ! (quadratic_block_terms) with its degree guard.
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use precision_mod, only: wp
  use para_mod, only: SDIV, MDIV, SMAX, DS, DM, r_e, allocate_fields
  use grid_mod, only: make_grid
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_DEGENERATE
  use perturbation_grid_mod, only: solve_band_system, solve_block_system, block_row
  use qnm_tensor_grid_mod, only: qnm_grid, prepare_qnm_grid, helicity_powers, qnm_unknown_index, qnm_radial_blocks, &
    assemble_qnm_metric_band, quadratic_block_terms, quadratic_block_value
  use lapack_interfaces_mod, only: dgbmv
  use test_utils, only: assert_true, max_or_nan, test_summary
  implicit none
  integer, parameter :: n_s = 201, n_mu = 6
  complex(wp), parameter :: omega = (0.9_wp, 0.1_wp)
  type(qnm_grid) :: grid
  type(block_row), allocatable :: blocks(:), work_blocks(:), terms(:,:)
  real(wp), allocatable :: matrix(:,:), row_scale(:), block_scale(:), work(:,:), expected(:,:), rhs(:,:), &
    band_solution(:,:), unused(:,:)
  complex(wp), allocatable :: block_rhs(:,:)
  integer, allocatable :: first(:), pairs(:), short_first(:)
  real(wp) :: residual(2), rcond(2), gap, form_gap
  logical :: cubic = .false.
  ! Planted non-finite entry: 1, 2 NaN and 3, 4 infinity at the held-out sample (1, 3) or a fitted node (2, 4).
  complex(wp), parameter :: planted_at(4) = [(0.5_wp, 0.5_wp), (2._wp, 0._wp), (0.5_wp, 0.5_wp), (2._wp, 0._wp)]
  character(len=*), parameter :: planted_label(4) = [character(len=36) :: 'NaN in the held-out assembly', &
    'NaN in a fitted assembly', 'infinity in the held-out assembly', 'infinity in a fitted assembly']
  complex(wp) :: planted_value(4)
  integer :: plant = 0
  integer :: powers(2,10), band, status(2), factorizations, n, k, i, columns, b

  SDIV = n_s; MDIV = 5
  DS = SMAX/(real(SDIV, wp)-1._wp); DM = 1._wp/(real(MDIV, wp)-1._wp)
  call allocate_fields()
  call make_grid
  r_e = 1._wp
  call prepare_qnm_grid(n_s, n_mu, grid)
  call helicity_powers(2, 1, powers)
  call assemble_qnm_metric_band(grid, (0._wp, 1._wp)*omega, 2, 0._wp, powers, matrix, row_scale, band, status(1))
  call qnm_radial_blocks(n_s, n_mu, powers, first)
  call assemble_qnm_metric_band(grid, (0._wp, 1._wp)*omega, 2, 0._wp, powers, unused, block_scale, band, status(2), &
    block_first=first, blocks=blocks)
  call assert_true('band and block assembly', all(status == NEUTRAL_OK))
  call assert_true('no band array on the block route', .not. allocated(unused))
  n = size(matrix, 2)
  call assert_true('row scale per complex row equals the band row scale', &
    all(block_scale == row_scale(1::2)) .and. all(block_scale == row_scale(2::2)))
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
    work_blocks = blocks
    block_rhs = cmplx(rhs(1::2,:), rhs(2::2,:), wp)
    call solve_block_system(work_blocks, first, block_scale, block_rhs, residual(2), status(2), factorizations, &
      rcond(2))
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
  ! Wrong partition: two radial nodes per middle block leaves the centred reach 3 outside the pattern.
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
  ! Centre value alone in block 1, then nodes 2..4 and 5..7: the centre rows reach node 7, two blocks away.
  short_first = [1, qnm_unknown_index(n_mu, powers, 1, 2, 1), qnm_unknown_index(n_mu, powers, 1, 5, 1), first(2:)]
  call assemble_qnm_metric_band(grid, (0._wp, 1._wp)*omega, 2, 0._wp, powers, unused, block_scale, band, status(2), &
    block_first=short_first, blocks=work_blocks)
  write(*,'(A,I3)') 'SWEEP short first block: status ', status(2)
  call assert_true('entry outside the pattern refused by the entry writer', status(2) /= NEUTRAL_OK)
  ! Coefficient form of the vacuum operator against its assembly at lambda = i omega; a cubic matter block fails the guard.
  call quadratic_block_terms(vacuum_operator, terms, gap, status(1))
  call quadratic_block_value(terms, (0._wp, 1._wp)*omega, work_blocks)
  form_gap = 0._wp
  do b = 1, size(blocks)
    form_gap = max_or_nan([form_gap, abs(work_blocks(b)%diagonal-blocks(b)%diagonal)])
    if (b > 1) form_gap = max_or_nan([form_gap, abs(work_blocks(b)%lower-blocks(b)%lower)])
    if (b < size(blocks)) form_gap = max_or_nan([form_gap, abs(work_blocks(b)%upper-blocks(b)%upper)])
  end do
  form_gap = form_gap/maxval([(maxval(abs(blocks(b)%diagonal)), b = 1, size(blocks))])
  write(*,'(A,I3,A,ES11.3,A,ES11.3)') 'SWEEP coefficient form: status ', status(1), '  guard gap ', gap, '  gap at i omega ', &
    form_gap
  call assert_true('vacuum operator held as A0 + lambda A1 + lambda^2 A2', status(1) == NEUTRAL_OK .and. gap <= 1.e-12_wp)
  call assert_true('coefficient form equals the assembly at i omega', form_gap <= 1.e-12_wp)
  cubic = .true.
  call quadratic_block_terms(vacuum_operator, terms, gap, status(1))
  write(*,'(A,I3,A,ES11.3)') 'SWEEP cubic matter block: status ', status(1), '  guard gap ', gap
  call assert_true('degree guard refuses a cubic operator', status(1) == NEUTRAL_DEGENERATE)
  ! One non-finite entry in any of the four assemblies must fail the degree guard.
  cubic = .false.
  planted_value(1:2) = ieee_value(1._wp, ieee_quiet_nan)
  planted_value(3:4) = ieee_value(1._wp, ieee_positive_inf)
  do plant = 1, 4
    call quadratic_block_terms(vacuum_operator, terms, gap, status(1))
    write(*,'(A,A,A,I3,A,ES11.3)') 'SWEEP planted ', trim(planted_label(plant)), ': status ', status(1), '  guard gap ', gap
    call assert_true('degree guard refuses '//trim(planted_label(plant)), status(1) == NEUTRAL_DEGENERATE)
  end do
  plant = 0
  call test_summary('qnm_block_sweep')

contains

  ! The vacuum operator in block storage; cubic adds a matter block 1e-2 lambda^3 on the value jets.
  subroutine vacuum_operator(lambda, operator_blocks, operator_status)
    complex(wp), intent(in) :: lambda
    type(block_row), allocatable, intent(out) :: operator_blocks(:)
    integer, intent(out) :: operator_status
    real(wp), allocatable :: no_matrix(:,:), scale(:)
    complex(wp), allocatable :: matter(:,:,:,:,:)
    integer :: no_band
    if (cubic) then
      allocate(matter(10,10,6,n_s,n_mu))
      matter = (0._wp, 0._wp)
      matter(:,:,1,2:n_s-1,:) = 1.e-2_wp*lambda**3
      call assemble_qnm_metric_band(grid, lambda, 2, 0._wp, powers, no_matrix, scale, no_band, operator_status, &
        matter_block=matter, block_first=first, blocks=operator_blocks)
    else
      call assemble_qnm_metric_band(grid, lambda, 2, 0._wp, powers, no_matrix, scale, no_band, operator_status, &
        block_first=first, blocks=operator_blocks)
    end if
    if (plant > 0 .and. operator_status == NEUTRAL_OK) then
      if (lambda == planted_at(plant)) operator_blocks(size(operator_blocks)/2)%diagonal(1,1) = planted_value(plant)
    end if
  end subroutine vacuum_operator
end program test_qnm_block_sweep
