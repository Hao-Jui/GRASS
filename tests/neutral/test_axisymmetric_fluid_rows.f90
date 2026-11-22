program test_axisymmetric_fluid_rows
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_nan, &
    ieee_is_finite
  use precision_mod, only: wp
  use stationary_metric_mod, only: stationary_point, prepare_point_geometry
  use axisymmetric_fluid_rows_mod, only: evaluate_axisymmetric_fluid_rows, potential_variation_metric
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT
  use test_utils, only: assert_true, max_or_nan, test_summary
  implicit none
  real(wp), parameter :: bar = 1.e-12_wp
  character(len=16384) :: line
  character(len=32) :: section
  type(stationary_point) :: point, flipped_point
  real(wp) :: r, mu, potentials(4,6), flipped(4,6), background(3,3), bad_background(3,3), cs2, s_parts(2)
  real(wp) :: metric_kind, h_parts(2,4,4,3), delta_potentials(4,3), fluid_parts(2,7,3), expected_parts(2,7)
  real(wp) :: gap
  complex(wp) :: s, h(4,4), dh(4,4,4), fluid(7,3), bad_fluid(7,3), expected(7), rows(7), bad_rows(7)
  integer :: unit, ios, status, item, cases(4)

  open(newunit=unit, file='tests/reference/axisymmetric_fluid_rows.ref', status='old', action='read', iostat=ios)
  call assert_true('fluid-row Wolfram reference opened', ios == 0)
  if (ios /= 0) call test_summary('axisymmetric_fluid_rows')
  section = ''
  cases = 0
  do
    read(unit,'(A)',iostat=ios) line
    if (ios /= 0) exit
    if (line(1:8) == '# begin ') section = adjustl(line(9:))
    if (line(1:1) == '#') cycle
    read(line,*,iostat=ios) r, mu, potentials, background, cs2, s_parts, metric_kind, h_parts, &
      delta_potentials, fluid_parts, expected_parts
    call assert_true('reference case parsed: '//trim(section), ios == 0)
    if (ios /= 0) cycle
    item = index_of(section)
    call assert_true('known reference section: '//trim(section), item > 0)
    if (item == 0) cycle
    cases(item) = cases(item)+1
    call prepare_point_geometry(r, mu, potentials, point)
    s = cmplx(s_parts(1), s_parts(2), wp)
    fluid = cmplx(fluid_parts(1,:,:), fluid_parts(2,:,:), wp)
    expected = cmplx(expected_parts(1,:), expected_parts(2,:), wp)
    if (nint(metric_kind) == 1) then
      h = cmplx(h_parts(1,:,:,1), h_parts(2,:,:,1), wp)
      dh = 0._wp
      dh(:,:,2) = cmplx(h_parts(1,:,:,2), h_parts(2,:,:,2), wp)
      dh(:,:,3) = cmplx(h_parts(1,:,:,3), h_parts(2,:,:,3), wp)
    else
      call potential_variation_metric(point, delta_potentials, h, dh)
    end if
    call evaluate_axisymmetric_fluid_rows(point, background, cs2, s, h, dh, fluid, rows, status)
    call assert_true('rows accepted: '//trim(section), status == NEUTRAL_OK)
    select case (item)
    case (1)
      gap = row_gap(rows, expected, 1, 7)
      write(*,'(A,I0,A,ES10.3)') '  known case ', cases(item), ' max row gap ', gap
      call assert_true('seven rows match the Wolfram record rows', gap <= bar)
      flipped = potentials
      flipped(4,:) = -potentials(4,:)
      call prepare_point_geometry(r, mu, flipped, flipped_point)
      call evaluate_axisymmetric_fluid_rows(flipped_point, background, cs2, s, h, dh, fluid, bad_rows, status)
      write(*,'(A,I0,A,2ES10.3)') '  flipped dragging case ', cases(item), ' Euler, Delta j gaps ', &
        row_gap(bad_rows, expected, 5, 6), row_gap(bad_rows, expected, 4, 4)
      call assert_true('flipped dragging misses the Euler rows', row_gap(bad_rows, expected, 5, 6) > bar)
      call assert_true('flipped dragging misses the Delta j row', row_gap(bad_rows, expected, 4, 4) > bar)
      if (cases(item) == 1) then
        bad_fluid = fluid
        bad_fluid(6,1) = cmplx(ieee_value(1._wp, ieee_quiet_nan), 0._wp, wp)
        call evaluate_axisymmetric_fluid_rows(point, background, cs2, s, h, dh, bad_fluid, bad_rows, status)
        call assert_true('NaN input refused with NaN rows', status == NEUTRAL_BAD_INPUT .and. &
          all(ieee_is_nan(real(bad_rows,wp))) .and. all(ieee_is_nan(aimag(bad_rows))))
        bad_background = background
        bad_background(2,1) = ieee_value(1._wp, ieee_positive_inf)
        call evaluate_axisymmetric_fluid_rows(point, bad_background, cs2, s, h, dh, fluid, bad_rows, status)
        call assert_true('Inf input refused with NaN rows', status == NEUTRAL_BAD_INPUT .and. &
          all(ieee_is_nan(real(bad_rows,wp))) .and. all(ieee_is_nan(aimag(bad_rows))))
      end if
    case (2)
      gap = row_gap(rows, expected, 1, 7)
      write(*,'(A,I0,A,ES10.3,A,ES10.3)') '  zero-frequency case ', cases(item), ' max scaled paper-row gap ', &
        gap, ' EOS row ', abs(rows(7))
      call assert_true('s=0 rows reproduce the scaled paper rows', gap <= bar)
      call assert_true('s=0 velocity rows return v', all(rows(1:2) == fluid(3:4,1)))
    case (3)
      write(*,'(A,I0,A,ES10.3)') '  dropped-flux reference case ', cases(item), ' baryon gap ', &
        row_gap(rows, expected, 3, 3)
      call assert_true('dropped baryon flux fails the comparator', row_gap(rows, expected, 3, 3) > bar)
    case (4)
      gap = row_gap(rows, expected, 1, 7)
      write(*,'(A,I0,A,ES10.3)') '  edge case ', cases(item), ' max row gap ', gap
      call assert_true('edge rows finite', all(ieee_is_finite(real(rows,wp))) .and. all(ieee_is_finite(aimag(rows))))
      call assert_true('edge rows match the reference', gap <= bar)
    end select
  end do
  close(unit)
  call assert_true('reference covers 3 known, 2 zero-frequency, 3 dropped-flux and 2 edge cases', &
    all(cases == [3, 2, 3, 2]))
  call test_summary('axisymmetric_fluid_rows')

contains

  integer function index_of(name)
    character(len=*), intent(in) :: name

    select case (trim(name))
    case ('known'); index_of = 1
    case ('neutral'); index_of = 2
    case ('discriminator'); index_of = 3
    case ('edge'); index_of = 4
    case default; index_of = 0
    end select
  end function index_of

  real(wp) function row_gap(actual, reference, first, last)
    complex(wp), intent(in) :: actual(:), reference(:)
    integer, intent(in) :: first, last

    row_gap = max_or_nan([abs(real(actual(first:last)-reference(first:last),wp)), &
      abs(aimag(actual(first:last)-reference(first:last)))])
  end function row_gap
end program test_axisymmetric_fluid_rows
