module test_utils
  use precision_mod, only: wp
  use toolkit_mod, only: max_or_nan
  implicit none
  integer :: n_pass = 0, n_fail = 0
contains
  subroutine assert_near(label, expected, actual, tol)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    character(*), intent(in) :: label
    real(wp), intent(in) :: expected, actual, tol
    ! Negated, because every comparison with a NaN is false: a NaN or an infinity fails.
    if (.not. (abs(expected - actual) <= tol .and. ieee_is_finite(tol))) then
      write(*,'(A,A,A,es15.7,A,es15.7)') "  FAIL: ", label, &
        " expected=", expected, " got=", actual
      n_fail = n_fail + 1
    else
      n_pass = n_pass + 1
    end if
  end subroutine
  subroutine assert_rel_near(label, expected, actual, rtol)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    character(*), intent(in) :: label
    real(wp), intent(in) :: expected, actual, rtol
    real(wp) :: rel_err
    if (abs(expected) < tiny(expected)) then
      rel_err = abs(actual)
    else
      rel_err = abs((expected - actual) / expected)
    end if
    if (.not. (rel_err <= rtol .and. ieee_is_finite(rtol))) then
      write(*,'(A,A,A,es15.7,A,es15.7,A,es10.2)') "  FAIL: ", label, &
        " expected=", expected, " got=", actual, " rel_err=", rel_err
      n_fail = n_fail + 1
    else
      n_pass = n_pass + 1
    end if
  end subroutine
  subroutine assert_true(label, condition)
    character(*), intent(in) :: label
    logical, intent(in) :: condition
    if (.not. condition) then
      write(*,'(A,A)') "  FAIL: ", label
      n_fail = n_fail + 1
    else
      n_pass = n_pass + 1
    end if
  end subroutine
  subroutine test_summary(suite_name)
    character(*), intent(in) :: suite_name
    write(*,'(A,A,A,I0,A,I0,A)') &
      "  ", suite_name, ": ", n_pass, " passed, ", n_fail, " failed"
    if (n_fail > 0) error stop "Tests failed"
    n_pass = 0; n_fail = 0
  end subroutine
  ! Inverse of a nonsingular square matrix by dgesv: with a setup's transform, trial coefficients c are
  ! matmul(inverse_matrix(transform), c) on the setup's orthonormal basis.
  function inverse_matrix(a) result(inverse)
    use lapack_interfaces_mod, only: dgesv
    real(wp), intent(in) :: a(:,:)
    real(wp) :: inverse(size(a,1),size(a,1))
    real(wp) :: copy(size(a,1),size(a,1))
    integer :: pivots(size(a,1)), info, i
    copy = a
    inverse = 0._wp
    do i = 1, size(a,1)
      inverse(i,i) = 1._wp
    end do
    call dgesv(size(a,1), size(a,1), copy, size(a,1), pivots, inverse, size(a,1), info)
    if (info /= 0) error stop 'inverse_matrix: singular matrix'
  end function
  ! The Green representation of vacuum on the current grid: every target zero, so the evaluator returns zero fields
  ! (a flat background) at the nodes.
  subroutine save_vacuum_green_state()
    use para_mod, only: SDIV, MDIV, LMAX, r_e
    use cell_green_mod, only: ray_roots, CELL_ROUTES
    use green_evaluation_mod, only: green_state_save
    real(wp), allocatable :: reduced(:,:,:), bounded(:,:,:), prefactor(:,:,:), prefix(:,:,:), suffix(:,:,:), weight(:,:,:)
    type(ray_roots), allocatable :: roots(:)
    integer :: n_lo(CELL_ROUTES), n_hi(CELL_ROUTES), last_ray(MDIV)

    allocate(reduced(SDIV,MDIV,CELL_ROUTES), bounded(SDIV,MDIV,CELL_ROUTES), prefactor(SDIV,MDIV,2*CELL_ROUTES), &
      prefix(SDIV,0:LMAX,CELL_ROUTES), suffix(SDIV,0:LMAX,CELL_ROUTES), weight(MDIV,0:LMAX,CELL_ROUTES), roots(MDIV))
    reduced = 0._wp; bounded = 0._wp; prefactor = 0._wp; prefix = 0._wp; suffix = 0._wp; weight = 0._wp
    n_lo = 0; n_hi = -1; last_ray = 0
    call green_state_save(r_e, .true., n_lo, n_hi, reduced, bounded, prefactor, last_ray, roots, prefix, suffix, &
      weight, 0._wp)
  end subroutine save_vacuum_green_state
end module test_utils
