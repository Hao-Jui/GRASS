module f_mode_continuation_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use lapack_interfaces_mod, only: dgesvd, dggev, dposv
  use neutral_result_mod, only: projected_mode, NEUTRAL_OK, NEUTRAL_BAD_INPUT, &
    NEUTRAL_LINEAR_FAILURE, NEUTRAL_BRANCH_LOST, NEUTRAL_DEGENERATE, NEUTRAL_COMPLEX_BRANCH
  implicit none
  private
  public :: find_projected_mode, select_physical_overlap, real_generalized_eigenpairs

contains

  recursive subroutine find_projected_mode(A, gram, delta_U, weights, reference, min_overlap, mode, constraints)
    real(wp), intent(in) :: A(:,:), gram(:,:), delta_U(:,:), weights(:), reference(:)
    real(wp), intent(in) :: min_overlap
    type(projected_mode), intent(out) :: mode
    real(wp), intent(in), optional :: constraints(:,:)
    real(wp), allocatable :: aa(:,:), bb(:,:), vr(:,:)
    real(wp), allocatable :: work(:), singular(:), ref(:), values(:)
    real(wp) :: a_scale, g_scale, tolerance, ref_norm
    real(wp) :: unused(1,1), rhs(size(A,1),1)
    integer :: n, nr, i, info, ios

    mode%status = NEUTRAL_BAD_INPUT
    n = size(A,1)
    nr = size(delta_U,1)
    if (n == 0 .or. nr == 0 .or. size(A,2) /= n) return
    if (any(shape(gram) /= [n,n]) .or. size(delta_U,2) /= n) return
    if (size(weights) /= nr .or. size(reference) /= nr) return
    if (.not. all(ieee_is_finite(A)) .or. .not. all(ieee_is_finite(gram))) return
    if (.not. all(ieee_is_finite(delta_U)) .or. .not. all(ieee_is_finite(weights))) return
    if (.not. all(ieee_is_finite(reference)) .or. .not. ieee_is_finite(min_overlap)) return
    if (present(constraints)) then
      if (size(constraints,2) /= n .or. .not. all(ieee_is_finite(constraints))) return
    end if
    if (any(weights < 0._wp) .or. .not. any(weights > 0._wp)) return
    if (min_overlap <= 0._wp .or. min_overlap > 1._wp) return
    g_scale = maxval(abs(gram))
    a_scale = maxval(abs(A))
    if (g_scale <= tiny(1._wp)) return
    tolerance = 64._wp*epsilon(1._wp)*real(n,wp)
    if (maxval(abs(gram/g_scale - transpose(gram)/g_scale)) > tolerance) return
    allocate(aa(n,n), bb(n,n), vr(n,n), &
      work(8*n), singular(n), ref(nr), values(n), stat=ios)
    if (ios /= 0) return
    ref = sqrt(weights)*reference
    ref_norm = norm2(ref)
    if (.not. ieee_is_finite(ref_norm) .or. ref_norm <= tiny(1._wp)) return
    ref = ref/ref_norm

    ! The overlap metric must agree with the physical trial functions.
    do i = 1, n
      aa(:,i) = matmul(transpose(delta_U), weights*delta_U(:,i))/g_scale
    end do
    if (.not. all(ieee_is_finite(aa))) return
    if (maxval(abs(aa - gram/g_scale)) > sqrt(epsilon(1._wp))) return
    bb = gram/g_scale
    rhs = 0._wp
    call dposv('U', n, 1, bb, n, rhs, n, info)
    mode%status = NEUTRAL_DEGENERATE
    if (info /= 0) return
    bb = gram/g_scale
    call dgesvd('N', 'N', n, n, bb, n, singular, unused, 1, unused, 1, work, size(work), info)
    mode%status = NEUTRAL_LINEAR_FAILURE
    if (info /= 0 .or. .not. all(ieee_is_finite(singular))) return
    mode%status = NEUTRAL_DEGENERATE
    if (singular(n) <= tolerance*singular(1)) return

    ! Linear constraint rows B c = 0: solve the pencil on an orthonormal basis Z of null(B).
    if (present(constraints)) then
      block
        real(wp), allocatable :: rows(:,:), vt(:,:), z(:,:), gz(:,:), row_singular(:), row_work(:), full(:)
        real(wp) :: row_norm
        integer :: nc, row_rank

        allocate(rows(max(1, size(constraints,1)),n))
        nc = 0
        do i = 1, size(constraints,1)
          row_norm = norm2(constraints(i,:))
          if (row_norm <= tiny(1._wp)) cycle
          nc = nc + 1
          rows(nc,:) = constraints(i,:)/row_norm
        end do
        row_rank = 0
        if (nc > 0) then
          allocate(vt(n,n), row_singular(min(nc,n)), row_work(8*max(nc,n)))
          call dgesvd('N', 'A', nc, n, rows, size(rows,1), row_singular, unused, 1, vt, n, &
            row_work, size(row_work), info)
          mode%status = NEUTRAL_LINEAR_FAILURE
          if (info /= 0 .or. .not. all(ieee_is_finite(row_singular))) return
          row_rank = count(row_singular > tolerance*row_singular(1))
        end if
        mode%status = NEUTRAL_DEGENERATE
        if (row_rank == n) return
        if (row_rank > 0) then
          z = transpose(vt(row_rank+1:,:))
          gz = matmul(transpose(z), matmul(gram, z))
          call find_projected_mode(matmul(transpose(z), matmul(A, z)), 0.5_wp*(gz + transpose(gz)), &
            matmul(delta_U, z), weights, reference, min_overlap, mode)
          if (mode%status == NEUTRAL_OK) then
            allocate(full(n))
            full = matmul(z, mode%coefficients)
            call move_alloc(full, mode%coefficients)
          end if
          return
        end if
      end block
    end if

    if (a_scale == 0._wp) then
      if (n /= 1) return
      vr = 1._wp
      values = 0._wp
      mode%singular_ratio = 0._wp
    else
      aa = A/a_scale
      call dgesvd('N', 'N', n, n, aa, n, singular, unused, 1, unused, 1, work, size(work), info)
      mode%status = NEUTRAL_LINEAR_FAILURE
      if (info /= 0 .or. .not. all(ieee_is_finite(singular))) return
      mode%singular_ratio = singular(n)/singular(1)
      mode%status = NEUTRAL_DEGENERATE
      if (n > 1) then
        if (singular(n-1) <= tolerance*singular(1)) return
      end if
      aa = A/a_scale
      bb = gram/g_scale
      call real_generalized_eigenpairs(aa, bb, values, vr, info)
      mode%status = NEUTRAL_LINEAR_FAILURE
      if (info /= 0) return
      if (.not. all(ieee_is_finite(vr))) return
      do i = 1, n
        if (values(i) /= huge(1._wp)) values(i) = values(i)*(a_scale/g_scale)
      end do
    end if

    call select_physical_overlap(delta_U, vr, values, weights, ref, min_overlap, mode)
    if (mode%status /= NEUTRAL_OK) return
    mode%null_residual = 0._wp
    if (a_scale > 0._wp) then
      mode%null_residual = norm2(matmul(A/a_scale, mode%coefficients))/ &
        (sqrt(sum((A/a_scale)**2))*norm2(mode%coefficients))
    end if
  end subroutine find_projected_mode

  ! Eigenpairs of the real pencil a v = lambda b v by dggev (workspace 8n); optional left vectors. a and b are
  ! overwritten. values(i) = alphar/beta for a real finite eigenvalue, huge for a packed complex
  ! pair or a zero beta.
  subroutine real_generalized_eigenpairs(a, b, values, vr, info, vl)
    real(wp), intent(inout) :: a(:,:), b(:,:)
    real(wp), intent(out) :: values(:), vr(:,:)
    integer, intent(out) :: info
    real(wp), intent(out), optional :: vl(:,:)
    real(wp), allocatable :: alphar(:), alphai(:), beta(:), work(:)
    real(wp) :: unused(1,1)
    integer :: n, i

    n = size(a,1)
    allocate(alphar(n), alphai(n), beta(n), work(8*n))
    if (present(vl)) then
      call dggev('V', 'V', n, a, n, b, n, alphar, alphai, beta, vl, n, vr, n, work, size(work), info)
    else
      call dggev('N', 'V', n, a, n, b, n, alphar, alphai, beta, unused, 1, vr, n, work, size(work), info)
    end if
    values = huge(1._wp)
    if (info /= 0) return
    do i = 1, n
      ! Any nonzero imaginary part denotes a packed complex pair, not two real modes.
      if (alphai(i) /= 0._wp) cycle
      if (abs(beta(i)) <= tiny(1._wp)) cycle
      values(i) = alphar(i)/beta(i)
    end do
  end subroutine real_generalized_eigenpairs

  subroutine select_physical_overlap(delta_U, vr, values, weights, ref, min_overlap, mode)
    real(wp), intent(in) :: delta_U(:,:), vr(:,:), values(:), weights(:), ref(:), min_overlap
    type(projected_mode), intent(inout) :: mode
    real(wp), allocatable :: field(:), overlaps(:)
    real(wp) :: field_norm, signed_overlap
    integer :: n, nr, i, best, ios

    n = size(vr,2)
    nr = size(delta_U,1)
    mode%status = NEUTRAL_BAD_INPUT
    allocate(field(nr), overlaps(n), stat=ios)
    if (ios /= 0) return
    ! Match physical delta_U, not coefficient vectors or the smallest eigenvalue.
    overlaps = -1._wp
    do i = 1, n
      if (.not. ieee_is_finite(values(i)) .or. values(i) == huge(1._wp)) cycle
      field = sqrt(weights)*matmul(delta_U, vr(:,i))
      field_norm = norm2(field)
      if (.not. ieee_is_finite(field_norm) .or. field_norm <= tiny(1._wp)) cycle
      overlaps(i) = min(1._wp, abs(dot_product(field/field_norm, ref)))
    end do
    mode%status = NEUTRAL_COMPLEX_BRANCH
    mode%candidate_values = values
    mode%candidate_overlaps = overlaps
    if (maxval(overlaps) < 0._wp) return
    best = maxloc(overlaps, dim=1)
    mode%overlap = overlaps(best)
    mode%status = NEUTRAL_BRANCH_LOST
    if (mode%overlap < min_overlap) return
    mode%status = NEUTRAL_DEGENERATE
    do i = 1, n
      if (i == best) cycle
      if (mode%overlap - overlaps(i) <= sqrt(epsilon(1._wp))) return
    end do
    allocate(mode%coefficients(n), mode%delta_U(nr), stat=ios)
    mode%status = NEUTRAL_BAD_INPUT
    if (ios /= 0) return
    mode%delta_U = matmul(delta_U, vr(:,best))
    field = sqrt(weights)*mode%delta_U
    field_norm = norm2(field)
    signed_overlap = dot_product(field/field_norm, ref)
    field_norm = sign(field_norm, signed_overlap)
    mode%coefficients = vr(:,best)/field_norm
    mode%delta_U = mode%delta_U/field_norm
    mode%residual = values(best)
    mode%status = NEUTRAL_OK
  end subroutine select_physical_overlap
end module f_mode_continuation_mod
