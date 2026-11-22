program test_neutral_continuation
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: projected_mode, NEUTRAL_OK, NEUTRAL_BAD_INPUT, &
    NEUTRAL_BRANCH_LOST, NEUTRAL_DEGENERATE, NEUTRAL_COMPLEX_BRANCH
  use f_mode_continuation_mod, only: find_projected_mode
  use test_utils, only: assert_true, assert_near, max_or_nan, test_summary
  implicit none
  real(wp) :: A(2,2), gram(2,2), U(3,2), weights(3), reference(3), b(2,2), root
  real(wp) :: A3(3,3), U3(3,3), b3(3,3), rows(2,3), no_rows(0,3)
  type(projected_mode) :: mode, transformed, constrained, unconstrained
  integer :: i

  U = 0._wp
  U(1,1) = 1._wp; U(2,2) = 1._wp
  gram = matmul(transpose(U),U)
  weights = 1._wp
  reference = [1._wp,0._wp,0._wp]
  b = reshape([2._wp,0._wp,1._wp,3._wp],[2,2])
  do i = -1, 1
    root = real(i,wp)*0.1_wp
    A = reshape([root,0._wp,3._wp,2._wp],[2,2])
    call find_projected_mode(A, gram, U, weights, reference, 0.95_wp, mode)
    call assert_true('real tracked mode', mode%status == NEUTRAL_OK)
    call assert_true('finite eigenpair', ieee_is_finite(mode%residual) .and. all(ieee_is_finite(mode%delta_U)))
    call assert_near('signed eigenvalue', root, mode%residual, 1.e-13_wp)
    call assert_near('physical normalization', 1._wp, sum(weights*mode%delta_U**2), 1.e-13_wp)
    call assert_true('continuous phase', dot_product(reference,mode%delta_U) > 0._wp)
    call find_projected_mode(matmul(transpose(b),matmul(A,b)), matmul(transpose(b),matmul(gram,b)), &
      matmul(U,b), weights, reference, 0.95_wp, transformed)
    call assert_true('transformed mode status', transformed%status == NEUTRAL_OK)
    call assert_near('basis invariant signed eigenvalue', mode%residual, transformed%residual, 1.e-13_wp)
    call assert_near('basis invariant physical field', 0._wp, max_or_nan([abs(mode%delta_U-transformed%delta_U)]), 1.e-13_wp)
    if (i == 0) then
      call assert_near('null equation', 0._wp, mode%null_residual, 1.e-13_wp)
      call assert_near('rank diagnostic', 0._wp, mode%singular_ratio, 1.e-13_wp)
    end if
  end do

  A = 0._wp; A(2,2) = 2._wp
  reference = [0._wp,1._wp,0._wp]
  call find_projected_mode(A, gram, U, weights, reference, 0.95_wp, mode)
  call assert_true('different branch can have a null', mode%status == NEUTRAL_OK .and. mode%singular_ratio == 0._wp)
  call assert_near('untracked null is not neutral', 2._wp, mode%residual, 1.e-13_wp)
  call assert_true('tracked projected equation is not null', mode%null_residual > 0.5_wp)
  reference = [0._wp,0._wp,1._wp]
  call find_projected_mode(A, gram, U, weights, reference, 0.5_wp, mode)
  call assert_true('branch loss rejected and output cleared', mode%status == NEUTRAL_BRANCH_LOST .and. .not. allocated(mode%coefficients))
  reference = [1._wp,0._wp,0._wp]
  A = 0._wp
  call find_projected_mode(A, gram, U, weights, reference, 0.5_wp, mode)
  call assert_true('multiple nulls rejected', mode%status == NEUTRAL_DEGENERATE)
  A = reshape([0._wp,1._wp,-1._wp,0._wp],[2,2])
  call find_projected_mode(A, gram, U, weights, reference, 0.5_wp, mode)
  call assert_true('complex branch rejected', mode%status == NEUTRAL_COMPLEX_BRANCH)
  A = reshape([1._wp,1.e-15_wp,-1.e-15_wp,1._wp],[2,2])
  call find_projected_mode(A, gram, U, weights, reference, 0.5_wp, mode)
  call assert_true('tiny complex pair is not two real modes', mode%status == NEUTRAL_COMPLEX_BRANCH)
  A = reshape([0._wp,-1.e-30_wp,1._wp,0._wp],[2,2])
  call find_projected_mode(A, gram, U, weights, reference, 0.5_wp, mode)
  call assert_true('unresolved defective pair is not accepted', mode%status /= NEUTRAL_OK)
  A = 0._wp; A(2,2) = 2._wp
  U(:,2) = U(:,1)
  gram = matmul(transpose(U),U)
  call find_projected_mode(A, gram, U, weights, reference, 0.5_wp, mode)
  call assert_true('dependent trial space rejected', mode%status == NEUTRAL_DEGENERATE)
  U(:,2) = [0._wp,1._wp,0._wp]
  gram = matmul(transpose(U),U)
  weights(1) = -1._wp
  call find_projected_mode(A, gram, U, weights, reference, 0.5_wp, mode)
  call assert_true('negative norm rejected', mode%status == NEUTRAL_BAD_INPUT)
  weights = 1._wp
  reference = 0._wp
  call find_projected_mode(A, gram, U, weights, reference, 0.5_wp, mode)
  call assert_true('missing branch seed rejected', mode%status == NEUTRAL_BAD_INPUT)
  reference(1) = 1._wp
  A(1,1) = ieee_value(0._wp,ieee_quiet_nan)
  call find_projected_mode(A, gram, U, weights, reference, 0.5_wp, mode)
  call assert_true('NaN matrix rejected', mode%status == NEUTRAL_BAD_INPUT)
  call find_projected_mode(reshape([0._wp],[1,1]), reshape([1._wp],[1,1]), &
    reshape([1._wp],[1,1]), [1._wp], [1._wp], 1._wp, mode)
  call assert_true('scalar exact null accepted', mode%status == NEUTRAL_OK)
  call assert_near('scalar null residual', 0._wp, mode%residual, 0._wp)

  ! Constraint rows B c = 0: known answer lambda = (a11+a22)/2 on null([1,-1,0]).
  U3 = 0._wp
  do i = 1, 3
    U3(i,i) = 1._wp
  end do
  A3 = 0._wp
  A3(1,1) = -0.2_wp; A3(2,2) = 0.4_wp; A3(3,3) = 3._wp
  reference = [1._wp,0._wp,0._wp]
  weights = 1._wp
  rows(1,:) = [1._wp,-1._wp,0._wp]
  rows(2,:) = 2._wp*rows(1,:)
  call find_projected_mode(A3, U3, U3, weights, reference, 0.5_wp, unconstrained)
  call assert_true('unconstrained reference mode', unconstrained%status == NEUTRAL_OK)
  call assert_true('unconstrained mode violates the rows', norm2(matmul(rows(1:1,:), unconstrained%coefficients))/ &
    (norm2(rows(1:1,:))*norm2(unconstrained%coefficients)) > 1.e-3_wp)
  call find_projected_mode(A3, U3, U3, weights, reference, 0.5_wp, constrained, rows(1:1,:))
  call assert_true('constrained mode status', constrained%status == NEUTRAL_OK)
  call assert_near('constrained eigenvalue', 0.1_wp, constrained%residual, 1.e-13_wp)
  call assert_true('constrained mode satisfies the rows', norm2(matmul(rows(1:1,:), constrained%coefficients))/ &
    (norm2(rows(1:1,:))*norm2(constrained%coefficients)) <= 1.e-10_wp)
  call assert_true('full coefficient length kept', size(constrained%coefficients) == 3)
  call assert_near('constrained physical field', 0._wp, &
    max_or_nan([abs(matmul(U3, constrained%coefficients)-constrained%delta_U)]), 1.e-13_wp)
  b3 = reshape([2._wp,0._wp,0._wp,1._wp,3._wp,0._wp,0._wp,1._wp,1._wp],[3,3])
  call find_projected_mode(matmul(transpose(b3),matmul(A3,b3)), matmul(transpose(b3),b3), b3, weights, &
    reference, 0.5_wp, transformed, matmul(rows(1:1,:),b3))
  call assert_true('transformed constrained status', transformed%status == NEUTRAL_OK)
  call assert_near('basis invariant constrained eigenvalue', 0.1_wp, transformed%residual, 1.e-13_wp)
  call assert_near('basis invariant constrained field', 0._wp, &
    max_or_nan([abs(transformed%delta_U-constrained%delta_U)]), 1.e-13_wp)
  call find_projected_mode(A3, U3, U3, weights, reference, 0.5_wp, constrained, no_rows)
  call assert_true('zero rows reproduce the unconstrained mode bitwise', constrained%status == NEUTRAL_OK .and. &
    constrained%residual == unconstrained%residual .and. &
    all(constrained%coefficients == unconstrained%coefficients) .and. &
    all(constrained%candidate_values == unconstrained%candidate_values))
  call find_projected_mode(A3, U3, U3, weights, reference, 0.5_wp, constrained, rows)
  call assert_true('dependent rows are rank-reduced', constrained%status == NEUTRAL_OK .and. &
    size(constrained%candidate_values) == 2)
  call assert_near('rank-reduced eigenvalue', 0.1_wp, constrained%residual, 1.e-13_wp)
  call find_projected_mode(A3, U3, U3, weights, reference, 0.5_wp, constrained, U3)
  call assert_true('empty null space rejected', constrained%status == NEUTRAL_DEGENERATE)
  call find_projected_mode(A3, U3, U3, weights, reference, 0.5_wp, constrained, rows(:,1:2))
  call assert_true('constraint width rejected', constrained%status == NEUTRAL_BAD_INPUT)
  rows(2,3) = ieee_value(0._wp,ieee_quiet_nan)
  call find_projected_mode(A3, U3, U3, weights, reference, 0.5_wp, constrained, rows)
  call assert_true('NaN constraint rejected', constrained%status == NEUTRAL_BAD_INPUT)
  call test_summary('test_neutral_continuation')
end program test_neutral_continuation
