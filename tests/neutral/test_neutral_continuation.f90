program test_neutral_continuation
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
  use precision_mod, only: wp
  use neutral_result_mod, only: projected_mode, NEUTRAL_OK, NEUTRAL_BAD_INPUT, &
    NEUTRAL_BRANCH_LOST, NEUTRAL_DEGENERATE, NEUTRAL_COMPLEX_BRANCH
  use f_mode_continuation_mod, only: find_projected_mode
  use test_utils, only: assert_true, assert_near, test_summary
  implicit none
  real(wp) :: A(2,2), gram(2,2), U(3,2), weights(3), reference(3), b(2,2), root
  type(projected_mode) :: mode, transformed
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
    call assert_near('basis invariant physical field', 0._wp, maxval(abs(mode%delta_U-transformed%delta_U)), 1.e-13_wp)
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
  call test_summary('test_neutral_continuation')
end program test_neutral_continuation
