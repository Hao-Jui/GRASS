! Disposable instrumentation of the IL math study (records/qnm/il_math_study.md); not production.
module study_clock_mod
  implicit none
  integer, parameter :: ck = selected_int_kind(18), n_stage = 40
  real(8) :: acc(n_stage) = 0
  integer :: calls(n_stage) = 0
  integer(ck) :: t0(n_stage) = 0
  ! Scratch toggle: skip the mixed-jet products of nodes whose mixed node block is below 1e-14 of the block.
  logical :: study_skip_jet5 = .false., study_node_skip = .false.
  character(len=28), parameter :: names(n_stage) = [character(len=28) :: &
    'eval admission+form', 'eval admission', 'form node blocks+rhs', 'form surface rows', 'form assemble', &
    'solve scale+copy', 'solve factor', 'solve rcond', 'solve apply', 'solve residual', &
    'form jets U', 'unused', 'form projection', 'finish (zggev etc)', 'form dU (rhs+solve+jets)', &
    'form d2U (rhs+solve+jets)', 'factor zgemm', 'factor zgetrf', 'factor zgetrs', 'setup pre-form', &
    'setup vacuum terms', 'setup grid nodes', 'setup surface points', 'setup quadrature nodes', &
    'setup prepare_surface_pts', 'unused', 'survey cowling split', 'unused', 'unused', 'survey hermite models', &
    'survey certify', 'unused', 'assemble allocate+zero', 'assemble jet-map loop', 'assemble row scale', 'rcond block solves', 'unused', 'unused', 'unused', 'unused']
contains
  subroutine tick(k)
    integer, intent(in) :: k
    call system_clock(t0(k))
  end subroutine tick
  subroutine tock(k)
    integer, intent(in) :: k
    integer(ck) :: t1, rate
    call system_clock(t1, rate)
    acc(k) = acc(k)+real(t1-t0(k), 8)/real(rate, 8)
    calls(k) = calls(k)+1
  end subroutine tock
  subroutine study_report(label)
    character(len=*), intent(in) :: label
    integer :: k
    do k = 1, n_stage
      if (calls(k) > 0) write(*,'(A,1X,A,1X,I3,1X,A28,I7,F12.4,ES12.4)') 'STUDY_CLOCK', label, k, names(k), calls(k), &
        acc(k), acc(k)/calls(k)
    end do
    acc = 0; calls = 0
  end subroutine study_report
end module study_clock_mod
