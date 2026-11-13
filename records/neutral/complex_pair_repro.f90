program complex_repro
  use precision_mod, only: wp
  use f_mode_continuation_mod, only: find_projected_mode
  use neutral_result_mod, only: projected_mode
  use lapack_interfaces_mod, only: dggev
  implicit none
  real(wp) :: A(2,2), gram(2,2), B(2,2), ar(2), ai(2), beta(2), vl(1,1), vr(2,2), work(16)
  type(projected_mode) :: mode
  integer :: info
  gram = reshape([1._wp,0._wp,0._wp,1._wp],[2,2])
  A = reshape([1._wp,1.e-15_wp,-1.e-15_wp,1._wp],[2,2])
  call find_projected_mode(A,gram,gram,[1._wp,1._wp],[1._wp,0._wp],0.9_wp,mode)
  print *, 'e1: status, residual, null_residual = ', mode%status, mode%residual, mode%null_residual
  call find_projected_mode(A,gram,gram,[1._wp,1._wp],[0._wp,1._wp],0.9_wp,mode)
  print *, 'e2: status, residual, null_residual = ', mode%status, mode%residual, mode%null_residual
  B=gram
  call dggev('N','V',2,A,2,B,2,ar,ai,beta,vl,1,vr,2,work,16,info)
  print *, 'LAPACK info, alphar, alphai, beta, VR = ', info, ar, ai, beta, vr
end program complex_repro
