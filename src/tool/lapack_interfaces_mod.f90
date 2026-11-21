module lapack_interfaces_mod
  implicit none

  interface
    subroutine dgbcon(norm,n,kl,ku,ab,ldab,ipiv,anorm,rcond,work,iwork,info)
      character(len=1), intent(in) :: norm
      integer, intent(in) :: n,kl,ku,ldab,ipiv(*)
      double precision, intent(in) :: ab(ldab,*),anorm
      double precision, intent(out) :: rcond,work(*)
      integer, intent(out) :: iwork(*),info
    end subroutine dgbcon

    subroutine dgbmv(trans,m,n,kl,ku,alpha,a,lda,x,incx,beta,y,incy)
      character(len=1), intent(in) :: trans
      integer, intent(in) :: m,n,kl,ku,lda,incx,incy
      double precision, intent(in) :: alpha,beta,a(lda,*),x(*)
      double precision, intent(inout) :: y(*)
    end subroutine dgbmv

    subroutine dgbtrf(m,n,kl,ku,ab,ldab,ipiv,info)
      integer, intent(in) :: m,n,kl,ku,ldab
      double precision, intent(inout) :: ab(ldab,*)
      integer, intent(out) :: ipiv(*),info
    end subroutine dgbtrf

    subroutine dgbtrs(trans,n,kl,ku,nrhs,ab,ldab,ipiv,b,ldb,info)
      character(len=1), intent(in) :: trans
      integer, intent(in) :: n,kl,ku,nrhs,ldab,ldb,ipiv(*)
      double precision, intent(in) :: ab(ldab,*)
      double precision, intent(inout) :: b(ldb,*)
      integer, intent(out) :: info
    end subroutine dgbtrs

    subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      character(len=1), intent(in) :: transa, transb
      integer, intent(in) :: m, n, k, lda, ldb, ldc
      double precision, intent(in) :: alpha, beta
      double precision, intent(in) :: a(lda, *), b(ldb, *)
      double precision, intent(inout) :: c(ldc, *)
    end subroutine dgemm

    subroutine dgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
      character(len=1), intent(in) :: trans
      integer, intent(in) :: m, n, lda, incx, incy
      double precision, intent(in) :: alpha, beta
      double precision, intent(in) :: a(lda, *), x(*)
      double precision, intent(inout) :: y(*)
    end subroutine dgemv

    subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
      character(len=1), intent(in) :: uplo
      integer, intent(in) :: n, nrhs, lda, ldb
      integer, intent(out) :: info
      double precision, intent(inout) :: a(lda, *), b(ldb, *)
    end subroutine dposv

    subroutine dpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
      character(len=1), intent(in) :: uplo
      integer, intent(in) :: n, kd, nrhs, ldab, ldb
      integer, intent(out) :: info
      double precision, intent(inout) :: ab(ldab, *), b(ldb, *)
    end subroutine dpbsv

    subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
      integer, intent(in) :: n, nrhs, lda, ldb
      integer, intent(out) :: info, ipiv(*)
      double precision, intent(inout) :: a(lda, *), b(ldb, *)
    end subroutine dgesv

    subroutine dgetrf(m, n, a, lda, ipiv, info)
      integer, intent(in) :: m, n, lda
      integer, intent(out) :: ipiv(*), info
      double precision, intent(inout) :: a(lda, *)
    end subroutine dgetrf

    subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
      character(len=1), intent(in) :: trans
      integer, intent(in) :: n, nrhs, lda, ldb, ipiv(*)
      integer, intent(out) :: info
      double precision, intent(in) :: a(lda, *)
      double precision, intent(inout) :: b(ldb, *)
    end subroutine dgetrs

    subroutine dgels(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
      character(len=1), intent(in) :: trans
      integer, intent(in) :: m, n, nrhs, lda, ldb, lwork
      integer, intent(out) :: info
      double precision, intent(inout) :: a(lda, *), b(ldb, *)
      double precision, intent(inout) :: work(*)
    end subroutine dgels

    subroutine dgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info)
      character(len=1), intent(in) :: jobu, jobvt
      integer, intent(in) :: m, n, lda, ldu, ldvt, lwork
      integer, intent(out) :: info
      double precision, intent(inout) :: a(lda, *)
      double precision, intent(out) :: s(*), u(ldu, *), vt(ldvt, *), work(*)
    end subroutine dgesvd

    subroutine dggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, &
                     vl, ldvl, vr, ldvr, work, lwork, info)
      character(len=1), intent(in) :: jobvl, jobvr
      integer, intent(in) :: n, lda, ldb, ldvl, ldvr, lwork
      integer, intent(out) :: info
      double precision, intent(inout) :: a(lda, *), b(ldb, *)
      double precision, intent(out) :: alphar(*), alphai(*), beta(*)
      double precision, intent(out) :: vl(ldvl, *), vr(ldvr, *), work(*)
    end subroutine dggev

    subroutine zggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, &
                     vl, ldvl, vr, ldvr, work, lwork, rwork, info)
      character(len=1), intent(in) :: jobvl, jobvr
      integer, intent(in) :: n, lda, ldb, ldvl, ldvr, lwork
      integer, intent(out) :: info
      complex(kind(1.d0)), intent(inout) :: a(lda, *), b(ldb, *)
      complex(kind(1.d0)), intent(out) :: alpha(*), beta(*)
      complex(kind(1.d0)), intent(out) :: vl(ldvl, *), vr(ldvr, *), work(*)
      double precision, intent(out) :: rwork(*)
    end subroutine zggev

    subroutine zgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, info)
      character(len=1), intent(in) :: jobu, jobvt
      integer, intent(in) :: m, n, lda, ldu, ldvt, lwork
      integer, intent(out) :: info
      complex(kind(1.d0)), intent(inout) :: a(lda, *)
      double precision, intent(out) :: s(*), rwork(*)
      complex(kind(1.d0)), intent(out) :: u(ldu, *), vt(ldvt, *), work(*)
    end subroutine zgesvd

    subroutine zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
      character(len=1), intent(in) :: jobvl, jobvr
      integer, intent(in) :: n, lda, ldvl, ldvr, lwork
      integer, intent(out) :: info
      complex(kind(1.d0)), intent(inout) :: a(lda, *)
      complex(kind(1.d0)), intent(out) :: w(*), vl(ldvl, *), vr(ldvr, *), work(*)
      double precision, intent(out) :: rwork(*)
    end subroutine zgeev

    subroutine zgetrf(m, n, a, lda, ipiv, info)
      integer, intent(in) :: m, n, lda
      complex(kind(1.d0)), intent(inout) :: a(lda, *)
      integer, intent(out) :: ipiv(*), info
    end subroutine zgetrf

    subroutine zgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
      character(len=1), intent(in) :: trans
      integer, intent(in) :: n, nrhs, lda, ldb, ipiv(*)
      complex(kind(1.d0)), intent(in) :: a(lda, *)
      complex(kind(1.d0)), intent(inout) :: b(ldb, *)
      integer, intent(out) :: info
    end subroutine zgetrs

    subroutine zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      character(len=1), intent(in) :: transa, transb
      integer, intent(in) :: m, n, k, lda, ldb, ldc
      complex(kind(1.d0)), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
      complex(kind(1.d0)), intent(inout) :: c(ldc, *)
    end subroutine zgemm

    subroutine dlacn2(n, v, x, isgn, est, kase, isave)
      integer, intent(in) :: n
      double precision, intent(out) :: v(*)
      double precision, intent(inout) :: x(*), est
      integer, intent(out) :: isgn(*)
      integer, intent(inout) :: kase, isave(3)
    end subroutine dlacn2
  end interface

end module lapack_interfaces_mod
