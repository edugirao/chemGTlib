!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE adjacency_matrix(nat,m,r,a1,a2,acc,tol,nn,nnmax)
IMPLICIT NONE
INTEGER:: nat,i,j,ii,jj,nnmax
INTEGER:: m(nat,nat),nn(nat)
REAL(KIND=8):: acc,tol,a1(3),a2(3)
REAL(KIND=8):: r(nat,3)
m=0
nn=0
DO i=1,nat
  DO j=1,nat
    DO ii=-1,1
      DO jj=-1,1
        IF(ABS(DSQRT(SUM((r(i,:)-r(j,:)-ii*a1-jj*a2)**2))-acc).lt.tol)THEN
          m(i,j)=1
          m(j,i)=1
          nn(i)=1+nn(i)
        END IF
      END DO
    END DO
  END DO
END DO
nnmax=MAXVAL(nn)
END SUBROUTINE adjacency_matrix

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
