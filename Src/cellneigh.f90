!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE cellneigh(nat,m,cell,nnmax,r,a1,a2,acc,tol)
IMPLICIT NONE
INTEGER:: nat,i,j,l,nnmax,ii,jj
INTEGER:: cell(nat,nnmax,2),m(nat,nat)
REAL(KIND=8):: acc,tol,a1(3),a2(3)
REAL(KIND=8):: r(nat,3)
cell=0
DO i=1,nat
  l=0
  DO j=1,nat
    IF(m(i,j).eq.1)THEN
      l=l+1
      DO ii=-1,1
        DO jj=-1,1
          IF(ABS(DSQRT(SUM((r(i,:)-r(j,:)-ii*a1-jj*a2)**2))-acc).lt.tol)THEN
            cell(i,l,1)=ii
            cell(i,l,2)=jj
          END IF
        END DO
      END DO      
    END IF
  END DO
END DO
END SUBROUTINE cellneigh

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
