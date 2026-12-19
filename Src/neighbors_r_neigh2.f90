!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE neighbors_r_neigh2(nat,r,a1,a2,acc,tol,nn,neigh,ncell)
IMPLICIT NONE
INTEGER:: nat,i,j,ii,jj,l
INTEGER:: neigh(nat,nat),ncell(nat,nat,2),nn(nat)
REAL(KIND=8):: acc,tol,a1(3),a2(3)
REAL(KIND=8):: r(nat,3)
neigh=0
ncell=0
DO i=1,nat
  l=0
  DO j=1,nat
    DO ii=-1,1
      DO jj=-1,1
        IF(ABS(DSQRT(SUM((r(i,:)-r(j,:)-ii*a1-jj*a2)**2))-acc).lt.tol)THEN
          l=l+1
          neigh(i,l)=j
          ncell(i,l,1)=ii
          ncell(i,l,2)=jj
        END IF
      END DO
    END DO
  END DO
  nn(i)=l
END DO
END SUBROUTINE neighbors_r_neigh2

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
