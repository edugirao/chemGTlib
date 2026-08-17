!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE neighbors_adj(nat,m,neigh,nnmax)
IMPLICIT NONE
INTEGER:: nat,i,j,l,nnmax
INTEGER:: neigh(nat,nnmax),m(nat,nat)
neigh=0
DO i=1,nat
  l=0
  DO j=1,nat
    IF(m(i,j).eq.1)THEN
      l=l+1
      neigh(i,l)=j
    END IF
  END DO
END DO
END SUBROUTINE neighbors_adj

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
