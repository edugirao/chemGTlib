!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE neighbors_adj2(nat,m,neigh,nn)
IMPLICIT NONE
INTEGER:: nat,i,j,l
INTEGER:: neigh(nat,nat),m(nat,nat),nn(nat)
neigh=0
DO i=1,nat
  l=0
  DO j=1,nat
    IF(m(i,j).eq.1)THEN
      l=l+1
      neigh(i,l)=j
    END IF
  END DO
  nn(i)=l
END DO
END SUBROUTINE neighbors_adj2

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
