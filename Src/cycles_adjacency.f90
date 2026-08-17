!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE cycles_adjacency(nat,n_cycle,npath,path,mc)
IMPLICIT NONE
INTEGER:: i,j,ii,jj,nat,n_cycle
INTEGER:: mc(n_cycle,n_cycle),path(n_cycle,nat),npath(n_cycle)
LOGICAL:: found
! Creating the Cycles Adjacency Matrix
mc=0
DO i=1,n_cycle
  DO j=i+1,n_cycle
    found=.false.
    DO ii=1,npath(i)
      DO jj=1,npath(j)
        IF(path(i,ii).eq.path(j,jj))THEN
          found=.true.
          mc(i,j)=1
          mc(j,i)=1
          EXIT
        END IF
      END DO
      IF(found) EXIT
    END DO
  END DO
END DO
END SUBROUTINE cycles_adjacency

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
