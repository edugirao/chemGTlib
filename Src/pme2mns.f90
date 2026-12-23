!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                                                                             !!!
SUBROUTINE pme2mns(nat,nn,nnmax,neigh,ne,e1st,e2nd,match,nsd)                !!!
IMPLICIT NONE                                                                !!!
INTEGER:: i,j,ne,nat,nnmax,v1,v2                                             !!!
INTEGER:: e1st(ne),e2nd(ne),match(nat/2)                                     !!!
INTEGER:: nsd(nat),nn(nat),neigh(nat,nnmax)                                  !!!
nsd=0 ! Initializing numerical string digits                                 !!!
! Creating nsd                                                               !!!
DO i=1,nat/2                                                                 !!!
  v1=e1st(match(i))  ! Identifying the vertices                              !!!
  v2=e2nd(match(i))  ! within edge match(i)                                  !!!
  ! String digit for v1                                                      !!!
  DO j=1,nn(v1)                                                              !!!
    IF(neigh(v1,j).eq.v2)THEN                                                !!!
      nsd(v1)=j                                                              !!!
      EXIT                                                                   !!!
    END IF                                                                   !!!
  END DO                                                                     !!!
  ! String digit for v2                                                      !!!
  DO j=1,nn(v2)                                                              !!!
    IF(neigh(v2,j).eq.v1)THEN                                                !!!
      nsd(v2)=j                                                              !!!
      EXIT                                                                   !!!
    END IF                                                                   !!!
  END DO                                                                     !!!
END DO                                                                       !!!
END SUBROUTINE pme2mns                                                       !!!
                                                                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
