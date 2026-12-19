!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE connected_components(n,m,v,nc)
IMPLICIT NONE
INTEGER:: n,i,nleft,nc
INTEGER:: m(n,n),v(n)
v=0
nc=0
nleft=n
DO i=1,n
  IF(v(i).eq.0)THEN
    nc=nc+1
    v(i)=nc
    nleft=nleft-1
    IF(nleft.eq.0) RETURN
    CALL connected_component_rec(i,n,m,v,nc,nleft)
  END IF
END DO
END SUBROUTINE connected_components

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

RECURSIVE SUBROUTINE connected_component_rec(i,n,m,v,nc,nleft)
IMPLICIT NONE
INTEGER:: n,i,j,nleft,nc
INTEGER:: m(n,n),v(n)
DO j=1,n
  IF(v(j).ne.0) CYCLE
  IF(m(j,i).eq.1)THEN
    v(j)=nc
    nleft=nleft-1
    CALL connected_component_rec(j,n,m,v,nc,nleft)
    IF(nleft.eq.0) RETURN
  END IF
END DO

END SUBROUTINE connected_component_rec

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


