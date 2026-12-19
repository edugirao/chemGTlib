!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE bipartition_check(n,m,v,bipartite)
IMPLICIT NONE
INTEGER:: n,i,nleft
INTEGER:: m(n,n),v(n)
LOGICAL:: bipartite
bipartite=.true.
v=0
nleft=n
DO i=1,n
  IF(v(i).eq.0)THEN
    v(i)=1
    nleft=nleft-1
    IF(nleft.eq.0) RETURN
    CALL bipartition_rec(i,n,m,v,bipartite,nleft)
    IF(.not.bipartite) RETURN
  END IF
END DO
END SUBROUTINE bipartition_check

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

RECURSIVE SUBROUTINE bipartition_rec(i,n,m,v,bipartite,nleft)
IMPLICIT NONE
INTEGER:: n,i,j,nleft
INTEGER:: m(n,n),v(n)
LOGICAL:: bipartite
DO j=1,n
  IF(m(j,i).eq.1)THEN
    IF(v(j).eq.-v(i))THEN
      CYCLE
    ELSE IF(v(j).eq.v(i))THEN
      bipartite=.false.
      RETURN
    ELSE IF(v(j).eq.0)THEN
      v(j)=-v(i)
      nleft=nleft-1
      CALL bipartition_rec(j,n,m,v,bipartite,nleft)
      IF(.not.bipartite) RETURN
      IF(nleft.eq.0) RETURN
    END IF
  END IF
END DO

END SUBROUTINE bipartition_rec

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


