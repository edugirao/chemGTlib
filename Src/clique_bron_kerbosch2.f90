!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE clique_bron_kerbosch2(n,m,clique_size,clique,nmaxcliques,outcliques)
IMPLICIT NONE
INTEGER,INTENT(IN):: n
INTEGER,INTENT(IN):: m(n,n)
INTEGER:: clique_size,outcliques,nmaxcliques,u
LOGICAL:: R(n),P(n),X(n),clique(n)
R=.false. ; P=.true. ; X=.false. ! Initializing R-P-X sets
clique_size=0 ! Initializing maximum number of cliques/independent-sets
nmaxcliques=0 ! Initializing number of maximum cliques/independent-sets
OPEN(NEWUNIT=u,FILE='outcliques.dat')
CALL clique_bron_kerbosch_rec2(n,m,R,P,X,clique_size,clique,nmaxcliques,outcliques,u)
WRITE(u,*) nmaxcliques
CLOSE(UNIT=u)
END SUBROUTINE clique_bron_kerbosch2
  
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

RECURSIVE SUBROUTINE clique_bron_kerbosch_rec2(n,m,R,P,X,clique_size,clique,nmaxcliques,outcliques,u)
IMPLICIT NONE
INTEGER:: i,j,n,clique_size,np,nr,nx,outcliques,nmaxcliques
INTEGER:: m(n,n),u
LOGICAL:: R(n),P(n),P2(n),P3(n),X(n),X2(n),X3(n),clique(n)
! Getting R, P, and X set sizes
nr=0 ; np=0 ; nx=0
DO i=1,n
  IF(R(i)) nr=nr+1 ; IF(P(i)) np=np+1 ; IF(X(i)) nx=nx+1
END DO
! Report if a clique
IF((np.eq.0).AND.(nx.eq.0))THEN
  IF(nr.eq.clique_size)THEN
    nmaxcliques=nmaxcliques+1
    WRITE(u,*) R
  ELSE IF(nr.gt.clique_size)THEN
    nmaxcliques=1
    clique_size=nr
    clique=R
    REWIND(UNIT=u)
    WRITE(u,*) R
  END IF
  IF(outcliques.eq.1) print*,nr,R
  RETURN
END IF
! Run the recursive routine for each element in P
P2=P ; X2=X ! First backtrack layer
DO i=1,n ! i represents the vertex v being added to R
  IF(P2(i))THEN
    ! R-Union-{v}
    R(i)=.true.
    ! P3-Intersection-N(v) and ! X3-Intersection-N(v)
    P3=P2 ; X3=X2 ! Second backtrack layer
    DO j=1,n
      IF(P3(j).AND.(m(j,i).eq.0)) P3(j)=.false.
      IF(X3(j).AND.(m(j,i).eq.0)) X3(j)=.false.
    END DO
    ! Recursive call
    CALL clique_bron_kerbosch_rec2(n,m,R,P3,X3,clique_size,clique,nmaxcliques,outcliques,u)
    ! Backtrack R
    R(i)=.false.
    ! P2 \ {v}
    P2(i)=.false.
    ! X2-Union-{v}
    X2(i)=.true.
  END IF
END DO
END SUBROUTINE clique_bron_kerbosch_rec2

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
