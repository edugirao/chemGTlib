!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE make_cycles_matrix(nat,ne,n_cycle,path,npath,cvecs)
IMPLICIT NONE
INTEGER:: i,j,l,n,ia,ib,nat
INTEGER:: n_cycle,ne,cvecs(ne,n_cycle)
INTEGER:: path(n_cycle,nat),npath(n_cycle)
! ne -> number of atoms pairs, not the number of edges
! ne -> the (unreachable) upper bound for the number of edges
! Pairs are ordered as 1(1,2)/2(1,3)/nat-1(1,nat)/nat(2,3)/.../ne(nat-1,nat)
! cmat(i,j)=1 if i-th pair is an edge in j-th cycle
! cmat(i,j)=0 otherwise
cvecs=0 ! zero initialization
! Run for all cycles
DO l=1,n_cycle     ! For a given cycle...
  DO i=1,npath(l) ! Run over all its edges
    ! First atom of the i-th cycle edge
    ia=path(l,i)
    ! Second atom of the i-th cycle edge
    IF(i.eq.npath(l)) ib=path(l,1)
    IF(i.ne.npath(l)) ib=path(l,i+1)
    ! Swap ia/ib if ia doesn't come first
    IF(ia.gt.ib)THEN
      j=ia
      ia=ib
      ib=j
    END IF
    ! Identifying pair index n
    n=(2*nat*(ia-1)-(1+ia)*ia+2*ib)/2 !(i,j) -> (n-1)+(n-2)+[n-(i-1)]+(j-i)
    cvecs(n,l)=1                      !(i,j) -> [n*(i-1)]-[1+2...+(i-1)+i]+j
  END DO                              !(i,j) -> [n*(i-1)]-[(1+i)*i/2]+j
END DO


END SUBROUTINE make_cycles_matrix

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
