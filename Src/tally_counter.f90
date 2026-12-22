!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE tally_counter(nat,m,filename,bf)
IMPLICIT NONE
INTEGER:: nat,n_match,tp,nnmax,u,i,j,l,x
INTEGER:: nsd(nat),m(nat,nat),nn(nat)
INTEGER,ALLOCATABLE:: neigh(:,:),inv_neigh(:,:)
CHARACTER*100:: filename!,string
CHARACTER*11:: fopt
CHARACTER*1:: bf
LOGICAL:: used(nat)
DO i=1,nat
  nn(i)=SUM(m(:,i))
END DO
nnmax=MAXVAL(nn)
ALLOCATE(neigh(nat,nnmax),inv_neigh(nat,nnmax))
CALL neighbors_adj(nat,m,neigh,nnmax)
! Inverse neigh
inv_neigh=0
DO i=1,nat
  DO j=1,nn(i)
    x=neigh(i,j)
    DO l=1,nn(x)
      IF(neigh(x,l).eq.i)THEN
        inv_neigh(i,j)=l
        EXIT
      END IF
    END DO
  END DO
END DO

n_match=0 ! Starting number of perfect matchings
tp=1      ! Initial position for the testing point (TP)
used=.false.
nsd=0
IF(bf.eq.'b')THEN
  fopt='UNFORMATTED'
ELSE IF(bf.eq.'f')THEN
  fopt='FORMATTED'
ELSE
  STOP 'Invalid bf option in tally_counter!'
END IF
OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.mns',FORM=TRIM(ADJUSTL(fopt)))
CALL tally_counter_pm(nat,nn,neigh,inv_neigh,nnmax,tp,used,n_match,nsd,u,bf)
CLOSE(UNIT=u)
OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.npm')
WRITE(u,*) n_match
CLOSE(UNIT=u)
END SUBROUTINE tally_counter

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

RECURSIVE SUBROUTINE tally_counter_pm(nat,nn,neigh,inv_neigh,nnmax,tp,used,n_match,nsd,u,bf)
IMPLICIT NONE
INTEGER:: nat,n_match,tp,nnmax,tp2,i,u,tpnext
INTEGER:: nsd(nat),nn(nat),neigh(nat,nnmax),inv_neigh(nat,nnmax)
LOGICAL:: used(nat)
CHARACTER*1:: bf
used(tp)=.true.
DO i=1,nn(tp)
  ! Checking conflict
  tp2=neigh(tp,i)
  IF(used(tp2)) CYCLE ! Skip if the neighbor has been used
  nsd(tp)=i
  nsd(tp2)=inv_neigh(tp,i)
  ! Next step
  used(tp2)=.true.
  ! Finding next testing point (tp)
  tpnext=tp
  DO
    tpnext=tpnext+1
    ! Branching if finding an unused atom
    IF(.not.used(tpnext)) EXIT
    ! Output and leave when finding a PM
    IF(tpnext.eq.nat)THEN
      n_match=n_match+1
      IF(bf.eq.'b')THEN
        WRITE(u) nsd
      ELSE
        WRITE(u,*) nsd
      END IF
      used(tp2)=.false. ! Pair backtracking
      used(tp)=.false.  ! Pair backtracking
      RETURN
    END IF
  END DO
  ! Branching
  CALL tally_counter_pm(nat,nn,neigh,inv_neigh,nnmax,tpnext,used,n_match,nsd,u,bf)
  used(tp2)=.false. ! Partial backtracking  
END DO
used(tp)=.false. ! Finishing backtracking
END SUBROUTINE tally_counter_pm

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


