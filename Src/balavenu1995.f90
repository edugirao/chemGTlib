!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE balavenu1995(nat,m,filename)
IMPLICIT NONE
INTEGER:: i,j,ne,ipos,nat,vprev,u,n_match
INTEGER:: partition(nat,2),m(nat,nat)
INTEGER,ALLOCATABLE:: e2nd(:),match(:)
LOGICAL:: used(nat)
CHARACTER*100:: filename
! Creating edges and partitions
ne=SUM(m)/2
ALLOCATE(e2nd(ne))
e2nd=0
ne=0
partition(:,1)=-1
partition(:,2)=-2
DO i=1,nat
  DO j=i+1,nat
    IF(m(i,j).eq.1)THEN
      ne=ne+1
      e2nd(ne)=j
      partition(i,2)=ne
      IF(partition(i,1).eq.-1) partition(i,1)=ne
    END IF
  END DO
END DO
! Inialization
ALLOCATE(match(ne))
vprev=0
ipos=0
match=0
used=.false.
n_match=0
! Performing recursive BalaVenu procedure
OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.pme')
CALL balavenu1995_pm(ne,e2nd,match,ipos,nat,used,partition,vprev,u,n_match)
CLOSE(UNIT=u)
OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.npm')
WRITE(u,*) n_match
CLOSE(UNIT=u)
END SUBROUTINE balavenu1995

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

RECURSIVE SUBROUTINE balavenu1995_pm(ne,e2nd,match,ipos,nat,used,partition,vprev,u,n_match)
IMPLICIT NONE
INTEGER:: i,ne,e2nd(ne),match(ne),ipos,nat,iatom,vprev,u,n_match,ipair
INTEGER:: partition(nat,2),iposnew
LOGICAL:: used(nat)
! Searching for the next available partition (unused atom)
DO iatom=vprev+1,nat
  ! Skip if itom has been used
  IF(used(iatom)) CYCLE
  ! Leave if unused atom has empty partition
  IF(partition(iatom,2).lt.partition(iatom,1)) RETURN
  ! Branching within the partition
  used(iatom)=.true.
  iposnew=ipos+1
  DO i=partition(iatom,1),partition(iatom,2)
    ! Test for disjoint edge
    ipair=e2nd(i)
    IF(used(ipair)) CYCLE
    ! What to do next?
    match(iposnew)=i
    used(ipair)=.true.
    IF(iposnew.eq.nat/2)THEN
      n_match=n_match+1
      WRITE(u,*) match(1:nat/2)
    ELSE
      CALL balavenu1995_pm(ne,e2nd,match,iposnew,nat,used,partition,iatom,u,n_match)
    END IF
    used(ipair)=.false.    
  END DO
  used(iatom)=.false.
  RETURN
END DO
END SUBROUTINE balavenu1995_pm

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
