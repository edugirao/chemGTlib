!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                                                                             !!!
SUBROUTINE balavenu1995(nat,m,filename)                                      !!!
IMPLICIT NONE                                                                !!!
INTEGER:: i,j,ne,ipos,nat,vprev,u,n_match                                    !!!
INTEGER:: partition(nat,2),m(nat,nat)                                        !!!
INTEGER,ALLOCATABLE:: e2nd(:),match(:)                                       !!!
LOGICAL:: used(nat)                                                          !!!
CHARACTER*100:: filename                                                     !!!
! Creating edges and partitions (one partition per atom)                     !!!
ne=SUM(m)/2        ! Number of edges                                         !!!
ALLOCATE(e2nd(ne)) ! e2nd(e) gives the 2nd vertex of the e-th edge           !!!
e2nd=0  ! e2nd initialization                                                !!!
ne=0    ! Reseting ne (will be recalculated in the loop)                     !!!
partition(:,1)=-1  ! partition(i,1) is the 1st edge in the i-th partition    !!!
partition(:,2)=-2  ! partition(i,2) is the last edge in the i-th partition   !!!
DO i=1,nat      ! This double loop looks for edges in the upper...           !!!
  DO j=i+1,nat  ! ...triangular part of the adjacency matrix.                !!!
    IF(m(i,j).eq.1)THEN  ! Found an edge?                                    !!!
      ne=ne+1            ! Update ne                                         !!!
      e2nd(ne)=j         ! Update e2nd                                       !!!
      partition(i,2)=ne  ! For now, this edge is the last in the partition   !!!
      IF(partition(i,1).eq.-1) partition(i,1)=ne ! If first partition edge   !!!
    END IF                                       ! has not been determined   !!!
  END DO                                         ! yet, this is the first    !!!
END DO                                           ! partition edge.           !!!
! Inialization                                                               !!!
ALLOCATE(match(ne))                                                          !!!
vprev=0 ! Last accounted partition (vprev+1 possibly next to be accounted)   !!!
ipos=0  ! Position of the last added edge in the PM's edge list.             !!!
match=0 ! Initializing PM's edge list - match(e) is the e-th edge in the PM. !!!
used=.false. ! used(i) says if atom i has been used in the PM or not.        !!!
n_match=0    ! Number of computed PM configurations.                         !!!
! Performing recursive BalaVenu procedure                                    !!!
OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.pme')                         !!!
CALL balavenu1995_pm(ne,e2nd,match,ipos,nat,used,partition,vprev,u,n_match)  !!!
CLOSE(UNIT=u)                                                                !!!
OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.npm')                         !!!
WRITE(u,*) n_match                                                           !!!
CLOSE(UNIT=u)                                                                !!!
END SUBROUTINE balavenu1995                                                  !!!
                                                                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                                                                             !!!
RECURSIVE SUBROUTINE balavenu1995_pm(ne,e2nd,match,ipos,nat,used,partition,vprev,u,n_match)
IMPLICIT NONE                                                                !!!
INTEGER:: i,ne,e2nd(ne),match(ne),ipos,nat,iatom,vprev,u,n_match,ipair       !!!
INTEGER:: partition(nat,2),iposnew                                           !!!
LOGICAL:: used(nat)                                                          !!!
! Searching for the next available partition (unused atom)                   !!!
DO iatom=vprev+1,nat                                                         !!!
  ! Skip if itom has been used                                               !!!
  IF(used(iatom)) CYCLE                                                      !!!
  ! Leave if unused atom has empty partition (cutting branch)                !!!
  IF(partition(iatom,2).lt.partition(iatom,1)) RETURN                        !!!
  ! Branching within the partition                                           !!!
  used(iatom)=.true. ! First, mark this atom (or partition) as used.         !!!
  iposnew=ipos+1     ! Position for the next edge in the PM's edges list.    !!!
  DO i=partition(iatom,1),partition(iatom,2)                                 !!!
    ! Test for disjoint edge                                                 !!!
    ipair=e2nd(i)         ! The i-th edge is made of vertices iatom & ipair  !!!
    IF(used(ipair)) CYCLE ! Skip if 2nd vertex in i-th edge has been used    !!!
    ! What to do next?                                                       !!!
    match(iposnew)=i   ! Both atoms available? -> Add this edge to the PM!   !!!
    used(ipair)=.true. ! And mark the second edge atom (ipair) as used.      !!!
    IF(iposnew.eq.nat/2)THEN ! Check if we have completed a PM edge list.    !!!
      n_match=n_match+1      ! Update number of computed PM configurations.  !!!
      WRITE(u,*) match(1:nat/2) ! Write the PM edge list to the output file. !!!
    ELSE                                                                     !!!
      ! Recursive call                                                       !!!
      CALL balavenu1995_pm(ne,e2nd,match,iposnew,nat,used,partition,iatom,u,n_match)
    END IF                                                                   !!!
    used(ipair)=.false. ! Un-using ipair for backtracking                    !!!
  END DO                                                                     !!!
  used(iatom)=.false. ! Un-using iatom for backtracking                      !!!
  RETURN                                                                     !!!
END DO                                                                       !!!
END SUBROUTINE balavenu1995_pm                                               !!!
                                                                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
