!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                                                                             !!!
SUBROUTINE mns2pme_files(nat,m,filename,bf)                                  !!!
IMPLICIT NONE                                                                !!!
INTEGER:: i,j,l,ie,ne,nat,u,v,n_match                                        !!!
INTEGER:: m(nat,nat)                                                         !!!
INTEGER,ALLOCATABLE:: match(:),nsd(:),nn(:),neigh(:,:)                       !!!
LOGICAL,ALLOCATABLE:: used(:)                                                !!!
CHARACTER*100:: filename                                                     !!!
CHARACTER*20:: form                                                          !!!
CHARACTER*1:: bf                                                             !!!
! Neighbors info                                                             !!!
ALLOCATE(nn(nat))                                                            !!!
DO i=1,nat                                                                   !!!
  nn(i)=SUM(m(i,:))                                                          !!!
END DO                                                                       !!!
ALLOCATE(neigh(nat,MAXVAL(nn)))                                              !!!
nn=0                                                                         !!!
DO i=1,nat                                                                   !!!
  DO j=1,nat                                                                 !!!
    IF(m(i,j).eq.1)THEN                                                      !!!
      nn(i)=nn(i)+1                                                          !!!
      neigh(i,nn(i))=j                                                       !!!
    END IF                                                                   !!!
  END DO                                                                     !!!
END DO                                                                       !!!
! Allocating the PM edges list, matching numerical string, and used vec      !!!
ALLOCATE(match(nat/2),nsd(nat),used(nat))                                    !!!
! Getting number of PM configurations                                        !!!
OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.npm')                         !!!
READ(u,*) n_match                                                            !!!
CLOSE(UNIT=u)                                                                !!!
! Reading-converting-writing                                                 !!!
form='FORMATTED'                                                             !!!
IF(bf.eq.'b') form='UNFORMATTED'                                             !!!
OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.mns',FORM=TRIM(ADJUSTL(form)))!!!
OPEN(NEWUNIT=v,FILE=TRIM(ADJUSTL(filename))//'.pme')                         !!!
DO i=1,n_match                                                               !!!
  ! Read the PM edge list from mns file.                                     !!!
  IF(bf.eq.'b')THEN                                                          !!!
    READ(u) nsd                                                              !!!
  ELSE                                                                       !!!
    READ(u,*) nsd                                                            !!!
  END IF                                                                     !!!
  print*,nsd
  ! Initialization                                                           !!!
  used=.false.                                                               !!!
  ie=0    ! Initializing the last edge position set in match                 !!!
  ne=0    ! Initializing the number of already visited edges                 !!!  
  match=0 ! Initializing PM edge list                                        !!!
  ! Creating match                                                           !!!
  DO j=1,nat                                                                 !!!
    ! Used vertex case                                                       !!!
    IF(used(j))THEN                                                          !!!
      DO l=1,nn(j) ! Update ne                                               !!!
        IF(neigh(j,l).gt.j) ne=ne+1                                          !!!
      END DO                                                                 !!!
      CYCLE ! Skip the step                                                  !!!
    END IF                                                                   !!!
    ! Unused vertex case                                                     !!!
    DO l=1,nn(j)                                                             !!!
      IF(neigh(j,l).gt.j) ne=ne+1 ! Updating number of visited edges         !!!
      ! Adding edge to match                                                 !!!
      IF(l.eq.nsd(j))THEN                                                    !!!
        ie=ie+1      ! Update ie                                             !!!
        match(ie)=ne ! Add edge to the match                                 !!!
        used(j)=.true. ! Mark the pair as used                               !!!
        used(neigh(j,l))=.true.                                              !!!
      END IF                                                                 !!!
    END DO                                                                   !!!
  END DO                                                                     !!!
  ! Writing match to .pme file                                               !!!
  IF(ie.ne.nat/2) stop 'aaa'
  WRITE(v,*) match                                                           !!!  
END DO                                                                       !!!
CLOSE(UNIT=u)                                                                !!!
CLOSE(UNIT=v)                                                                !!!
END SUBROUTINE mns2pme_files                                                 !!!
                                                                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
