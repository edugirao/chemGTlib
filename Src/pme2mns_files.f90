!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                                                                             !!!
SUBROUTINE pme2mns_files(nat,m,filename,bf)                                  !!!
IMPLICIT NONE                                                                !!!
INTEGER:: i,j,l,ne,nat,u,v,n_match,v1,v2                                     !!!
INTEGER:: m(nat,nat)                                                         !!!
INTEGER,ALLOCATABLE:: e1st(:),e2nd(:),match(:),nsd(:),nn(:),neigh(:,:)       !!!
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
! Creating edges and partitions (one partition per atom)                     !!!
ne=SUM(m)/2        ! Number of edges                                         !!!
ALLOCATE(e1st(ne)) ! e1st(e) gives the 1st vertex of the e-th edge           !!!
ALLOCATE(e2nd(ne)) ! e2nd(e) gives the 2nd vertex of the e-th edge           !!!
e1st=0  ! e1st initialization                                                !!!
e2nd=0  ! e2nd initialization                                                !!!
ne=0    ! Reseting ne (will be recalculated in the loop)                     !!!
DO i=1,nat      ! This double loop looks for edges in the upper...           !!!
  DO j=i+1,nat  ! ...triangular part of the adjacency matrix.                !!!
    IF(m(i,j).eq.1)THEN  ! Found an edge?                                    !!!
      ne=ne+1            ! Update ne                                         !!!
      e1st(ne)=i         ! Update e1st                                       !!!
      e2nd(ne)=j         ! Update e2nd                                       !!!
    END IF                                                                   !!!
  END DO                                                                     !!!
END DO                                                                       !!!
! Allocating the PM edges list                                               !!!
ALLOCATE(match(nat/2),nsd(nat))                                              !!!
! Getting number of PM configurations                                        !!!
OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.npm')                         !!!
READ(u,*) n_match                                                            !!!
CLOSE(UNIT=u)                                                                !!!
! Reading-converting-writing                                                 !!!
OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.pme')                         !!!
form='FORMATTED'                                                             !!!
IF(bf.eq.'b') form='UNFORMATTED'                                             !!!
OPEN(NEWUNIT=v,FILE=TRIM(ADJUSTL(filename))//'.mns',FORM=TRIM(ADJUSTL(form)))!!!
DO i=1,n_match                                                               !!!
  READ(u,*) match ! Read the PM edge list from pme file.                     !!!
  nsd=0 ! Initializing numerical string digits                               !!!
  ! Creating nsd                                                             !!!
  DO j=1,nat/2                                                               !!!
    v1=e1st(match(j))  ! Identifying the vertices                            !!!
    v2=e2nd(match(j))  ! within edge match(j)                                !!!
    ! String digit for v1                                                    !!!
    DO l=1,nn(v1)                                                            !!!
      IF(neigh(v1,l).eq.v2)THEN                                              !!!
        nsd(v1)=l                                                            !!!
        EXIT                                                                 !!!
      END IF                                                                 !!!
    END DO                                                                   !!!
    ! String digit for v2                                                    !!!
    DO l=1,nn(v2)                                                            !!!
      IF(neigh(v2,l).eq.v1)THEN                                              !!!
        nsd(v2)=l                                                            !!!
        EXIT                                                                 !!!
      END IF                                                                 !!!
    END DO                                                                   !!!
  END DO                                                                     !!!
  IF(bf.eq.'b')THEN                                                          !!!
    WRITE(v) nsd                                                             !!!
  ELSE                                                                       !!!
    WRITE(v,*) nsd                                                           !!!
  END IF                                                                     !!!
END DO                                                                       !!!
CLOSE(UNIT=u)                                                                !!!
CLOSE(UNIT=v)                                                                !!!
END SUBROUTINE pme2mns_files                                                 !!!
                                                                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
