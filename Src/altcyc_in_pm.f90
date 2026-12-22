!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE altcyc_in_pm(nat,m,neigh,nnmax,filename,bf)
IMPLICIT NONE
INTEGER:: i,j,l,i1,i2,i3,a,b,nat,m(nat,nat),mtry(nat,nat)
INTEGER:: n_match,n_cycle,nnmax,neigh(nat,nnmax)
INTEGER,ALLOCATABLE:: nsd(:,:),path(:,:),npath(:),circuit(:,:)
! INTEGER,ALLOCATABLE:: infty(:)
CHARACTER*100:: filename,string
CHARACTER*11:: fopt
CHARACTER*1:: bf
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Reading maximal matchings
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.npm')
READ(1,*) n_match
CLOSE(UNIT=1)
IF(bf.eq.'b')THEN
  fopt='UNFORMATTED'
ELSE IF(bf.eq.'f')THEN
  fopt='FORMATTED'
ELSE
  STOP 'Invalid bf option in tally_counter!'
END IF
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.mns',FORM=TRIM(ADJUSTL(fopt)))
ALLOCATE(nsd(n_match,nat))
DO i=1,n_match
  IF(bf.eq.'b')THEN
    READ(1) nsd(i,:)
  ELSE
    READ(1,*) nsd(i,:)
  END IF
END DO
CLOSE(UNIT=1)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Reading closed paths
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
OPEN(UNIT=2,FILE=TRIM(ADJUSTL(filename))//'.cyc')
READ(2,*) n_cycle
ALLOCATE(path(n_cycle,nat),npath(n_cycle))!,infty(n_cycle))
DO i=1,n_cycle
  READ(2,*) npath(i)
  BACKSPACE(UNIT=2)
  READ(2,*) j,path(i,1:npath(i))!,infty(i)
END DO
CLOSE(UNIT=2)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Identifying circuits for each PM configuration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
ALLOCATE(circuit(n_match,n_cycle)) ! circuit(i,j)=1 if j-th cycle within i-th PM
! Opening "Cycles Per Matching (.cpm) file"
OPEN(UNIT=3,FILE=TRIM(ADJUSTL(filename))//'.cpm')
! Writing number of PMs and number of cycles
WRITE(3,*) n_match,n_cycle
IF(n_cycle.eq.0)THEN
  CLOSE(UNIT=3)
  RETURN
END IF
WRITE(string,'(I0)') n_cycle
string='(I3,1X,'//TRIM(ADJUSTL(string))//'I2)'
DO i=1,n_match
  ! Cycle-less case
  IF(n_cycle.eq.0)THEN
    WRITE(3,'(I3)') 0
    CYCLE
  END IF
  mtry=m  
  DO j=1,nat ! Adding the DBs to the adjacency matrix
    l=neigh(j,nsd(i,j))
    mtry(j,l)=-1  ! Adding DB for atom j
    mtry(l,j)=-1  ! Adding DB for atom j
  END DO  
  DO j=1,n_cycle
    circuit(i,j)=1
    DO l=1,npath(j)-1
      i1=l
      i2=l+1
      i3=l+2
      IF(i2.eq.npath(j)) i3=1
      a=mtry(path(j,i1),path(j,i2))
      b=mtry(path(j,i2),path(j,i3))
      IF(a*b.ne.-1)THEN
        circuit(i,j)=0
        EXIT
      END IF
    END DO
  END DO
  ! Writing number of cycles within this PM and who they are
  WRITE(3,TRIM(ADJUSTL(string))) SUM(circuit(i,:)),circuit(i,:)
END DO
CLOSE(UNIT=3)
DEALLOCATE(circuit,path,npath,nsd)!,infty)
END SUBROUTINE altcyc_in_pm

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
