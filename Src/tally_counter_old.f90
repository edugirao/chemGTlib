!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE tally_counter_old(nat,m,neigh,nn,nnmax,filename)
IMPLICIT NONE
INTEGER:: nat,n_match,itry,tp,nnmax,i
INTEGER:: m(nat,nat),mtry(nat,nat),nsd(nat),nn(nat),neigh(nat,nnmax)
INTEGER,ALLOCATABLE:: nsd_list(:,:)
CHARACTER*100:: filename,string
LOGICAL:: conflict,pm
mtry=m    ! trial matrix with 1/2 for SB/DB (start as the adjacency matrix)
n_match=0 ! Starting number of perfect matchings
nsd=1     ! nsd(i) numerical string (NS) digit for site i (start as 1...1)
itry=0    ! Counting the number of perfect matching tries
tp=1      ! Initial position for the testing point (TP)
OPEN(UNIT=2,STATUS='SCRATCH')
DO
  itry=itry+1
  ! Testing
  CALL testing(tp,mtry,nat,conflict,nn,nnmax,neigh,nsd,n_match,pm)
  ! Output if a perfect matching is found
  IF(pm) WRITE(2,*) nsd
  ! Update
  CALL update_string(tp,nsd,nat,mtry,neigh,nn,nnmax) ! Update NS/TP/mtry   
  ! Checking for algorithm ending
  IF(nsd(1).eq.nn(1)+1) EXIT
END DO
! Writing the .mns file with n_match in the first line
REWIND(UNIT=2)
ALLOCATE(nsd_list(n_match,nat))
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.mns')
WRITE(1,'(I0)') n_match
WRITE(string,'(I0)') nat
string='('//TRIM(ADJUSTL(string))//'I2)'
DO i=1,n_match
  READ(2,*) nsd_list(i,:)
  WRITE(1,TRIM(ADJUSTL(string))) nsd_list(i,:)
END DO
CLOSE(UNIT=2)
CLOSE(UNIT=1)
DEALLOCATE(nsd_list)
END SUBROUTINE tally_counter_old

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE testing(tp,mtry,nat,conflict,nn,nnmax,neigh,nsd,n_match,pm)
IMPLICIT NONE
INTEGER:: tp,nat,mtry(nat,nat),nn(nat),nsd(nat),neigh(nat,nnmax)
INTEGER:: n_match,nnmax
LOGICAL:: conflict,pm
! Running over the digits
pm=.false.
DO
  ! Adding DB to the TP site
  mtry(tp,neigh(tp,nsd(tp)))=2
  mtry(neigh(tp,nsd(tp)),tp)=2
  ! Cheking for conflicts 
  CALL conflict_check(tp,mtry,nat,conflict,nn,neigh,nnmax)
  ! What to do?
  IF(conflict)THEN 
    ! 1) Get a conflict -> update
    RETURN
  ELSE IF(tp.eq.nat)THEN 
    ! 2) No conflict up to TP -> perfect match - write and update
    n_match=n_match+1
    pm=.true.
    RETURN
  ELSE  
    ! 3) No conflict for TP at intermediate site -> move TP forward    
    tp=tp+1
  END IF
END DO
END SUBROUTINE testing

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE conflict_check(tp,mtry,nat,conflict,nn,neigh,nnmax)
IMPLICIT NONE
INTEGER:: j,tp,nat,mtry(nat,nat),nn(nat),nnmax,neigh(nat,nnmax)
LOGICAL:: conflict
conflict=.false.    
DO j=1,tp ! Conflict at j?
  IF(SUM(mtry(neigh(j,1:nn(j)),j)).ne.nn(j)+1)THEN
    conflict=.true.
    EXIT
  END IF
END DO 
END SUBROUTINE conflict_check

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE update_string(tp,nsd,nat,mtry,neigh,nn,nnmax)
IMPLICIT NONE
INTEGER:: i,j,l,nat,nsd(nat),mtry(nat,nat)
INTEGER:: tp,neigh(nat,nnmax),nn(nat),nnmax,jlast
mtry(tp,neigh(tp,nsd(tp)))=1  ! Undoing DB for the TP 
mtry(neigh(tp,nsd(tp)),tp)=1  ! 
nsd(tp)=nsd(tp)+1             ! Moving the TP digit by one unit
jlast=tp
DO j=jlast,2,-1           ! We start with the last moved double bond
  IF(nsd(j).eq.nn(j)+1)THEN    ! If we pass nn for this atom, then:
    mtry(j-1,neigh(j-1,nsd(j-1)))=1  ! 1) Undoing DB for the 
    mtry(neigh(j-1,nsd(j-1)),j-1)=1  !    updated TP
    nsd(j-1)=nsd(j-1)+1              ! 2) Move the previous DB forward
    nsd(j)=1                         ! 3) Reset position 1 for this atom
    tp=tp-1                          ! 4) Update the TP
  ELSE
    DO i=1,tp-1 ! Making sure the DBs before the TP are ok.
      l=neigh(i,nsd(i))
      mtry(i,l)=2  ! Adding DB for atom i before the TP.
      mtry(l,i)=2  ! Adding DB for atom i before the TP.
    END DO
    RETURN
  END IF
END DO
END SUBROUTINE update_string

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
