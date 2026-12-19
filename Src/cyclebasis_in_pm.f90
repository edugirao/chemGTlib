!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE cyclebasis_in_pm(nat,filename)
IMPLICIT NONE
INTEGER:: i,j,l,nat
INTEGER:: n_match,n_cycle,n_cycle_pm,ne
INTEGER,ALLOCATABLE:: path(:,:),npath(:),circuit(:,:),basis(:,:),ndim(:)
INTEGER,ALLOCATABLE:: cmat_tmp(:,:),cmat(:,:),id(:,:)!,infty(:)
CHARACTER*100:: filename,string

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
IF(n_cycle.eq.0) RETURN
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Getting circuits for each PM configuration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
OPEN(UNIT=3,FILE=TRIM(ADJUSTL(filename))//'.cpm')
READ(3,*) n_match
ALLOCATE(circuit(n_match,n_cycle)) ! circuit(i,j)=1 if j-th cycle within i-th PM
DO i=1,n_match
  READ(3,*) j,circuit(i,:)
END DO
CLOSE(UNIT=3)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Creating cycle matrix
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
ne=(nat*(nat-1))/2  ! ne -> number of atoms pairs
ALLOCATE(cmat(ne,n_cycle)) ! cmat(i,j)=1 if i-th pair is an edge in j-th cycle
CALL make_cycles_matrix(nat,ne,n_cycle,path,npath,cmat)
! ndim(i) /ndim(0) -> cycle basis dimension for the "i-th PM"/"whole cycle set"
ALLOCATE(ndim(0:n_match))
ndim=ne ! starting value for them all (later we lower then to the correct value)
! Opening "Cycle Basis per Matching (.cbm) file"
OPEN(UNIT=3,FILE=TRIM(ADJUSTL(filename))//'.cbm')
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Creating cycle basis for the whole set of cycles
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Creating cycles matrix - total cycle set
ALLOCATE(cmat_tmp(ne,n_cycle))
cmat_tmp=cmat
! Modulo 2 Gaussian elimination - total cycle set
CALL gaussian_mod2_elimination(ne,n_cycle,cmat_tmp,ndim(0))
! Writing cycle-basis-dimension and # of cycles
WRITE(3,*) ndim(0),n_cycle
! Writing the Modulo-2 cycle system
WRITE(string,'(I0)') n_cycle
string='('//TRIM(ADJUSTL(string))//'I2)'
DO i=1,ndim(0)
  WRITE(3,TRIM(ADJUSTL(string))) cmat_tmp(i,:)
END DO
cmat=cmat_tmp
DEALLOCATE(cmat_tmp)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Creating cycle basis for each PM
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
ALLOCATE(id(n_match,n_cycle))
ALLOCATE(basis(n_match,ne))
id=0
basis=0
DO j=1,n_match
  n_cycle_pm=SUM(circuit(j,:))
  ! Creating cycles matrix - PM cycle set
  ALLOCATE(cmat_tmp(ne,n_cycle_pm))
  CALL make_pm_cycles_matrix(n_match,n_cycle,circuit,j,ne,cmat,n_cycle_pm,cmat_tmp,id)
  ! Modulo 2 Gaussian elimination - PM cycle set
  CALL gaussian_mod2_elimination(ne,n_cycle_pm,cmat_tmp,ndim(j))
  ! Writing PM identification
  WRITE(3,*) j
  ! Writing cycle-basis-dimension and # of cycles
  WRITE(3,*) ndim(j),n_cycle_pm
  ! Fast exit if no cycles
  IF((n_cycle_pm.eq.0).OR.(ndim(j).eq.0))THEN
    DEALLOCATE(cmat_tmp)
    CYCLE
  END IF
  ! Writing the Modulo-2 cycle system
  WRITE(string,'(I0)') n_cycle_pm
  string='('//TRIM(ADJUSTL(string))//'I2)'
  DO i=1,ndim(j)
    WRITE(3,TRIM(ADJUSTL(string))) cmat_tmp(i,:)
    ! Identifying cycle basis element
    DO l=1,n_cycle_pm
      IF(cmat_tmp(i,l).eq.1)THEN
        basis(j,i)=id(j,l)
        EXIT
      END IF
    END DO
  END DO
  DEALLOCATE(cmat_tmp)
  ! Writing cycles within the PM and their sizes
  WRITE(string,'(I0)') n_cycle_pm
  string='('//TRIM(ADJUSTL(string))//'I5)'    
  WRITE(3,TRIM(ADJUSTL(string))) id(j,1:n_cycle_pm)
  WRITE(3,TRIM(ADJUSTL(string))) npath(id(j,1:n_cycle_pm))
  ! Writing cycle basis for the PM and their component sizes
  WRITE(string,'(I0)') ndim(j)
  string='('//TRIM(ADJUSTL(string))//'I5)'    
  WRITE(3,TRIM(ADJUSTL(string))) basis(j,1:ndim(j))
  WRITE(3,TRIM(ADJUSTL(string))) npath(basis(j,1:ndim(j)))  
END DO
DEALLOCATE(id)
CLOSE(UNIT=3)
! CALL SYSTEM('cp '//TRIM(ADJUSTL(filename))//'.cpm '//TRIM(ADJUSTL(filename)))
DEALLOCATE(cmat)
DEALLOCATE(circuit,path,npath)
END SUBROUTINE cyclebasis_in_pm

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
