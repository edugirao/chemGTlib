!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Need to fix infty role
SUBROUTINE chemical_graph_info(nat,filename,bf)
IMPLICIT NONE
INTEGER:: i,j,l,n,nat
INTEGER:: n_match,ncpath,ne
INTEGER,ALLOCATABLE:: nsd(:,:),path(:,:),npath(:),circuit(:,:),basis(:,:)
INTEGER,ALLOCATABLE:: cvecs(:,:),pm_cvecs(:,:),id(:,:)
INTEGER,ALLOCATABLE:: den(:),num(:),ndim(:),infty(:)
CHARACTER*100:: filename,string,string2
CHARACTER*11:: fopt
CHARACTER*1:: bf

OPEN(UNIT=7,FILE=TRIM(ADJUSTL(filename))//'.cgi')
! Reading maximal matchings
WRITE(7,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
WRITE(7,'(A)') 'Perfect Matching numerical strings'
WRITE(7,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.npm')
READ(1,*) n_match
CLOSE(UNIT=1)
WRITE(7,'(I0,1X,A)') n_match,'Perfect Matchings'
WRITE(string,'(I0)') nat
string='(A9,I5,A4,'//TRIM(ADJUSTL(string))//'I2)'
ALLOCATE(nsd(n_match,nat))
IF(bf.eq.'b')THEN
  fopt='UNFORMATTED'
ELSE IF(bf.eq.'f')THEN
  fopt='FORMATTED'
ELSE
  STOP 'Invalid bf option in tally_counter!'
END IF
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.mns',FORM=TRIM(ADJUSTL(fopt)))
DO i=1,n_match
  IF(bf.eq.'b')THEN
    READ(1) nsd(i,:)
  ELSE
    READ(1,*) nsd(i,:)
  END IF
  WRITE(7,TRIM(ADJUSTL(string))) 'Matching ',i,' -> ',nsd(i,:)
END DO
CLOSE(UNIT=1)
! Reading closed paths
WRITE(7,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
WRITE(7,'(A)') 'Cycles information'
WRITE(7,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
OPEN(UNIT=2,FILE=TRIM(ADJUSTL(filename))//'.cyc')
READ(2,*) ncpath
WRITE(7,'(I0,1X,A)') ncpath,'Cycles'
IF(ncpath.eq.0)THEN
  CLOSE(UNIT=7)
  RETURN
END IF
ALLOCATE(path(ncpath,nat),npath(ncpath),infty(ncpath))
l=1
DO
  IF(nat/(10**l).eq.0)THEN
    EXIT
  ELSE
    l=l+1
  END IF
END DO
WRITE(string2,'(I0)') l+1
DO i=1,ncpath
  READ(2,*) npath(i)
  BACKSPACE(UNIT=2)
  READ(2,*) j,path(i,1:npath(i))!,infty(i)
  infty=0
  WRITE(string,'(I0)') npath(i)
  string='(A6,I5,A4,I3,A10,'//TRIM(ADJUSTL(string))//'I'//TRIM(ADJUSTL(string2))//')'
  IF(infty(i).eq.1) WRITE(7,TRIM(ADJUSTL(string))) 'Cycle ',i,'(i):',npath(i),' atoms -> ',path(i,1:npath(i))
  IF(infty(i).eq.0) WRITE(7,TRIM(ADJUSTL(string))) 'Cycle ',i,'(c):',npath(i),' atoms -> ',path(i,1:npath(i))
END DO
CLOSE(UNIT=2)
! Identifying circuits for each PM configuration
ALLOCATE(circuit(n_match,ncpath))
circuit=0
OPEN(UNIT=3,FILE=TRIM(ADJUSTL(filename))//'.cpm')
WRITE(7,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
WRITE(7,'(A)') 'Cycles consistent with each Matching'
WRITE(7,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
WRITE(7,'(I0,1X,A,1X,I0,1X,A)') n_match,'PMs',ncpath,'Cycles'
WRITE(string,'(I0)') ncpath
string='(A6,I5,A1,I3,A4,'//TRIM(ADJUSTL(string))//'I2)'
READ(3,*)
DO i=1,n_match
  READ(3,*) j,circuit(i,:)
  WRITE(7,TRIM(ADJUSTL(string))) 'Match ',i,':',SUM(circuit(i,:)),' -> ',circuit(i,:)
END DO
CLOSE(UNIT=3)
! ! Modulo 2 Gaussian elimination - total cycle set
! ne=(nat*(nat-1))/2
! ALLOCATE(cvecs(ne,ncpath),ndim(0:n_match))
! OPEN(UNIT=3,FILE=TRIM(ADJUSTL(filename))//'.cbm')
! WRITE(7,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
! WRITE(7,'(A)') 'Cycle Basis for each Matching'
! WRITE(7,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
! READ(3,*) ndim(0)
! write(7,'(A)') '-> Total Cycles set'
! write(7,'(A,I0)') 'N_eqs ==== ',ndim(0)
! write(7,'(A,I0)') 'N_cycles = ',ncpath
! write(7,'(A,I0)') 'Modulo-2 system'
! WRITE(string,'(I0)') ncpath
! string='('//TRIM(ADJUSTL(string))//'I2)'
! DO i=1,ndim(0)
!   READ(3,TRIM(ADJUSTL(string))) cvecs(i,:)
!   WRITE(7,TRIM(ADJUSTL(string))) cvecs(i,:)
! END DO
! 
! 
! ALLOCATE(id(n_match,ncpath))
! ALLOCATE(basis(n_match,ne))
! id=0
! basis=0
! DO j=1,n_match
!   READ(3,*) 
!   READ(3,*) ndim(j),n
!   ALLOCATE(pm_cvecs(ndim(j),n))
!   WRITE(7,'(A)') '----------------------------------------'
!   write(7,'(A,I0)') '-> Perfect Matching -> ',j
!   write(7,'(A,I0)') 'N_eqs ==== ',ndim(j)
!   write(7,'(A,I0)') 'N_cycles = ',n
!   IF((n.eq.0).OR.(ndim(j).eq.0))THEN
!     DEALLOCATE(pm_cvecs)
!     CYCLE
!   END IF  
!   write(7,'(A)') 'Modulo-2 system'  
!   WRITE(string,'(I0)') n
!   string='('//TRIM(ADJUSTL(string))//'I2)'
!   DO i=1,ndim(j)
!     READ(3,*) pm_cvecs(i,:)
!     write(7,TRIM(ADJUSTL(string))) pm_cvecs(i,:)
!   END DO
!   DEALLOCATE(pm_cvecs)  
!   write(7,'(A)') 'Cycles within the PM and their sizes'    
!   write(7,'(I0,A)') n,' Cycles'    
!   WRITE(string,'(I0)') n
!   string='('//TRIM(ADJUSTL(string))//'I5)'    
!   READ(3,TRIM(ADJUSTL(string))) id(j,1:n)
!   READ(3,*)
!   WRITE(string,'(I0)') n
!   string='(A,'//TRIM(ADJUSTL(string))//'I5)'      
!   write(7,TRIM(ADJUSTL(string))) 'All Cycles ---> ',id(j,1:n)
!   write(7,TRIM(ADJUSTL(string))) 'Sizes --------> ',npath(id(j,1:n))
!   write(7,'(A)') 'Cycles within the PM and their sizes'      
!   write(7,'(I0,A)') ndim(j),' Cycles'
!   WRITE(string,'(I0)') ndim(j)
!   string='(A,'//TRIM(ADJUSTL(string))//'I5)'      
!   READ(3,*) basis(j,1:ndim(j))
!   READ(3,*)
!   write(7,TRIM(ADJUSTL(string))) 'Basis Cycles -> ',basis(j,1:ndim(j))
!   write(7,TRIM(ADJUSTL(string))) 'Sizes --------> ',npath(basis(j,1:ndim(j)))  
! END DO
! CLOSE(UNIT=3)
! 
! ! Randic stuff
! ALLOCATE(num(nat),den(nat))
! num=0
! den=n_match
! DO i=1,n_match
!   DO j=1,ndim(i)
!     IF(infty(basis(i,j)).eq.0)THEN
!       num(npath(basis(i,j)))=num(npath(basis(i,j)))+1
!     END IF
!   END DO  
! END DO
! 
! string='('
! l=0
! DO i=1,nat
!   IF(num(i).ne.0)THEN
!     l=l+1
!     IF(l.gt.1) string=TRIM(ADJUSTL(string))//'+'
!     WRITE(string2,'(I0)') num(i)
!     string=TRIM(ADJUSTL(string))//TRIM(ADJUSTL(string2))
!     string=TRIM(ADJUSTL(string))//'R'
!     WRITE(string2,'(I0)') i
!     string=TRIM(ADJUSTL(string))//TRIM(ADJUSTL(string2))
!   END IF
! END DO
! string=TRIM(ADJUSTL(string))//')/'
! WRITE(string2,'(I0)') n_match
! string=TRIM(ADJUSTL(string))//TRIM(ADJUSTL(string2))
! WRITE(7,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
! WRITE(7,'(A)') 'Randic Coeficients'
! WRITE(7,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
! WRITE(7,'(A)') TRIM(ADJUSTL(string))
! print*,TRIM(ADJUSTL(string))

CLOSE(UNIT=7)
! DEALLOCATE(id,basis)
! DEALLOCATE(cvecs)
DEALLOCATE(circuit,path,npath,nsd)
END SUBROUTINE chemical_graph_info

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
