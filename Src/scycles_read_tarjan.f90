!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE scycles_read_tarjan(nat,nn,neigh,cell,nnmax,filename,iR,npol,pol)
IMPLICIT NONE
INTEGER:: i,nat,nnmax,ncycle,icycle,Rx,Ry,cstart,u,npol,iR
INTEGER:: nn(nat),neigh(nat,nnmax),cell(nat,nnmax,2),path(nat),pol(npol)
CHARACTER*100:: filename
LOGICAL:: used(nat)

OPEN(NEWUNIT=u,FILE=TRIM(ADJUSTL(filename))//'.cyc')
ncycle=0 ! Initializing cycles counter
DO i=nat,1,-1
  ! Looking for cycles starting at vertex i - contains only j>i vertices
  path=0    ! path(i) is the i-th vertex in the trial cycle
  path(1)=i ! i is the first path element - path(1)
  icycle=1  ! icycle is the last vertex's index in path
  cstart=i  ! cstart gives the first vertex of the trial path
  used(1:i)=.true. ! Vertices not available to insertion are marked as used
  used(i+1:nat)=.false. ! Remainning vertices are available
  Rx=0 ; Ry=0    ! Initializing Bravais lattice displacements
  ! Recursive application of Read-Tarjan's algorithm
  CALL read_tarjan_rec(nat,nn,neigh,cell,nnmax, &
     & ncycle,cstart,icycle,path,used,Rx,Ry,u,iR,npol,pol)
END DO
CLOSE(UNIT=u)
CALL cycles_organization(nat,ncycle,filename)
print*,ncycle
END SUBROUTINE scycles_read_tarjan

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

RECURSIVE SUBROUTINE read_tarjan_rec(nat,nn,neigh,cell,nnmax, &
                   & ncycle,cstart,icycle,path,used,Rx,Ry,u,iR,npol,pol)
IMPLICIT NONE
INTEGER:: i,j,nat,nnmax,u,ncycle,cstart,icycle,vnext,vnow
INTEGER:: Rx,Ry,Rx2,Ry2,celltest1,celltest2,iR,npol
INTEGER:: nn(nat),neigh(nat,nnmax),cell(nat,nnmax,2),path(nat),pol(npol)
LOGICAL:: used(nat),add
CHARACTER*20:: forma
vnow=path(icycle)
DO i=1,nn(vnow)
  vnext=neigh(vnow,i)
  IF (vnext.lt.cstart) CYCLE
  IF(.not.used(vnext))THEN
    path(icycle+1)=vnext
    used(vnext)=.true.
    Rx2=Rx+cell(vnow,i,1)
    Ry2=Ry+cell(vnow,i,2)
    CALL read_tarjan_rec(nat,nn,neigh,cell,nnmax, &
       & ncycle,cstart,icycle+1,path,used,Rx2,Ry2,u,iR,npol,pol)
    used(vnext)=.false.
  ELSE IF(vnext.eq.cstart)THEN
    celltest1=Rx+cell(vnow,i,1)
    celltest2=Ry+cell(vnow,i,2)
    ! Skipping periodic cycles if iR=0
    IF(iR.eq.0)THEN
      IF(celltest1.ne.0) CYCLE
      IF(celltest2.ne.0) CYCLE
    END IF
    ! Skipping duplicate
    IF(path(2).gt.path(icycle)) CYCLE    
    ! Selecting desired cycle sizes
    add=.false.
    DO j=1,npol
      IF(icycle.eq.pol(j))THEN
        add=.true.
        EXIT
      END IF
    END DO
    IF(.not.add) CYCLE
    ncycle=ncycle+1
    WRITE(forma,'(I0)') icycle+1
    forma='(I3,3X,'//TRIM(ADJUSTL(forma))//'I3)'    
    WRITE(u,TRIM(ADJUSTL(forma))) icycle,path(1:icycle),0
  END IF
END DO

END SUBROUTINE read_tarjan_rec

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE cycles_organization(nat,ncpath,filename)
IMPLICIT NONE
INTEGER:: i,j,ll,nat,ncpath,l(1)
INTEGER:: path(ncpath,nat),npath(ncpath)
INTEGER:: vec(nat),infty(ncpath)
CHARACTER*100:: filename,string,string2
! Reading
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.cyc')
DO i=1,ncpath
  READ(1,*) npath(i)
  BACKSPACE(UNIT=1)
  READ(1,*) j,path(i,1:npath(i)),infty(i)
END DO
CLOSE(UNIT=1)
! Number of digits for each site
ll=1
DO
  IF(nat/(10**ll).eq.0)THEN
    EXIT
  ELSE
    ll=ll+1
  END IF
END DO
WRITE(string2,'(I0)') ll+1
! Rewriting
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.cyc')
WRITE(1,*) ncpath
DO j=1,nat
  DO i=1,ncpath
    WRITE(string,'(I0)') npath(i)+2
    string='('//TRIM(ADJUSTL(string))//'I'//TRIM(ADJUSTL(string2))//')'
    IF(npath(i).eq.j) WRITE(1,TRIM(ADJUSTL(string))) npath(i),path(i,1:npath(i)),infty(i)
  END DO
END DO
CLOSE(UNIT=1)

END SUBROUTINE cycles_organization

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
