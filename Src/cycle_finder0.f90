!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE cycle_finder0(nat,m,nn,neigh,cell,nnmax,filename,iR,npol,pol)
IMPLICIT NONE
INTEGER:: i,j,l(1),n,path(nat),ncpath,vec(nat),infty,iR,npol
INTEGER:: nat,m(nat,nat),nn(nat),nnmax,neigh(nat,nnmax),pol(npol)
INTEGER:: inext,ipos,trial,cell(nat,nnmax,2),Rvec(nat,2),Rall(2)
INTEGER,ALLOCATABLE:: mpath(:,:),npath(:),bit(:)
CHARACTER*100:: filename
LOGICAL:: ok,iout,add

OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.cyc')
ncpath=0 ! Initializing counter of closed paths
DO i=1,nat
  ! Looking for paths containing atom i - at most nat-(i-1) elements
  path(1)=i ! i is the first path element
  inext=2   ! Position of the next element in the path  
  ALLOCATE(bit(nat-i+1)) ! Initializing bit structure  
  bit=1                  ! with all bits equal to one
  Rvec=0    ! Initializing Bravais lattice displacements
  iloop: DO
    ! Candidate for next element of the path ! bit(inext-1)-th neigh
    trial=neigh(path(inext-1),bit(inext-1))  ! of path(inext-1) atom
    ! Testing if candidate is ok
    ok=.true.
    IF(trial.lt.i)THEN
      ok=.false. ! Paths with j<i already accounted 
    ELSE  
      DO j=1,inext-1
        IF(trial.eq.path(j))THEN ! Cheking repeated atom in the path
          ok=.false.
          EXIT
        END IF
      END DO
    END IF
    ! Adding to path if ok
    IF(ok)THEN
      Rvec(inext-1,:)=cell(path(inext-1),bit(inext-1),:)    
      path(inext)=trial
      inext=inext+1
      CYCLE
    END IF
    ! Check for closed path
    IF((trial.eq.i).AND.(inext.gt.3))THEN ! Back to i with path > 3
      Rvec(inext-1,:)=cell(path(inext-1),bit(inext-1),:)
      Rall(1)=SUM(Rvec(1:inext-1,1))
      Rall(2)=SUM(Rvec(1:inext-1,2))
      IF(SUM(Rall**2).eq.0)THEN ! Cheking zero Bravais for cycle
        infty=0
      ELSE
        infty=1
      END IF
      add=.false.
      DO n=1,npol
        IF(inext-1.eq.pol(n)) add=.true.
      END DO
      IF((iR.eq.0).AND.(infty.eq.1)) add=.false.
      IF(add)THEN
        ncpath=ncpath+1
        WRITE(1,*) inext-1,path(1:inext-1),infty
      END IF
    END IF
    ! If not ok or closed path, update bit structure
    DO j=inext-1,1,-1
      bit(j)=bit(j)+1
      IF(bit(j).gt.nn(path(j)))THEN
        ! Reseting digit
        bit(j)=1
        path(j)=0
        Rvec(j,:)=0
        ! Cheking if finish looking paths over i
        IF(j.eq.1) EXIT iloop        
      ELSE
        ipos=j+1
        EXIT
      END IF
    END DO
    inext=ipos
  END DO iloop
  DEALLOCATE(bit)
END DO
CLOSE(UNIT=1)
! Removing repeated and odd-membered cycles
CALL cleaning_cycles0(nat,ncpath,filename)

END SUBROUTINE cycle_finder0

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE cleaning_cycles0(nat,ncpath,filename)
IMPLICIT NONE
INTEGER:: i,j,ll,n,nat,ncpath,l(1)
INTEGER:: mpath(ncpath,nat),npath(ncpath)
INTEGER:: vec(nat),infty(ncpath)
CHARACTER*100:: filename,string,string2

OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.cyc')
DO i=1,ncpath
  READ(1,*) npath(i)
  BACKSPACE(UNIT=1)
  READ(1,*) j,mpath(i,1:npath(i)),infty(i)
END DO
CLOSE(UNIT=1)

n=0 
DO i=1,ncpath
  l=MINLOC(mpath(i,1:npath(i)))
  vec=0
  DO j=l(1),npath(i)
    vec(1+j-l(1))=mpath(i,j)
  END DO
  DO j=1,l(1)-1
    vec(1+npath(i)-l(1)+j)=mpath(i,j)
  END DO
  IF(vec(npath(i)).lt.vec(2))THEN
    mpath(i,1)=vec(1)  
    DO j=2,npath(i)
      mpath(i,j)=vec(npath(i)-j+2)  
    END DO
  ELSE
    mpath(i,:)=vec  
  END IF
  DO j=1,i-1
    IF(npath(i).eq.npath(j))THEN
      IF(SUM((mpath(i,1:npath(i))-mpath(j,1:npath(i)))**2).eq.0)THEN
        npath(i)=0
        mpath(i,:)=0
        EXIT
      END IF
    END IF
  END DO  
  IF(MOD(npath(i),2).eq.1) mpath(i,:)=0
  IF(MOD(npath(i),2).eq.1) npath(i)=0
  IF(npath(i).eq.0) n=n+1  
END DO
ll=1
DO
  IF(nat/(10**ll).eq.0)THEN
    EXIT
  ELSE
    ll=ll+1
  END IF
END DO
WRITE(string2,'(I0)') ll+1
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.cyc')
WRITE(1,*) ncpath-n
DO j=1,nat
  DO i=1,ncpath
    WRITE(string,'(I0)') npath(i)+2
    string='('//TRIM(ADJUSTL(string))//'I'//TRIM(ADJUSTL(string2))//')'
    IF(npath(i).eq.j) WRITE(1,TRIM(ADJUSTL(string))) npath(i),mpath(i,1:npath(i)),infty(i)
  END DO
END DO
! DO i=1,ncpath
!   IF(npath(i).ne.0) WRITE(1,*) npath(i),mpath(i,1:npath(i))
! END DO
CLOSE(UNIT=1)
ncpath=ncpath-n

END SUBROUTINE cleaning_cycles0

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
