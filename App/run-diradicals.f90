PROGRAM run_diradicals
IMPLICIT NONE
INTEGER:: nat,i,i1,i2,nnmax,l,n_match,opt(2,2),npol,ios
INTEGER,ALLOCATABLE:: nn(:),pol(:)!,neigh(:,:),ncell(:,:)
REAL(KIND=8):: a1(3),a2(3),acc,tol
REAL(KIND=8),ALLOCATABLE:: r(:,:),r1(:,:)
CHARACTER*100:: filename,string,filename0
CHARACTER*1:: bf
LOGICAL:: makediracidal
! Reading of the parent information
OPEN(UNIT=1,FILE='in')   ! This is to get the systemlabel
READ(1,*) filename0       ! Program will search for systemlabel.xyz and.lat
CLOSE(UNIT=1)
OPEN(UNIT=1,FILE='todo') ! Reads opt
READ(1,*) opt(1,:)       ! opt(i,1)=1 -> makes PM(i=1)/cycle(i=2) .svgs/.pfds
READ(1,*) opt(2,:)       ! opt(i,2)=1 -> moves PM(i=1)/cycle(i=2) to folders
READ(1,*) npol
ALLOCATE(pol(npol))
DO i=1,npol
  READ(1,*) pol(i)
END DO
READ(1,*,IOSTAT=ios) bf
IF(ios.ne.0) bf='b'
CLOSE(UNIT=1)
CALL reading_n(nat,filename0,'.xyz')
ALLOCATE(r(nat,3),r1(nat-2,3),nn(nat-2))
CALL reading_xyz(nat,filename0,r,a1,a2)
CALL reading_lig(acc,tol)              ! Reads from sdalg.inf (if exist)
! Running diradicals formation
DO i1=1,nat
  DO i2=i1+1,nat
    ! Diradical coordinates
    r1=0.0D0
    l=0
    DO i=1,nat
      IF(i.eq.i1) CYCLE
      IF(i.eq.i2) CYCLE
      l=l+1
      r1(l,:)=r(i,:)
    END DO
    ! Checking if there are isolated atoms -> task not performed
    CALL neighbors_r_nn(nat-2,r1,a1,a2,acc,tol,nn,nnmax)
    makediracidal=.true.
    DO i=1,nat-2
      IF(nn(i).eq.0) makediracidal=.false.
    END DO
    IF(.not.makediracidal) CYCLE
    ! Diradical filename
    WRITE(string,'(I2)') i1
    IF(i1.lt.10) string='0'//TRIM(ADJUSTL(string))
    filename=TRIM(ADJUSTL(filename0))//'-diradical-'//TRIM(ADJUSTL(string))
    WRITE(string,'(I2)') i2
    IF(i2.lt.10) string='0'//TRIM(ADJUSTL(string))
    filename=TRIM(ADJUSTL(filename))//'-'//TRIM(ADJUSTL(string))
    ! Writing diradical xyz
    OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.xyz')
    WRITE(1,*) nat-2
    WRITE(1,*)
    DO i=1,nat
      IF(i.eq.i1) CYCLE
      IF(i.eq.i2) CYCLE
      WRITE(1,*) 'C',r(i,:)
    END DO
    WRITE(1,*)
    CLOSE(UNIT=1)
    ! in file
    OPEN(UNIT=1,FILE='in')
    WRITE(1,*) TRIM(ADJUSTL(filename))
    WRITE(1,*)
    CLOSE(UNIT=1)
    ! Creating .lat file
    CALL SYSTEM('cp '//TRIM(ADJUSTL(filename0))//'.lat '//TRIM(ADJUSTL(filename))//'.lat')
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Reso Graph Theory Works
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    WRITE(*,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    WRITE(*,'(2A)') 'System: ',TRIM(ADJUSTL(filename))
    WRITE(*,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'        
    CALL reso_gt_works(filename,opt,npol,pol,bf,nat-2,r1,a1,a2,acc,tol)
    ! Eliminating files if n_match=0
    OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'/'//TRIM(ADJUSTL(filename))//'.npm')
    READ(1,*) n_match
    CLOSE(UNIT=1)
    IF(n_match.eq.0)THEN
      CALL SYSTEM('rm -r '//TRIM(ADJUSTL(filename))//'/')
      CYCLE
    END IF
  END DO
END DO  




END PROGRAM run_diradicals


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
