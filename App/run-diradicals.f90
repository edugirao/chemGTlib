PROGRAM run_diradicals
IMPLICIT NONE
INTEGER:: nat,i,i1,i2,nnmax,l,n_match
INTEGER,ALLOCATABLE:: nn(:)!,neigh(:,:),ncell(:,:)
REAL(KIND=8):: a1(3),a2(3),acc,tol
REAL(KIND=8),ALLOCATABLE:: r(:,:),r1(:,:)
CHARACTER*100:: filename,string,filename0
LOGICAL:: makediracidal
OPEN(UNIT=1,FILE='in')   ! This is to get the systemlabel
READ(1,*) filename0       ! Program will search for systemlabel.xyz and.lat
CLOSE(UNIT=1)
CALL reading_n(nat,filename0,'.xyz')
ALLOCATE(r(nat,3),r1(nat-2,3),nn(nat-2))
CALL reading_xyz(nat,filename0,r,a1,a2)
acc=1.42D0
tol=0.2D0
DO i1=1,nat
  DO i2=i1+1,nat
    r1=0.0D0
    l=0
    DO i=1,nat
      IF(i.eq.i1) CYCLE
      IF(i.eq.i2) CYCLE
      l=l+1
      r1(l,:)=r(i,:)
    END DO
    CALL neighbors_r_nn(nat-2,r1,a1,a2,acc,tol,nn,nnmax)
    makediracidal=.true.
    DO i=1,nat-2
      IF(nn(i).eq.0) makediracidal=.false.
    END DO
    IF(.not.makediracidal) CYCLE
    WRITE(string,'(I2)') i1
    IF(i1.lt.10) string='0'//TRIM(ADJUSTL(string))
    filename=TRIM(ADJUSTL(filename0))//'-diradical-'//TRIM(ADJUSTL(string))
    WRITE(string,'(I2)') i2
    IF(i2.lt.10) string='0'//TRIM(ADJUSTL(string))
    filename=TRIM(ADJUSTL(filename))//'-'//TRIM(ADJUSTL(string))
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
    OPEN(UNIT=1,FILE='in')
    WRITE(1,*) TRIM(ADJUSTL(filename))
    WRITE(1,*)
    CLOSE(UNIT=1)
    
    
    
    CALL SYSTEM('cp '//TRIM(ADJUSTL(filename0))//'.lat '//TRIM(ADJUSTL(filename))//'.lat')
    CALL SYSTEM('resogtw')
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
