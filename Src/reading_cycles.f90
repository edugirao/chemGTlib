!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE reading_cycles(nat,ncycle,path,npath,filename)
IMPLICIT NONE
INTEGER:: i,j
INTEGER,INTENT(IN):: ncycle,nat
INTEGER,INTENT(OUT):: path(ncycle,nat),npath(ncycle)
CHARACTER*100:: filename
! Reading .cyc
OPEN(UNIT=2,FILE=TRIM(ADJUSTL(filename))//'.cyc')
READ(2,*) j
DO i=1,ncycle
  READ(2,*) npath(i)
  BACKSPACE(UNIT=2)
  READ(2,*) j,path(i,1:npath(i))!,infty(i)
END DO
CLOSE(UNIT=2)
END SUBROUTINE reading_cycles

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
