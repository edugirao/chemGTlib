!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE reading_cycles_per_pm(nmatch,ncycle,circuit,ncircuit,filename)
IMPLICIT NONE
INTEGER:: i,j
INTEGER,INTENT(IN):: nmatch,ncycle
INTEGER,INTENT(OUT):: circuit(nmatch,ncycle),ncircuit(nmatch)
CHARACTER*100:: filename
! Reading .cpm
OPEN(UNIT=3,FILE=TRIM(ADJUSTL(filename))//'.cpm')
READ(3,*) i,j
IF((i.eq.0).OR.(j.eq.0))THEN
  CLOSE(UNIT=3)
  RETURN
END IF
DO i=1,nmatch    ! circuit(i,j)=1 if j-th cycle within i-th PM
  READ(3,*) ncircuit(i),circuit(i,:)
END DO
CLOSE(UNIT=3)
END SUBROUTINE reading_cycles_per_pm
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
