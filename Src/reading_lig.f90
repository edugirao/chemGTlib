!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE reading_lig(acc,tol)
IMPLICIT NONE
REAL(KIND=8):: acc,tol
LOGICAL:: sda_inf
! Reading other input info and output options 
INQUIRE(FILE='sdalg.inf',EXIST=sda_inf)
IF(sda_inf)THEN
  OPEN(UNIT=1,FILE='sdalg.inf')
  READ(1,*) acc   ! Reading carbon-carbon distance
  READ(1,*) tol   ! Reading tolerance for bond distance
  CLOSE(UNIT=1)
ELSE
  acc=1.42D0
  tol=0.2D0
  WRITE(*,'(A)') 'sdalg.inf file not found - using default values'
  WRITE(*,'(A)') 'acc=1.42D0 / tol=0.2D0'
END IF
END SUBROUTINE reading_lig

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
