!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE reading_n(n,filename,extension)
IMPLICIT NONE
INTEGER:: n
CHARACTER*100:: filename
CHARACTER(LEN=*):: extension

! Reading number of atoms
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//TRIM(ADJUSTL(extension)))
READ(1,*) n
CLOSE(UNIT=1)
END SUBROUTINE reading_n

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
