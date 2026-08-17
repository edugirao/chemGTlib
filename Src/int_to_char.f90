!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE int_to_char(i,filename)
IMPLICIT NONE
INTEGER:: i
CHARACTER*100:: filename
WRITE(filename,'(I50)') i
IF(i.lt.10) filename='0'//TRIM(ADJUSTL(filename))
IF(i.lt.100) filename='0'//TRIM(ADJUSTL(filename))
IF(i.lt.1000) filename='0'//TRIM(ADJUSTL(filename))
IF(i.lt.10000) filename='0'//TRIM(ADJUSTL(filename))
END SUBROUTINE int_to_char

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
