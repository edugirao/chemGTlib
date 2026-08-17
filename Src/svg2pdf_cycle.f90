!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE svg2pdf_cycle(i)
IMPLICIT NONE
INTEGER:: i
CHARACTER*100:: filename
CALL int_to_char(i,filename)
CALL SYSTEM('gunzip  '//TRIM(ADJUSTL(filename))//'.svg')    
CALL SYSTEM('inkscape '//TRIM(ADJUSTL(filename))//'.svg -o '//TRIM(ADJUSTL(filename))//'.pdf')
CALL SYSTEM('gzip  '//TRIM(ADJUSTL(filename))//'.svg')    

END SUBROUTINE svg2pdf_cycle

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
