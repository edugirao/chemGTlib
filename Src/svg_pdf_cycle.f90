!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE svg_pdf_cycle(nat,acc,tol,a1,a2,r,filename)
IMPLICIT NONE
INTEGER:: i,l,nat,ncpath,vec(nat+1)
REAL(KIND=8):: a1(3),a2(3),r(nat,3),acc,tol
CHARACTER*100:: filename
OPEN(UNIT=2,FILE=TRIM(ADJUSTL(filename))//'.cyc')
READ(2,*) ncpath
DO i=1,ncpath
  READ(2,*) l
  BACKSPACE(UNIT=2)
  READ(2,*) vec(1:l+1)
  CALL svg_maker_cycle(nat,acc,tol,a1,a2,r,vec,i)
  CALL svg2pdf_cycle(i)
END DO
CLOSE(UNIT=2)
END SUBROUTINE svg_pdf_cycle

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
