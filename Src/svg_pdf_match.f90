!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE svg_pdf_match(nat,m,neigh,nnmax,acc,tol,a1,a2,r,filename,bf)
IMPLICIT NONE
INTEGER:: i,j,l,n_match,nat,nsd(nat)
INTEGER:: nnmax,neigh(nat,nnmax),m(nat,nat),mtry(nat,nat)
REAL(KIND=8):: acc,tol,a1(3),a2(3),r(nat,3)
CHARACTER*100:: filename
CHARACTER*11:: fopt
CHARACTER*1:: bf

OPEN(UNIT=2,FILE=TRIM(ADJUSTL(filename))//'.npm')
READ(2,*) n_match
CLOSE(UNIT=2)
IF(bf.eq.'b')THEN
  fopt='UNFORMATTED'
ELSE IF(bf.eq.'f')THEN
  fopt='FORMATTED'
ELSE
  STOP 'Invalid bf option in tally_counter!'
END IF
OPEN(UNIT=2,FILE=TRIM(ADJUSTL(filename))//'.mns',FORM=TRIM(ADJUSTL(fopt)))
DO i=1,n_match
  mtry=m
  IF(bf.eq.'b')THEN
    READ(2) nsd
  ELSE
    READ(2,*) nsd
  END IF
  DO j=1,nat ! Adding the DBs to the adjacency matrix
    l=neigh(j,nsd(j))
    mtry(j,l)=2  ! Adding DB for atom j
    mtry(l,j)=2  ! Adding DB for atom j
  END DO
  CALL svg_maker_match(nat,mtry,acc,tol,a1,a2,r,i)
  CALL svg2pdf_match(i)
END DO
CLOSE(UNIT=2)

END SUBROUTINE svg_pdf_match

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
