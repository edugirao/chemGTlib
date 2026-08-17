!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE reading_xyz(nat,filename,r,a1,a2)
IMPLICIT NONE
INTEGER:: nat,i
REAL(KIND=8):: r(nat,3),acc,tol,a1(3),a2(3)
CHARACTER*100:: filename
CHARACTER*1:: atom
! Reading xyz
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.xyz')
READ(1,*)
READ(1,*) 
DO i=1,nat
  READ(1,*) atom,r(i,:) ! Reading atomic positions
END DO
CLOSE(UNIT=1)
! Reading lattice vectors
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.lat')
READ(1,*) a1  ! Reading lattice vector 1
READ(1,*) a2  ! Reading lattice vector 1
CLOSE(UNIT=1)
END SUBROUTINE reading_xyz

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
