!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE adjacency_eig(filename,nat,m)

IMPLICIT NONE
INTEGER:: i,nat,m(nat,nat),INFO,LWORK,nullity
REAL(KIND=8):: eigval(nat),eigvec(nat,nat)
REAL(KIND=8),ALLOCATABLE:: WORK(:)
CHARACTER*100::filename,formato

! Diagonalizing the adjacency matrix 
ALLOCATE(WORK(1))
eigvec=m ! Double precision copy of the adjacency matrix
CALL DSYEV('V','U',nat,eigvec,nat,eigval,WORK,-1,INFO)
IF(INFO.ne.0) STOP 'aaa'
LWORK=NINT(WORK(1))
DEALLOCATE(WORK)
ALLOCATE(WORK(LWORK))
CALL DSYEV('V','U',nat,eigvec,nat,eigval,WORK,LWORK,INFO )
IF(INFO.ne.0) STOP 'aaa'
! Writing eigenproblem information
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.eig')
WRITE(1,*) 'Adjacency Matrix Eigenvalues'
DO i=1,nat
  WRITE(1,*) eigval(i)  
END DO
WRITE(1,*) 'Adjacency Matrix Eigenvectors'
WRITE(formato,'(I5)') nat
formato='('//TRIM(ADJUSTL(formato))//'F11.7)'
DO i=1,nat
  WRITE(1,TRIM(ADJUSTL(formato))) eigvec(i,:)  
END DO
! Nullity
nullity=0
DO i=1,nat
  IF(ABS(eigval(i)).lt.1.0D-6) nullity=nullity+1
END DO
WRITE(1,'(A,I0)') 'Graph Nullity ',nullity
WRITE(*,'(A,I0)') 'Nullity = ',nullity
WRITE(1,*)
CLOSE(UNIT=1)
END SUBROUTINE adjacency_eig

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
