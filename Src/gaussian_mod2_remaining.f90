!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE gaussian_mod2_remaining(ne,ncpath,cvecs,ndim)
IMPLICIT NONE
INTEGER:: ne,ncpath,cvecs(ne,ncpath),ndim,neq,i,tmp(ncpath),ipivot
LOGICAL:: found
! Gaussian elimination on the remaining
neq=0 ! Starting the number of independent equations
! Running for each possible pivot
DO ipivot=1,ncpath
  ! Number of independent equations cannot exceed ndim 
  IF(neq.eq.ndim) EXIT
  ! Run over the not-added equations looking for a new independent equation
  found=.false.
  DO i=neq+1,ndim
    ! Found a non-added equation with the desired pivot?  
    IF(cvecs(i,ipivot).eq.1)THEN
      ! Swap positions of the i-th (with desired pivot) and...
      ! ...(neq+1)-th equations within in the system
      tmp=cvecs(neq+1,:)        ! Back-up for (neq+1)-th equation
      cvecs(neq+1,:)=cvecs(i,:) ! Move i-th equation to neq+1 (end) position
      cvecs(i,:)=tmp            ! Move old (neq+1)-th eq. back-up to i-th position 
      ! Warn the program that a new pivot equation was found...
      found=.true.
      ! ...then leave.
      EXIT
    END IF
  END DO
  ! Found no pivot equation, skip to next pivot position
  IF(.not.found) CYCLE
  ! If a pivot equation was found, update the system
  neq=neq+1       ! Update number of equations
  DO i=neq+1,ndim ! Eliminate the pivot from the not-added equations
    IF(cvecs(i,ipivot).eq.1)THEN
      ! Add the pivot equation
      cvecs(i,:)=cvecs(neq,:)+cvecs(i,:)
      ! Apply MOD2
      cvecs(i,:)=MOD(cvecs(i,:),2)
    END IF
  END DO
  ! There is no need to check for zeroed equations since...
  ! ... there was no repeated equations previously.  
  ! Check for repeated equations
  CALL gaussian_mod2_delete_repeated_eqs(ne,ncpath,cvecs,ndim)
END DO
END SUBROUTINE gaussian_mod2_remaining

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

