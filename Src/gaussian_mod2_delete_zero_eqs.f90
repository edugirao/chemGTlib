!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE gaussian_mod2_delete_zero_eqs(ne,ncpath,cvecs,ndim)
IMPLICIT NONE
INTEGER:: ne,ncpath,cvecs(ne,ncpath),ndim,ilim,i,tmp(ncpath)
! Eliminating full-zero equations
ilim=ndim ! Initial ndim is the limit for the search
! Each cvecs line is interpreted as an equation
! We look for zeroed equations from the last to the first
DO i=ilim,1,-1 ! Run the set of equations backwards
  ! Sum the equation coefficients to catch zeroed equations
  IF(SUM(cvecs(i,:)).eq.0)THEN
    ! Swap i-th (zeroed) and ndim-th equations positions in the system
    tmp=cvecs(ndim,:)        ! Back-up for ndim-th equation
    cvecs(ndim,:)=cvecs(i,:) ! Move zeroed (i) equation to ndim (end) position
    cvecs(i,:)=tmp           ! Move old ndim-th eq. back-up to i-th position 
    ! Reduce ndim by one unit
    ndim=ndim-1    
  END IF
END DO

END SUBROUTINE gaussian_mod2_delete_zero_eqs

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

