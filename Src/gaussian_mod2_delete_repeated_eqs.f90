!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE gaussian_mod2_delete_repeated_eqs(ne,ncpath,cvecs,ndim)
IMPLICIT NONE
INTEGER:: ne,ncpath,cvecs(ne,ncpath),ndim,ilim,i,j!,tmp(ncpath)
! Eliminating repeated equations
ilim=ndim ! Initial ndim is the limit for the search
! Each cvecs line is interpreted as an equation
! We look for repeated equations from the last to the first
DO i=ilim,1,-1 ! i is always less-or-equal to ndim
  DO j=1,i-1 ! We compare each equation with the previous ones
    ! Got a repeated equation?
    IF(SUM((cvecs(i,:)-cvecs(j,:))**2).eq.0)THEN
      ! Replace i-th (repeated) with the ndim-th equation
      cvecs(i,:)=cvecs(ndim,:)
      ! Turn the old i-th (now in ndim-th position) into zeroed equation
      cvecs(ndim,:)=0
      ! Reduce ndim by one unit
      ndim=ndim-1
      ! Exit j-loop
      EXIT
    END IF
  END DO
END DO
END SUBROUTINE gaussian_mod2_delete_repeated_eqs

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

