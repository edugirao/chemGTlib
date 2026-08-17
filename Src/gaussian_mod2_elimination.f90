!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE gaussian_mod2_elimination(ne,ncpath,cvecs,ndim)
IMPLICIT NONE
INTEGER:: ne,ncpath,cvecs(ne,ncpath),ndim
! Eliminating full-zero equations
CALL gaussian_mod2_delete_zero_eqs(ne,ncpath,cvecs,ndim)
! Eliminating repeated equations
CALL gaussian_mod2_delete_repeated_eqs(ne,ncpath,cvecs,ndim)
! Gaussian elimination on the remaining
CALL gaussian_mod2_remaining(ne,ncpath,cvecs,ndim)
END SUBROUTINE gaussian_mod2_elimination

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

