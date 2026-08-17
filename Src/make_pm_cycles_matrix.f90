!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE make_pm_cycles_matrix(n_match,n_cycle,circuit,j,ne,cmat,n_cycle_pm,cmat_tmp,id)
IMPLICIT NONE
INTEGER:: n_match,n_cycle,ne,n_cycle_pm,i,j,l
INTEGER:: circuit(n_match,n_cycle),cmat(ne,n_cycle)
INTEGER:: cmat_tmp(ne,n_cycle_pm),id(n_match,n_cycle)
l=0
DO i=1,n_cycle
  IF(circuit(j,i).eq.1)THEN
    l=l+1
    cmat_tmp(:,l)=cmat(:,i)
    id(j,l)=i
  END IF
END DO
END SUBROUTINE make_pm_cycles_matrix

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
