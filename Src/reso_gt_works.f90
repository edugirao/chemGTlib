!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE reso_gt_works(filename,opt,npol,pol,bf,nat,r,a1,a2,acc,tol)
IMPLICIT NONE
INTEGER:: nat,nnmax,opt(2,2),npol
INTEGER:: pol(npol)
INTEGER,ALLOCATABLE:: m(:,:),nn(:),neigh(:,:),cell(:,:,:)
REAL(KIND=8):: acc,tol,a1(3),a2(3)
REAL(KIND=8):: r(nat,3)
CHARACTER*100:: filename
CHARACTER*1:: bf
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Creating the initial Adjacency Matrix for the auxiliary graph
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Computes adjacency matrix from coordinates/acc/tol and number of neighbors
ALLOCATE(m(nat,nat))   ! Allocating Adjacency Matrix
ALLOCATE(nn(nat))      ! Allocating number of neighbors per atom
CALL adjacency_matrix(nat,m,r,a1,a2,acc,tol,nn,nnmax)
! Computes neighbors from the adjacency matrix
ALLOCATE(neigh(nat,nnmax),cell(nat,nnmax,2)) ! Allocating neighbors information
CALL neighbors_adj(nat,m,neigh,nnmax)
! Computes the unit cell from each neighbor
CALL cellneigh(nat,m,cell,nnmax,r,a1,a2,acc,tol)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Perfect Matching search
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
CALL tally_counter(nat,m,filename,bf)
IF(opt(1,1).eq.1) CALL svg_pdf_match(nat,m,neigh,nnmax,acc,tol,a1,a2,r,filename,bf)
IF(opt(1,2).eq.1) CALL files_dealing_match(filename)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Cycle search
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
CALL scycles_read_tarjan(nat,nn,neigh,cell,nnmax,filename,0,npol,pol)
IF(opt(2,1).eq.1) CALL svg_pdf_cycle(nat,acc,tol,a1,a2,r,filename)
IF(opt(2,2).eq.1) CALL files_dealing_cycle(filename)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Alternating cycles for each perfect matching
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
CALL altcyc_in_pm(nat,m,neigh,nnmax,filename,bf)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Cycle basis for each perfect matching
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! CALL cyclebasis_in_pm(nat,filename)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Maximun independent set of cycles in each pm
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
CALL max_sextets_in_pm(nat,filename)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Writing Chemical Graph Info file
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
CALL chemical_graph_info(nat,filename,bf)
CALL SYSTEM('mkdir '//TRIM(ADJUSTL(filename)))
CALL SYSTEM('mv '//TRIM(ADJUSTL(filename))//'.* '//TRIM(ADJUSTL(filename)))
CALL SYSTEM('cp '//TRIM(ADJUSTL(filename))//'/'//TRIM(ADJUSTL(filename))//'.xyz .')
CALL SYSTEM('cp '//TRIM(ADJUSTL(filename))//'/'//TRIM(ADJUSTL(filename))//'.lat .')
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
DEALLOCATE(m,nn,neigh,cell)

END SUBROUTINE reso_gt_works

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

