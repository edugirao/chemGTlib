PROGRAM reso_group_theory_works

IMPLICIT NONE
INTEGER:: i,nat,nnmax,opt(2,2),npol,ios
INTEGER,ALLOCATABLE:: m(:,:),nn(:),neigh(:,:),cell(:,:,:),pol(:)
REAL(KIND=8):: acc,tol,a1(3),a2(3)
REAL(KIND=8),ALLOCATABLE:: r(:,:)
CHARACTER*100:: filename
CHARACTER*1:: bf
! Version from Dec/21/2026
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Identifying input file
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
OPEN(UNIT=1,FILE='in')   ! This is to get the systemlabel
READ(1,*) filename       ! Program will search for systemlabel.xyz and.lat
CLOSE(UNIT=1)
WRITE(*,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
WRITE(*,'(2A)') 'System: ',TRIM(ADJUSTL(filename))
WRITE(*,'(A)') '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
OPEN(UNIT=1,FILE='todo') ! Reads opt
READ(1,*) opt(1,:)       ! opt(i,1)=1 -> makes PM(i=1)/cycle(i=2) .svgs/.pfds
READ(1,*) opt(2,:)       ! opt(i,2)=1 -> moves PM(i=1)/cycle(i=2) to folders
READ(1,*) npol
ALLOCATE(pol(npol))
DO i=1,npol
  READ(1,*) pol(i)
END DO
READ(1,*,IOSTAT=ios) bf
IF(ios.ne.0) bf='b'
CLOSE(UNIT=1)            ! opt(i,3)=1 -> manage files to folders
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Reading Structural Data
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
CALL reading_n(nat,filename,'.xyz')    ! Reading number of atoms (from .xyz)
ALLOCATE(r(nat,3))                     ! Allocating atomic positions
CALL reading_xyz(nat,filename,r,a1,a2) ! Reading other inputs (from .xyz/.lat)
CALL reading_lig(acc,tol)              ! Reads from sdalg.inf (if exist)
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
! CALL SYSTEM('mv '//TRIM(ADJUSTL(filename))//'.cgi '//TRIM(ADJUSTL(filename)))
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
DEALLOCATE(r,m,nn,neigh,cell)
END PROGRAM reso_group_theory_works

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!



!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


