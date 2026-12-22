PROGRAM reso_graph_theory_works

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
! Reso Graph Theory Works
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
CALL reso_gt_works(filename,opt,npol,pol,bf,nat,r,a1,a2,acc,tol)

DEALLOCATE(r)
END PROGRAM reso_graph_theory_works

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
