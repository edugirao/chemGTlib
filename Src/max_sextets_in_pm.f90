!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE max_sextets_in_pm(nat,filename)
IMPLICIT NONE
INTEGER:: i,j,l,nat,imatch,ncirc_pm,u,k,nstypes,maxsextets
INTEGER:: n_match,n_cycle,ndset,nmaxclique
INTEGER,ALLOCATABLE:: path(:,:),npath(:),circuit(:,:),ncircuit(:)
INTEGER,ALLOCATABLE:: mc(:,:),nsextets(:)!,infty(:)
INTEGER,ALLOCATABLE:: id(:),mc_pm(:,:),adj(:,:),vec(:,:),sextets(:,:)
INTEGER,ALLOCATABLE:: stypes(:,:)
CHARACTER*100:: filename
LOGICAL:: new
LOGICAL,ALLOCATABLE:: clique(:)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Reading closed paths
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
CALL reading_n(n_cycle,filename,'.cyc')
ALLOCATE(path(n_cycle,nat),npath(n_cycle))!,infty(n_cycle))
CALL reading_cycles(nat,n_cycle,path,npath,filename)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Getting circuits for each PM configuration
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
CALL reading_n(n_match,filename,'.cpm')
ALLOCATE(circuit(n_match,n_cycle),ncircuit(n_match)) 
CALL reading_cycles_per_pm(n_match,n_cycle,circuit,ncircuit,filename)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Creating the Adjacency Matrix for the Cycles Graph
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
ALLOCATE(mc(n_cycle,n_cycle))
CALL cycles_adjacency(nat,n_cycle,npath,path,mc)
!DEALLOCATE(path,npath)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Size of the "Maximum Indepedent Set" (MIS) for each PM
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
IF(n_cycle.eq.0)THEN
  OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.sxt')
  WRITE(1,'(A12,I0,1X,A20,I0)') '# of PMs -> ',n_match,'Max # of sextets -> ',0
  WRITE(1,'(A,I0,A,I0)') 'PMs with ',n_match,' sextets -> ',0
  CLOSE(UNIT=1)
  RETURN
END IF
ALLOCATE(nsextets(n_match),sextets(n_match,n_cycle))
nsextets=0
DO imatch=1,n_match
  ! Identifying # of circuits in the PM
  ncirc_pm=ncircuit(imatch)
  ! Identifying circuits in the PM
  ALLOCATE(id(ncirc_pm))
  id=0
  l=0
  DO i=1,n_cycle
    IF(circuit(imatch,i).eq.1)THEN
      l=l+1
      id(l)=i
    END IF
  END DO
  ! Adjacency matrix for the reduced-cycle-graph
  ALLOCATE(mc_pm(ncirc_pm,ncirc_pm))
  mc_pm(:,:)=mc(id(:),id(:))
  ! Adjacency matrix for the inverse reduced-cycle-graph
  ALLOCATE(adj(ncirc_pm,ncirc_pm))
  adj=1-mc_pm
  DO i=1,ncirc_pm
    adj(i,i)=0
  END DO
  ! Bron Kerbosch algorithm for finding the maximum clique size
  ALLOCATE(clique(ncirc_pm))
  CALL clique_bron_kerbosch2(ncirc_pm,adj,ndset,clique,nmaxclique,0)
  ! Identifying sextets types in the PM
  IF(ndset.gt.0)THEN
    ALLOCATE(vec(nmaxclique,ndset))      
    ! Reading cycles from the maximal cliques
    OPEN(NEWUNIT=u,FILE='outcliques.dat')
    DO j=1,nmaxclique
      READ(u,*) clique
      l=0
      DO i=1,ncirc_pm
        IF(clique(i)) l=l+1
        IF(clique(i)) vec(j,l)=npath(id(i))
      END DO
    END DO
    CLOSE(UNIT=u)
    ! Putting into lexycographic order
    CALL matrix_lexy_rows(nmaxclique,ndset,vec)
    ! Setting the sextets types as the first lexy-clique
    sextets(imatch,1:ndset)=vec(1,:)
    deallocate(vec)
  END IF
  ! Getting # of sextets in the PM
  nsextets(imatch)=ndset
  DEALLOCATE(id,mc_pm,adj,clique)
END DO
DEALLOCATE(circuit,ncircuit)
! Writing sextets output
maxsextets=MAXVAL(nsextets)
IF(n_match.eq.0) maxsextets=0
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.sxt')
WRITE(1,'(A12,I0,1X,A20,I0)') '# of PMs -> ',n_match,'Max # of sextets -> ',maxsextets
WRITE(*,'(A12,I0,1X,A20,I0)') '# of PMs -> ',n_match,'Max # of sextets -> ',maxsextets
IF((maxsextets.eq.0).AND.(n_match.eq.0)) RETURN
ALLOCATE(stypes(n_match,n_cycle))
DO i=0,maxsextets
  IF(i.eq.0)THEN  
    l=0
    DO j=1,n_match
      IF(nsextets(j).eq.i) l=l+1
    END DO
    WRITE(1,'(A,I0,A,I0)') 'PMs with ',i,' sextets -> ',l
    WRITE(*,'(A,I0,A,I0)') 'PMs with ',i,' sextets -> ',l
  ELSE
    stypes=0
    nstypes=0
    DO j=1,n_match
      IF(nsextets(j).eq.i)THEN
        new=.true.
        DO k=1,nstypes
          IF(SUM((sextets(j,1:i)-stypes(k,1:i))**2).eq.0)THEN
            new=.false.
            EXIT
          END IF
        END DO
        IF(new)THEN
          nstypes=nstypes+1
          stypes(nstypes,1:i)=sextets(j,1:i)
        END IF
      END IF
    END DO    
  
    DO k=1,nstypes
      l=0
      DO j=1,n_match
        IF(nsextets(j).eq.i)THEN
          IF(SUM((stypes(k,1:i)-sextets(j,1:i))**2).eq.0)THEN
            l=l+1
          END IF
        END IF
      END DO
      WRITE(*,'(A,I0,A,I0,1X,A2,*(1X,I0))') 'PMs with ',i,' sextets -> ',l,'->',stypes(k,1:i)
      WRITE(1,'(A,I0,A,I0,1X,A2,*(1X,I0))') 'PMs with ',i,' sextets -> ',l,'->',stypes(k,1:i)
    END DO  
    IF(nstypes.eq.0)THEN
      WRITE(*,'(A,I0,A,I0)') 'PMs with ',i,' sextets -> ',0
      WRITE(1,'(A,I0,A,I0)') 'PMs with ',i,' sextets -> ',0
    END IF
  END IF
END DO
CLOSE(UNIT=1)
END SUBROUTINE max_sextets_in_pm

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE matrix_lexy_rows(n,m,a)
IMPLICIT NONE
INTEGER:: n,m,a(n,m),tmp(m),i,j,k
LOGICAL:: swap
DO i=1,n
  CALL bubblesort(m,a(i,:))
END DO

DO i=n,2,-1
  DO j=1,i-1
    swap=.false.
    DO k=1,m
      IF(a(j,k).eq.a(j+1,k))CYCLE
      IF(a(j,k).gt.a(j+1,k)) swap=.true.
      EXIT
    END DO
    IF(swap)THEN
      tmp=a(j,:)
      a(j,:)=a(j+1,:)
      a(j+1,:)=tmp
    END IF
  END DO
END DO

END SUBROUTINE matrix_lexy_rows

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE bubblesort(n,a)
IMPLICIT NONE
INTEGER:: n,a(n),i,j,l
DO i=n,2,-1
  DO j=1,i-1
    IF(a(j).gt.a(j+1))THEN
      l=a(j)
      a(j)=a(j+1)
      a(j+1)=l
    END IF
  END DO
END DO
END SUBROUTINE bubblesort

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
