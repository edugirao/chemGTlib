!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE svg_maker_match(nat,m,acc,tol,a1,a2,r,iconfig)

IMPLICIT NONE
INTEGER:: nat,i,j,i1,i2,j1,j2,iconfig,l
INTEGER:: m(nat,nat),frame1,frame2
REAL(KIND=8):: acc,tol,a1(3),a2(3),v(3),u(3),dist,v1(3),v2(3),v3(3)
REAL(KIND=8):: r(nat,3),l1,l2,alpha,pi,side,factor
CHARACTER*100:: filename
LOGICAL:: same_l,h_angle,to_do
! Defining filename and opening it
CALL int_to_char(iconfig,filename)
OPEN(UNIT=1,FILE=TRIM(ADJUSTL(filename))//'.svg')
! Defining viewbox
write(1,*) '<svg viewBox="-500.0 -500.0 1000.0 1000.0">'
! Parameters to identify lattice type
l1=DSQRT(SUM(a1**2)) ! Lattice parameters
l2=DSQRT(SUM(a2**2)) ! Lattice parameters
pi=DACOS(-1.0D0)
alpha=DACOS(SUM(a1*a2)/(l1*l2))
alpha=alpha*180.0D0/pi ! a1-to-a2 angle
! Rescaling factor to fit the viewbox
side=20.0D0
factor=998.0/side
! Writting lattice cell in red
same_l=ABS(l1-l2).lt.1.0D-5
h_angle=(ABS(alpha-60.0D0).lt.1.0D-2).OR.(ABS(alpha-120.0D0).lt.1.0D-2)
IF(same_l.and.h_angle)THEN
  ! Hexagonal lattice
  write(1,*) '<polyline points="'
  v=factor*( 1.0D0*a1+1.0D0*a2)/3.0D0
  write(1,*) v(1),',',v(2)
  v=factor*( 2.0D0*a1-1.0D0*a2)/3.0D0
  write(1,*) v(1),',',v(2)
  v=factor*( 1.0D0*a1-2.0D0*a2)/3.0D0
  write(1,*) v(1),',',v(2)
  v=factor*(-1.0D0*a1-1.0D0*a2)/3.0D0
  write(1,*) v(1),',',v(2)
  v=factor*(-2.0D0*a1+1.0D0*a2)/3.0D0
  write(1,*) v(1),',',v(2)
  v=factor*(-1.0D0*a1+2.0D0*a2)/3.0D0
  write(1,*) v(1),',',v(2)    
  v=factor*( 1.0D0*a1+1.0D0*a2)/3.0D0
  write(1,*) v(1),',',v(2)        
  write(1,*) '" style="stroke:red;stroke-width:6.0" fill="none" />'      
ELSE
  ! Tetragonal and other lattices (rectangular-centered-oblique)
  write(1,*) '<polyline points="'
  v=factor*(-0.5D0*a1-0.5D0*a2)
  write(1,*) v(1),',',v(2)
  v=factor*( 0.5D0*a1-0.5D0*a2)
  write(1,*) v(1),',',v(2)
  v=factor*( 0.5D0*a1+0.5D0*a2)
  write(1,*) v(1),',',v(2)
  v=factor*(-0.5D0*a1+0.5D0*a2)
  write(1,*) v(1),',',v(2)
  v=factor*(-0.5D0*a1-0.5D0*a2)
  write(1,*) v(1),',',v(2)
  v=factor*( 0.5D0*a1-0.5D0*a2)
  write(1,*) v(1),',',v(2)    
  write(1,*) '" style="stroke:red;stroke-width:6.0" fill="none" />'      
END IF
WRITE(1,*)

! Drawing Kekulé
DO i=1,nat  ! i site 
DO i1=-3,3  ! Spanning lattice cells for i
DO i2=-3,3  ! Spanning lattice cells for i
  DO j=1,nat ! j site
  IF(m(i,j).eq.0)CYCLE ! Fast skip when no connection
  DO j1=-1,1  ! Spanning lattice cells for j
  DO j2=-1,1  ! Spanning lattice cells for j
    ! Checking bond distance to avoid atoms from different cell images
    v=r(i,:)+i1*a1+i2*a2-r(j,:)-(i1+j1)*a1-(i2+j2)*a2
    dist=DSQRT(SUM(v**2))
    IF(ABS(dist-acc).gt.tol) CYCLE
    IF(m(i,j).eq.2)THEN ! Making double bond
      ! Double bond lateral displacement
      u(1)=v(2)
      u(2)=-v(1)
      u(3)=v(3)     
      u=0.1D0*u/DSQRT(SUM(u*u))      
      ! i site vector - first bond
      v1=r(i,:)+i1*a1+i2*a2+u
      ! j site vector - first bond
      v2=r(j,:)+(i1+j1)*a1+(i2+j2)*a2+u
      ! Checking corrections at the viewbox edges
      CALL viewbox_check(v1,v2,side,to_do)
      IF(.not.to_do) CYCLE      
      ! Rescaling edge endpoints
      v1=v1*factor
      v2=v2*factor
      ! Writting edge
      write(1,*) '<line x1="',v1(1),'" y1="',v1(2),'" x2="',v2(1),'" y2="',v2(2),'" style="stroke:black;stroke-width:3.6" />'          
      ! i site vector - second bond
      v1=r(i,:)+i1*a1+i2*a2-u
      ! j site vector - second bond     
      v2=r(j,:)+(i1+j1)*a1+(i2+j2)*a2-u
      ! Checking corrections at the viewbox edges
      CALL viewbox_check(v1,v2,side,to_do)      
      ! Rescaling edge endpoints
      v1=v1*factor
      v2=v2*factor   
      ! Writting edge
      write(1,*) '<line x1="',v1(1),'" y1="',v1(2),'" x2="',v2(1),'" y2="',v2(2),'" style="stroke:black;stroke-width:3.6" />'          
    ELSE IF(m(i,j).eq.1)THEN
      ! i site vector - single bond
      v1=r(i,:)+i1*a1+i2*a2
      ! j site vector - single bond      
      v2=r(j,:)+(i1+j1)*a1+(i2+j2)*a2
      ! Checking corrections at the viewbox edges
      CALL viewbox_check(v1,v2,side,to_do)      
      ! Rescaling edge endpoints
      v1=v1*factor
      v2=v2*factor   
      ! Writting edge
      write(1,*) '<line x1="',v1(1),'" y1="',v1(2),'" x2="',v2(1),'" y2="',v2(2),'" style="stroke:black;stroke-width:3.6" />'              
    END IF
  END DO  
  END DO
  END DO
END DO
END DO
END DO
write(1,*) '<polyline points="'
write(1,*) 498.0,',',498.0
write(1,*) -498.0,',',498.0
write(1,*) -498.0,',',-498.0
write(1,*) 498.0,',',-498.0
write(1,*) 498.0,',',498.0
write(1,*) '" style="stroke:black;stroke-width:4.0" fill="none" />'      
write(1,*) ' </svg>'
CLOSE(UNIT=1)    
CALL SYSTEM('gzip  '//TRIM(ADJUSTL(filename))//'.svg')    
END SUBROUTINE svg_maker_match

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
