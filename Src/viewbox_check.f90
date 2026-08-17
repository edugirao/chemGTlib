!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE viewbox_check(v1,v2,side,to_do)

IMPLICIT NONE
INTEGER:: l,frame1,frame2
REAL(KIND=8):: side,v1(3),v2(3),v3(3)
LOGICAL:: to_do
to_do=.true.
! Checking if i site is within viewbox
frame1=1
IF((ABS(v1(1)).gt.side/2).OR.(ABS(v1(2)).gt.side/2)) frame1=0
! Checking if j site is within viewbox
frame2=1
IF((ABS(v2(1)).gt.side/2).OR.(ABS(v2(2)).gt.side/2)) frame2=0      
! Drawing nothing if both i and j outside viewbox
IF((frame1.eq.0).AND.(frame2.eq.0)) to_do=.false.
! Drawing i-to-intermediate if j outside viewbox
IF((frame1.eq.1).AND.(frame2.eq.0))THEN
  DO l=1,1000
    v3=v1+(v2-v1)*l/1000.0
    IF((ABS(v3(1)).gt.side/2.0).OR.(ABS(v3(2)).gt.side/2.0))THEN
      v2=v1+(v2-v1)*(l-1)/1000.0
      EXIT
    END IF
  END DO      
END IF
! Drawing j-to-intermediate if i outside viewbox
IF((frame1.eq.0).AND.(frame2.eq.1))THEN
  DO l=1,1000
    v3=v2+(v1-v2)*l/1000.0
    IF((ABS(v3(1)).gt.side/2.0).OR.(ABS(v3(2)).gt.side/2.0))THEN
      v1=v2+(v1-v2)*(l-1)/1000.0
      EXIT
    END IF
  END DO      
END IF    
END SUBROUTINE viewbox_check

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
