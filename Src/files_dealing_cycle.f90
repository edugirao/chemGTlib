!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE files_dealing_cycle(filename)

IMPLICIT NONE
CHARACTER*100:: filename
CALL SYSTEM('mkdir '//TRIM(ADJUSTL(filename)))
CALL SYSTEM('mkdir '//TRIM(ADJUSTL(filename))//'/cycle')
CALL SYSTEM('pdftk *pdf cat output all_cycles.pdf')
CALL SYSTEM('mv *.pdf '//TRIM(ADJUSTL(filename))//'/cycle/')
CALL SYSTEM('mv *.svg.gz '//TRIM(ADJUSTL(filename))//'/cycle/')
CALL SYSTEM('cp '//TRIM(ADJUSTL(filename))//'.* '//TRIM(ADJUSTL(filename)))

END SUBROUTINE files_dealing_cycle

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
