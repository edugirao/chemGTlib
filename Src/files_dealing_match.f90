!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE files_dealing_match(filename)

IMPLICIT NONE
CHARACTER*100:: filename
CALL SYSTEM('mkdir '//TRIM(ADJUSTL(filename)))
CALL SYSTEM('mkdir '//TRIM(ADJUSTL(filename))//'/match')
CALL SYSTEM('pdftk *pdf cat output all_match.pdf')
CALL SYSTEM('mv *.pdf '//TRIM(ADJUSTL(filename))//'/match/')
CALL SYSTEM('mv *.svg.gz '//TRIM(ADJUSTL(filename))//'/match/')
CALL SYSTEM('cp '//TRIM(ADJUSTL(filename))//'.* '//TRIM(ADJUSTL(filename)))

END SUBROUTINE files_dealing_match

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

