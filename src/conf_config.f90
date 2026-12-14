!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_config
  !--------------------------------------------------------------------------
  !! Build-time configuration: which optional engines were compiled in.
  !! xtb (tblite library, -D__XTB) and UMA (fairchem python, -D__UMA) are
  !! optional; UFF and DFT (PWscf, + Environ if QE has it) are always there.
  !! conf_build.inc is written by install.sh (--with-xtb / --with-uma).
  IMPLICIT NONE
  INCLUDE 'conf_build.inc'
#if defined(__XTB)
  LOGICAL, PARAMETER :: have_xtb = .TRUE.
#else
  LOGICAL, PARAMETER :: have_xtb = .FALSE.
#endif
#if defined(__UMA)
  LOGICAL, PARAMETER :: have_uma = .TRUE.
#else
  LOGICAL, PARAMETER :: have_uma = .FALSE.
#endif
#if defined(__ENVIRON)
  LOGICAL, PARAMETER :: have_environ = .TRUE.
#else
  LOGICAL, PARAMETER :: have_environ = .FALSE.
#endif
CONTAINS
  FUNCTION engines_compiled() RESULT(s)
    CHARACTER(LEN=80) :: s
    s = 'uff, dft'
    IF ( have_environ ) s = TRIM(s)//'(+Environ)'
    IF ( have_xtb ) s = TRIM(s)//', xtb'
    IF ( have_uma ) s = TRIM(s)//', uma'
  END FUNCTION engines_compiled
  LOGICAL FUNCTION engine_compiled( name )
    CHARACTER(LEN=*), INTENT(IN) :: name
    SELECT CASE ( TRIM(name) )
    CASE ( 'xtb' )        ; engine_compiled = have_xtb
    CASE ( 'uma' )        ; engine_compiled = have_uma
    CASE ( 'dft', 'uff', 'none' ) ; engine_compiled = .TRUE.
    CASE DEFAULT          ; engine_compiled = .FALSE.
    END SELECT
  END FUNCTION engine_compiled
END MODULE conf_config
