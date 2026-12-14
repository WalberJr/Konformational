!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_uma
  !--------------------------------------------------------------------------
  !! UMA (Meta FAIR chemistry universal model for atoms) engine.
  !! A persistent python process (tools/uma_server.py, fairchem-core >= 2)
  !! loads the model once; requests/answers travel through two named pipes
  !! (FIFOs) as plain text. Only the I/O rank talks to the server.
  !! Energies in eV, forces in eV/A.
  !
  USE kinds, ONLY : DP
  IMPLICIT NONE
  PRIVATE
  !
  LOGICAL :: started = .FALSE.
  INTEGER :: u_to = -1, u_from = -1
  CHARACTER(LEN=512) :: fifo_to, fifo_from
  !
  PUBLIC :: uma_start, uma_compute, uma_stop
  !
CONTAINS
#if defined(__UMA)
  !
  !--------------------------------------------------------------------------
  SUBROUTINE uma_start( python, script, model, task, device, workdir, prefix )
    !------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: python, script, model, task, device, workdir, prefix
    CHARACTER(LEN=2048) :: cmd
    CHARACTER(LEN=64) :: line
    INTEGER :: ios, stat
    LOGICAL :: exst
    !
    IF ( started ) RETURN
    INQUIRE( FILE=TRIM(script), EXIST=exst )
    IF ( .NOT. exst ) CALL errore( 'uma_start', 'UMA server script not found: '//TRIM(script)// &
         ' (set uma_server or CONF_ROOT)', 1 )
    fifo_to   = TRIM(workdir)//'/'//TRIM(prefix)//'.uma_in.fifo'
    fifo_from = TRIM(workdir)//'/'//TRIM(prefix)//'.uma_out.fifo'
    CALL execute_command_line( 'rm -f '//TRIM(fifo_to)//' '//TRIM(fifo_from)//' && mkfifo '// &
         TRIM(fifo_to)//' '//TRIM(fifo_from), EXITSTAT=stat )
    IF ( stat /= 0 ) CALL errore( 'uma_start', 'mkfifo failed', 1 )
    cmd = TRIM(python)//' -u '//TRIM(script)//' --model '//TRIM(model)//' --task '//TRIM(task)// &
          ' --device '//TRIM(device)//' --input '//TRIM(fifo_to)//' --output '//TRIM(fifo_from)// &
          ' > '//TRIM(workdir)//'/'//TRIM(prefix)//'.uma_server.log 2>&1 &'
    CALL execute_command_line( TRIM(cmd), EXITSTAT=stat )
    IF ( stat /= 0 ) CALL errore( 'uma_start', 'cannot launch '//TRIM(cmd), 1 )
    ! open order must match the server: request pipe first, then answer pipe
    OPEN( NEWUNIT=u_to, FILE=TRIM(fifo_to), ACTION='write', FORM='formatted', &
          IOSTAT=ios )
    IF ( ios /= 0 ) CALL errore( 'uma_start', 'cannot open '//TRIM(fifo_to), 1 )
    OPEN( NEWUNIT=u_from, FILE=TRIM(fifo_from), ACTION='read', FORM='formatted', &
          IOSTAT=ios )
    IF ( ios /= 0 ) CALL errore( 'uma_start', 'cannot open '//TRIM(fifo_from), 1 )
    READ( u_from, '(A)', IOSTAT=ios ) line
    IF ( ios /= 0 .OR. line(1:5) /= 'READY' ) CALL errore( 'uma_start', &
         'UMA server did not start, see '//TRIM(prefix)//'.uma_server.log', 1 )
    started = .TRUE.
  END SUBROUTINE uma_start
  !
  !--------------------------------------------------------------------------
  SUBROUTINE uma_compute( nat, z, pos, cell, pbc, charge, spin, energy, forces, ok )
    !------------------------------------------------------------------------
    INTEGER,  INTENT(IN)  :: nat, z(nat), spin
    REAL(DP), INTENT(IN)  :: pos(3,nat), cell(3,3), charge
    LOGICAL,  INTENT(IN)  :: pbc(3)
    REAL(DP), INTENT(OUT) :: energy, forces(3,nat)
    LOGICAL,  INTENT(OUT) :: ok
    CHARACTER(LEN=64) :: tag
    INTEGER :: ia, ios, nr
    !
    ok = .FALSE. ; energy = 0.0_DP ; forces = 0.0_DP
    IF ( .NOT. started ) CALL errore( 'uma_compute', 'server not started', 1 )
    WRITE( u_to, '(A,1X,I0,1X,3L2,1X,F8.3,1X,I0)' ) 'CALC', nat, pbc, charge, spin
    WRITE( u_to, '(3ES24.15)' ) cell
    DO ia = 1, nat
       WRITE( u_to, '(I4,3ES24.15)' ) z(ia), pos(:,ia)
    END DO
    FLUSH( u_to )
    READ( u_from, *, IOSTAT=ios ) tag, energy, nr
    IF ( ios /= 0 ) RETURN
    IF ( TRIM(tag) /= 'OK' .OR. nr /= nat ) RETURN
    DO ia = 1, nat
       READ( u_from, *, IOSTAT=ios ) forces(:,ia)
       IF ( ios /= 0 ) RETURN
    END DO
    ok = ( energy == energy )
  END SUBROUTINE uma_compute
  !
  !--------------------------------------------------------------------------
  SUBROUTINE uma_stop()
    IF ( .NOT. started ) RETURN
    WRITE( u_to, '(A)' ) 'STOP'
    FLUSH( u_to )
    CLOSE( u_to ) ; CLOSE( u_from )
    CALL execute_command_line( 'rm -f '//TRIM(fifo_to)//' '//TRIM(fifo_from) )
    started = .FALSE.
  END SUBROUTINE uma_stop
  !
#else
  !
  ! compiled without UMA support (install.sh without --with-uma): stubs
  SUBROUTINE uma_start( python, script, model, task, device, workdir, prefix )
    CHARACTER(LEN=*), INTENT(IN) :: python, script, model, task, device, workdir, prefix
    CALL errore( 'uma_start', 'conformational.x was compiled without UMA: reinstall with '// &
         'install.sh --with-uma=<python with fairchem-core> and run make conf', 1 )
  END SUBROUTINE uma_start
  SUBROUTINE uma_compute( nat, z, pos, cell, pbc, charge, spin, energy, forces, ok )
    INTEGER, INTENT(IN) :: nat, z(nat), spin
    REAL(DP), INTENT(IN) :: pos(3,nat), cell(3,3), charge
    LOGICAL, INTENT(IN) :: pbc(3)
    REAL(DP), INTENT(OUT) :: energy, forces(3,nat)
    LOGICAL, INTENT(OUT) :: ok
    energy = 0.0_DP ; forces = 0.0_DP ; ok = .FALSE.
    CALL errore( 'uma_compute', 'compiled without UMA', 1 )
  END SUBROUTINE uma_compute
  SUBROUTINE uma_stop()
  END SUBROUTINE uma_stop
  !
#endif
END MODULE conf_uma
