!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_xtb
  !--------------------------------------------------------------------------
  !! GFN-xTB engine, linked in-process against the tblite library built
  !! as part of xtb (grimme-lab/xtb, -Dtblite=enabled). Supports periodic
  !! (3D, Gamma point) and molecular systems. Energies in eV, forces eV/A.
  !
  USE kinds, ONLY : DP
#if defined(__XTB)
  USE mctc_env,              ONLY : error_type, wp
  USE mctc_io,               ONLY : structure_type, new
  USE tblite_context,        ONLY : context_type
  USE tblite_lapack_solver,  ONLY : lapack_solver, lapack_algorithm
  USE tblite_wavefunction,   ONLY : wavefunction_type, new_wavefunction, sad_guess
  USE tblite_xtb_calculator, ONLY : xtb_calculator
  USE tblite_xtb_gfn1,       ONLY : new_gfn1_calculator
  USE tblite_xtb_gfn2,       ONLY : new_gfn2_calculator
  USE tblite_xtb_ipea1,      ONLY : new_ipea1_calculator
  USE tblite_xtb_singlepoint,ONLY : xtb_singlepoint
#endif
  IMPLICIT NONE
  PRIVATE
  !
  REAL(DP), PARAMETER :: ang2bohr = 1.0_DP/0.529177210903_DP
  REAL(DP), PARAMETER :: hartree_ev = 27.211386245988_DP
  REAL(DP), PARAMETER :: kt_au_per_k = 3.166808578545117E-06_DP
  !
  TYPE, PUBLIC :: xtb_engine_t
     LOGICAL :: initialized = .FALSE.
     LOGICAL :: have_wfn = .FALSE.
     INTEGER :: nat = 0
     REAL(DP) :: accuracy = 1.0_DP
#if defined(__XTB)
     TYPE(structure_type)    :: mol
     TYPE(xtb_calculator)    :: calc
     TYPE(wavefunction_type) :: wfn
     TYPE(context_type)      :: ctx
#endif
  END TYPE xtb_engine_t
  !
  PUBLIC :: xtb_engine_init, xtb_engine_compute, xtb_available
  !
CONTAINS
  !
  LOGICAL FUNCTION xtb_available()
#if defined(__XTB)
    xtb_available = .TRUE.
#else
    xtb_available = .FALSE.
#endif
  END FUNCTION xtb_available
  !
  !--------------------------------------------------------------------------
  SUBROUTINE xtb_engine_init( eng, nat, z, pos, cell, periodic, method, etemp, &
                              accuracy, charge, damping, maxiter )
    !------------------------------------------------------------------------
    TYPE(xtb_engine_t), INTENT(INOUT) :: eng
    INTEGER,  INTENT(IN) :: nat, z(nat)
    REAL(DP), INTENT(IN) :: pos(3,nat), cell(3,3)
    LOGICAL,  INTENT(IN) :: periodic(3)
    CHARACTER(LEN=*), INTENT(IN) :: method
    REAL(DP), INTENT(IN) :: etemp, accuracy, charge, damping
    INTEGER,  INTENT(IN) :: maxiter
#if defined(__XTB)
    TYPE(error_type), ALLOCATABLE :: error
    REAL(wp), ALLOCATABLE :: xyz(:,:)
    REAL(wp) :: lat(3,3)
    !
    ALLOCATE( xyz(3,nat) )
    xyz = pos * ang2bohr
    lat = cell * ang2bohr
    IF ( ANY(periodic) ) THEN
       CALL new( eng%mol, z, xyz, lattice=lat, periodic=periodic )
    ELSE
       CALL new( eng%mol, z, xyz )
    END IF
    eng%mol%charge = charge
    eng%mol%uhf = 0
    SELECT CASE ( TRIM(method) )
    CASE ( 'gfn2', 'gfn2-xtb' )
       CALL new_gfn2_calculator( eng%calc, eng%mol, error )
    CASE ( 'gfn1', 'gfn1-xtb' )
       CALL new_gfn1_calculator( eng%calc, eng%mol, error )
    CASE ( 'ipea1', 'ipea1-xtb' )
       CALL new_ipea1_calculator( eng%calc, eng%mol, error )
    CASE DEFAULT
       CALL errore( 'xtb_engine_init', 'unknown xtb_method '//TRIM(method), 1 )
    END SELECT
    IF ( ALLOCATED(error) ) CALL errore( 'xtb_engine_init', TRIM(error%message), 1 )
    ! SCF mixer: lower damping helps charge sloshing in metal slabs
    eng%calc%mixer_input%damping  = damping
    eng%calc%mixer_input%max_iter = maxiter
    eng%calc%max_iter             = maxiter
    eng%ctx%solver = lapack_solver( lapack_algorithm%gvd )
    eng%ctx%verbosity = 0
    CALL eng%calc%set_partition( eng%ctx%partition )
    CALL new_wavefunction( eng%wfn, eng%mol%nat, eng%calc%bas%nsh, eng%calc%bas%nao, 1, &
                           etemp * kt_au_per_k )
    eng%nat = nat
    eng%accuracy = accuracy
    eng%have_wfn = .FALSE.
    eng%initialized = .TRUE.
#else
    CALL errore( 'xtb_engine_init', 'conformational.x compiled without xtb (-D__XTB)', 1 )
#endif
  END SUBROUTINE xtb_engine_init
  !
  !--------------------------------------------------------------------------
  SUBROUTINE xtb_engine_compute( eng, pos, energy, forces, ok )
    !------------------------------------------------------------------------
    TYPE(xtb_engine_t), INTENT(INOUT) :: eng
    REAL(DP), INTENT(IN)  :: pos(:,:)
    REAL(DP), INTENT(OUT) :: energy, forces(:,:)
    LOGICAL,  INTENT(OUT) :: ok
#if defined(__XTB)
    TYPE(error_type), ALLOCATABLE :: error
    REAL(wp), ALLOCATABLE :: grad(:,:)
    REAL(wp) :: sigma(3,3), e
    INTEGER :: itry
    !
    ok = .FALSE. ; energy = 0.0_DP ; forces = 0.0_DP
    IF ( .NOT. eng%initialized ) CALL errore( 'xtb_engine_compute', 'not initialized', 1 )
    ALLOCATE( grad(3,eng%nat) )
    eng%mol%xyz(:,1:eng%nat) = pos(:,1:eng%nat) * ang2bohr
    DO itry = 1, 2
       IF ( .NOT. eng%have_wfn .OR. itry == 2 ) CALL sad_guess( eng%mol, eng%calc, eng%wfn )
       CALL xtb_singlepoint( eng%ctx, eng%mol, eng%calc, eng%wfn, eng%accuracy, e, &
                             grad, sigma, verbosity=0 )
       IF ( eng%ctx%failed() ) THEN
          DO WHILE ( eng%ctx%failed() )
             CALL eng%ctx%get_error( error )
          END DO
          eng%have_wfn = .FALSE.
          CYCLE
       END IF
       IF ( e /= e ) CYCLE   ! NaN
       ok = .TRUE.
       EXIT
    END DO
    IF ( ok ) THEN
       eng%have_wfn = .TRUE.
       energy = e * hartree_ev
       forces(:,1:eng%nat) = -grad * hartree_ev * ang2bohr
    END IF
#else
    ok = .FALSE. ; energy = 0.0_DP ; forces = 0.0_DP
    CALL errore( 'xtb_engine_compute', 'conformational.x compiled without xtb', 1 )
#endif
  END SUBROUTINE xtb_engine_compute
  !
END MODULE conf_xtb
