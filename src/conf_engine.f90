!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_engine
  !--------------------------------------------------------------------------
  !! Dispatch of energy/force evaluations to the selected engine:
  !!   'xtb' : GFN2/GFN1-xTB (tblite backend of xtb), in-process
  !!   'uma' : fairchem UMA machine-learned potential, python server
  !!   'dft' : PWscf (+ Environ), in-process
  !!   'uff' : Universal Force Field, in-process
  !! A "subset" mode evaluates a part of the system (isolated substrate or
  !! gas-phase adsorbate) for adsorption energies (xtb, uma, uff).
  !
  USE kinds,       ONLY : DP
  USE io_global,   ONLY : stdout, ionode, ionode_id
  USE mp,          ONLY : mp_bcast
  USE mp_world,    ONLY : world_comm
  USE conf_xtb
  USE conf_uma
  USE conf_dft
  USE conf_uff
  USE conf_system
  USE conf_params
  IMPLICIT NONE
  PRIVATE
  !
  CHARACTER(LEN=16), PUBLIC :: active_engine = ' '
  INTEGER, PUBLIC :: ncalls(4) = 0                   ! xtb, uma, dft, uff
  REAL(DP), PUBLIC :: tcalls(4) = 0.0_DP
  !
  TYPE(xtb_engine_t) :: xtb_full, xtb_sub
  LOGICAL :: uff_full_ready = .FALSE., uff_printed = .FALSE., uma_printed = .FALSE.
  !
  ! subset description
  INTEGER :: nsub = 0
  INTEGER, ALLOCATABLE :: sub_idx(:)
  LOGICAL :: sub_pbc(3)
  !
  PUBLIC :: engine_select, energy_forces, subset_select, subset_energy_forces, &
            engine_finalize, engine_report, engine_id
  !
CONTAINS
  !
  INTEGER FUNCTION engine_id( name )
    CHARACTER(LEN=*), INTENT(IN) :: name
    SELECT CASE ( TRIM(name) )
    CASE ( 'xtb' ) ; engine_id = 1
    CASE ( 'uma' ) ; engine_id = 2
    CASE ( 'dft' ) ; engine_id = 3
    CASE ( 'uff' ) ; engine_id = 4
    CASE DEFAULT   ; engine_id = 0
    END SELECT
  END FUNCTION engine_id
  !
  !--------------------------------------------------------------------------
  SUBROUTINE engine_select( name )
    !------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: name
    LOGICAL :: bmat(nat,nat)
    INTEGER :: i, j
    CHARACTER(LEN=256) :: subtypes
    CHARACTER(LEN=16)  :: lab
    !
    active_engine = TRIM(name)
    SELECT CASE ( TRIM(name) )
    CASE ( 'xtb' )
       IF ( .NOT. xtb_available() ) CALL errore( 'engine_select', &
            'engine xtb requested but conformational.x was compiled without xtb', 1 )
       IF ( ionode .AND. .NOT. xtb_full%initialized ) THEN
          CALL xtb_engine_init( xtb_full, nat, zat, pos0, cell, pbc, xtb_method, xtb_etemp, &
                                xtb_accuracy, xtb_charge, xtb_mixer_damping, xtb_maxiter )
          WRITE( stdout, '(5X,"xTB engine ready: ",A,"-xTB (tblite), periodic = ",3L2)' ) &
               TRIM(xtb_method), pbc
       END IF
    CASE ( 'uma' )
       IF ( ionode ) THEN
          CALL uma_start( uma_python, uma_server, uma_model, uma_task, uma_device, &
                          conf_outdir, conf_prefix )
          IF ( .NOT. uma_printed ) WRITE( stdout, '(5X,"UMA engine ready: model ",A,", task ",A)' ) &
               TRIM(uma_model), TRIM(uma_task)
          uma_printed = .TRUE.
       END IF
    CASE ( 'dft' )
       CALL dft_init()
    CASE ( 'uff' )
       IF ( .NOT. uff_full_ready ) THEN
          CALL full_bond_matrix( bmat )
          IF ( ionode ) CALL uff_init( nat, zat, elem, pos0, bmat, mask, cell, icell, pbc, &
                                       uff_param, uff_cutoff )
          uff_full_ready = .TRUE.
          IF ( ionode .AND. .NOT. uff_printed ) THEN
             uff_printed = .TRUE.
             WRITE( stdout, '(5X,"UFF engine ready, adsorbate atom types:")' )
             WRITE( stdout, '((7X,8(A,I0,":",A,1X)))' ) ( TRIM(elem(ads(i))), ads(i), &
                  TRIM(uff_type_label(ads(i))), i = 1, nads )
             ! distinct UFF types of the substrate (one line, in order of appearance)
             subtypes = ' '
             DO i = 1, nat
                IF ( is_ads(i) ) CYCLE
                lab = TRIM(uff_type_label(i))
                IF ( INDEX( ' '//TRIM(subtypes)//' ', ' '//TRIM(lab)//' ' ) == 0 ) &
                   subtypes = TRIM(subtypes)//' '//TRIM(lab)
             END DO
             IF ( LEN_TRIM(subtypes) > 0 ) &
                WRITE( stdout, '(7X,"substrate types:",A)' ) TRIM(subtypes)
          END IF
       END IF
    CASE DEFAULT
       CALL errore( 'engine_select', 'unknown engine '//TRIM(name), 1 )
    END SELECT
  END SUBROUTINE engine_select
  !
  SUBROUTINE full_bond_matrix( bmat )
    !! covalent bonds used by UFF: only inside the adsorbate
    LOGICAL, INTENT(OUT) :: bmat(nat,nat)
    INTEGER :: i, j
    bmat = .FALSE.
    DO i = 1, nads
       DO j = 1, nads
          bmat(ads(i),ads(j)) = bonded(i,j)
       END DO
    END DO
  END SUBROUTINE full_bond_matrix
  !
  !--------------------------------------------------------------------------
  SUBROUTINE energy_forces( pos, energy, forces, ok )
    !------------------------------------------------------------------------
    !! full system, active engine. pos/forces (3,nat) in A and eV/A
    REAL(DP), INTENT(IN)  :: pos(:,:)
    REAL(DP), INTENT(OUT) :: energy, forces(:,:)
    LOGICAL,  INTENT(OUT) :: ok
    INTEGER :: id
    REAL(DP) :: t0, t1
    !
    id = engine_id( active_engine )
    CALL cpu_time_wall( t0 )
    SELECT CASE ( id )
    CASE ( 1 )
       IF ( ionode ) CALL xtb_engine_compute( xtb_full, pos, energy, forces, ok )
    CASE ( 2 )
       IF ( ionode ) CALL uma_compute( nat, zat, pos, cell, pbc, xtb_charge, 1, energy, forces, ok )
    CASE ( 3 )
       CALL dft_compute( nat, pos, energy, forces, ok )
    CASE ( 4 )
       IF ( ionode ) THEN
          CALL uff_compute( pos, energy, forces )
          ok = .TRUE.
       END IF
    CASE DEFAULT
       CALL errore( 'energy_forces', 'no active engine', 1 )
    END SELECT
    IF ( id /= 3 ) THEN
       CALL mp_bcast( energy, ionode_id, world_comm )
       CALL mp_bcast( forces, ionode_id, world_comm )
       CALL mp_bcast( ok, ionode_id, world_comm )
    END IF
    ! constraints
    forces(:,1:nat) = forces(:,1:nat) * mask(:,1:nat)
    CALL cpu_time_wall( t1 )
    ncalls(id) = ncalls(id) + 1
    tcalls(id) = tcalls(id) + ( t1 - t0 )
  END SUBROUTINE energy_forces
  !
  !--------------------------------------------------------------------------
  SUBROUTINE subset_select( sel, periodic, pos )
    !------------------------------------------------------------------------
    !! prepare evaluation of the atoms with sel=.true. (positions pos)
    LOGICAL,  INTENT(IN) :: sel(nat), periodic(3)
    REAL(DP), INTENT(IN) :: pos(3,nat)
    INTEGER :: i, k
    LOGICAL, ALLOCATABLE :: bmat(:,:)
    REAL(DP), ALLOCATABLE :: ps(:,:), ms(:,:)
    INTEGER, ALLOCATABLE :: zs(:)
    CHARACTER(LEN=3), ALLOCATABLE :: es(:)
    REAL(DP) :: bigcell(3,3), ibig(3,3)
    !
    IF ( ALLOCATED(sub_idx) ) DEALLOCATE( sub_idx )
    nsub = COUNT( sel )
    ALLOCATE( sub_idx(nsub), ps(3,nsub), zs(nsub), es(nsub), ms(3,nsub), bmat(nsub,nsub) )
    k = 0
    DO i = 1, nat
       IF ( sel(i) ) THEN
          k = k + 1 ; sub_idx(k) = i
       END IF
    END DO
    sub_pbc = periodic
    ps = pos(:,sub_idx) ; zs = zat(sub_idx) ; es = elem(sub_idx) ; ms = mask(:,sub_idx)
    bigcell = cell
    IF ( .NOT. ANY(periodic) ) THEN
       bigcell = 0.0_DP
       bigcell(1,1) = 50.0_DP ; bigcell(2,2) = 50.0_DP ; bigcell(3,3) = 50.0_DP
    END IF
    SELECT CASE ( engine_id(active_engine) )
    CASE ( 1 )
       IF ( ionode ) CALL xtb_engine_init( xtb_sub, nsub, zs, ps, bigcell, periodic, xtb_method, &
                                           xtb_etemp, xtb_accuracy, xtb_charge, &
                                           xtb_mixer_damping, xtb_maxiter )
    CASE ( 4 )
       bmat = .FALSE.
       DO i = 1, nsub
          DO k = 1, nsub
             IF ( is_ads(sub_idx(i)) .AND. is_ads(sub_idx(k)) ) &
                bmat(i,k) = bonded( local_ads(sub_idx(i)), local_ads(sub_idx(k)) )
          END DO
       END DO
       CALL cell_inverse_local( bigcell, ibig )
       IF ( ionode ) CALL uff_init( nsub, zs, es, ps, bmat, ms, bigcell, ibig, periodic, &
                                    uff_param, uff_cutoff )
       uff_full_ready = .FALSE.        ! module state now describes the subset
    CASE ( 2 )
    CASE DEFAULT
       CALL errore( 'subset_select', 'subset evaluation not available for engine '// &
            TRIM(active_engine), 1 )
    END SELECT
    DEALLOCATE( ps, zs, es, ms, bmat )
  END SUBROUTINE subset_select
  !
  INTEGER FUNCTION local_ads( ia )
    INTEGER, INTENT(IN) :: ia
    INTEGER :: k
    local_ads = 0
    DO k = 1, nads
       IF ( ads(k) == ia ) local_ads = k
    END DO
  END FUNCTION local_ads
  !
  SUBROUTINE cell_inverse_local( c, ic )
    USE conf_util, ONLY : cell_inverse
    REAL(DP), INTENT(IN) :: c(3,3)
    REAL(DP), INTENT(OUT) :: ic(3,3)
    CALL cell_inverse( c, ic )
  END SUBROUTINE cell_inverse_local
  !
  !--------------------------------------------------------------------------
  SUBROUTINE subset_energy_forces( pos, energy, forces, ok )
    !------------------------------------------------------------------------
    !! pos/forces are FULL-system arrays (3,nat); only subset atoms are used,
    !! forces of the other atoms are zero.
    REAL(DP), INTENT(IN)  :: pos(:,:)
    REAL(DP), INTENT(OUT) :: energy, forces(:,:)
    LOGICAL,  INTENT(OUT) :: ok
    REAL(DP), ALLOCATABLE :: ps(:,:), fs(:,:)
    REAL(DP) :: bigcell(3,3)
    INTEGER :: id
    !
    ALLOCATE( ps(3,nsub), fs(3,nsub) )
    ps = pos(:,sub_idx)
    forces = 0.0_DP ; fs = 0.0_DP ; ok = .FALSE. ; energy = 0.0_DP
    id = engine_id( active_engine )
    bigcell = cell
    IF ( .NOT. ANY(sub_pbc) ) THEN
       bigcell = 0.0_DP
       bigcell(1,1) = 50.0_DP ; bigcell(2,2) = 50.0_DP ; bigcell(3,3) = 50.0_DP
    END IF
    IF ( ionode ) THEN
       SELECT CASE ( id )
       CASE ( 1 )
          CALL xtb_engine_compute( xtb_sub, ps, energy, fs, ok )
       CASE ( 2 )
          CALL uma_compute( nsub, zat(sub_idx), ps, bigcell, sub_pbc, xtb_charge, 1, energy, fs, ok )
       CASE ( 4 )
          CALL uff_compute( ps, energy, fs ) ; ok = .TRUE.
       END SELECT
       forces(:,sub_idx) = fs * mask(:,sub_idx)
    END IF
    CALL mp_bcast( energy, ionode_id, world_comm )
    CALL mp_bcast( forces, ionode_id, world_comm )
    CALL mp_bcast( ok, ionode_id, world_comm )
    ncalls(id) = ncalls(id) + 1
    DEALLOCATE( ps, fs )
  END SUBROUTINE subset_energy_forces
  !
  !--------------------------------------------------------------------------
  SUBROUTINE engine_finalize()
    IF ( ionode ) CALL uma_stop()
  END SUBROUTINE engine_finalize
  !
  SUBROUTINE engine_report()
    CHARACTER(LEN=3), PARAMETER :: nm(4) = (/ 'xtb', 'uma', 'dft', 'uff' /)
    INTEGER :: i
    IF ( .NOT. ionode ) RETURN
    WRITE( stdout, '(/,5X,"Energy/force evaluations")' )
    DO i = 1, 4
       IF ( ncalls(i) > 0 ) WRITE( stdout, '(7X,A,": ",I8," calls, ",F12.1," s wall (", &
            & F9.3," s/call)")' ) nm(i), ncalls(i), tcalls(i), tcalls(i)/MAX(1,ncalls(i))
    END DO
  END SUBROUTINE engine_report
  !
  SUBROUTINE cpu_time_wall( t )
    REAL(DP), INTENT(OUT) :: t
    INTEGER(8) :: cnt, rate
    CALL SYSTEM_CLOCK( cnt, rate )
    t = REAL(cnt,DP) / REAL(rate,DP)
  END SUBROUTINE cpu_time_wall
  !
END MODULE conf_engine
