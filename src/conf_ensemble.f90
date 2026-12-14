!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_ensemble
  !--------------------------------------------------------------------------
  !! Conformer ensemble: storage, duplicate removal
  !! (energy + permutation-invariant distance descriptor), sorting,
  !! energy window, Boltzmann weights and output files.
  !
  USE kinds,       ONLY : DP
  USE io_global,   ONLY : stdout, ionode
  USE conf_util
  USE conf_system
  USE conf_moves
  USE conf_params
  IMPLICIT NONE
  PRIVATE
  !
  TYPE, PUBLIC :: conformer_t
     REAL(DP), ALLOCATABLE :: pos(:,:)
     REAL(DP), ALLOCATABLE :: fp(:)
     REAL(DP) :: energy = 0.0_DP
     REAL(DP) :: e_refine = 0.0_DP
     REAL(DP) :: eads = 0.0_DP
     LOGICAL  :: refined = .FALSE.
     LOGICAL  :: has_eads = .FALSE.
     INTEGER  :: nfound = 1
     CHARACTER(LEN=16) :: origin = ' '
  END TYPE conformer_t
  !
  INTEGER, PUBLIC :: nconf = 0
  TYPE(conformer_t), ALLOCATABLE, PUBLIC :: ens(:)
  INTEGER :: nfp = 0
  !
  PUBLIC :: ens_init, ens_add, ens_sort, ens_prune, ens_write, ens_print, ens_emin
  PUBLIC :: is_duplicate, write_pw_input, write_xyz_frame
  !
CONTAINS
  !
  SUBROUTINE ens_init()
    INTEGER :: i
    nfp = fingerprint_size()
    IF ( ALLOCATED(ens) ) DEALLOCATE( ens )
    ALLOCATE( ens(max_conformers) )
    DO i = 1, max_conformers
       ALLOCATE( ens(i)%pos(3,nat), ens(i)%fp(nfp) )
    END DO
    nconf = 0
  END SUBROUTINE ens_init
  !
  REAL(DP) FUNCTION ens_emin()
    INTEGER :: i
    ens_emin = 1.0E30_DP
    DO i = 1, nconf
       ens_emin = MIN( ens_emin, ens(i)%energy )
    END DO
  END FUNCTION ens_emin
  !
  LOGICAL FUNCTION is_duplicate( fpa, ea, fpb, eb )
    REAL(DP), INTENT(IN) :: fpa(:), fpb(:), ea, eb
    REAL(DP) :: dr
    is_duplicate = .FALSE.
    IF ( ABS( ea - eb ) > ethr ) RETURN
    dr = SQRT( SUM( (fpa - fpb)**2 ) / REAL( SIZE(fpa), DP ) )
    is_duplicate = ( dr < rmsd_thr )
  END FUNCTION is_duplicate
  !
  !--------------------------------------------------------------------------
  SUBROUTINE ens_add( pos, energy, origin, idx, new )
    !------------------------------------------------------------------------
    !! add a structure; if it is a duplicate the lower-energy copy is kept.
    !! When the ensemble is full the highest-energy member is replaced.
    REAL(DP), INTENT(IN) :: pos(:,:), energy
    CHARACTER(LEN=*), INTENT(IN) :: origin
    INTEGER, INTENT(OUT) :: idx
    LOGICAL, INTENT(OUT) :: new
    REAL(DP) :: fp(nfp), emax
    INTEGER :: i, imax
    !
    CALL fingerprint( pos, fp )
    new = .FALSE.
    DO i = 1, nconf
       IF ( is_duplicate( fp, energy, ens(i)%fp, ens(i)%energy ) ) THEN
          idx = i
          ens(i)%nfound = ens(i)%nfound + 1
          IF ( energy < ens(i)%energy ) THEN
             ens(i)%pos = pos ; ens(i)%fp = fp ; ens(i)%energy = energy
          END IF
          RETURN
       END IF
    END DO
    new = .TRUE.
    IF ( nconf < max_conformers ) THEN
       nconf = nconf + 1 ; idx = nconf
    ELSE
       emax = -1.0E30_DP ; imax = 1
       DO i = 1, nconf
          IF ( ens(i)%energy > emax ) THEN
             emax = ens(i)%energy ; imax = i
          END IF
       END DO
       IF ( energy >= emax ) THEN
          idx = 0 ; new = .FALSE. ; RETURN
       END IF
       idx = imax
    END IF
    ens(idx)%pos = pos ; ens(idx)%fp = fp ; ens(idx)%energy = energy
    ens(idx)%origin = origin ; ens(idx)%nfound = 1
    ens(idx)%refined = .FALSE. ; ens(idx)%has_eads = .FALSE.
  END SUBROUTINE ens_add
  !
  SUBROUTINE ens_sort( by_refine )
    LOGICAL, INTENT(IN), OPTIONAL :: by_refine
    TYPE(conformer_t) :: t
    INTEGER :: i, j
    LOGICAL :: ref
    ref = .FALSE.
    IF ( PRESENT(by_refine) ) ref = by_refine
    DO i = 2, nconf
       t = ens(i) ; j = i - 1
       DO WHILE ( j >= 1 )
          IF ( key(ens(j)) <= key(t) ) EXIT
          ens(j+1) = ens(j) ; j = j - 1
       END DO
       ens(j+1) = t
    END DO
  CONTAINS
    REAL(DP) FUNCTION key( c )
      TYPE(conformer_t), INTENT(IN) :: c
      IF ( ref ) THEN
         IF ( c%refined ) THEN
            key = c%e_refine - 1.0E10_DP          ! refined first, by refined energy
         ELSE
            key = c%energy
         END IF
      ELSE
         key = c%energy
      END IF
    END FUNCTION key
  END SUBROUTINE ens_sort
  !
  SUBROUTINE ens_prune( window )
    !! remove duplicates (after re-optimization) and conformers above window
    REAL(DP), INTENT(IN) :: window
    INTEGER :: i, j, n
    LOGICAL :: keep(nconf)
    REAL(DP) :: emin
    CALL ens_sort()
    IF ( nconf == 0 ) RETURN
    emin = ens(1)%energy
    keep = .TRUE.
    DO i = 1, nconf
       CALL fingerprint( ens(i)%pos, ens(i)%fp )
       IF ( ens(i)%energy - emin > window ) keep(i) = .FALSE.
    END DO
    DO i = 1, nconf
       IF ( .NOT. keep(i) ) CYCLE
       DO j = i+1, nconf
          IF ( .NOT. keep(j) ) CYCLE
          IF ( is_duplicate( ens(i)%fp, ens(i)%energy, ens(j)%fp, ens(j)%energy ) ) THEN
             keep(j) = .FALSE.
             ens(i)%nfound = ens(i)%nfound + ens(j)%nfound
          END IF
       END DO
    END DO
    n = 0
    DO i = 1, nconf
       IF ( keep(i) ) THEN
          n = n + 1
          IF ( n /= i ) ens(n) = ens(i)
       END IF
    END DO
    nconf = n
  END SUBROUTINE ens_prune
  !
  !--------------------------------------------------------------------------
  SUBROUTINE boltzmann( e, w )
    REAL(DP), INTENT(IN) :: e(:)
    REAL(DP), INTENT(OUT) :: w(:)
    REAL(DP) :: kt
    kt = kb_ev * boltz_temp
    w = EXP( -( e - MINVAL(e) ) / kt )
    w = w / SUM(w)
  END SUBROUTINE boltzmann
  !
  SUBROUTINE ens_print( title, nmax_print, refined )
    CHARACTER(LEN=*), INTENT(IN) :: title
    INTEGER, INTENT(IN) :: nmax_print
    LOGICAL, INTENT(IN), OPTIONAL :: refined
    INTEGER :: i, nb
    REAL(DP) :: e(nconf), w(nconf), emin
    CHARACTER(LEN=256) :: desc
    LOGICAL :: ref
    IF ( .NOT. ionode .OR. nconf == 0 ) RETURN
    ref = .FALSE. ; IF ( PRESENT(refined) ) ref = refined
    DO i = 1, nconf
       e(i) = ens(i)%energy
       IF ( ref .AND. ens(i)%refined ) e(i) = ens(i)%e_refine
    END DO
    emin = MINVAL( e )
    CALL boltzmann( e, w )
    WRITE( stdout, '(/,5X,A)' ) TRIM(title)
    WRITE( stdout, '(5X,"  #        E (eV)      dE (eV) dE(kcal/mol)   pop(%)   Eads(eV)  found  origin", &
         &"      binding")' )
    DO i = 1, MIN( nconf, nmax_print )
       CALL binding_info( ens(i)%pos, desc, nb )
       IF ( ens(i)%has_eads ) THEN
          WRITE( stdout, '(5X,I4,F16.6,F12.4,F12.3,F9.2,F11.4,I7,2X,A10,2X,A)' ) i, e(i), &
               e(i)-emin, (e(i)-emin)*ev_kcal, 100.0_DP*w(i), ens(i)%eads, ens(i)%nfound, &
               ens(i)%origin, TRIM(desc)
       ELSE
          WRITE( stdout, '(5X,I4,F16.6,F12.4,F12.3,F9.2,A11,I7,2X,A10,2X,A)' ) i, e(i), &
               e(i)-emin, (e(i)-emin)*ev_kcal, 100.0_DP*w(i), '-', ens(i)%nfound, &
               ens(i)%origin, TRIM(desc)
       END IF
    END DO
    IF ( nconf > nmax_print ) WRITE( stdout, '(5X,"  ... (",I0," more)")' ) nconf - nmax_print
  END SUBROUTINE ens_print
  !
  !--------------------------------------------------------------------------
  SUBROUTINE write_xyz_frame( iun, pos, comment )
    !! extended XYZ (ASE/OVITO readable)
    INTEGER, INTENT(IN) :: iun
    REAL(DP), INTENT(IN) :: pos(:,:)
    CHARACTER(LEN=*), INTENT(IN) :: comment
    INTEGER :: i
    CHARACTER(LEN=3) :: pb
    WRITE( iun, '(I0)' ) nat
    pb = 'TTT' ; IF ( .NOT. ANY(pbc) ) pb = 'FFF'
    WRITE( iun, '("Lattice=""",9F12.6,""" Properties=species:S:1:pos:R:3:adsorbate:L:1 pbc=""", &
         & A1," ",A1," ",A1,""" ",A)' ) cell, pb(1:1), pb(2:2), pb(3:3), TRIM(comment)
    DO i = 1, nat
       WRITE( iun, '(A3,3F14.8,2X,A1)' ) elem(i), pos(:,i), MERGE('T','F',is_ads(i))
    END DO
  END SUBROUTINE write_xyz_frame
  !
  SUBROUTINE write_xsf_header( iun )
    !! XSF: periodic systems as CRYSTAL with PRIMVEC (A), isolated as MOLECULE
    INTEGER, INTENT(IN) :: iun
    INTEGER :: k
    IF ( ANY(pbc) ) THEN
       WRITE( iun, '("CRYSTAL")' )
    ELSE
       WRITE( iun, '("MOLECULE")' )
    END IF
    WRITE( iun, '("PRIMVEC")' )
    WRITE( iun, '(3F14.8)' ) ( cell(:,k), k = 1, 3 )
  END SUBROUTINE write_xsf_header
  !
  SUBROUTINE write_xsf_coords( iun, pos, istep )
    !! istep > 0: frame of an animated XSF; 0: single structure
    INTEGER, INTENT(IN) :: iun, istep
    REAL(DP), INTENT(IN) :: pos(:,:)
    INTEGER :: i
    CHARACTER(LEN=16) :: tag
    tag = ' '
    IF ( istep > 0 ) WRITE( tag, '(1X,I0)' ) istep
    IF ( ANY(pbc) ) THEN
       WRITE( iun, '("PRIMCOORD",A)' ) TRIM(tag)
       WRITE( iun, '(I0," 1")' ) nat
    ELSE
       WRITE( iun, '("ATOMS",A)' ) TRIM(tag)
    END IF
    DO i = 1, nat
       WRITE( iun, '(I4,3F16.8)' ) zat(i), pos(:,i)
    END DO
  END SUBROUTINE write_xsf_coords
  !
  SUBROUTINE write_pw_input( fname, pos, comment )
    !! copy of the pw.x part of the input with new ATOMIC_POSITIONS (angstrom)
    CHARACTER(LEN=*), INTENT(IN) :: fname, comment
    REAL(DP), INTENT(IN) :: pos(:,:)
    INTEGER :: iun, i, ia
    LOGICAL :: skipping
    CHARACTER(LEN=512) :: l
    OPEN( NEWUNIT=iun, FILE=TRIM(fname), STATUS='replace', ACTION='write' )
    WRITE( iun, '("! ",A)' ) TRIM(comment)
    skipping = .FALSE.
    DO i = 1, npwlines
       l = upper_case( ADJUSTL(pwlines(i)) )
       IF ( skipping ) THEN
          IF ( is_card(l) .OR. l(1:1) == '&' ) THEN
             skipping = .FALSE.
          ELSE
             CYCLE
          END IF
       END IF
       IF ( l(1:16) == 'ATOMIC_POSITIONS' ) THEN
          skipping = .TRUE.
          WRITE( iun, '("ATOMIC_POSITIONS angstrom")' )
          DO ia = 1, nat
             IF ( ANY( if_pos_in(:,ia) == 0 ) ) THEN
                WRITE( iun, '(A6,3F16.10,3I3)' ) species(ityp(ia)), pos(:,ia), if_pos_in(:,ia)
             ELSE
                WRITE( iun, '(A6,3F16.10)' ) species(ityp(ia)), pos(:,ia)
             END IF
          END DO
          CYCLE
       END IF
       WRITE( iun, '(A)' ) TRIM(pwlines(i))
    END DO
    CLOSE( iun )
  CONTAINS
    LOGICAL FUNCTION is_card( s )
      CHARACTER(LEN=*), INTENT(IN) :: s
      is_card = ( s(1:14) == 'ATOMIC_SPECIES' .OR. s(1:8) == 'K_POINTS' .OR.        &
                  s(1:15) == 'CELL_PARAMETERS' .OR. s(1:11) == 'OCCUPATIONS' .OR.    &
                  s(1:11) == 'CONSTRAINTS' .OR. s(1:13) == 'ATOMIC_FORCES' .OR.     &
                  s(1:19) == 'ADDITIONAL_K_POINTS' .OR. s(1:8) == 'SOLVENTS' .OR.    &
                  s(1:7) == 'HUBBARD' .OR. s(1:17) == 'ATOMIC_VELOCITIES' .OR.       &
                  s(1:12) == 'TOTAL_CHARGE' .OR. s(1:22) == 'REFERENCE_CELL_PARAMET' )
    END FUNCTION is_card
  END SUBROUTINE write_pw_input
  !
  !--------------------------------------------------------------------------
  SUBROUTINE ens_write( refined )
    !------------------------------------------------------------------------
    LOGICAL, INTENT(IN) :: refined
    INTEGER :: iun, i, nb
    REAL(DP) :: e(nconf), w(nconf), emin
    CHARACTER(LEN=512) :: fname, comment
    CHARACTER(LEN=256) :: desc
    CHARACTER(LEN=64) :: level
    REAL(DP), PARAMETER :: rytoev_c = 13.605693122994_DP
    IF ( .NOT. ionode .OR. nconf == 0 ) RETURN
    level = TRIM(engine)
    IF ( refined ) level = TRIM(refine_engine)//' (refined)'
    DO i = 1, nconf
       e(i) = ens(i)%energy
       IF ( refined .AND. ens(i)%refined ) e(i) = ens(i)%e_refine
    END DO
    emin = MINVAL( e )
    CALL boltzmann( e, w )
    !
    ! all configurations (extended XYZ; also accepted by ensemble_input)
    fname = TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.all_configurations.xyz'
    OPEN( NEWUNIT=iun, FILE=TRIM(fname), STATUS='replace', ACTION='write' )
    DO i = 1, nconf
       WRITE( comment, '("conformer=",I0," energy=",F0.6," dE_eV=",F7.5," pop=",F6.4, &
            & " origin=",A)' ) i, e(i), e(i)-emin, w(i), TRIM(ens(i)%origin)
       CALL write_xyz_frame( iun, ens(i)%pos, comment )
    END DO
    CLOSE( iun )
    ! all configurations, animated XSF (XCrySDen, VESTA, OVITO)
    fname = TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.all_configurations.xsf'
    OPEN( NEWUNIT=iun, FILE=TRIM(fname), STATUS='replace', ACTION='write' )
    WRITE( iun, '("# conformational.x: ",I0," configurations, sorted by energy (",A,")")' ) &
         nconf, TRIM(level)
    WRITE( iun, '("ANIMSTEPS ",I0)' ) nconf
    CALL write_xsf_header( iun )
    DO i = 1, nconf
       WRITE( iun, '("# conformer ",I0,"  E = ",F0.6," eV  dE = ",F8.5," eV  w = ",F8.6)' ) &
            i, e(i), e(i)-emin, w(i)
       CALL write_xsf_coords( iun, ens(i)%pos, i )
    END DO
    CLOSE( iun )
    ! best configuration
    fname = TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.best_configuration.xyz'
    OPEN( NEWUNIT=iun, FILE=TRIM(fname), STATUS='replace', ACTION='write' )
    WRITE( comment, '("conformer=1 energy=",F0.6," pop=",F6.4)' ) e(1), w(1)
    CALL write_xyz_frame( iun, ens(1)%pos, comment )
    CLOSE( iun )
    fname = TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.best_configuration.xsf'
    OPEN( NEWUNIT=iun, FILE=TRIM(fname), STATUS='replace', ACTION='write' )
    WRITE( iun, '("# conformational.x best configuration  E = ",F0.6," eV (",A,")")' ) e(1), TRIM(level)
    CALL write_xsf_header( iun )
    CALL write_xsf_coords( iun, ens(1)%pos, 0 )
    CLOSE( iun )
    ! energies and Boltzmann weights
    fname = TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.energies.dat'
    OPEN( NEWUNIT=iun, FILE=TRIM(fname), STATUS='replace', ACTION='write' )
    WRITE( iun, '("# conformational.x   energy level: ",A)' ) TRIM(level)
    WRITE( iun, '("# Boltzmann weights at T = ",F7.2," K   (kT = ",F8.6," eV)")' ) boltz_temp, &
         kb_ev*boltz_temp
    WRITE( iun, '("# conformer id = frame in .all_configurations.xyz/.xsf = conf_NNN.pwi")' )
    WRITE( iun, '("#",3X,"id",6X,"E_abs(eV)",11X,"E_abs(Ry)",7X,"E_rel(eV)",3X,"E_rel(kcal/mol)", &
         &3X,"w_Boltzmann")' )
    DO i = 1, nconf
       WRITE( iun, '(I6,F18.6,F18.6,F14.6,F14.4,F16.8)' ) i, e(i), e(i)/rytoev_c, e(i)-emin, &
            (e(i)-emin)*ev_kcal, w(i)
    END DO
    CLOSE( iun )
    !
    CALL execute_command_line( 'mkdir -p '//TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'_conformers' )
    DO i = 1, nconf
       WRITE( fname, '(A,"/",A,"_conformers/conf_",I3.3,".pwi")' ) TRIM(conf_outdir), &
            TRIM(conf_prefix), i
       WRITE( comment, '("conformational.x conformer ",I0,"  E = ",F0.6," eV  dE = ",F0.5, &
            &" eV  engine = ",A)' ) i, e(i), e(i)-emin, TRIM(engine)
       CALL write_pw_input( fname, ens(i)%pos, comment )
    END DO
    !
    fname = TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.summary.dat'
    OPEN( NEWUNIT=iun, FILE=TRIM(fname), STATUS='replace', ACTION='write' )
    WRITE( iun, '("# conformational.x ensemble   engine=",A,"  refine=",A,"  T(Boltzmann)=",F7.2," K")' ) &
         TRIM(engine), TRIM(refine_engine), boltz_temp
    WRITE( iun, '("# rank      E(eV)         dE(eV)  dE(kcal/mol)  pop     Eads(eV)  E_search(eV)", &
         &"    found origin     binding")' )
    DO i = 1, nconf
       CALL binding_info( ens(i)%pos, desc, nb )
       WRITE( iun, '(I5,F16.6,F12.5,F12.4,F9.5,F11.4,F16.6,I6,1X,A10,1X,A)' ) i, e(i), &
            e(i)-emin, (e(i)-emin)*ev_kcal, w(i), MERGE(ens(i)%eads,0.0_DP,ens(i)%has_eads), &
            ens(i)%energy, ens(i)%nfound, ens(i)%origin, TRIM(desc)
    END DO
    CLOSE( iun )
    WRITE( stdout, '(/,5X,"Output files:")' )
    WRITE( stdout, '(7X,A)' ) TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.energies.dat'
    WRITE( stdout, '(7X,A)' ) TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.all_configurations.xyz'
    WRITE( stdout, '(7X,A)' ) TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.all_configurations.xsf'
    WRITE( stdout, '(7X,A)' ) TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.best_configuration.xyz'
    WRITE( stdout, '(7X,A)' ) TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.best_configuration.xsf'
    WRITE( stdout, '(7X,A)' ) TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.summary.dat'
    WRITE( stdout, '(7X,A)' ) TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'_conformers/conf_NNN.pwi'
  END SUBROUTINE ens_write
  !
END MODULE conf_ensemble
