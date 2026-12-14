!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_search
  !--------------------------------------------------------------------------
  !! Conformational / adsorption-mode search workflow:
  !!
  !!  0. initial structures: input geometry + ninit random placements
  !!     (random orientation, lateral site, height and torsions)
  !!  1. MTD : RMSD-biased metadynamics:
  !!           V_bias = sum_i k N exp(-alpha RMSD_i^2) over
  !!           reference structures added along the trajectory; snapshots
  !!           are optimized and collected
  !!  2. GC  : genetic crossing in torsion space + site exchange between
  !!           low-energy conformers
  !!  3. MC  : Monte Carlo with minimization (basin hopping), Metropolis
  !!           acceptance, moves: translation, rotation, torsion, site hop,
  !!           flip; walker restarts after mc_reset unproductive steps
  !!  4. final tight re-optimization + duplicate removal, energy window
  !!  5. multilevel refinement of the best nrefine conformers (refine_engine)
  !!  6. adsorption energies E_ads = E(slab+mol) - E(slab) - E(mol,gas)
  !
  USE kinds,       ONLY : DP
  USE io_global,   ONLY : stdout, ionode
  USE conf_util
  USE conf_params
  USE conf_system
  USE conf_moves
  USE conf_engine
  USE conf_opt
  USE conf_ensemble
  IMPLICIT NONE
  PRIVATE
  !
  REAL(DP), PARAMETER :: acc_conv = 9.648533212E-3_DP   ! eV/(A amu) -> A/fs^2
  INTEGER :: nopt = 0, nopt_fail = 0, nreact = 0
  ! progress bar: work units = local optimizations, MD segments of mtd_dump fs,
  ! refinement calculations; replanned at the start of every stage
  INTEGER :: nwork = 0, nplanned = 1, nwork0_stage = 0, nplan_stage = 1
  REAL(DP) :: t_start = 0.0_DP, t_stage = 0.0_DP
  CHARACTER(LEN=8) :: stage_name = 'init'
  !
  PUBLIC :: run_search
  !
CONTAINS
  !
  !--------------------------------------------------------------------------
  SUBROUTINE run_search()
    !------------------------------------------------------------------------
    CALL ens_init()
    IF ( TRIM(ensemble_input) == ' ' ) CALL engine_select( engine )
    CALL plan_work()
    !
    IF ( TRIM(ensemble_input) /= ' ' ) THEN
       ! multilevel restart: conformers from a previous run, no search
       CALL read_ensemble( ensemble_input )
    ELSE
       CALL stage_initial()
       IF ( INDEX( search_method, 'mtd' ) > 0 ) CALL stage_mtd()
       IF ( INDEX( search_method, 'gc' )  > 0 ) CALL stage_gc()
       IF ( INDEX( search_method, 'mc' )  > 0 ) CALL stage_mc()
       CALL stage_final()
    END IF
    !
    IF ( compute_eads .AND. TRIM(mode) /= 'molecule' .AND. TRIM(engine) /= 'dft' .AND. &
         TRIM(ensemble_input) == ' ' ) THEN
       CALL stage_eads( engine, .FALSE. )
       CALL engine_select( engine )
    END IF
    !
    CALL ens_print( 'Final ensemble ('//TRIM(engine)//')', 50 )
    !
    IF ( TRIM(refine_engine) /= 'none' ) THEN
       CALL stage_refine()
       ! E_ads from the search engine is not comparable with refined energies
       IF ( TRIM(refine_engine) /= TRIM(engine) ) ens(1:nconf)%has_eads = .FALSE.
       IF ( compute_eads .AND. TRIM(mode) /= 'molecule' .AND. TRIM(refine_engine) /= 'dft' ) &
          CALL stage_eads( refine_engine, .TRUE. )
       CALL ens_sort( by_refine=.TRUE. )
       ! energies of different levels must not be mixed in the ranking
       nconf = COUNT( ens(1:nconf)%refined )
       IF ( nconf == 0 ) CALL errore( 'run_search', 'refinement failed for every conformer', 1 )
       CALL ens_print( 'Refined ensemble ('//TRIM(refine_engine)//')', &
                       50, refined=.TRUE. )
       CALL ens_write( .TRUE. )
    ELSE
       CALL ens_write( .FALSE. )
    END IF
    nplanned = nwork ; nwork0_stage = 0 ; nplan_stage = nwork ; stage_name = 'done'
    CALL progress_bar()
    IF ( ionode ) WRITE( stdout, '(/,5X,"Optimizations: ",I0,"  (failed SCF/opt: ",I0, &
         &", topology changes rejected: ",I0,")")' ) nopt, nopt_fail, nreact
  END SUBROUTINE run_search
  !
  !--------------------------------------------------------------------------
  SUBROUTINE optimize( pos, e, fmax, ok, nsteps )
    !------------------------------------------------------------------------
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    REAL(DP), INTENT(OUT) :: e
    REAL(DP), INTENT(IN) :: fmax
    LOGICAL, INTENT(OUT) :: ok
    INTEGER, INTENT(OUT) :: nsteps
    LOGICAL :: conv
    CALL optimize_geometry( opt_method, energy_forces, pos, e, fmax, opt_maxsteps, opt_maxstep, &
                            nsteps, conv, ok )
    nopt = nopt + 1
    CALL tick()
    IF ( .NOT. ok ) THEN
       nopt_fail = nopt_fail + 1 ; RETURN
    END IF
    CALL wrap_adsorbate( pos )
    IF ( check_topology ) THEN
       IF ( .NOT. topology_ok( pos ) ) THEN
          ok = .FALSE. ; nreact = nreact + 1
       END IF
    END IF
  END SUBROUTINE optimize
  !
  SUBROUTINE plan_work()
    INTEGER(8) :: cnt, rate
    CALL SYSTEM_CLOCK( cnt, rate )
    t_start = REAL(cnt,DP)/REAL(rate,DP)
    nwork = 0
    CALL begin_stage( 0, 'init' )
  END SUBROUTINE plan_work
  !
  INTEGER FUNCTION mtd_nsnap()
    mtd_nsnap = MAX( 1, NINT( mtd_time*1000.0_DP / MAX(mtd_dump,mtd_dt) ) )
  END FUNCTION mtd_nsnap
  !
  INTEGER FUNCTION est_stage( is )
    !! estimated work units of stage is (0 init, 1 mtd, 2 gc, 3 mc, 4 final,
    !! 5 E_ads search engine, 6 refinement, 7 E_ads refine engine)
    INTEGER, INTENT(IN) :: is
    INTEGER :: nsearch, nfin
    LOGICAL :: search, eads_ok
    search = TRIM(ensemble_input) == ' '
    eads_ok = compute_eads .AND. TRIM(mode) /= 'molecule'
    nsearch = ninit + 1
    IF ( INDEX( search_method, 'mtd' ) > 0 ) nsearch = nsearch + mtd_runs*mtd_nsnap()
    IF ( INDEX( search_method, 'gc' ) > 0 )  nsearch = nsearch + gc_pairs
    IF ( INDEX( search_method, 'mc' ) > 0 )  nsearch = nsearch + nmc_steps
    ! conformers reaching the tight re-optimization: real count once known
    IF ( is > 4 .OR. .NOT. search ) THEN
       nfin = MAX( 1, nconf )
    ELSE
       nfin = MIN( max_conformers, MAX( nconf, nsearch/2, 1 ) )
    END IF
    est_stage = 0
    SELECT CASE ( is )
    CASE ( 0 )
       IF ( search ) est_stage = ninit + 1
    CASE ( 1 )
       IF ( search .AND. INDEX( search_method, 'mtd' ) > 0 ) est_stage = 2*mtd_runs*mtd_nsnap()
    CASE ( 2 )
       IF ( search .AND. INDEX( search_method, 'gc' ) > 0 ) est_stage = gc_pairs
    CASE ( 3 )
       IF ( search .AND. INDEX( search_method, 'mc' ) > 0 ) est_stage = nmc_steps
    CASE ( 4 )
       IF ( search ) est_stage = nfin
    CASE ( 5 )
       IF ( search .AND. eads_ok .AND. TRIM(engine) /= 'dft' ) est_stage = MIN( 5, nfin )
    CASE ( 6 )
       IF ( TRIM(refine_engine) /= 'none' ) est_stage = MIN( nrefine, nfin )
    CASE ( 7 )
       IF ( TRIM(refine_engine) /= 'none' .AND. eads_ok .AND. TRIM(refine_engine) /= 'dft' ) &
          est_stage = MIN( 5, nfin )
    END SELECT
  END FUNCTION est_stage
  !
  SUBROUTINE begin_stage( is, name )
    !! replan: work done so far + this stage + estimate of the following ones
    INTEGER, INTENT(IN) :: is
    CHARACTER(LEN=*), INTENT(IN) :: name
    INTEGER(8) :: cnt, rate
    INTEGER :: k
    stage_name = name
    nwork0_stage = nwork
    nplan_stage = MAX( 1, est_stage( is ) )
    nplanned = nwork + nplan_stage
    DO k = is + 1, 7
       nplanned = nplanned + est_stage( k )
    END DO
    CALL SYSTEM_CLOCK( cnt, rate )
    t_stage = REAL(cnt,DP)/REAL(rate,DP)
  END SUBROUTINE begin_stage
  !
  SUBROUTINE tick()
    nwork = nwork + 1
    CALL progress_bar()
  END SUBROUTINE tick
  !
  SUBROUTINE progress_bar()
    !! [#########.....................]  31% | mtd 12/24 | total 31/101 | elapsed hh:mm:ss | ETA hh:mm:ss
    !! ETA: remaining units of the current stage at the pace of this stage, the
    !! rest at the average pace (stages may differ a lot in cost, e.g. DFT refinement)
    INTEGER, PARAMETER :: w = 30
    INTEGER(8) :: cnt, rate
    INTEGER :: nfill, ndone_st, nleft_st, nleft_rest
    REAL(DP) :: frac, el, eta, now, r_all, r_st
    CHARACTER(LEN=w) :: bar
    IF ( .NOT. ionode ) RETURN
    ndone_st = nwork - nwork0_stage
    IF ( ndone_st > nplan_stage ) THEN       ! stage longer than estimated
       nplanned = nplanned + ( ndone_st - nplan_stage )
       nplan_stage = ndone_st
    END IF
    nplanned = MAX( nplanned, nwork )
    frac = REAL(nwork,DP)/REAL(MAX(nplanned,1),DP)
    nfill = MIN( w, NINT( frac*w ) )
    bar = REPEAT( '#', nfill )//REPEAT( '.', w-nfill )
    CALL SYSTEM_CLOCK( cnt, rate )
    now = REAL(cnt,DP)/REAL(rate,DP)
    el = now - t_start
    r_all = el/MAX( nwork, 1 )
    r_st = r_all
    IF ( ndone_st > 0 ) r_st = ( now - t_stage )/ndone_st
    nleft_st = nplan_stage - ndone_st
    nleft_rest = nplanned - nwork - nleft_st
    eta = nleft_st*r_st + MAX( 0, nleft_rest )*r_all
    WRITE( stdout, '(5X,"[",A,"] ",I3,"% | ",A," ",I0,"/",I0," | total ",I0,"/",I0, &
         &" | elapsed ",A," | ETA ",A)' ) bar, NINT(100*frac), TRIM(stage_name), ndone_st, &
         nplan_stage, nwork, nplanned, hms(el), hms(eta)
    FLUSH( stdout )
  END SUBROUTINE progress_bar
  !
  FUNCTION hms( t ) RESULT(s)
    REAL(DP), INTENT(IN) :: t
    CHARACTER(LEN=8) :: s
    INTEGER :: it
    it = NINT( MAX( 0.0_DP, MIN( t, 359999.0_DP ) ) )
    WRITE( s, '(I2.2,":",I2.2,":",I2.2)' ) it/3600, MOD(it,3600)/60, MOD(it,60)
  END FUNCTION hms
  !
  SUBROUTINE log_line( stage, step, what, e, emin, new, idx, nsteps, extra )
    CHARACTER(LEN=*), INTENT(IN) :: stage, what, extra
    INTEGER, INTENT(IN) :: step, idx, nsteps
    REAL(DP), INTENT(IN) :: e, emin
    LOGICAL, INTENT(IN) :: new
    CHARACTER(LEN=24) :: tag
    IF ( .NOT. ionode ) RETURN
    IF ( new ) THEN
       WRITE( tag, '("new #",I0)' ) idx
    ELSE IF ( idx > 0 ) THEN
       WRITE( tag, '("dup of #",I0)' ) idx
    ELSE
       tag = 'discarded'
    END IF
    WRITE( stdout, '(5X,A4,I6,2X,A6,"  E = ",F16.6," eV  dE = ",F9.4,"  ",A14,"  opt ",I4, &
         &" st  nconf ",I4,2X,A)' ) stage, step, what, e, MERGE( e - emin, 0.0_DP, emin < 1.0E29_DP ), &
         tag, nsteps, nconf, TRIM(extra)
    FLUSH( stdout )
  END SUBROUTINE log_line
  !
  !--------------------------------------------------------------------------
  SUBROUTINE stage_initial()
    !------------------------------------------------------------------------
    REAL(DP) :: pos(3,nat), e
    LOGICAL :: ok, new
    INTEGER :: i, idx, ns
    !
    CALL begin_stage( 0, 'init' )
    IF ( ionode ) WRITE( stdout, '(/,5X,"=== Stage 0: initial structures (",I0," random + input) ===")' ) ninit
    DO i = 0, ninit
       pos = pos0
       IF ( i > 0 ) THEN
          CALL place_random( pos, ok )
          IF ( .NOT. ok ) CYCLE
       ELSE
          CALL wrap_adsorbate( pos )
       END IF
       CALL optimize( pos, e, fmax_search, ok, ns )
       IF ( .NOT. ok ) THEN
          CALL log_line( 'INIT', i, MERGE('input ','random',i==0), e, ens_emin(), .FALSE., 0, ns, &
                         'rejected' )
          CYCLE
       END IF
       CALL ens_add( pos, e, 'init', idx, new )
       CALL log_line( 'INIT', i, MERGE('input ','random',i==0), e, MIN(e,ens_emin()), new, idx, ns, ' ' )
    END DO
    IF ( nconf == 0 ) CALL errore( 'stage_initial', 'every initial structure was rejected '// &
         '(SCF failure or covalent topology changed during the optimization: check the engine, '// &
         'or set check_topology=.false.)', 1 )
    CALL ens_sort()
  END SUBROUTINE stage_initial
  !
  !--------------------------------------------------------------------------
  SUBROUTINE read_ensemble( fname )
    !------------------------------------------------------------------------
    !! read an (extended) xyz ensemble written by conformational.x; energies
    !! from "energy=" in the comment line (0 if absent). Atom order and
    !! number of atoms must be those of the input.
    USE io_global, ONLY : ionode_id
    USE mp,        ONLY : mp_bcast
    USE mp_world,  ONLY : world_comm
    CHARACTER(LEN=*), INTENT(IN) :: fname
    INTEGER :: iun, ios, n, i, k, idx
    CHARACTER(LEN=2048) :: comment
    CHARACTER(LEN=8) :: sym
    REAL(DP) :: pos(3,nat), e
    LOGICAL :: new, eof
    IF ( ionode ) WRITE( stdout, '(/,5X,"=== Reading ensemble from ",A," (no search) ===")' ) TRIM(fname)
    IF ( ionode ) THEN
       OPEN( NEWUNIT=iun, FILE=TRIM(fname), STATUS='old', ACTION='read', IOSTAT=ios )
       IF ( ios /= 0 ) CALL errore( 'read_ensemble', 'cannot open '//TRIM(fname), 1 )
    END IF
    DO
       eof = .FALSE.
       IF ( ionode ) THEN
          READ( iun, *, IOSTAT=ios ) n
          IF ( ios /= 0 ) eof = .TRUE.
          IF ( .NOT. eof ) THEN
             IF ( n /= nat ) CALL errore( 'read_ensemble', 'number of atoms differs from input', 1 )
             READ( iun, '(A)' ) comment
             DO i = 1, nat
                READ( iun, * ) sym, pos(:,i)
             END DO
             e = 0.0_DP
             k = INDEX( comment, 'energy=' )
             IF ( k > 0 ) READ( comment(k+7:), *, IOSTAT=ios ) e
          END IF
       END IF
       CALL mp_bcast( eof, ionode_id, world_comm )
       IF ( eof ) EXIT
       CALL mp_bcast( pos, ionode_id, world_comm )
       CALL mp_bcast( e, ionode_id, world_comm )
       CALL ens_add( pos, e, 'read', idx, new )
    END DO
    IF ( ionode ) CLOSE( iun )
    IF ( nconf == 0 ) CALL errore( 'read_ensemble', 'no structures read', 1 )
    CALL ens_sort()
    IF ( ionode ) WRITE( stdout, '(7X,I0," conformers read")' ) nconf
  END SUBROUTINE read_ensemble
  !
  !--------------------------------------------------------------------------
  SUBROUTINE stage_mtd()
    !------------------------------------------------------------------------
    REAL(DP), PARAMETER :: fk(6) = (/ 1.0_DP, 0.5_DP, 1.0_DP, 0.5_DP, 2.0_DP, 0.25_DP /)
    REAL(DP), PARAMETER :: fa(6) = (/ 1.0_DP, 1.0_DP, 0.5_DP, 0.5_DP, 0.3_DP, 1.5_DP /)
    INTEGER :: irun, nstep, istep, nref, maxref, nsnap, maxsnap, i, k, ns, idx, nbias_every, ndump
    REAL(DP), ALLOCATABLE :: x(:,:), v(:,:), f(:,:), fb(:,:), m(:,:), refs(:,:,:), snaps(:,:,:)
    REAL(DP) :: e, eb, kpush, alpha, temp_inst, ekin, lam, sig, tau_t, ndof
    REAL(DP) :: pos(3,nat), ee
    LOGICAL :: ok, new
    !
    CALL begin_stage( 1, 'mtd' )
    IF ( ionode ) WRITE( stdout, '(/,5X,"=== Stage 1: RMSD-biased metadynamics (",I0," runs) ===")' ) &
         mtd_runs
    nstep = MAX( 1, NINT( mtd_time*1000.0_DP / mtd_dt ) )
    nbias_every = MAX( 1, NINT( mtd_bias_every / mtd_dt ) )
    ndump = MAX( 1, NINT( mtd_dump / mtd_dt ) )
    maxref = nstep/nbias_every + 2
    maxsnap = nstep/ndump + 1
    ALLOCATE( x(3,nat), v(3,nat), f(3,nat), fb(3,nat), m(3,nat), refs(3,nads,maxref), &
              snaps(3,nat,maxsnap) )
    DO i = 1, nat
       m(:,i) = amass(i)
       IF ( zat(i) == 1 ) m(:,i) = mtd_hmass
    END DO
    ndof = MAX( 1.0_DP, SUM( mask ) )
    tau_t = 50.0_DP      ! fs, Berendsen coupling
    !
    DO irun = 1, mtd_runs
       kpush = mtd_kpush * fk( MOD(irun-1,6)+1 ) * nads
       alpha = mtd_alpha * fa( MOD(irun-1,6)+1 )
       x = ens( MOD(irun-1, MIN(nconf,3)) + 1 )%pos
       ! Maxwell-Boltzmann velocities
       DO i = 1, nat
          DO k = 1, 3
             sig = SQRT( kb_ev*mtd_temp*acc_conv / m(k,i) )
             v(k,i) = sig*rng_gauss()*mask(k,i)
          END DO
       END DO
       nref = 1 ; refs(:,:,1) = x(:,ads)
       nsnap = 0
       CALL energy_forces( x, e, f, ok )
       IF ( .NOT. ok ) CYCLE
       CALL bias( x, nref, kpush, alpha, eb, fb )
       f = f + fb
       IF ( ionode ) WRITE( stdout, '(/,5X,"MTD run ",I0,": k = ",F8.4," eV  alpha = ",F6.3, &
            &" A^-2  steps = ",I0,"  start E = ",F16.6)' ) irun, kpush, alpha, nstep, e
       DO istep = 1, nstep
          ! velocity Verlet
          v = v + 0.5_DP*mtd_dt*acc_conv*f/m*mask
          x = x + mtd_dt*v
          CALL energy_forces( x, e, f, ok )
          IF ( .NOT. ok ) EXIT
          CALL bias( x, nref, kpush, alpha, eb, fb )
          f = f + fb
          v = v + 0.5_DP*mtd_dt*acc_conv*f/m*mask
          ! Berendsen thermostat
          ekin = 0.5_DP*SUM( m*v*v )/acc_conv
          temp_inst = 2.0_DP*ekin/( ndof*kb_ev )
          lam = SQRT( MAX( 0.25_DP, 1.0_DP + mtd_dt/tau_t*( mtd_temp/MAX(temp_inst,1.0_DP) - 1.0_DP ) ) )
          v = v*MIN( lam, 1.25_DP )
          !
          IF ( check_topology ) THEN
             IF ( .NOT. topology_ok( x ) ) THEN
                IF ( ionode ) WRITE( stdout, '(7X,"step ",I0,": topology changed, run stopped")' ) istep
                nreact = nreact + 1
                EXIT
             END IF
          END IF
          IF ( MOD( istep, nbias_every ) == 0 .AND. nref < maxref ) THEN
             nref = nref + 1 ; refs(:,:,nref) = x(:,ads)
          END IF
          IF ( MOD( istep, ndump ) == 0 .AND. nsnap < maxsnap ) THEN
             nsnap = nsnap + 1 ; snaps(:,:,nsnap) = x
             CALL tick()
             IF ( ionode .AND. iprint > 1 ) WRITE( stdout, '(7X,"t = ",F9.1," fs  E = ",F16.6, &
                  &"  Ebias = ",F10.4,"  T = ",F8.1)' ) istep*mtd_dt, e, eb, temp_inst
          END IF
       END DO
       IF ( ionode ) WRITE( stdout, '(7X,"MD finished: ",I0," snapshots, ",I0," bias references,", &
            &" final T = ",F8.1," K")' ) nsnap, nref, temp_inst
       ! optimize snapshots
       DO i = 1, nsnap
          pos = snaps(:,:,i)
          CALL wrap_adsorbate( pos )
          CALL optimize( pos, ee, fmax_search, ok, ns )
          IF ( .NOT. ok ) CYCLE
          CALL ens_add( pos, ee, 'mtd', idx, new )
          CALL log_line( 'MTD', i, 'snap', ee, MIN(ee,ens_emin()), new, idx, ns, ' ' )
       END DO
       CALL ens_sort()
    END DO
    DEALLOCATE( x, v, f, fb, m, refs, snaps )
  CONTAINS
    SUBROUTINE bias( xx, nr, kk, aa, ebias, fbias )
      !! V = sum_r kk exp(-aa RMSD_r^2), RMSD over adsorbate atoms (min image)
      !! plus a flat-bottom wall keeping the adsorbate near the surface
      REAL(DP), INTENT(IN) :: xx(:,:), kk, aa
      INTEGER, INTENT(IN) :: nr
      REAL(DP), INTENT(OUT) :: ebias, fbias(:,:)
      REAL(DP) :: d(3,nads), r2, w, h
      INTEGER :: ir, j
      ebias = 0.0_DP ; fbias = 0.0_DP
      DO ir = 1, nr
         DO j = 1, nads
            d(:,j) = min_image( xx(:,ads(j)) - refs(:,j,ir), cell, icell, pbc )
         END DO
         r2 = SUM( d*d ) / nads
         w = kk*EXP( -aa*r2 )
         ebias = ebias + w
         DO j = 1, nads
            fbias(:,ads(j)) = fbias(:,ads(j)) + w*aa*2.0_DP*d(:,j)/nads
         END DO
      END DO
      IF ( TRIM(mode) == 'surface' ) THEN
         DO j = 1, nads
            h = DOT_PRODUCT( xx(:,ads(j)), normal ) - z_top
            IF ( h > mtd_wall ) THEN
               ebias = ebias + 0.5_DP*( h - mtd_wall )**2
               fbias(:,ads(j)) = fbias(:,ads(j)) - ( h - mtd_wall )*normal
            END IF
         END DO
      END IF
      fbias = fbias*mask
    END SUBROUTINE bias
  END SUBROUTINE stage_mtd
  !
  !--------------------------------------------------------------------------
  SUBROUTINE stage_gc()
    !------------------------------------------------------------------------
    INTEGER :: ip, ia, ib, k, ntop, idx, ns
    REAL(DP) :: pos(3,nat), e, ca(3), cb(3), dlat(3)
    LOGICAL :: ok, new
    CHARACTER(LEN=8) :: what
    !
    IF ( nconf < 2 ) RETURN
    CALL begin_stage( 2, 'gc' )
    IF ( ionode ) WRITE( stdout, '(/,5X,"=== Stage 2: genetic crossing (",I0," children) ===")' ) gc_pairs
    CALL ens_sort()
    ntop = MIN( nconf, 10 )
    DO ip = 1, gc_pairs
       ia = rng_int( ntop )
       ib = rng_int( ntop )
       IF ( ia == ib ) ib = MOD( ia, ntop ) + 1
       pos = ens(ia)%pos
       IF ( nrot > 0 .AND. ( rng_uniform() < 0.6_DP .OR. TRIM(mode) == 'molecule' ) ) THEN
          what = 'tors'
          DO k = 1, nrot
             IF ( rng_uniform() < 0.5_DP ) CALL set_dihedral( pos, k, get_dihedral( ens(ib)%pos, k ) )
          END DO
       ELSE
          ! conformation of A on the adsorption site of B
          what = 'site'
          ca = ads_com( ens(ia)%pos ) ; cb = ads_com( ens(ib)%pos )
          dlat = cb - ca
          IF ( TRIM(mode) == 'surface' ) dlat = dlat - DOT_PRODUCT( dlat, normal )*normal
          CALL translate_adsorbate( pos, dlat )
       END IF
       CALL wrap_adsorbate( pos )
       IF ( clash( pos ) ) CYCLE
       CALL optimize( pos, e, fmax_search, ok, ns )
       IF ( .NOT. ok ) CYCLE
       CALL ens_add( pos, e, 'gc', idx, new )
       CALL log_line( 'GC', ip, what, e, MIN(e,ens_emin()), new, idx, ns, ' ' )
    END DO
    CALL ens_sort()
  END SUBROUTINE stage_gc
  !
  !--------------------------------------------------------------------------
  SUBROUTINE stage_mc()
    !------------------------------------------------------------------------
    REAL(DP) :: cur(3,nat), trial(3,nat), ecur, etr, kt, ebest_walk
    INTEGER :: istep, idx, ns, nacc, nstuck, nmoves(5), naccm(5), im
    LOGICAL :: ok, new, acc
    CHARACTER(LEN=8) :: what
    CHARACTER(LEN=8), PARAMETER :: names(5) = (/ 'trans   ', 'rot     ', 'tors    ', 'hop     ', &
                                                 'flip    ' /)
    !
    IF ( nmc_steps <= 0 ) RETURN
    CALL begin_stage( 3, 'mc' )
    IF ( ionode ) WRITE( stdout, '(/,5X,"=== Stage 3: Monte Carlo with minimization (",I0, &
         &" steps, T = ",F7.1," K) ===")' ) nmc_steps, mc_temperature
    kt = kb_ev*mc_temperature
    CALL ens_sort()
    cur = ens(1)%pos ; ecur = ens(1)%energy
    ebest_walk = ecur
    nacc = 0 ; nstuck = 0 ; nmoves = 0 ; naccm = 0
    DO istep = 1, nmc_steps
       trial = cur
       CALL mc_move( trial, what, ok )
       IF ( .NOT. ok ) CYCLE
       im = 1
       DO idx = 1, 5
          IF ( TRIM(names(idx)) == TRIM(what) ) im = idx
       END DO
       nmoves(im) = nmoves(im) + 1
       CALL optimize( trial, etr, fmax_search, ok, ns )
       IF ( .NOT. ok ) THEN
          CALL log_line( 'MC', istep, what, etr, ens_emin(), .FALSE., 0, ns, 'rejected' )
          nstuck = nstuck + 1
          CYCLE
       END IF
       CALL ens_add( trial, etr, 'mc', idx, new )
       acc = ( etr <= ecur )
       IF ( .NOT. acc ) acc = ( rng_uniform() < EXP( -( etr - ecur )/kt ) )
       IF ( acc ) THEN
          cur = trial ; ecur = etr ; nacc = nacc + 1 ; naccm(im) = naccm(im) + 1
       END IF
       IF ( etr < ebest_walk - ethr ) THEN
          ebest_walk = etr ; nstuck = 0
       ELSE
          nstuck = nstuck + 1
       END IF
       CALL log_line( 'MC', istep, what, etr, MIN(etr,ens_emin()), new, idx, ns, &
                      MERGE('accepted','        ',acc) )
       IF ( nstuck >= mc_reset .AND. nconf > 0 ) THEN
          ! restart the walker from a random low-energy conformer
          CALL ens_sort()
          idx = rng_int( MIN( nconf, 5 ) )
          cur = ens(idx)%pos ; ecur = ens(idx)%energy ; ebest_walk = ecur ; nstuck = 0
          IF ( ionode ) WRITE( stdout, '(7X,"walker restarted from conformer #",I0)' ) idx
       END IF
    END DO
    IF ( ionode ) THEN
       WRITE( stdout, '(/,7X,"MC acceptance: ",F6.1," %")' ) 100.0_DP*nacc/MAX(1,nmc_steps)
       DO im = 1, 5
          IF ( nmoves(im) > 0 ) WRITE( stdout, '(9X,A6,": ",I5," moves, ",F6.1," % accepted")' ) &
               names(im), nmoves(im), 100.0_DP*naccm(im)/nmoves(im)
       END DO
    END IF
    CALL ens_sort()
  END SUBROUTINE stage_mc
  !
  !--------------------------------------------------------------------------
  SUBROUTINE stage_final()
    !------------------------------------------------------------------------
    INTEGER :: i, ns, n0
    REAL(DP) :: pos(3,nat), e
    LOGICAL :: ok
    !
    CALL ens_prune( 2.0_DP*ewin + 0.2_DP )      ! drop very high conformers before tight opt
    n0 = nconf
    CALL begin_stage( 4, 'final' )
    IF ( ionode ) WRITE( stdout, '(/,5X,"=== Stage 4: tight re-optimization of ",I0, &
         &" conformers (fmax = ",F6.3," eV/A) ===")' ) nconf, fmax_final
    DO i = 1, nconf
       pos = ens(i)%pos
       CALL optimize( pos, e, fmax_final, ok, ns )
       IF ( ok ) THEN
          ens(i)%pos = pos ; ens(i)%energy = e
       ELSE
          ens(i)%energy = ens(i)%energy + 1000.0_DP     ! will be removed by the window
       END IF
       IF ( ionode .AND. iprint > 0 ) WRITE( stdout, '(7X,"conformer ",I4,"  E = ",F16.6, &
            &"  opt ",I4," st",A)' ) i, ens(i)%energy, ns, MERGE('          ',' (failed) ',ok)
    END DO
    CALL ens_prune( ewin )
    IF ( ionode ) WRITE( stdout, '(/,5X,"Ensemble: ",I0," -> ",I0," unique conformers within ",F6.3, &
         &" eV (",F5.2," kcal/mol)")' ) n0, nconf, ewin, ewin*ev_kcal
  END SUBROUTINE stage_final
  !
  !--------------------------------------------------------------------------
  SUBROUTINE stage_refine()
    !------------------------------------------------------------------------
    INTEGER :: i, ns, nr
    REAL(DP) :: pos(3,nat), e, f(3,nat)
    LOGICAL :: ok, conv
    !
    nr = MIN( nrefine, nconf )
    IF ( ionode ) WRITE( stdout, '(/,5X,"=== Stage 5: refinement of ",I0," conformers with ",A, &
         &" (",A,") ===")' ) nr, TRIM(refine_engine), TRIM(refine_mode)
    CALL engine_select( refine_engine )
    CALL begin_stage( 6, 'refine' )
    DO i = 1, nr
       pos = ens(i)%pos
       IF ( TRIM(refine_mode) == 'relax' ) THEN
          CALL optimize_geometry( opt_method, energy_forces, pos, e, fmax_final, opt_maxsteps, &
                                  opt_maxstep, ns, conv, ok )
       ELSE
          CALL energy_forces( pos, e, f, ok ) ; ns = 0 ; conv = .TRUE.
       END IF
       IF ( ok ) THEN
          CALL wrap_adsorbate( pos )
          ens(i)%pos = pos ; ens(i)%e_refine = e ; ens(i)%refined = .TRUE.
       END IF
       IF ( ionode ) THEN
          IF ( ok ) THEN
             WRITE( stdout, '(7X,"conformer ",I4,"  E(",A,") = ",F18.6," eV  steps ",I4, &
                  &"  converged ",L1)' ) i, TRIM(refine_engine), e, ns, conv
          ELSE
             WRITE( stdout, '(7X,"conformer ",I4,"  ",A," FAILED (SCF/optimization not ", &
                  &"converged): left out of the refined ranking")' ) i, TRIM(refine_engine)
          END IF
       END IF
       FLUSH( stdout )
       CALL tick()
    END DO
  END SUBROUTINE stage_refine
  !
  !--------------------------------------------------------------------------
  SUBROUTINE stage_eads( eng, use_refined )
    !------------------------------------------------------------------------
    !! E_ads = E(adsorbate/substrate) - E(substrate) - E(adsorbate, gas phase)
    CHARACTER(LEN=*), INTENT(IN) :: eng
    LOGICAL, INTENT(IN) :: use_refined
    LOGICAL :: sel(nat), ok, conv
    REAL(DP) :: pos(3,nat), f(3,nat), e_sub, e_gas, e, eg
    INTEGER :: i, ns, ntry
    LOGICAL, PARAMETER :: nopbc(3) = .FALSE.
    !
    CALL begin_stage( MERGE( 7, 5, use_refined ), 'E_ads' )
    IF ( ionode ) WRITE( stdout, '(/,5X,"=== Adsorption energies with ",A," ===")' ) TRIM(eng)
    CALL engine_select( eng )
    ! substrate (single point at the input geometry)
    sel = .NOT. is_ads
    CALL subset_select( sel, pbc, pos0 )
    CALL subset_energy_forces( pos0, e_sub, f, ok )
    IF ( .NOT. ok ) THEN
       IF ( ionode ) WRITE( stdout, '(7X,"substrate calculation failed, E_ads skipped")' )
       RETURN
    END IF
    ! gas-phase adsorbate: relax from the adsorbed geometries of the best conformers
    sel = is_ads
    CALL subset_select( sel, nopbc, ens(1)%pos )
    e_gas = 1.0E30_DP
    ntry = MIN( nconf, 5 )
    DO i = 1, ntry
       pos = ens(i)%pos
       CALL make_whole( pos )
       CALL optimize_geometry( opt_method, subset_energy_forces, pos, eg, fmax_final, &
                               opt_maxsteps, opt_maxstep, ns, conv, ok )
       IF ( ok ) e_gas = MIN( e_gas, eg )
       CALL tick()
    END DO
    IF ( e_gas > 1.0E29_DP ) RETURN
    IF ( ionode ) WRITE( stdout, '(7X,"E(substrate) = ",F18.6," eV   E(adsorbate,gas) = ",F18.6, &
         &" eV")' ) e_sub, e_gas
    DO i = 1, nconf
       IF ( use_refined ) THEN
          IF ( .NOT. ens(i)%refined ) CYCLE
          e = ens(i)%e_refine
       ELSE
          e = ens(i)%energy
       END IF
       ens(i)%eads = e - e_sub - e_gas
       ens(i)%has_eads = .TRUE.
    END DO
    CALL engine_select( eng )     ! restore full-system engine state
  END SUBROUTINE stage_eads
  !
END MODULE conf_search
