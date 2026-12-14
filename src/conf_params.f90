!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_params
  !--------------------------------------------------------------------------
  !! Input of conformational.x.
  !!
  !! The input file is a standard pw.x input (&CONTROL, &SYSTEM, &ELECTRONS,
  !! ATOMIC_SPECIES, ATOMIC_POSITIONS, K_POINTS, CELL_PARAMETERS, ...) with an
  !! additional namelist &CONFORMATIONAL placed anywhere in the file.
  !! The namelist is extracted here; the remaining text is written to
  !! "<conf_prefix>.pw.in" and parsed by the standard Quantum ESPRESSO
  !! input parser (read_input_file), so every pw.x keyword is valid.
  !
  USE kinds,     ONLY : DP
  USE io_global, ONLY : stdout, ionode, ionode_id
  USE mp,        ONLY : mp_bcast
  USE mp_world,  ONLY : world_comm
  USE conf_util, ONLY : lower_case
  USE conf_config, ONLY : engine_compiled, engines_compiled, uma_python_build
  IMPLICIT NONE
  SAVE
  !
  INTEGER, PARAMETER :: lenstr = 256
  !
  ! ---------------- &CONFORMATIONAL variables -----------------------------
  CHARACTER(LEN=lenstr) :: mode          = 'surface'  ! surface | bulk | molecule
  CHARACTER(LEN=lenstr) :: engine        = 'xtb'      ! xtb | uma | dft | uff
  CHARACTER(LEN=lenstr) :: refine_engine = 'none'     ! none | xtb | uma | dft | uff
  CHARACTER(LEN=lenstr) :: refine_mode   = 'relax'    ! relax | scf
  INTEGER               :: nrefine       = 3
  CHARACTER(LEN=lenstr) :: search_method = 'all'      ! mc | mtd | gc | all (=mtd+gc+mc) or 'a+b+c'
  CHARACTER(LEN=lenstr) :: conf_prefix   = 'conf'
  CHARACTER(LEN=lenstr) :: conf_outdir   = './'
  INTEGER               :: seed          = 12345
  INTEGER               :: iprint        = 1
  !
  ! adsorbate definition
  INTEGER               :: adsorbate_start = 0        ! 0 = automatic (by species)
  INTEGER               :: adsorbate_end   = 0
  CHARACTER(LEN=lenstr) :: substrate_species = ' '    ! e.g. 'Pt' or 'Pt Au'; default species of atom 1
  LOGICAL               :: fix_substrate   = .TRUE.   ! freeze every substrate atom during the search
  !
  ! initial structures / placement
  INTEGER               :: ninit        = 8
  REAL(DP)              :: height_min   = 1.8_DP      ! A, lowest adsorbate atom above top layer
  REAL(DP)              :: height_max   = 3.2_DP
  REAL(DP)              :: clash_scale  = 0.70_DP     ! d < clash_scale*(rcov_i+rcov_j) -> clash
  REAL(DP)              :: bond_scale   = 1.25_DP     ! bond if d < bond_scale*(rcov_i+rcov_j)
  REAL(DP)              :: bind_scale   = 1.30_DP     ! adsorbate-substrate contact for site analysis
  CHARACTER(LEN=lenstr) :: ensemble_input = ' '       ! extended xyz: skip the search, refine these
  LOGICAL               :: check_topology = .TRUE.
  !
  ! Monte Carlo (basin hopping / Monte Carlo minimization)
  INTEGER               :: nmc_steps     = 100
  REAL(DP)              :: mc_temperature = 1000.0_DP ! K, Metropolis temperature
  REAL(DP)              :: max_trans     = 1.5_DP     ! A
  REAL(DP)              :: max_rot       = 45.0_DP    ! degrees
  REAL(DP)              :: max_tors      = 180.0_DP   ! degrees
  REAL(DP)              :: p_trans = 0.25_DP, p_rot = 0.25_DP, p_tors = 0.35_DP, &
                           p_hop = 0.10_DP, p_flip = 0.05_DP
  INTEGER               :: mc_reset      = 25         ! restart walker after n steps without improvement
  !
  ! RMSD-biased metadynamics
  INTEGER               :: mtd_runs      = 4
  REAL(DP)              :: mtd_time      = 1.0_DP     ! ps per run
  REAL(DP)              :: mtd_dt        = 1.0_DP     ! fs
  REAL(DP)              :: mtd_temp      = 400.0_DP   ! K
  REAL(DP)              :: mtd_kpush     = 0.03_DP    ! eV per adsorbate atom
  REAL(DP)              :: mtd_alpha     = 1.0_DP     ! A^-2
  REAL(DP)              :: mtd_bias_every = 100.0_DP  ! fs, new RMSD reference
  REAL(DP)              :: mtd_dump      = 50.0_DP    ! fs, snapshot frequency
  REAL(DP)              :: mtd_hmass     = 4.0_DP     ! amu, mass used for H in MD
  REAL(DP)              :: mtd_wall      = 6.0_DP     ! A, flat-bottom wall above the surface
  !
  ! genetic crossing
  INTEGER               :: gc_pairs      = 10
  !
  ! geometry optimization
  REAL(DP)              :: fmax_search   = 0.10_DP    ! eV/A (loose, during search)
  REAL(DP)              :: fmax_final    = 0.03_DP    ! eV/A (tight, final ensemble)
  INTEGER               :: opt_maxsteps  = 300
  REAL(DP)              :: opt_maxstep   = 0.20_DP    ! A, max displacement per step
  CHARACTER(LEN=lenstr) :: opt_method    = 'lbfgs'    ! lbfgs | fire
  !
  ! ensemble sorting
  REAL(DP)              :: ewin          = 0.26_DP    ! eV (~6 kcal/mol)
  REAL(DP)              :: ethr          = 0.005_DP   ! eV
  REAL(DP)              :: rmsd_thr      = 0.125_DP   ! A
  INTEGER               :: max_conformers = 200
  REAL(DP)              :: boltz_temp    = 298.15_DP  ! K
  LOGICAL               :: compute_eads  = .TRUE.
  !
  ! xTB (tblite backend of xtb)
  CHARACTER(LEN=lenstr) :: xtb_method    = 'gfn2'     ! gfn2 | gfn1 | ipea1
  REAL(DP)              :: xtb_etemp     = 300.0_DP   ! K
  REAL(DP)              :: xtb_accuracy  = 1.0_DP
  REAL(DP)              :: xtb_charge    = 0.0_DP
  REAL(DP)              :: xtb_mixer_damping = 0.4_DP ! Broyden damping of the SCF
  INTEGER               :: xtb_maxiter   = 250        ! max SCF iterations
  !
  ! UMA (fairchem) through the python server
  CHARACTER(LEN=lenstr) :: uma_model     = 'uma-s-1p1'
  CHARACTER(LEN=lenstr) :: uma_task      = 'oc20'     ! oc20 | omat | omol | odac | omc
  CHARACTER(LEN=lenstr) :: uma_device    = 'cpu'
  CHARACTER(LEN=lenstr) :: uma_python    = ' '        ! default: python given to install.sh --with-uma
  CHARACTER(LEN=lenstr) :: uma_server    = ' '        ! default: $CONF_ROOT/tools/uma_server.py
  !
  ! UFF
  CHARACTER(LEN=lenstr) :: uff_param     = ' '        ! default: $CONF_ROOT/data/UFF.prm
  REAL(DP)              :: uff_cutoff    = 10.0_DP    ! A, van der Waals cutoff
  !
  NAMELIST / conformational / mode, engine, refine_engine, refine_mode, nrefine, &
       search_method, conf_prefix, conf_outdir, seed, iprint,                     &
       adsorbate_start, adsorbate_end, substrate_species, fix_substrate,          &
       ninit, height_min, height_max, clash_scale, bond_scale, check_topology,    &
       bind_scale, ensemble_input,                                                &
       nmc_steps, mc_temperature, max_trans, max_rot, max_tors,                   &
       p_trans, p_rot, p_tors, p_hop, p_flip, mc_reset,                           &
       mtd_runs, mtd_time, mtd_dt, mtd_temp, mtd_kpush, mtd_alpha,                &
       mtd_bias_every, mtd_dump, mtd_hmass, mtd_wall, gc_pairs,                   &
       fmax_search, fmax_final, opt_maxsteps, opt_maxstep, opt_method,            &
       ewin, ethr, rmsd_thr, max_conformers, boltz_temp, compute_eads,            &
       xtb_method, xtb_etemp, xtb_accuracy, xtb_charge, xtb_mixer_damping,        &
       xtb_maxiter,                                                               &
       uma_model, uma_task, uma_device, uma_python, uma_server,                   &
       uff_param, uff_cutoff
  !
  ! text of the pw.x part of the input (kept to write pw.x inputs of conformers)
  INTEGER :: npwlines = 0
  CHARACTER(LEN=512), ALLOCATABLE :: pwlines(:)
  CHARACTER(LEN=lenstr) :: pw_input_file = ' '
  CHARACTER(LEN=lenstr) :: conf_root = ' '
  !
  PRIVATE :: lenstr
  !
CONTAINS
  !
  !--------------------------------------------------------------------------
  SUBROUTINE conf_read_input( input_file )
    !------------------------------------------------------------------------
    !! Split the input in the &CONFORMATIONAL namelist and the pw.x part.
    CHARACTER(LEN=*), INTENT(IN) :: input_file
    INTEGER, PARAMETER :: maxl = 100000
    CHARACTER(LEN=512), ALLOCATABLE :: lines(:)
    CHARACTER(LEN=512) :: buf
    INTEGER :: iun, ios, nl, i, j, istart, iend, ntmp, nmlun
    LOGICAL :: inq, found, done
    CHARACTER(LEN=1) :: q
    !
    CALL get_environment_variable( 'CONF_ROOT', conf_root )
    IF ( TRIM(conf_root) == ' ' ) CALL default_conf_root( conf_root )
    !
    IF ( ionode ) THEN
       ALLOCATE( lines(maxl) )
       IF ( TRIM(input_file) == ' ' ) THEN
          iun = 5
       ELSE
          OPEN( NEWUNIT=iun, FILE=TRIM(input_file), STATUS='old', ACTION='read', IOSTAT=ios )
          IF ( ios /= 0 ) CALL errore( 'conf_read_input', 'cannot open '//TRIM(input_file), 1 )
       END IF
       nl = 0
       DO
          READ( iun, '(A)', IOSTAT=ios ) buf
          IF ( ios /= 0 ) EXIT
          nl = nl + 1
          IF ( nl > maxl ) CALL errore( 'conf_read_input', 'input too long', 1 )
          lines(nl) = buf
       END DO
       IF ( iun /= 5 ) CLOSE( iun )
       !
       ! locate &CONFORMATIONAL ... /
       istart = 0 ; iend = 0
       DO i = 1, nl
          IF ( INDEX( lower_case(ADJUSTL(lines(i))), '&conformational' ) == 1 ) THEN
             istart = i ; EXIT
          END IF
       END DO
       IF ( istart > 0 ) THEN
          inq = .FALSE. ; done = .FALSE. ; q = ' '
          DO i = istart, nl
             buf = lines(i)
             j = 1
             IF ( i == istart ) j = INDEX( buf, '&' ) + 1
             DO WHILE ( j <= LEN_TRIM(buf) )
                IF ( inq ) THEN
                   IF ( buf(j:j) == q ) inq = .FALSE.
                ELSE
                   IF ( buf(j:j) == '"' .OR. buf(j:j) == "'" ) THEN
                      inq = .TRUE. ; q = buf(j:j)
                   ELSE IF ( buf(j:j) == '!' ) THEN
                      EXIT
                   ELSE IF ( buf(j:j) == '/' ) THEN
                      done = .TRUE. ; EXIT
                   END IF
                END IF
                j = j + 1
             END DO
             IF ( done ) THEN
                iend = i ; EXIT
             END IF
          END DO
          IF ( iend == 0 ) CALL errore( 'conf_read_input', '&CONFORMATIONAL not terminated by /', 1 )
          !
          OPEN( NEWUNIT=nmlun, STATUS='scratch', FORM='formatted' )
          DO i = istart, iend
             WRITE( nmlun, '(A)' ) TRIM(lines(i))
          END DO
          REWIND( nmlun )
          READ( nmlun, NML=conformational, IOSTAT=ios )
          IF ( ios /= 0 ) THEN
             REWIND( nmlun )
             READ( nmlun, NML=conformational )   ! reproduce the error message
          END IF
          CLOSE( nmlun )
       ELSE
          WRITE( stdout, '(5X,"WARNING: no &CONFORMATIONAL namelist found, using defaults")' )
       END IF
       !
       ! store pw.x part
       ntmp = nl - MERGE( iend-istart+1, 0, istart > 0 )
       ALLOCATE( pwlines(MAX(ntmp,1)) )
       npwlines = 0
       DO i = 1, nl
          IF ( istart > 0 .AND. i >= istart .AND. i <= iend ) CYCLE
          npwlines = npwlines + 1
          pwlines(npwlines) = lines(i)
       END DO
       DEALLOCATE( lines )
    END IF
    !
    CALL conf_bcast()
    !
    CALL mp_bcast( npwlines, ionode_id, world_comm )
    IF ( .NOT. ionode ) ALLOCATE( pwlines(MAX(npwlines,1)) )
    DO i = 1, npwlines
       CALL mp_bcast( pwlines(i), ionode_id, world_comm )
    END DO
    !
    CALL conf_check()
    !
    ! write the pw.x input that is parsed by the standard QE reader
    IF ( TRIM(conf_outdir) == ' ' ) conf_outdir = './'
    IF ( ionode ) CALL execute_command_line( 'mkdir -p '//TRIM(conf_outdir) )
    pw_input_file = TRIM(conf_outdir)//'/'//TRIM(conf_prefix)//'.pw.in'
    IF ( ionode ) THEN
       OPEN( NEWUNIT=iun, FILE=TRIM(pw_input_file), STATUS='replace', ACTION='write' )
       DO i = 1, npwlines
          WRITE( iun, '(A)' ) TRIM(pwlines(i))
       END DO
       CLOSE( iun )
    END IF
    found = .TRUE.
  END SUBROUTINE conf_read_input
  !
  !--------------------------------------------------------------------------
  SUBROUTINE default_conf_root( root )
    !------------------------------------------------------------------------
    !! <root>/src/conformational.x -> <root> (package directory)
    USE iso_c_binding, ONLY : c_char, c_int
    CHARACTER(LEN=*), INTENT(OUT) :: root
    INTERFACE
       SUBROUTINE conf_exe_path( buf, n ) BIND(C, NAME='conf_exe_path')
         IMPORT :: c_char, c_int
         CHARACTER(KIND=c_char), INTENT(OUT) :: buf(*)
         INTEGER(c_int), INTENT(INOUT) :: n
       END SUBROUTINE conf_exe_path
    END INTERFACE
    CHARACTER(KIND=c_char) :: buf(1024)
    INTEGER(c_int) :: n
    INTEGER :: i, k
    n = 1024
    CALL conf_exe_path( buf, n )
    root = ' '
    DO i = 1, MIN( INT(n), LEN(root) )
       root(i:i) = buf(i)
    END DO
    DO k = 1, 2                      ! strip "/conformational.x" and "/src"
       i = INDEX( root, '/', BACK=.TRUE. )
       IF ( i > 1 ) root = root(1:i-1)
    END DO
  END SUBROUTINE default_conf_root
  !
  !--------------------------------------------------------------------------
  SUBROUTINE conf_bcast()
    !------------------------------------------------------------------------
    CALL mp_bcast( mode, ionode_id, world_comm )
    CALL mp_bcast( engine, ionode_id, world_comm )
    CALL mp_bcast( refine_engine, ionode_id, world_comm )
    CALL mp_bcast( refine_mode, ionode_id, world_comm )
    CALL mp_bcast( nrefine, ionode_id, world_comm )
    CALL mp_bcast( search_method, ionode_id, world_comm )
    CALL mp_bcast( conf_prefix, ionode_id, world_comm )
    CALL mp_bcast( conf_outdir, ionode_id, world_comm )
    CALL mp_bcast( seed, ionode_id, world_comm )
    CALL mp_bcast( iprint, ionode_id, world_comm )
    CALL mp_bcast( adsorbate_start, ionode_id, world_comm )
    CALL mp_bcast( adsorbate_end, ionode_id, world_comm )
    CALL mp_bcast( substrate_species, ionode_id, world_comm )
    CALL mp_bcast( fix_substrate, ionode_id, world_comm )
    CALL mp_bcast( ninit, ionode_id, world_comm )
    CALL mp_bcast( height_min, ionode_id, world_comm )
    CALL mp_bcast( height_max, ionode_id, world_comm )
    CALL mp_bcast( clash_scale, ionode_id, world_comm )
    CALL mp_bcast( bond_scale, ionode_id, world_comm )
    CALL mp_bcast( bind_scale, ionode_id, world_comm )
    CALL mp_bcast( ensemble_input, ionode_id, world_comm )
    CALL mp_bcast( check_topology, ionode_id, world_comm )
    CALL mp_bcast( nmc_steps, ionode_id, world_comm )
    CALL mp_bcast( mc_temperature, ionode_id, world_comm )
    CALL mp_bcast( max_trans, ionode_id, world_comm )
    CALL mp_bcast( max_rot, ionode_id, world_comm )
    CALL mp_bcast( max_tors, ionode_id, world_comm )
    CALL mp_bcast( p_trans, ionode_id, world_comm )
    CALL mp_bcast( p_rot, ionode_id, world_comm )
    CALL mp_bcast( p_tors, ionode_id, world_comm )
    CALL mp_bcast( p_hop, ionode_id, world_comm )
    CALL mp_bcast( p_flip, ionode_id, world_comm )
    CALL mp_bcast( mc_reset, ionode_id, world_comm )
    CALL mp_bcast( mtd_runs, ionode_id, world_comm )
    CALL mp_bcast( mtd_time, ionode_id, world_comm )
    CALL mp_bcast( mtd_dt, ionode_id, world_comm )
    CALL mp_bcast( mtd_temp, ionode_id, world_comm )
    CALL mp_bcast( mtd_kpush, ionode_id, world_comm )
    CALL mp_bcast( mtd_alpha, ionode_id, world_comm )
    CALL mp_bcast( mtd_bias_every, ionode_id, world_comm )
    CALL mp_bcast( mtd_dump, ionode_id, world_comm )
    CALL mp_bcast( mtd_hmass, ionode_id, world_comm )
    CALL mp_bcast( mtd_wall, ionode_id, world_comm )
    CALL mp_bcast( gc_pairs, ionode_id, world_comm )
    CALL mp_bcast( fmax_search, ionode_id, world_comm )
    CALL mp_bcast( fmax_final, ionode_id, world_comm )
    CALL mp_bcast( opt_maxsteps, ionode_id, world_comm )
    CALL mp_bcast( opt_maxstep, ionode_id, world_comm )
    CALL mp_bcast( opt_method, ionode_id, world_comm )
    CALL mp_bcast( ewin, ionode_id, world_comm )
    CALL mp_bcast( ethr, ionode_id, world_comm )
    CALL mp_bcast( rmsd_thr, ionode_id, world_comm )
    CALL mp_bcast( max_conformers, ionode_id, world_comm )
    CALL mp_bcast( boltz_temp, ionode_id, world_comm )
    CALL mp_bcast( compute_eads, ionode_id, world_comm )
    CALL mp_bcast( xtb_method, ionode_id, world_comm )
    CALL mp_bcast( xtb_etemp, ionode_id, world_comm )
    CALL mp_bcast( xtb_accuracy, ionode_id, world_comm )
    CALL mp_bcast( xtb_charge, ionode_id, world_comm )
    CALL mp_bcast( xtb_mixer_damping, ionode_id, world_comm )
    CALL mp_bcast( xtb_maxiter, ionode_id, world_comm )
    CALL mp_bcast( uma_model, ionode_id, world_comm )
    CALL mp_bcast( uma_task, ionode_id, world_comm )
    CALL mp_bcast( uma_device, ionode_id, world_comm )
    CALL mp_bcast( uma_python, ionode_id, world_comm )
    CALL mp_bcast( uma_server, ionode_id, world_comm )
    CALL mp_bcast( uff_param, ionode_id, world_comm )
    CALL mp_bcast( uff_cutoff, ionode_id, world_comm )
  END SUBROUTINE conf_bcast
  !
  !--------------------------------------------------------------------------
  SUBROUTINE conf_check()
    !------------------------------------------------------------------------
    REAL(DP) :: ptot
    mode = lower_case(ADJUSTL(mode))
    engine = lower_case(ADJUSTL(engine))
    refine_engine = lower_case(ADJUSTL(refine_engine))
    refine_mode = lower_case(ADJUSTL(refine_mode))
    search_method = lower_case(ADJUSTL(search_method))
    xtb_method = lower_case(ADJUSTL(xtb_method))
    opt_method = lower_case(ADJUSTL(opt_method))
    IF ( TRIM(opt_method) /= 'lbfgs' .AND. TRIM(opt_method) /= 'fire' ) &
       CALL errore( 'conf_check', 'opt_method must be lbfgs or fire', 1 )
    IF ( TRIM(search_method) == 'all' ) search_method = 'mtd+gc+mc'
    SELECT CASE ( TRIM(mode) )
    CASE ( 'surface', 'bulk', 'molecule' )
    CASE DEFAULT
       CALL errore( 'conf_check', 'mode must be surface, bulk or molecule', 1 )
    END SELECT
    SELECT CASE ( TRIM(engine) )
    CASE ( 'xtb', 'uma', 'dft', 'uff' )
    CASE DEFAULT
       CALL errore( 'conf_check', 'engine must be xtb, uma, dft or uff', 1 )
    END SELECT
    SELECT CASE ( TRIM(refine_engine) )
    CASE ( 'none', 'xtb', 'uma', 'dft', 'uff' )
    CASE DEFAULT
       CALL errore( 'conf_check', 'refine_engine must be none, xtb, uma, dft or uff', 1 )
    END SELECT
    IF ( .NOT. engine_compiled( engine ) ) CALL errore( 'conf_check', 'engine '//TRIM(engine)// &
         ' not compiled in (available: '//TRIM(engines_compiled())//'); reinstall with '// &
         'install.sh --with-'//TRIM(engine)//'=... and make conf', 1 )
    IF ( .NOT. engine_compiled( refine_engine ) ) CALL errore( 'conf_check', 'refine_engine '// &
         TRIM(refine_engine)//' not compiled in (available: '//TRIM(engines_compiled())//')', 1 )
    SELECT CASE ( TRIM(refine_mode) )
    CASE ( 'relax', 'scf' )
    CASE DEFAULT
       CALL errore( 'conf_check', 'refine_mode must be relax or scf', 1 )
    END SELECT
    IF ( INDEX(search_method,'mc')==0 .AND. INDEX(search_method,'mtd')==0 .AND. &
         INDEX(search_method,'gc')==0 ) &
       CALL errore( 'conf_check', 'search_method: use all, mc, mtd, gc or a + combination (e.g. mtd+mc)', 1 )
    ptot = p_trans + p_rot + p_tors + p_hop + p_flip
    IF ( ptot <= 0.0_DP ) CALL errore( 'conf_check', 'move probabilities must be > 0', 1 )
    p_trans = p_trans/ptot ; p_rot = p_rot/ptot ; p_tors = p_tors/ptot
    p_hop = p_hop/ptot ; p_flip = p_flip/ptot
    IF ( height_max < height_min ) CALL errore( 'conf_check', 'height_max < height_min', 1 )
    IF ( ninit < 1 ) ninit = 1
    IF ( TRIM(uma_python) == ' ' ) uma_python = uma_python_build
    IF ( TRIM(uma_server) == ' ' ) uma_server = TRIM(conf_root)//'/tools/uma_server.py'
    IF ( TRIM(uff_param) == ' ' ) uff_param = TRIM(conf_root)//'/data/UFF.prm'
  END SUBROUTINE conf_check
  !
  !--------------------------------------------------------------------------
  SUBROUTINE conf_summary()
    !------------------------------------------------------------------------
    IF ( .NOT. ionode ) RETURN
    WRITE( stdout, '(/,5X,"Conformational search parameters (&CONFORMATIONAL)")' )
    WRITE( stdout, '(5X,"-------------------------------------------------")' )
    WRITE( stdout, '(5X,"mode           = ",A)' ) TRIM(mode)
    WRITE( stdout, '(5X,"engine         = ",A)' ) TRIM(engine)
    IF ( TRIM(engine) == 'xtb' ) WRITE( stdout, '(5X,"xtb_method     = ",A, &
         &"   etemp = ",F8.1," K   accuracy = ",F6.2)' ) TRIM(xtb_method), xtb_etemp, xtb_accuracy
    IF ( TRIM(engine) == 'uma' ) WRITE( stdout, '(5X,"uma_model      = ",A,"  task = ",A, &
         & "  device = ",A)' ) TRIM(uma_model), TRIM(uma_task), TRIM(uma_device)
    IF ( TRIM(engine) == 'uff' ) WRITE( stdout, '(5X,"uff_param      = ",A)' ) TRIM(uff_param)
    WRITE( stdout, '(5X,"refine_engine  = ",A,"   (",A,", nrefine = ",I4,")")' ) &
         TRIM(refine_engine), TRIM(refine_mode), nrefine
    WRITE( stdout, '(5X,"search_method  = ",A)' ) TRIM(search_method)
    WRITE( stdout, '(5X,"seed           = ",I12)' ) seed
    WRITE( stdout, '(5X,"ninit          = ",I6)' ) ninit
    IF ( INDEX(search_method,'mc') > 0 ) THEN
       WRITE( stdout, '(5X,"MC: nsteps = ",I6,"  T = ",F8.1," K  max_trans = ",F6.2, &
            &" A  max_rot = ",F6.1,"  max_tors = ",F6.1," deg")' ) &
            nmc_steps, mc_temperature, max_trans, max_rot, max_tors
       WRITE( stdout, '(5X,"    P(trans,rot,tors,hop,flip) = ",5F6.3)' ) &
            p_trans, p_rot, p_tors, p_hop, p_flip
    END IF
    IF ( INDEX(search_method,'mtd') > 0 ) THEN
       WRITE( stdout, '(5X,"MTD: runs = ",I3,"  time = ",F7.2," ps  dt = ",F5.2, &
            &" fs  T = ",F7.1," K")' ) mtd_runs, mtd_time, mtd_dt, mtd_temp
       WRITE( stdout, '(5X,"     k_push = ",F7.4," eV/atom  alpha = ",F6.3," A^-2", &
            &"  bias every ",F7.1," fs  dump every ",F7.1," fs")' ) &
            mtd_kpush, mtd_alpha, mtd_bias_every, mtd_dump
    END IF
    IF ( INDEX(search_method,'gc') > 0 ) &
       WRITE( stdout, '(5X,"GC: pairs = ",I5)' ) gc_pairs
    WRITE( stdout, '(5X,"optimizer = ",A,"   fmax search/final = ",2F8.4," eV/A   max steps = ",I6)' ) &
         TRIM(opt_method), fmax_search, fmax_final, opt_maxsteps
    WRITE( stdout, '(5X,"ewin = ",F7.4," eV  ethr = ",F7.4," eV  rmsd_thr = ",F6.3," A")' ) &
         ewin, ethr, rmsd_thr
    WRITE( stdout, '(5X,"pw.x part of the input written to ",A)' ) TRIM(pw_input_file)
  END SUBROUTINE conf_summary
  !
END MODULE conf_params
