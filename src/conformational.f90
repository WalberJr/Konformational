!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
PROGRAM conformational
  !--------------------------------------------------------------------------
  !! conformational.x : conformational and adsorption-mode search for
  !! molecules on surfaces, inside bulk hosts or in the gas phase.
  !!
  !! Usage (same command-line conventions as pw.x):
  !!    mpirun -np N conformational.x [-environ] -i input.in > output.out
  !!
  !! The input is a pw.x input plus the namelist &CONFORMATIONAL.
  !! Engines: xTB (GFN2/GFN1 via tblite), UMA (fairchem), DFT (PWscf,
  !! optionally with Environ) and UFF. See CONFORMATIONAL/Doc/INPUT_CONFORMATIONAL.md
  !
  USE kinds,                ONLY : DP
  USE io_global,            ONLY : stdout, ionode
  USE mp_global,            ONLY : mp_startup, mp_global_end
  USE environment,          ONLY : environment_start, environment_end
  USE read_input,           ONLY : read_input_file
  USE command_line_options, ONLY : input_file_
  USE conf_params,          ONLY : conf_read_input, conf_summary, pw_input_file, seed, engine, &
                                   refine_engine
  USE conf_system,          ONLY : system_from_qe_input, system_summary
  USE conf_util,            ONLY : rng_seed
  USE conf_search,          ONLY : run_search
  USE conf_engine,          ONLY : engine_report, engine_finalize
  USE conf_dft,             ONLY : dft_is_initialized, dft_finalize
  USE conf_config,          ONLY : engines_compiled
  IMPLICIT NONE
  INTEGER :: exit_status
  !
  CALL mp_startup( )
  CALL environment_start( 'CONFORMATIONAL' )
  IF ( ionode ) THEN
     WRITE( stdout, '(/,5X,"conformational.x : conformational & adsorption search plugin")' )
     WRITE( stdout, '(5X,"engines compiled in: ",A)' ) TRIM(engines_compiled())
     WRITE( stdout, '(5X,"algorithms: random sampling, RMSD-biased metadynamics,", &
          &" genetic crossing, Monte Carlo minimization")' )
  END IF
  !
  CALL conf_read_input( input_file_ )
  CALL read_input_file( 'PW', pw_input_file )
  CALL system_from_qe_input()
  CALL rng_seed( seed )
  CALL conf_summary()
  CALL system_summary()
  !
  CALL run_search()
  !
  CALL engine_report()
  CALL engine_finalize()
  exit_status = 0
  IF ( dft_is_initialized() ) THEN
     CALL dft_finalize()
     CALL laxlib_end()
     CALL stop_run( exit_status )     ! closes PWscf (and Environ), ends MPI
     CALL do_stop( exit_status )
  ELSE
     CALL environment_end( 'CONFORMATIONAL' )
     CALL mp_global_end()
  END IF
  !
END PROGRAM conformational
