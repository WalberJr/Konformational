!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_dft
  !--------------------------------------------------------------------------
  !! Plane-wave DFT engine: PWscf runs in-process. The pw.x part of the
  !! conformational.x input is set up once (iosys/setup/init_run); every
  !! new geometry goes through update_pot/hinit1/electrons/forces, i.e.
  !! the same sequence used by pw.x in relax/MD and driver (i-PI) mode.
  !! Environ (implicit solvation, electrochemical interfaces, ...) is active
  !! when QE was configured --with-environ and the code is run with
  !! "-environ" and an environ.in file, exactly as for pw.x.
  !! The number of atoms and the cell cannot change. Energies eV, forces eV/A.
  !
  USE kinds, ONLY : DP
  IMPLICIT NONE
  PRIVATE
  !
  LOGICAL :: initialized = .FALSE.
  LOGICAL :: first_step  = .TRUE.
  !
  PUBLIC :: dft_init, dft_compute, dft_finalize, dft_is_initialized
  !
CONTAINS
  !
  LOGICAL FUNCTION dft_is_initialized()
    dft_is_initialized = initialized
  END FUNCTION dft_is_initialized
  !
  !--------------------------------------------------------------------------
  SUBROUTINE dft_init()
    !------------------------------------------------------------------------
    USE io_global,         ONLY : stdout, ionode, ionode_id
    USE mp_images,         ONLY : intra_image_comm
    USE control_flags,     ONLY : gamma_only, lforce, lscf, tstress, lmd, lbfgs, nstep
    USE check_stop,        ONLY : check_stop_init
#if defined (__ENVIRON)
    USE plugin_flags,      ONLY : use_environ
    USE environ_pw_module, ONLY : is_ms_gcs, init_ms_gcs
#endif
    !
    IF ( initialized ) RETURN
    IF ( ionode ) WRITE( stdout, '(/,5X,"Initializing the PWscf (DFT) engine",/)' )
    IF ( ionode ) CALL plugin_arguments()
    CALL plugin_arguments_bcast( ionode_id, intra_image_comm )
    CALL iosys()
    IF ( gamma_only ) WRITE( stdout, '(/,5X,"gamma-point specific algorithms are used")' )
#if defined(__LEGACY_PLUGINS)
    CALL plugin_initialization()
#endif
#if defined (__ENVIRON)
    IF ( use_environ ) THEN
       IF ( ionode ) WRITE( stdout, '(5X,"Environ is active in the DFT engine")' )
       IF ( is_ms_gcs() ) CALL init_ms_gcs()
    END IF
#endif
    CALL check_stop_init()
    ! energies and forces at every call; ionic moves are driven here
    lscf    = .TRUE.
    lforce  = .TRUE.
    tstress = .FALSE.
    CALL setup()
    CALL init_run()
    initialized = .TRUE.
    first_step  = .TRUE.
  END SUBROUTINE dft_init
  !
  !--------------------------------------------------------------------------
  SUBROUTINE dft_compute( nat, pos, energy, frc, ok )
    !------------------------------------------------------------------------
    USE ions_base,     ONLY : tau, nat_pw => nat
    USE cell_base,     ONLY : alat
    USE constants,     ONLY : BOHR_RADIUS_ANGS, RYTOEV
    USE control_flags, ONLY : conv_elec, istep, ethr
    USE force_mod,     ONLY : force
    USE ener,          ONLY : etot
    USE extrapolation, ONLY : update_file, update_pot
    INTEGER,  INTENT(IN)  :: nat
    REAL(DP), INTENT(IN)  :: pos(3,nat)
    REAL(DP), INTENT(OUT) :: energy, frc(3,nat)
    LOGICAL,  INTENT(OUT) :: ok
    !
    IF ( .NOT. initialized ) CALL dft_init()
    IF ( nat /= nat_pw ) CALL errore( 'dft_compute', 'number of atoms changed', 1 )
    tau(:,1:nat) = pos(:,1:nat) / ( alat * BOHR_RADIUS_ANGS )
    IF ( .NOT. first_step ) THEN
       CALL update_pot()
       CALL hinit1()
       ethr = 1.0E-6_DP
    END IF
    CALL electrons()
    ok = conv_elec
    CALL forces()          ! PWscf forces (external subroutine)
    energy = etot * RYTOEV
    frc(:,1:nat) = force(:,1:nat) * RYTOEV / BOHR_RADIUS_ANGS
    istep = istep + 1
    CALL update_file()
    first_step = .FALSE.
  END SUBROUTINE dft_compute
  !
  !--------------------------------------------------------------------------
  SUBROUTINE dft_finalize()
    IF ( .NOT. initialized ) RETURN
    CALL punch( 'all' )
  END SUBROUTINE dft_finalize
  !
END MODULE conf_dft
