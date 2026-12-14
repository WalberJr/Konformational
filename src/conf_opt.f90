!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_opt
  !--------------------------------------------------------------------------
  !! FIRE geometry optimizer (Bitzek et al., PRL 97, 170201 (2006)),
  !! same parameters as the ASE implementation. Fixed coordinates are
  !! handled through the system mask (forces already projected).
  !
  USE kinds, ONLY : DP
  IMPLICIT NONE
  PRIVATE
  !
  ABSTRACT INTERFACE
     SUBROUTINE efunc_t( pos, energy, forces, ok )
       IMPORT :: DP
       REAL(DP), INTENT(IN)  :: pos(:,:)
       REAL(DP), INTENT(OUT) :: energy, forces(:,:)
       LOGICAL,  INTENT(OUT) :: ok
     END SUBROUTINE efunc_t
  END INTERFACE
  !
  PUBLIC :: efunc_t, fire_optimize, lbfgs_optimize, optimize_geometry, max_force
  !
CONTAINS
  !
  REAL(DP) FUNCTION max_force( f )
    REAL(DP), INTENT(IN) :: f(:,:)
    INTEGER :: i
    max_force = 0.0_DP
    DO i = 1, SIZE(f,2)
       max_force = MAX( max_force, SQRT(SUM(f(:,i)**2)) )
    END DO
  END FUNCTION max_force
  !
  !--------------------------------------------------------------------------
  SUBROUTINE fire_optimize( efunc, pos, energy, fmax, maxsteps, maxstep, nsteps, &
                            converged, ok, forces_out )
    !------------------------------------------------------------------------
    PROCEDURE(efunc_t) :: efunc
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    REAL(DP), INTENT(OUT)   :: energy
    REAL(DP), INTENT(IN)    :: fmax, maxstep
    INTEGER,  INTENT(IN)    :: maxsteps
    INTEGER,  INTENT(OUT)   :: nsteps
    LOGICAL,  INTENT(OUT)   :: converged, ok
    REAL(DP), INTENT(OUT), OPTIONAL :: forces_out(:,:)
    !
    REAL(DP), PARAMETER :: dt0 = 0.1_DP, dtmax = 1.0_DP, finc = 1.1_DP, fdec = 0.5_DP, &
                           astart = 0.1_DP, fa = 0.99_DP
    INTEGER,  PARAMETER :: nmin = 5
    REAL(DP), ALLOCATABLE :: v(:,:), f(:,:), dr(:,:), best_pos(:,:)
    REAL(DP) :: dt, a, vf, vnorm, fnorm, drnorm, best_e, e_old
    INTEGER :: nsince, it, nup
    !
    ALLOCATE( v(SIZE(pos,1),SIZE(pos,2)), f(SIZE(pos,1),SIZE(pos,2)), &
              dr(SIZE(pos,1),SIZE(pos,2)), best_pos(SIZE(pos,1),SIZE(pos,2)) )
    v = 0.0_DP ; dt = dt0 ; a = astart ; nsince = 0 ; nup = 0
    converged = .FALSE. ; nsteps = 0
    !
    CALL efunc( pos, energy, f, ok )
    IF ( .NOT. ok ) RETURN
    best_e = energy ; best_pos = pos ; e_old = energy
    !
    DO it = 1, maxsteps
       IF ( max_force(f) < fmax ) THEN
          converged = .TRUE. ; EXIT
       END IF
       vf = SUM( v*f )
       IF ( vf > 0.0_DP ) THEN
          vnorm = SQRT( SUM(v*v) ) ; fnorm = SQRT( SUM(f*f) )
          v = (1.0_DP - a)*v + a*f/MAX(fnorm,1.0E-12_DP)*vnorm
          IF ( nsince > nmin ) THEN
             dt = MIN( dt*finc, dtmax ) ; a = a*fa
          END IF
          nsince = nsince + 1
       ELSE
          v = 0.0_DP ; a = astart ; dt = dt*fdec ; nsince = 0
       END IF
       v = v + dt*f
       dr = dt*v
       drnorm = SQRT( SUM(dr*dr) )
       IF ( drnorm > maxstep ) dr = maxstep*dr/drnorm
       pos = pos + dr
       nsteps = it
       CALL efunc( pos, energy, f, ok )
       IF ( .NOT. ok ) THEN
          ! electronic failure: go back to the best point and stop
          pos = best_pos ; energy = best_e
          CALL efunc( pos, energy, f, ok )
          EXIT
       END IF
       IF ( energy < best_e ) THEN
          best_e = energy ; best_pos = pos
       END IF
       ! energy blow-up guard (e.g. SCF jump): count uphill steps
       IF ( energy > e_old + 1.0_DP ) THEN
          nup = nup + 1
          IF ( nup > 5 ) THEN
             pos = best_pos
             CALL efunc( pos, energy, f, ok )
             EXIT
          END IF
       END IF
       e_old = energy
    END DO
    IF ( .NOT. converged .AND. ok ) converged = ( max_force(f) < fmax )
    IF ( PRESENT(forces_out) ) forces_out = f
    DEALLOCATE( v, f, dr, best_pos )
  END SUBROUTINE fire_optimize
  !
  !--------------------------------------------------------------------------
  SUBROUTINE optimize_geometry( method, efunc, pos, energy, fmax, maxsteps, maxstep, nsteps, &
                                converged, ok )
    !! dispatch: 'lbfgs' (default) or 'fire'
    CHARACTER(LEN=*), INTENT(IN) :: method
    PROCEDURE(efunc_t) :: efunc
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    REAL(DP), INTENT(OUT)   :: energy
    REAL(DP), INTENT(IN)    :: fmax, maxstep
    INTEGER,  INTENT(IN)    :: maxsteps
    INTEGER,  INTENT(OUT)   :: nsteps
    LOGICAL,  INTENT(OUT)   :: converged, ok
    IF ( TRIM(method) == 'fire' ) THEN
       CALL fire_optimize( efunc, pos, energy, fmax, maxsteps, maxstep, nsteps, converged, ok )
    ELSE
       CALL lbfgs_optimize( efunc, pos, energy, fmax, maxsteps, maxstep, nsteps, converged, ok )
    END IF
  END SUBROUTINE optimize_geometry
  !
  !--------------------------------------------------------------------------
  SUBROUTINE lbfgs_optimize( efunc, pos, energy, fmax, maxsteps, maxstep, nsteps, &
                             converged, ok )
    !------------------------------------------------------------------------
    !! Limited-memory BFGS (Nocedal), as in ASE: initial inverse Hessian 1/alpha
    !! (alpha = 70 eV/A^2), step capped so that no atom moves more than maxstep.
    !! Safeguard: an energy rise resets the memory and halves the step.
    PROCEDURE(efunc_t) :: efunc
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    REAL(DP), INTENT(OUT)   :: energy
    REAL(DP), INTENT(IN)    :: fmax, maxstep
    INTEGER,  INTENT(IN)    :: maxsteps
    INTEGER,  INTENT(OUT)   :: nsteps
    LOGICAL,  INTENT(OUT)   :: converged, ok
    INTEGER,  PARAMETER :: mem = 30
    REAL(DP), PARAMETER :: alpha = 70.0_DP
    REAL(DP), ALLOCATABLE :: f(:,:), f0(:,:), r0(:,:), q(:,:), dr(:,:), &
                             s(:,:,:), y(:,:,:), best(:,:)
    REAL(DP) :: rho(mem), a(mem), b, ys, longest, e0, ebest, scale
    INTEGER :: n1, n2, it, k, nst, i, ihead, idx, nfail
    !
    n1 = SIZE(pos,1) ; n2 = SIZE(pos,2)
    ALLOCATE( f(n1,n2), f0(n1,n2), r0(n1,n2), q(n1,n2), dr(n1,n2), s(n1,n2,mem), &
              y(n1,n2,mem), best(n1,n2) )
    converged = .FALSE. ; nsteps = 0 ; nst = 0 ; ihead = 0 ; nfail = 0 ; scale = 1.0_DP
    CALL efunc( pos, energy, f, ok )
    IF ( .NOT. ok ) RETURN
    ebest = energy ; best = pos
    DO it = 1, maxsteps
       IF ( max_force(f) < fmax ) THEN
          converged = .TRUE. ; EXIT
       END IF
       ! two-loop recursion: q -> H*g, step = -H*g = H*f
       q = -f
       DO k = 0, nst-1
          idx = MODULO( ihead - 1 - k, mem ) + 1
          a(idx) = rho(idx)*SUM( s(:,:,idx)*q )
          q = q - a(idx)*y(:,:,idx)
       END DO
       q = q/alpha
       DO k = nst-1, 0, -1
          idx = MODULO( ihead - 1 - k, mem ) + 1
          b = rho(idx)*SUM( y(:,:,idx)*q )
          q = q + s(:,:,idx)*( a(idx) - b )
       END DO
       dr = -q
       IF ( SUM( dr*f ) <= 0.0_DP ) THEN          ! not a descent direction: reset
          nst = 0 ; dr = f/alpha
       END IF
       longest = 0.0_DP
       DO i = 1, n2
          longest = MAX( longest, SQRT( SUM( dr(:,i)**2 ) ) )
       END DO
       dr = dr*scale
       IF ( longest*scale > maxstep ) dr = dr*maxstep/(longest*scale)
       r0 = pos ; f0 = f ; e0 = energy
       pos = pos + dr
       nsteps = it
       CALL efunc( pos, energy, f, ok )
       IF ( .NOT. ok ) THEN
          pos = best
          CALL efunc( pos, energy, f, ok )
          EXIT
       END IF
       IF ( energy > e0 + 1.0E-4_DP .AND. nfail < 10 ) THEN
          ! uphill: go back, forget curvature information, shorter step
          nfail = nfail + 1
          pos = r0 ; f = f0 ; energy = e0 ; nst = 0 ; scale = 0.5_DP*scale
          CYCLE
       END IF
       scale = MIN( 1.0_DP, 2.0_DP*scale )
       IF ( energy < ebest ) THEN
          ebest = energy ; best = pos
       END IF
       ! update memory
       ys = SUM( (pos - r0)*(f0 - f) )
       IF ( ys > 1.0E-10_DP ) THEN
          ihead = MODULO( ihead, mem ) + 1
          s(:,:,ihead) = pos - r0
          y(:,:,ihead) = f0 - f
          rho(ihead) = 1.0_DP/ys
          nst = MIN( nst + 1, mem )
       END IF
    END DO
    IF ( .NOT. converged .AND. ok ) converged = ( max_force(f) < fmax )
    DEALLOCATE( f, f0, r0, q, dr, s, y, best )
  END SUBROUTINE lbfgs_optimize
  !
END MODULE conf_opt
