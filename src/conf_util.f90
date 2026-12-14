!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_util
  !--------------------------------------------------------------------------
  !! Generic utilities for conformational.x: a reproducible random number
  !! generator (identical on every MPI rank), periodic geometry helpers,
  !! rotations and covalent radii.
  !
  USE kinds, ONLY : DP
  IMPLICIT NONE
  PRIVATE
  !
  REAL(DP), PARAMETER, PUBLIC :: pi_c   = 3.14159265358979323846_DP
  REAL(DP), PARAMETER, PUBLIC :: kb_ev  = 8.617333262E-5_DP   ! eV/K
  REAL(DP), PARAMETER, PUBLIC :: ev_kcal = 23.060547830619_DP ! kcal/mol per eV
  !
  INTEGER(8) :: rng_state = 88172645463325252_8
  !
  PUBLIC :: rng_seed, rng_uniform, rng_gauss, rng_int, rng_unit_vector
  PUBLIC :: cross, norm3, rotation_matrix, random_rotation
  PUBLIC :: cell_inverse, min_image, wrap_frac
  PUBLIC :: covalent_radius, lower_case, upper_case
  !
CONTAINS
  !
  SUBROUTINE rng_seed( seed )
    INTEGER, INTENT(IN) :: seed
    INTEGER :: i
    REAL(DP) :: x
    rng_state = INT(seed,8) * 2654435761_8 + 1442695040888963407_8
    IF ( rng_state == 0_8 ) rng_state = 88172645463325252_8
    DO i = 1, 20
       x = rng_uniform()
    END DO
  END SUBROUTINE rng_seed
  !
  FUNCTION rng_uniform() RESULT(r)
    !! xorshift64* generator, uniform in [0,1)
    REAL(DP) :: r
    INTEGER(8) :: x, y
    x = rng_state
    x = IEOR( x, ISHFT( x, -12 ) )
    x = IEOR( x, ISHFT( x,  25 ) )
    x = IEOR( x, ISHFT( x, -27 ) )
    rng_state = x
    y = ISHFT( x * 2685821657736338717_8, -11 )   ! 53 random bits
    r = REAL( y, DP ) / 9007199254740992.0_DP
  END FUNCTION rng_uniform
  !
  FUNCTION rng_gauss() RESULT(g)
    REAL(DP) :: g, u1, u2
    u1 = MAX( rng_uniform(), 1.0E-300_DP )
    u2 = rng_uniform()
    g = SQRT( -2.0_DP*LOG(u1) ) * COS( 2.0_DP*pi_c*u2 )
  END FUNCTION rng_gauss
  !
  FUNCTION rng_int( n ) RESULT(k)
    !! uniform integer in 1..n
    INTEGER, INTENT(IN) :: n
    INTEGER :: k
    k = MIN( n, 1 + INT( rng_uniform()*n ) )
  END FUNCTION rng_int
  !
  FUNCTION rng_unit_vector() RESULT(v)
    REAL(DP) :: v(3), z, phi, s
    z = 2.0_DP*rng_uniform() - 1.0_DP
    phi = 2.0_DP*pi_c*rng_uniform()
    s = SQRT( MAX(0.0_DP, 1.0_DP - z*z) )
    v = (/ s*COS(phi), s*SIN(phi), z /)
  END FUNCTION rng_unit_vector
  !
  PURE FUNCTION cross( a, b ) RESULT(c)
    REAL(DP), INTENT(IN) :: a(3), b(3)
    REAL(DP) :: c(3)
    c = (/ a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1) /)
  END FUNCTION cross
  !
  PURE FUNCTION norm3( a ) RESULT(n)
    REAL(DP), INTENT(IN) :: a(3)
    REAL(DP) :: n
    n = SQRT( SUM(a*a) )
  END FUNCTION norm3
  !
  PURE FUNCTION rotation_matrix( axis, angle ) RESULT(r)
    !! Rodrigues rotation matrix (angle in radians, right-handed)
    REAL(DP), INTENT(IN) :: axis(3), angle
    REAL(DP) :: r(3,3), u(3), c, s, t
    u = axis / MAX( SQRT(SUM(axis*axis)), 1.0E-12_DP )
    c = COS(angle) ; s = SIN(angle) ; t = 1.0_DP - c
    r(1,1) = t*u(1)*u(1) + c
    r(1,2) = t*u(1)*u(2) - s*u(3)
    r(1,3) = t*u(1)*u(3) + s*u(2)
    r(2,1) = t*u(1)*u(2) + s*u(3)
    r(2,2) = t*u(2)*u(2) + c
    r(2,3) = t*u(2)*u(3) - s*u(1)
    r(3,1) = t*u(1)*u(3) - s*u(2)
    r(3,2) = t*u(2)*u(3) + s*u(1)
    r(3,3) = t*u(3)*u(3) + c
  END FUNCTION rotation_matrix
  !
  FUNCTION random_rotation() RESULT(r)
    !! uniformly distributed random rotation (random quaternion)
    REAL(DP) :: r(3,3), q(4), u1, u2, u3
    u1 = rng_uniform() ; u2 = rng_uniform() ; u3 = rng_uniform()
    q(1) = SQRT(1.0_DP-u1)*SIN(2.0_DP*pi_c*u2)
    q(2) = SQRT(1.0_DP-u1)*COS(2.0_DP*pi_c*u2)
    q(3) = SQRT(u1)*SIN(2.0_DP*pi_c*u3)
    q(4) = SQRT(u1)*COS(2.0_DP*pi_c*u3)
    r(1,1) = 1.0_DP - 2.0_DP*(q(2)**2 + q(3)**2)
    r(1,2) = 2.0_DP*(q(1)*q(2) - q(3)*q(4))
    r(1,3) = 2.0_DP*(q(1)*q(3) + q(2)*q(4))
    r(2,1) = 2.0_DP*(q(1)*q(2) + q(3)*q(4))
    r(2,2) = 1.0_DP - 2.0_DP*(q(1)**2 + q(3)**2)
    r(2,3) = 2.0_DP*(q(2)*q(3) - q(1)*q(4))
    r(3,1) = 2.0_DP*(q(1)*q(3) - q(2)*q(4))
    r(3,2) = 2.0_DP*(q(2)*q(3) + q(1)*q(4))
    r(3,3) = 1.0_DP - 2.0_DP*(q(1)**2 + q(2)**2)
  END FUNCTION random_rotation
  !
  SUBROUTINE cell_inverse( cell, icell )
    !! cell(:,i) = i-th lattice vector; icell = inverse (rows = reciprocal/2pi)
    REAL(DP), INTENT(IN)  :: cell(3,3)
    REAL(DP), INTENT(OUT) :: icell(3,3)
    REAL(DP) :: det
    det = DOT_PRODUCT( cell(:,1), cross(cell(:,2),cell(:,3)) )
    icell(1,:) = cross( cell(:,2), cell(:,3) ) / det
    icell(2,:) = cross( cell(:,3), cell(:,1) ) / det
    icell(3,:) = cross( cell(:,1), cell(:,2) ) / det
  END SUBROUTINE cell_inverse
  !
  PURE FUNCTION min_image( d, cell, icell, pbc ) RESULT(dm)
    !! minimum-image version of the displacement d (cartesian)
    REAL(DP), INTENT(IN) :: d(3), cell(3,3), icell(3,3)
    LOGICAL,  INTENT(IN) :: pbc(3)
    REAL(DP) :: dm(3), s(3), best(3), trial(3), dbest
    INTEGER :: i, j, k, ni, nj, nk
    s = MATMUL( icell, d )
    DO i = 1, 3
       IF ( pbc(i) ) s(i) = s(i) - ANINT( s(i) )
    END DO
    dm = MATMUL( cell, s )
    ! check neighbouring images (needed for strongly skewed cells)
    best = dm ; dbest = SUM(dm*dm)
    ni = MERGE(1,0,pbc(1)) ; nj = MERGE(1,0,pbc(2)) ; nk = MERGE(1,0,pbc(3))
    DO i = -ni, ni
       DO j = -nj, nj
          DO k = -nk, nk
             trial = dm + i*cell(:,1) + j*cell(:,2) + k*cell(:,3)
             IF ( SUM(trial*trial) < dbest - 1.0E-12_DP ) THEN
                best = trial ; dbest = SUM(trial*trial)
             END IF
          END DO
       END DO
    END DO
    dm = best
  END FUNCTION min_image
  !
  PURE FUNCTION wrap_frac( s, pbc ) RESULT(w)
    REAL(DP), INTENT(IN) :: s(3)
    LOGICAL,  INTENT(IN) :: pbc(3)
    REAL(DP) :: w(3)
    INTEGER :: i
    w = s
    DO i = 1, 3
       IF ( pbc(i) ) w(i) = s(i) - FLOOR( s(i) )
    END DO
  END FUNCTION wrap_frac
  !
  PURE FUNCTION covalent_radius( z ) RESULT(r)
    !! Single-bond covalent radii (Angstrom), Pyykko & Atsumi 2009, Z=1..96
    INTEGER, INTENT(IN) :: z
    REAL(DP) :: r
    REAL(DP), PARAMETER :: rc(96) = (/ &
       0.32_DP,0.46_DP,1.33_DP,1.02_DP,0.85_DP,0.75_DP,0.71_DP,0.63_DP,0.64_DP,0.67_DP, &
       1.55_DP,1.39_DP,1.26_DP,1.16_DP,1.11_DP,1.03_DP,0.99_DP,0.96_DP,1.96_DP,1.71_DP, &
       1.48_DP,1.36_DP,1.34_DP,1.22_DP,1.19_DP,1.16_DP,1.11_DP,1.10_DP,1.12_DP,1.18_DP, &
       1.24_DP,1.21_DP,1.21_DP,1.16_DP,1.14_DP,1.17_DP,2.10_DP,1.85_DP,1.63_DP,1.54_DP, &
       1.47_DP,1.38_DP,1.28_DP,1.25_DP,1.25_DP,1.20_DP,1.28_DP,1.36_DP,1.42_DP,1.40_DP, &
       1.40_DP,1.36_DP,1.33_DP,1.31_DP,2.32_DP,1.96_DP,1.80_DP,1.63_DP,1.76_DP,1.74_DP, &
       1.73_DP,1.72_DP,1.68_DP,1.69_DP,1.68_DP,1.67_DP,1.66_DP,1.65_DP,1.64_DP,1.70_DP, &
       1.62_DP,1.52_DP,1.46_DP,1.37_DP,1.31_DP,1.29_DP,1.22_DP,1.23_DP,1.24_DP,1.33_DP, &
       1.44_DP,1.44_DP,1.51_DP,1.45_DP,1.47_DP,1.42_DP,2.23_DP,2.01_DP,1.86_DP,1.75_DP, &
       1.69_DP,1.70_DP,1.71_DP,1.72_DP,1.66_DP,1.66_DP /)
    IF ( z >= 1 .AND. z <= 96 ) THEN
       r = rc(z)
    ELSE
       r = 1.5_DP
    END IF
  END FUNCTION covalent_radius
  !
  FUNCTION lower_case( s ) RESULT(l)
    CHARACTER(LEN=*), INTENT(IN) :: s
    CHARACTER(LEN=LEN(s)) :: l
    INTEGER :: i, ic
    l = s
    DO i = 1, LEN(s)
       ic = ICHAR(s(i:i))
       IF ( ic >= 65 .AND. ic <= 90 ) l(i:i) = CHAR(ic+32)
    END DO
  END FUNCTION lower_case
  !
  FUNCTION upper_case( s ) RESULT(l)
    CHARACTER(LEN=*), INTENT(IN) :: s
    CHARACTER(LEN=LEN(s)) :: l
    INTEGER :: i, ic
    l = s
    DO i = 1, LEN(s)
       ic = ICHAR(s(i:i))
       IF ( ic >= 97 .AND. ic <= 122 ) l(i:i) = CHAR(ic-32)
    END DO
  END FUNCTION upper_case
  !
END MODULE conf_util
