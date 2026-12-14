!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_moves
  !--------------------------------------------------------------------------
  !! Geometry manipulation of the adsorbate: random placement, Monte Carlo
  !! moves (translation, rotation, torsion, site hop, flip), dihedrals,
  !! clash/topology checks, descriptors for duplicate detection.
  !
  USE kinds,       ONLY : DP
  USE conf_util
  USE conf_system
  USE conf_params, ONLY : mode, height_min, height_max, clash_scale, bind_scale, max_trans, max_rot, &
                          max_tors, p_trans, p_rot, p_tors, p_hop, p_flip
  IMPLICIT NONE
  PRIVATE
  !
  REAL(DP), PARAMETER :: deg = pi_c/180.0_DP
  !
  PUBLIC :: make_whole, wrap_adsorbate, ads_com, place_random, randomize_torsions
  PUBLIC :: mc_move, clash, topology_ok, get_dihedral, set_dihedral
  PUBLIC :: min_height, fingerprint_size, fingerprint, binding_info
  PUBLIC :: rotate_adsorbate, translate_adsorbate
  !
CONTAINS
  !
  !--------------------------------------------------------------------------
  SUBROUTINE make_whole( pos )
    !! unwrap the adsorbate so that every bond is a minimum-image bond
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    LOGICAL :: seen(nads)
    INTEGER :: stack(nads), ns, i, j, s
    seen = .FALSE.
    DO s = 1, nads
       IF ( seen(s) ) CYCLE
       seen(s) = .TRUE. ; ns = 1 ; stack(1) = s
       DO WHILE ( ns > 0 )
          i = stack(ns) ; ns = ns - 1
          DO j = 1, nads
             IF ( bonded(i,j) .AND. .NOT. seen(j) ) THEN
                pos(:,ads(j)) = pos(:,ads(i)) + &
                     min_image( pos(:,ads(j)) - pos(:,ads(i)), cell, icell, pbc )
                seen(j) = .TRUE. ; ns = ns + 1 ; stack(ns) = j
             END IF
          END DO
       END DO
    END DO
  END SUBROUTINE make_whole
  !
  FUNCTION ads_com( pos ) RESULT(c)
    REAL(DP), INTENT(IN) :: pos(:,:)
    REAL(DP) :: c(3), mt
    INTEGER :: k
    c = 0.0_DP ; mt = 0.0_DP
    DO k = 1, nads
       c = c + amass(ads(k))*pos(:,ads(k))
       mt = mt + amass(ads(k))
    END DO
    c = c / mt
  END FUNCTION ads_com
  !
  SUBROUTINE translate_adsorbate( pos, d )
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    REAL(DP), INTENT(IN) :: d(3)
    INTEGER :: k
    DO k = 1, nads
       pos(:,ads(k)) = pos(:,ads(k)) + d
    END DO
  END SUBROUTINE translate_adsorbate
  !
  SUBROUTINE rotate_adsorbate( pos, rot )
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    REAL(DP), INTENT(IN) :: rot(3,3)
    REAL(DP) :: c(3)
    INTEGER :: k
    c = ads_com( pos )
    DO k = 1, nads
       pos(:,ads(k)) = c + MATMUL( rot, pos(:,ads(k)) - c )
    END DO
  END SUBROUTINE rotate_adsorbate
  !
  SUBROUTINE wrap_adsorbate( pos )
    !! bring the adsorbate centre of mass inside the cell (molecule kept whole)
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    REAL(DP) :: s(3), sh(3)
    INTEGER :: i
    LOGICAL :: wr(3)
    IF ( .NOT. ANY(pbc) ) RETURN
    CALL make_whole( pos )
    wr = pbc
    IF ( TRIM(mode) == 'surface' ) wr(3) = .FALSE.
    s = MATMUL( icell, ads_com(pos) )
    sh = 0.0_DP
    DO i = 1, 3
       IF ( wr(i) ) sh(i) = -FLOOR( s(i) )
    END DO
    CALL translate_adsorbate( pos, MATMUL( cell, sh ) )
  END SUBROUTINE wrap_adsorbate
  !
  REAL(DP) FUNCTION min_height( pos )
    !! lowest adsorbate atom above the top substrate layer (surface mode)
    REAL(DP), INTENT(IN) :: pos(:,:)
    INTEGER :: k
    min_height = 1.0E30_DP
    DO k = 1, nads
       min_height = MIN( min_height, DOT_PRODUCT( pos(:,ads(k)), normal ) - z_top )
    END DO
  END FUNCTION min_height
  !
  !--------------------------------------------------------------------------
  SUBROUTINE place_random( pos, ok )
    !------------------------------------------------------------------------
    !! random orientation + random position (surface: random lateral site
    !! and height in [height_min,height_max]; bulk: random point in the cell)
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    LOGICAL, INTENT(OUT) :: ok
    INTEGER :: itry
    REAL(DP) :: s(3), target(3), h
    REAL(DP), ALLOCATABLE :: p0(:,:)
    ALLOCATE( p0(3,SIZE(pos,2)) )
    CALL make_whole( pos )
    p0 = pos
    ok = .FALSE.
    DO itry = 1, 500
       pos = p0
       CALL randomize_torsions( pos )
       CALL rotate_adsorbate( pos, random_rotation() )
       SELECT CASE ( TRIM(mode) )
       CASE ( 'surface' )
          s = (/ rng_uniform(), rng_uniform(), 0.0_DP /)
          target = MATMUL( cell, s )
          target = target - DOT_PRODUCT( target, normal )*normal
          CALL translate_adsorbate( pos, target - ( ads_com(pos) - &
               DOT_PRODUCT( ads_com(pos), normal )*normal ) )
          h = height_min + ( height_max - height_min )*rng_uniform()
          CALL translate_adsorbate( pos, ( h - min_height(pos) )*normal )
       CASE ( 'bulk' )
          s = (/ rng_uniform(), rng_uniform(), rng_uniform() /)
          CALL translate_adsorbate( pos, MATMUL( cell, s ) - ads_com(pos) )
       CASE DEFAULT
       END SELECT
       CALL wrap_adsorbate( pos )
       IF ( .NOT. clash( pos ) ) THEN
          ok = .TRUE. ; EXIT
       END IF
    END DO
    DEALLOCATE( p0 )
  END SUBROUTINE place_random
  !
  SUBROUTINE randomize_torsions( pos )
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    INTEGER :: k
    REAL(DP), ALLOCATABLE :: p0(:,:)
    ALLOCATE( p0(3,SIZE(pos,2)) )
    DO k = 1, nrot
       p0 = pos
       CALL rotate_torsion( pos, k, ( 2.0_DP*rng_uniform() - 1.0_DP )*pi_c )
       IF ( clash_intra( pos ) ) pos = p0
    END DO
    DEALLOCATE( p0 )
  END SUBROUTINE randomize_torsions
  !
  !--------------------------------------------------------------------------
  SUBROUTINE rotate_torsion( pos, k, angle )
    !! rotate the moving side of rotatable bond k by angle (radians)
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    INTEGER, INTENT(IN) :: k
    REAL(DP), INTENT(IN) :: angle
    REAL(DP) :: axis(3), rot(3,3), orig(3)
    INTEGER :: i, b, c
    CALL make_whole( pos )
    b = rot_bond(2,k) ; c = rot_bond(3,k)
    orig = pos(:,ads(c))
    axis = pos(:,ads(c)) - pos(:,ads(b))
    rot = rotation_matrix( axis, angle )
    DO i = 1, nads
       IF ( rot_side(i,k) ) pos(:,ads(i)) = orig + MATMUL( rot, pos(:,ads(i)) - orig )
    END DO
  END SUBROUTINE rotate_torsion
  !
  REAL(DP) FUNCTION get_dihedral( pos, k )
    REAL(DP), INTENT(IN) :: pos(:,:)
    INTEGER, INTENT(IN) :: k
    REAL(DP) :: b1(3), b2(3), b3(3), m(3), n(3)
    b1 = min_image( pos(:,ads(rot_bond(2,k))) - pos(:,ads(rot_bond(1,k))), cell, icell, pbc )
    b2 = min_image( pos(:,ads(rot_bond(3,k))) - pos(:,ads(rot_bond(2,k))), cell, icell, pbc )
    b3 = min_image( pos(:,ads(rot_bond(4,k))) - pos(:,ads(rot_bond(3,k))), cell, icell, pbc )
    m = cross( b1, b2 ) ; n = cross( b2, b3 )
    get_dihedral = ATAN2( norm3(b2)*DOT_PRODUCT(b1,n), DOT_PRODUCT(m,n) )
  END FUNCTION get_dihedral
  !
  SUBROUTINE set_dihedral( pos, k, value )
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    INTEGER, INTENT(IN) :: k
    REAL(DP), INTENT(IN) :: value
    REAL(DP) :: cur
    INTEGER :: it
    DO it = 1, 3        ! side atoms move rigidly: one step is exact up to sign convention
       cur = get_dihedral( pos, k )
       IF ( ABS( MODULO( value - cur + pi_c, 2.0_DP*pi_c ) - pi_c ) < 1.0E-6_DP ) EXIT
       CALL rotate_torsion( pos, k, MODULO( value - cur + pi_c, 2.0_DP*pi_c ) - pi_c )
       IF ( ABS( MODULO( value - get_dihedral(pos,k) + pi_c, 2.0_DP*pi_c ) - pi_c ) > 1.0E-3_DP ) &
          CALL rotate_torsion( pos, k, -2.0_DP*( MODULO( value - cur + pi_c, 2.0_DP*pi_c ) - pi_c ) )
    END DO
  END SUBROUTINE set_dihedral
  !
  !--------------------------------------------------------------------------
  SUBROUTINE mc_move( pos, kind_name, ok )
    !------------------------------------------------------------------------
    !! apply one random Monte Carlo move; retries until no clash
    REAL(DP), INTENT(INOUT) :: pos(:,:)
    CHARACTER(LEN=*), INTENT(OUT) :: kind_name
    LOGICAL, INTENT(OUT) :: ok
    REAL(DP), ALLOCATABLE :: p0(:,:)
    REAL(DP) :: r, d(3), ax(3), h, s(3), target(3)
    INTEGER :: itry, k
    ALLOCATE( p0(3,SIZE(pos,2)) )
    p0 = pos
    ok = .FALSE.
    DO itry = 1, 200
       pos = p0
       r = rng_uniform()
       ! isolated molecule: rigid moves are meaningless, use torsions only
       IF ( TRIM(mode) == 'molecule' ) r = p_trans + p_rot + p_tors*rng_uniform()
       IF ( nrot == 0 .AND. r >= p_trans + p_rot .AND. r < p_trans + p_rot + p_tors ) &
          r = p_trans + p_rot*rng_uniform()
       IF ( r < p_trans ) THEN
          kind_name = 'trans'
          d = (/ 2.0_DP*rng_uniform()-1.0_DP, 2.0_DP*rng_uniform()-1.0_DP, &
                 2.0_DP*rng_uniform()-1.0_DP /) * max_trans
          IF ( TRIM(mode) == 'surface' ) THEN
             d = d - DOT_PRODUCT( d, normal )*normal
             d = d + 0.3_DP*max_trans*( 2.0_DP*rng_uniform() - 1.0_DP )*normal
          END IF
          CALL translate_adsorbate( pos, d )
       ELSE IF ( r < p_trans + p_rot ) THEN
          kind_name = 'rot'
          CALL rotate_adsorbate( pos, rotation_matrix( rng_unit_vector(), &
               ( 2.0_DP*rng_uniform() - 1.0_DP )*max_rot*deg ) )
       ELSE IF ( r < p_trans + p_rot + p_tors ) THEN
          kind_name = 'tors'
          k = rng_int( nrot )
          IF ( rng_uniform() < 0.5_DP ) THEN
             ! jump between staggered minima (+-120 deg)
             CALL rotate_torsion( pos, k, SIGN( 120.0_DP*deg, rng_uniform() - 0.5_DP ) )
          ELSE
             CALL rotate_torsion( pos, k, ( 2.0_DP*rng_uniform() - 1.0_DP )*max_tors*deg )
          END IF
          ! occasionally a second torsion
          IF ( nrot > 1 .AND. rng_uniform() < 0.3_DP ) &
             CALL rotate_torsion( pos, rng_int(nrot), SIGN( 120.0_DP*deg, rng_uniform() - 0.5_DP ) )
       ELSE IF ( r < p_trans + p_rot + p_tors + p_hop ) THEN
          kind_name = 'hop'
          IF ( TRIM(mode) == 'surface' ) THEN
             s = (/ rng_uniform(), rng_uniform(), 0.0_DP /)
             target = MATMUL( cell, s )
             target = target - DOT_PRODUCT( target, normal )*normal
             CALL translate_adsorbate( pos, target - ( ads_com(pos) - &
                  DOT_PRODUCT( ads_com(pos), normal )*normal ) )
             h = height_min + ( height_max - height_min )*rng_uniform()
             CALL translate_adsorbate( pos, ( h - min_height(pos) )*normal )
          ELSE IF ( TRIM(mode) == 'bulk' ) THEN
             s = (/ rng_uniform(), rng_uniform(), rng_uniform() /)
             CALL translate_adsorbate( pos, MATMUL( cell, s ) - ads_com(pos) )
          END IF
       ELSE
          kind_name = 'flip'
          IF ( TRIM(mode) == 'surface' ) THEN
             ax = rng_unit_vector()
             ax = ax - DOT_PRODUCT( ax, normal )*normal
             CALL rotate_adsorbate( pos, rotation_matrix( ax, pi_c ) )
             CALL translate_adsorbate( pos, ( height_min + 0.3_DP - min_height(pos) )*normal )
          ELSE
             CALL rotate_adsorbate( pos, random_rotation() )
          END IF
       END IF
       ! keep the adsorbate above the surface
       IF ( TRIM(mode) == 'surface' ) THEN
          h = min_height( pos )
          IF ( h < 0.8_DP*height_min ) CALL translate_adsorbate( pos, ( height_min - h )*normal )
          IF ( h > height_max + 2.0_DP ) CALL translate_adsorbate( pos, ( height_max - h )*normal )
       END IF
       CALL wrap_adsorbate( pos )
       IF ( .NOT. clash( pos ) ) THEN
          ok = .TRUE. ; EXIT
       END IF
    END DO
    IF ( .NOT. ok ) pos = p0
    DEALLOCATE( p0 )
  END SUBROUTINE mc_move
  !
  !--------------------------------------------------------------------------
  LOGICAL FUNCTION clash( pos )
    !! too-short contacts adsorbate-substrate or nonbonded adsorbate pairs
    REAL(DP), INTENT(IN) :: pos(:,:)
    INTEGER :: k, j
    REAL(DP) :: d, rmin
    clash = clash_intra( pos )
    IF ( clash ) RETURN
    DO k = 1, nads
       DO j = 1, nat
          IF ( is_ads(j) ) CYCLE
          d = norm3( dvec( pos, ads(k), j ) )
          rmin = clash_scale*( covalent_radius(zat(ads(k))) + covalent_radius(zat(j)) )
          IF ( d < rmin ) THEN
             clash = .TRUE. ; RETURN
          END IF
       END DO
    END DO
  END FUNCTION clash
  !
  LOGICAL FUNCTION clash_intra( pos )
    REAL(DP), INTENT(IN) :: pos(:,:)
    INTEGER :: i, j
    REAL(DP) :: d, rmin
    clash_intra = .FALSE.
    DO i = 1, nads
       DO j = i+1, nads
          IF ( topo_dist(i,j) <= 2 ) CYCLE
          d = norm3( dvec( pos, ads(i), ads(j) ) )
          rmin = 0.85_DP*( covalent_radius(zat(ads(i))) + covalent_radius(zat(ads(j))) ) + 0.3_DP
          IF ( zat(ads(i)) == 1 .OR. zat(ads(j)) == 1 ) rmin = rmin - 0.25_DP  ! allow H-bonds
          IF ( d < rmin ) THEN
             clash_intra = .TRUE. ; RETURN
          END IF
       END DO
    END DO
  END FUNCTION clash_intra
  !
  LOGICAL FUNCTION topology_ok( pos )
    !! covalent topology of the adsorbate unchanged (no reaction/dissociation)
    REAL(DP), INTENT(IN) :: pos(:,:)
    LOGICAL :: bm(nads,nads)
    CALL adsorbate_bonds( pos, bm )
    topology_ok = ALL( bm .EQV. bonded )
  END FUNCTION topology_ok
  !
  !--------------------------------------------------------------------------
  INTEGER FUNCTION fingerprint_size()
    fingerprint_size = nads*(nads-1)/2 + nads
  END FUNCTION fingerprint_size
  !
  SUBROUTINE fingerprint( pos, fp )
    !! permutation-invariant descriptor: sorted intramolecular distances +
    !! sorted heights above the surface (zero for bulk/molecule). Invariant
    !! under the symmetry operations of the substrate and lattice translations.
    REAL(DP), INTENT(IN) :: pos(:,:)
    REAL(DP), INTENT(OUT) :: fp(:)
    INTEGER :: i, j, n, nd
    nd = nads*(nads-1)/2
    n = 0
    DO i = 1, nads
       DO j = i+1, nads
          n = n + 1
          fp(n) = norm3( dvec( pos, ads(i), ads(j) ) )
       END DO
    END DO
    CALL sort_real( fp(1:nd) )
    DO i = 1, nads
       IF ( TRIM(mode) == 'surface' ) THEN
          fp(nd+i) = DOT_PRODUCT( pos(:,ads(i)), normal ) - z_top
       ELSE IF ( TRIM(mode) == 'bulk' ) THEN
          fp(nd+i) = nearest_substrate( pos, ads(i) )
       ELSE
          fp(nd+i) = 0.0_DP
       END IF
    END DO
    CALL sort_real( fp(nd+1:nd+nads) )
  END SUBROUTINE fingerprint
  !
  REAL(DP) FUNCTION nearest_substrate( pos, ia )
    REAL(DP), INTENT(IN) :: pos(:,:)
    INTEGER, INTENT(IN) :: ia
    INTEGER :: j
    nearest_substrate = 0.0_DP
    IF ( nads == nat ) RETURN
    nearest_substrate = 1.0E30_DP
    DO j = 1, nat
       IF ( is_ads(j) ) CYCLE
       nearest_substrate = MIN( nearest_substrate, norm3( dvec( pos, ia, j ) ) )
    END DO
  END FUNCTION nearest_substrate
  !
  SUBROUTINE sort_real( a )
    REAL(DP), INTENT(INOUT) :: a(:)
    INTEGER :: i, j
    REAL(DP) :: t
    DO i = 2, SIZE(a)
       t = a(i) ; j = i - 1
       DO WHILE ( j >= 1 )
          IF ( a(j) <= t ) EXIT
          a(j+1) = a(j) ; j = j - 1
       END DO
       a(j+1) = t
    END DO
  END SUBROUTINE sort_real
  !
  !--------------------------------------------------------------------------
  SUBROUTINE binding_info( pos, desc, nbound )
    !! adsorbate atoms bound to the substrate and their site (top/bridge/hollow)
    REAL(DP), INTENT(IN) :: pos(:,:)
    CHARACTER(LEN=*), INTENT(OUT) :: desc
    INTEGER, INTENT(OUT) :: nbound
    INTEGER :: k, j, nc, kmin, jmin
    REAL(DP) :: d, dmin
    CHARACTER(LEN=8) :: site
    desc = ' ' ; nbound = 0
    IF ( nads == nat ) THEN
       desc = 'gas' ; RETURN
    END IF
    DO k = 1, nads
       nc = 0
       DO j = 1, nat
          IF ( is_ads(j) ) CYCLE
          d = norm3( dvec( pos, ads(k), j ) )
          IF ( d < bind_scale*( covalent_radius(zat(ads(k))) + covalent_radius(zat(j)) ) ) nc = nc + 1
       END DO
       IF ( nc == 0 ) CYCLE
       nbound = nbound + 1
       SELECT CASE ( nc )
       CASE ( 1 ) ; site = 'top'
       CASE ( 2 ) ; site = 'bridge'
       CASE ( 3 ) ; site = 'hollow'
       CASE DEFAULT ; site = 'hollow4'
       END SELECT
       IF ( LEN_TRIM(desc) < LEN(desc) - 20 ) &
          WRITE( desc(LEN_TRIM(desc)+2:), '(A,I0,"(",A,")")' ) TRIM(elem(ads(k))), k, TRIM(site)
    END DO
    IF ( nbound == 0 ) THEN
       ! no contact within bind_scale: report the shortest heavy-atom contact
       dmin = 1.0E30_DP ; kmin = 0 ; jmin = 0
       DO k = 1, nads
          IF ( zat(ads(k)) == 1 .AND. ANY( zat(ads) /= 1 ) ) CYCLE
          DO j = 1, nat
             IF ( is_ads(j) ) CYCLE
             d = norm3( dvec( pos, ads(k), j ) )
             IF ( d < dmin ) THEN
                dmin = d ; kmin = k ; jmin = j
             END IF
          END DO
       END DO
       IF ( kmin > 0 ) WRITE( desc, '("no bond: ",A,I0,"..",A," ",F4.2)' ) &
            TRIM(elem(ads(kmin))), kmin, TRIM(elem(jmin)), dmin
       IF ( TRIM(mode) == 'surface' ) &
          WRITE( desc(LEN_TRIM(desc)+1:), '(" h=",F4.2)' ) min_height( pos )
    END IF
    desc = ADJUSTL( desc )
  END SUBROUTINE binding_info
  !
END MODULE conf_moves
