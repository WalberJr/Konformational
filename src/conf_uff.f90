!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_uff
  !--------------------------------------------------------------------------
  !! Universal Force Field (Rappe et al., JACS 114, 10024 (1992)) with
  !! periodic boundary conditions.
  !!
  !! Bonded terms (bond, angle, torsion, inversion) are built from the
  !! covalent topology of the adsorbate. Adsorbate-substrate and nonbonded
  !! adsorbate-adsorbate interactions are Lennard-Jones 12-6 (UFF x_i, D_i)
  !! summed over periodic images within a cutoff. Pairs of two fixed atoms
  !! are skipped (constant energy). No electrostatics. UFF describes only
  !! physisorption on metals: use it as a cheap pre-screening engine.
  !! Energies in eV, forces in eV/A.
  !
  USE kinds,     ONLY : DP
  USE conf_util, ONLY : cross, norm3, min_image, covalent_radius, ev_kcal
  IMPLICIT NONE
  PRIVATE
  !
  TYPE :: uff_par_t
     CHARACTER(LEN=8) :: label
     REAL(DP) :: r1, theta0, x1, d1, zeta, z1, vi, uj, xi
  END TYPE uff_par_t
  !
  INTEGER :: npar = 0
  TYPE(uff_par_t), ALLOCATABLE :: par(:)
  !
  ! topology / terms
  INTEGER :: nat_ = 0
  INTEGER, ALLOCATABLE :: atype(:)                  ! (nat) parameter index
  INTEGER :: nb = 0, nang = 0, ntor = 0, ninv = 0
  INTEGER,  ALLOCATABLE :: b_ij(:,:), a_ijk(:,:), t_ijkl(:,:), i_ijkl(:,:)
  REAL(DP), ALLOCATABLE :: b_k(:), b_r0(:)
  REAL(DP), ALLOCATABLE :: a_k(:), a_c0(:), a_c1(:), a_c2(:)
  INTEGER,  ALLOCATABLE :: a_lin(:)
  REAL(DP), ALLOCATABLE :: t_v(:), t_n(:), t_cos0(:)
  REAL(DP), ALLOCATABLE :: i_k(:), i_c0(:), i_c1(:), i_c2(:)
  LOGICAL,  ALLOCATABLE :: excl(:,:)                ! (nat,nat) 1-2 / 1-3 exclusions
  LOGICAL,  ALLOCATABLE :: fixed(:)
  REAL(DP) :: cell_(3,3), icell_(3,3), rcut = 10.0_DP
  LOGICAL  :: pbc_(3)
  !
  PUBLIC :: uff_init, uff_compute, uff_type_label
  !
CONTAINS
  !
  !--------------------------------------------------------------------------
  SUBROUTINE read_params( fname )
    CHARACTER(LEN=*), INTENT(IN) :: fname
    INTEGER :: iun, ios, n
    CHARACTER(LEN=512) :: line
    CHARACTER(LEN=16) :: key
    TYPE(uff_par_t) :: p
    REAL(DP) :: hard, rad
    IF ( ALLOCATED(par) ) RETURN
    OPEN( NEWUNIT=iun, FILE=TRIM(fname), STATUS='old', ACTION='read', IOSTAT=ios )
    IF ( ios /= 0 ) CALL errore( 'uff', 'cannot open UFF parameter file '//TRIM(fname)// &
         ' (set uff_param or CONF_ROOT)', 1 )
    ALLOCATE( par(300) )
    n = 0
    DO
       READ( iun, '(A)', IOSTAT=ios ) line
       IF ( ios /= 0 ) EXIT
       DO WHILE ( INDEX(line, CHAR(9)) > 0 )
          line(INDEX(line,CHAR(9)):INDEX(line,CHAR(9))) = ' '
       END DO
       IF ( line(1:6) /= 'param ' ) CYCLE
       READ( line, *, IOSTAT=ios ) key, p%label, p%r1, p%theta0, p%x1, p%d1, p%zeta, &
            p%z1, p%vi, p%uj, p%xi, hard, rad
       IF ( ios /= 0 ) CYCLE
       n = n + 1
       par(n) = p
    END DO
    CLOSE( iun )
    npar = n
    IF ( npar == 0 ) CALL errore( 'uff', 'no parameters read from '//TRIM(fname), 1 )
  END SUBROUTINE read_params
  !
  INTEGER FUNCTION find_label( lab )
    CHARACTER(LEN=*), INTENT(IN) :: lab
    INTEGER :: i
    find_label = 0
    DO i = 1, npar
       IF ( TRIM(par(i)%label) == TRIM(lab) ) THEN
          find_label = i ; RETURN
       END IF
    END DO
  END FUNCTION find_label
  !
  INTEGER FUNCTION first_for_element( sym )
    !! first parameter set whose label starts with the element symbol
    CHARACTER(LEN=*), INTENT(IN) :: sym
    INTEGER :: i, l, ic
    CHARACTER(LEN=8) :: lab
    first_for_element = 0
    l = LEN_TRIM(sym)
    DO i = 1, npar
       lab = par(i)%label
       IF ( lab(1:l) /= sym(1:l) ) CYCLE
       ic = ICHAR( lab(l+1:l+1) )
       IF ( ic >= 97 .AND. ic <= 122 ) CYCLE     ! e.g. 'C' must not match 'Cl'
       IF ( TRIM(lab) == 'D' ) CYCLE
       first_for_element = i ; RETURN
    END DO
  END FUNCTION first_for_element
  !
  FUNCTION uff_type_label( ia ) RESULT(lab)
    INTEGER, INTENT(IN) :: ia
    CHARACTER(LEN=8) :: lab
    lab = '?'
    IF ( ALLOCATED(atype) ) lab = par(atype(ia))%label
  END FUNCTION uff_type_label
  !
  !--------------------------------------------------------------------------
  SUBROUTINE uff_init( nat, z, elem, pos, bondmat, mask, cell, icell, pbc, fname, cutoff )
    !------------------------------------------------------------------------
    !! bondmat(nat,nat): covalent bonds (only intra-adsorbate bonds are used)
    INTEGER,  INTENT(IN) :: nat, z(nat)
    CHARACTER(LEN=*), INTENT(IN) :: elem(nat)
    REAL(DP), INTENT(IN) :: pos(3,nat), mask(3,nat), cell(3,3), icell(3,3), cutoff
    LOGICAL,  INTENT(IN) :: bondmat(nat,nat), pbc(3)
    CHARACTER(LEN=*), INTENT(IN) :: fname
    !
    INTEGER :: i, j, k, l, n, nbr(nat), nl(12,nat), m
    REAL(DP) :: ri, rj, chi_i, chi_j, rbo, ren, r0, bo
    REAL(DP) :: rij, rjk, rik2, ct0, st0, th0, zi, zk, kk
    INTEGER, ALLOCATABLE :: tb(:,:), ta(:,:), tt(:,:), ti(:,:)
    CHARACTER(LEN=8) :: lab
    LOGICAL :: arom(nat)
    !
    CALL read_params( fname )
    nat_ = nat ; cell_ = cell ; icell_ = icell ; pbc_ = pbc ; rcut = cutoff
    IF ( ALLOCATED(atype) ) DEALLOCATE( atype, excl, fixed )
    ALLOCATE( atype(nat), excl(nat,nat), fixed(nat) )
    DO i = 1, nat
       fixed(i) = ALL( mask(:,i) < 0.5_DP )
    END DO
    !
    ! neighbour lists
    nbr = 0
    DO i = 1, nat
       DO j = 1, nat
          IF ( i /= j .AND. bondmat(i,j) ) THEN
             nbr(i) = nbr(i) + 1
             IF ( nbr(i) <= 12 ) nl(nbr(i),i) = j
          END IF
       END DO
       nbr(i) = MIN( nbr(i), 12 )
    END DO
    CALL detect_aromatic( arom )
    !
    ! atom typing
    DO i = 1, nat
       lab = ' '
       SELECT CASE ( z(i) )
       CASE ( 1 )
          lab = 'H_'
       CASE ( 6 )
          IF ( arom(i) ) THEN
             lab = 'C_R'
          ELSE IF ( nbr(i) >= 4 ) THEN
             lab = 'C_3'
          ELSE IF ( nbr(i) == 3 ) THEN
             lab = 'C_2'
          ELSE IF ( nbr(i) == 2 ) THEN
             lab = 'C_1'
             IF ( ANY( z(nl(1:2,i)) == 8 ) .OR. count_heavy_unsat(i) < 2 ) lab = 'C_2'
          ELSE
             lab = 'C_3'
          END IF
       CASE ( 7 )
          IF ( arom(i) ) THEN
             lab = 'N_R'
          ELSE IF ( nbr(i) >= 3 ) THEN
             lab = 'N_3'
             IF ( bonded_to_sp2(i) ) lab = 'N_R'      ! amide/aniline-like N
          ELSE IF ( nbr(i) == 2 ) THEN
             lab = 'N_2'
          ELSE
             lab = 'N_1'
          END IF
       CASE ( 8 )
          IF ( arom(i) ) THEN
             lab = 'O_R'
          ELSE IF ( nbr(i) >= 2 ) THEN
             lab = 'O_3'
          ELSE IF ( nbr(i) == 1 ) THEN
             ! carbonyl O if bound to an unsaturated C/N, otherwise alkoxide
             IF ( nbr(nl(1,i)) < 4 .AND. ( z(nl(1,i)) == 6 .OR. z(nl(1,i)) == 7 ) ) THEN
                lab = 'O_2'
             ELSE
                lab = 'O_3'
             END IF
          ELSE
             lab = 'O_3'
          END IF
       CASE ( 15 )
          lab = MERGE( 'P_3+5', 'P_3+3', nbr(i) >= 4 )
       CASE ( 16 )
          IF ( nbr(i) <= 1 ) THEN
             lab = 'S_2'
          ELSE IF ( nbr(i) == 2 ) THEN
             lab = 'S_3+2'
          ELSE IF ( nbr(i) == 3 ) THEN
             lab = 'S_3+4'
          ELSE
             lab = 'S_3+6'
          END IF
       END SELECT
       IF ( lab /= ' ' ) THEN
          atype(i) = find_label( lab )
       ELSE
          atype(i) = 0
       END IF
       IF ( atype(i) == 0 ) atype(i) = first_for_element( elem(i) )
       IF ( atype(i) == 0 ) CALL errore( 'uff_init', 'no UFF type for '//TRIM(elem(i)), 1 )
    END DO
    !
    ! ---- bonds
    ALLOCATE( tb(2,nat*6) )
    nb = 0
    DO i = 1, nat
       DO k = 1, nbr(i)
          j = nl(k,i)
          IF ( j > i ) THEN
             nb = nb + 1 ; tb(:,nb) = (/ i, j /)
          END IF
       END DO
    END DO
    IF ( ALLOCATED(b_ij) ) DEALLOCATE( b_ij, b_k, b_r0 )
    ALLOCATE( b_ij(2,MAX(nb,1)), b_k(MAX(nb,1)), b_r0(MAX(nb,1)) )
    DO n = 1, nb
       i = tb(1,n) ; j = tb(2,n)
       b_ij(:,n) = tb(:,n)
       bo = bond_order( i, j )
       b_r0(n) = r0_bond( atype(i), atype(j), bo )
       b_k(n)  = 664.12_DP * par(atype(i))%z1 * par(atype(j))%z1 / b_r0(n)**3
    END DO
    !
    ! ---- angles i-j-k (j central)
    ALLOCATE( ta(3,nat*66) )
    nang = 0
    DO j = 1, nat
       DO k = 1, nbr(j)
          DO l = k+1, nbr(j)
             nang = nang + 1 ; ta(:,nang) = (/ nl(k,j), j, nl(l,j) /)
          END DO
       END DO
    END DO
    IF ( ALLOCATED(a_ijk) ) DEALLOCATE( a_ijk, a_k, a_c0, a_c1, a_c2, a_lin )
    ALLOCATE( a_ijk(3,MAX(nang,1)), a_k(MAX(nang,1)), a_c0(MAX(nang,1)), a_c1(MAX(nang,1)), &
              a_c2(MAX(nang,1)), a_lin(MAX(nang,1)) )
    DO n = 1, nang
       i = ta(1,n) ; j = ta(2,n) ; k = ta(3,n)
       a_ijk(:,n) = ta(:,n)
       th0 = par(atype(j))%theta0 * 3.14159265358979_DP / 180.0_DP
       ct0 = COS(th0) ; st0 = SIN(th0)
       rij = r0_bond( atype(i), atype(j), bond_order(i,j) )
       rjk = r0_bond( atype(j), atype(k), bond_order(j,k) )
       rik2 = rij*rij + rjk*rjk - 2.0_DP*rij*rjk*ct0
       zi = par(atype(i))%z1 ; zk = par(atype(k))%z1
       kk = 664.12_DP * zi * zk / rik2**2.5_DP * rij * rjk * &
            ( 3.0_DP*rij*rjk*(1.0_DP - ct0*ct0) - rik2*ct0 )
       a_k(n) = kk
       IF ( par(atype(j))%theta0 > 179.0_DP ) THEN
          a_lin(n) = 1                                ! E = K (1 + cos)
          a_c0(n) = 1.0_DP ; a_c1(n) = 1.0_DP ; a_c2(n) = 0.0_DP
       ELSE
          a_lin(n) = 0
          a_c2(n) = 1.0_DP / ( 4.0_DP * st0*st0 )
          a_c1(n) = -4.0_DP * a_c2(n) * ct0
          a_c0(n) = a_c2(n) * ( 2.0_DP*ct0*ct0 + 1.0_DP )
       END IF
    END DO
    !
    ! ---- torsions i-j-k-l about j-k
    ALLOCATE( tt(4,nat*144) )
    ntor = 0
    DO n = 1, nb
       j = b_ij(1,n) ; k = b_ij(2,n)
       IF ( nbr(j) < 2 .OR. nbr(k) < 2 ) CYCLE
       DO m = 1, nbr(j)
          i = nl(m,j)
          IF ( i == k ) CYCLE
          DO l = 1, nbr(k)
             IF ( nl(l,k) == j .OR. nl(l,k) == i ) CYCLE
             ntor = ntor + 1 ; tt(:,ntor) = (/ i, j, k, nl(l,k) /)
          END DO
       END DO
    END DO
    IF ( ALLOCATED(t_ijkl) ) DEALLOCATE( t_ijkl, t_v, t_n, t_cos0 )
    ALLOCATE( t_ijkl(4,MAX(ntor,1)), t_v(MAX(ntor,1)), t_n(MAX(ntor,1)), t_cos0(MAX(ntor,1)) )
    DO n = 1, ntor
       t_ijkl(:,n) = tt(:,n)
       j = tt(2,n) ; k = tt(3,n)
       CALL torsion_params( j, k, t_v(n), t_n(n), t_cos0(n) )
       t_v(n) = t_v(n) / REAL( (nbr(j)-1)*(nbr(k)-1), DP )
    END DO
    !
    ! ---- inversions (sp2 C/N centres with 3 neighbours)
    ALLOCATE( ti(4,nat*3) )
    ninv = 0
    DO j = 1, nat
       IF ( nbr(j) /= 3 ) CYCLE
       lab = par(atype(j))%label
       IF ( lab /= 'C_2' .AND. lab /= 'C_R' .AND. lab /= 'N_R' .AND. lab /= 'N_2' ) CYCLE
       ! three permutations: central j, plane atoms, out-of-plane atom l
       ninv = ninv + 1 ; ti(:,ninv) = (/ nl(1,j), j, nl(2,j), nl(3,j) /)
       ninv = ninv + 1 ; ti(:,ninv) = (/ nl(2,j), j, nl(3,j), nl(1,j) /)
       ninv = ninv + 1 ; ti(:,ninv) = (/ nl(3,j), j, nl(1,j), nl(2,j) /)
    END DO
    IF ( ALLOCATED(i_ijkl) ) DEALLOCATE( i_ijkl, i_k, i_c0, i_c1, i_c2 )
    ALLOCATE( i_ijkl(4,MAX(ninv,1)), i_k(MAX(ninv,1)), i_c0(MAX(ninv,1)), i_c1(MAX(ninv,1)), &
              i_c2(MAX(ninv,1)) )
    DO n = 1, ninv
       i_ijkl(:,n) = ti(:,n)
       j = ti(2,n)
       i_c0(n) = 1.0_DP ; i_c1(n) = -1.0_DP ; i_c2(n) = 0.0_DP
       i_k(n) = 6.0_DP
       IF ( z(j) == 6 .AND. ANY( (/ (par(atype(nl(m,j)))%label == 'O_2', m=1,3) /) ) ) &
          i_k(n) = 50.0_DP
       i_k(n) = i_k(n) / 3.0_DP
    END DO
    !
    ! ---- exclusions 1-2 and 1-3
    excl = .FALSE.
    DO i = 1, nat
       excl(i,i) = .TRUE.
       DO k = 1, nbr(i)
          j = nl(k,i)
          excl(i,j) = .TRUE.
          DO l = 1, nbr(j)
             excl(i,nl(l,j)) = .TRUE.
          END DO
       END DO
    END DO
    DEALLOCATE( tb, ta, tt, ti )
    !
  CONTAINS
    !
    INTEGER FUNCTION count_heavy_unsat( ia )
      INTEGER, INTENT(IN) :: ia
      INTEGER :: q
      count_heavy_unsat = 0
      DO q = 1, nbr(ia)
         IF ( z(nl(q,ia)) > 1 .AND. nbr(nl(q,ia)) < 4 ) count_heavy_unsat = count_heavy_unsat + 1
      END DO
    END FUNCTION count_heavy_unsat
    !
    LOGICAL FUNCTION bonded_to_sp2( ia )
      INTEGER, INTENT(IN) :: ia
      INTEGER :: q, jb
      bonded_to_sp2 = .FALSE.
      DO q = 1, nbr(ia)
         jb = nl(q,ia)
         IF ( z(jb) == 6 .AND. nbr(jb) == 3 ) bonded_to_sp2 = .TRUE.
      END DO
    END FUNCTION bonded_to_sp2
    !
    SUBROUTINE detect_aromatic( ar )
      !! atoms in a planar ring of 5/6 sp2-like atoms (C,N,O,S) -> aromatic
      LOGICAL, INTENT(OUT) :: ar(nat)
      INTEGER :: a0, a1, a2, a3, a4, a5, p1, p2, p3, p4, p5
      ar = .FALSE.
      DO a0 = 1, nat
         IF ( .NOT. sp2like(a0) ) CYCLE
         DO p1 = 1, nbr(a0)
            a1 = nl(p1,a0) ; IF ( .NOT. sp2like(a1) ) CYCLE
            DO p2 = 1, nbr(a1)
               a2 = nl(p2,a1) ; IF ( a2 == a0 .OR. .NOT. sp2like(a2) ) CYCLE
               DO p3 = 1, nbr(a2)
                  a3 = nl(p3,a2) ; IF ( a3 == a1 .OR. a3 == a0 .OR. .NOT. sp2like(a3) ) CYCLE
                  DO p4 = 1, nbr(a3)
                     a4 = nl(p4,a3)
                     IF ( a4 == a2 .OR. a4 == a1 .OR. .NOT. sp2like(a4) ) CYCLE
                     IF ( a4 == a0 ) CYCLE
                     ! 5-ring?
                     IF ( bondmat(a4,a0) ) THEN
                        ar((/a0,a1,a2,a3,a4/)) = .TRUE.
                        CYCLE
                     END IF
                     DO p5 = 1, nbr(a4)
                        a5 = nl(p5,a4)
                        IF ( a5 == a3 .OR. a5 == a2 .OR. a5 == a1 .OR. a5 == a0 ) CYCLE
                        IF ( .NOT. sp2like(a5) ) CYCLE
                        IF ( bondmat(a5,a0) ) ar((/a0,a1,a2,a3,a4,a5/)) = .TRUE.
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
    END SUBROUTINE detect_aromatic
    !
    LOGICAL FUNCTION sp2like( ia )
      INTEGER, INTENT(IN) :: ia
      SELECT CASE ( z(ia) )
      CASE ( 6 ) ; sp2like = ( nbr(ia) == 3 )
      CASE ( 7 ) ; sp2like = ( nbr(ia) == 2 .OR. nbr(ia) == 3 )
      CASE ( 8, 16 ) ; sp2like = ( nbr(ia) == 2 )
      CASE DEFAULT ; sp2like = .FALSE.
      END SELECT
    END FUNCTION sp2like
    !
    REAL(DP) FUNCTION bond_order( ia, ja )
      INTEGER, INTENT(IN) :: ia, ja
      CHARACTER(LEN=8) :: li, lj
      li = par(atype(ia))%label ; lj = par(atype(ja))%label
      bond_order = 1.0_DP
      IF ( ( li == 'C_R' .OR. li == 'N_R' ) .AND. ( lj == 'C_R' .OR. lj == 'N_R' ) ) THEN
         bond_order = 1.5_DP
      ELSE IF ( li == 'C_R' .AND. ( lj == 'O_R' .OR. lj == 'N_R' ) ) THEN
         bond_order = 1.5_DP
      ELSE IF ( ( li == 'C_2' .AND. lj == 'O_2' ) .OR. ( li == 'O_2' .AND. lj == 'C_2' ) ) THEN
         bond_order = 2.0_DP
      ELSE IF ( li == 'C_1' .AND. lj == 'C_1' ) THEN
         bond_order = 3.0_DP
      ELSE IF ( ( li == 'C_1' .AND. lj == 'N_1' ) .OR. ( li == 'N_1' .AND. lj == 'C_1' ) ) THEN
         bond_order = 3.0_DP
      ELSE IF ( li == 'C_2' .AND. lj == 'C_2' ) THEN
         IF ( nbr(ia) == 3 .AND. nbr(ja) == 3 .AND. count_h(ia)+count_h(ja) >= 2 ) &
              bond_order = 2.0_DP
      END IF
    END FUNCTION bond_order
    !
    INTEGER FUNCTION count_h( ia )
      INTEGER, INTENT(IN) :: ia
      INTEGER :: q
      count_h = 0
      DO q = 1, nbr(ia)
         IF ( z(nl(q,ia)) == 1 ) count_h = count_h + 1
      END DO
    END FUNCTION count_h
    !
    SUBROUTINE torsion_params( jb, kb, v, nper, cos0 )
      INTEGER, INTENT(IN) :: jb, kb
      REAL(DP), INTENT(OUT) :: v, nper, cos0
      CHARACTER(LEN=8) :: lj, lk
      LOGICAL :: sp3j, sp3k
      REAL(DP) :: vj, vk
      lj = par(atype(jb))%label ; lk = par(atype(kb))%label
      sp3j = ( INDEX(lj,'_3') > 0 .OR. lj(1:3) == 'P_3' .OR. lj(1:3) == 'S_3' )
      sp3k = ( INDEX(lk,'_3') > 0 .OR. lk(1:3) == 'P_3' .OR. lk(1:3) == 'S_3' )
      IF ( sp3j .AND. sp3k ) THEN
         vj = par(atype(jb))%vi ; vk = par(atype(kb))%vi
         v = SQRT( vj*vk ) ; nper = 3.0_DP ; cos0 = -1.0_DP     ! phi0 = 180 (n=3)
         ! group 16 special case
         IF ( is_g16(z(jb)) .AND. is_g16(z(kb)) ) THEN
            v = SQRT( g16v(z(jb)) * g16v(z(kb)) ) ; nper = 2.0_DP ; cos0 = -1.0_DP
         END IF
      ELSE IF ( .NOT. sp3j .AND. .NOT. sp3k ) THEN
         vj = par(atype(jb))%uj ; vk = par(atype(kb))%uj
         v = 5.0_DP * SQRT( vj*vk ) * ( 1.0_DP + 4.18_DP*LOG( bond_order(jb,kb) ) )
         nper = 2.0_DP ; cos0 = 1.0_DP                       ! phi0 = 180 (n=2)
      ELSE
         v = 1.0_DP ; nper = 6.0_DP ; cos0 = 1.0_DP          ! phi0 = 0
      END IF
    END SUBROUTINE torsion_params
    !
    LOGICAL FUNCTION is_g16( zz )
      INTEGER, INTENT(IN) :: zz
      is_g16 = ( zz == 8 .OR. zz == 16 .OR. zz == 34 .OR. zz == 52 )
    END FUNCTION is_g16
    REAL(DP) FUNCTION g16v( zz )
      INTEGER, INTENT(IN) :: zz
      g16v = 6.8_DP
      IF ( zz == 8 ) g16v = 2.0_DP
    END FUNCTION g16v
    !
  END SUBROUTINE uff_init
  !
  REAL(DP) FUNCTION r0_bond( ti, tj, bo )
    INTEGER, INTENT(IN) :: ti, tj
    REAL(DP), INTENT(IN) :: bo
    REAL(DP) :: ri, rj, xi, xj, rbo, ren
    ri = par(ti)%r1 ; rj = par(tj)%r1
    xi = par(ti)%xi ; xj = par(tj)%xi
    rbo = -0.1332_DP * ( ri + rj ) * LOG( bo )
    ren = ri*rj*( SQRT(xi) - SQRT(xj) )**2 / ( xi*ri + xj*rj )
    r0_bond = ri + rj + rbo - ren
  END FUNCTION r0_bond
  !
  !--------------------------------------------------------------------------
  SUBROUTINE uff_compute( pos, energy, forces )
    !------------------------------------------------------------------------
    REAL(DP), INTENT(IN)  :: pos(:,:)
    REAL(DP), INTENT(OUT) :: energy, forces(:,:)
    INTEGER :: n, i, j, k, l, ia, ja, n1, n2, n3, nmax(3)
    REAL(DP) :: d(3), r, dr, e, g, a(3), b(3), ca, la, lb, dc_i(3), dc_k(3)
    REAL(DP) :: b1(3), b2(3), b3(3), m(3), nn(3), mm2, nn2, lb2, phi, dphi_i(3), &
                dphi_l(3), dphi_j(3), dphi_k(3), dedphi, ec
    REAL(DP) :: dmin(3), dij, xij, sr6, ecut, s6c, x6
    REAL(DP) :: shift(3), vec(3)
    REAL(DP) :: f4(3,4), p4(3,4), e0, ep, em, h
    INTEGER :: q, c
    !
    energy = 0.0_DP ; forces = 0.0_DP
    !
    ! bonds
    DO n = 1, nb
       i = b_ij(1,n) ; j = b_ij(2,n)
       d = min_image( pos(:,j) - pos(:,i), cell_, icell_, pbc_ )
       r = norm3(d) ; dr = r - b_r0(n)
       energy = energy + 0.5_DP * b_k(n) * dr*dr
       g = b_k(n) * dr / r
       forces(:,i) = forces(:,i) + g*d
       forces(:,j) = forces(:,j) - g*d
    END DO
    !
    ! angles
    DO n = 1, nang
       i = a_ijk(1,n) ; j = a_ijk(2,n) ; k = a_ijk(3,n)
       a = min_image( pos(:,i) - pos(:,j), cell_, icell_, pbc_ )
       b = min_image( pos(:,k) - pos(:,j), cell_, icell_, pbc_ )
       la = norm3(a) ; lb = norm3(b)
       ca = DOT_PRODUCT(a,b) / (la*lb)
       ca = MAX( -1.0_DP, MIN( 1.0_DP, ca ) )
       e = a_k(n) * ( a_c0(n) + a_c1(n)*ca + a_c2(n)*(2.0_DP*ca*ca - 1.0_DP) )
       energy = energy + e
       g = a_k(n) * ( a_c1(n) + 4.0_DP*a_c2(n)*ca )        ! dE/dcos
       dc_i = b/(la*lb) - ca*a/(la*la)
       dc_k = a/(la*lb) - ca*b/(lb*lb)
       forces(:,i) = forces(:,i) - g*dc_i
       forces(:,k) = forces(:,k) - g*dc_k
       forces(:,j) = forces(:,j) + g*(dc_i + dc_k)
    END DO
    !
    ! torsions: E = V/2 [ 1 - cos0 * cos(n phi) ]
    DO n = 1, ntor
       i = t_ijkl(1,n) ; j = t_ijkl(2,n) ; k = t_ijkl(3,n) ; l = t_ijkl(4,n)
       b1 = min_image( pos(:,j) - pos(:,i), cell_, icell_, pbc_ )
       b2 = min_image( pos(:,k) - pos(:,j), cell_, icell_, pbc_ )
       b3 = min_image( pos(:,l) - pos(:,k), cell_, icell_, pbc_ )
       m = cross( b1, b2 ) ; nn = cross( b2, b3 )
       mm2 = DOT_PRODUCT(m,m) ; nn2 = DOT_PRODUCT(nn,nn)
       IF ( mm2 < 1.0E-10_DP .OR. nn2 < 1.0E-10_DP ) CYCLE
       lb2 = norm3(b2)
       phi = ATAN2( lb2*DOT_PRODUCT(b1,nn), DOT_PRODUCT(m,nn) )
       energy = energy + 0.5_DP*t_v(n)*( 1.0_DP - t_cos0(n)*COS(t_n(n)*phi) )
       dedphi = 0.5_DP*t_v(n)*t_cos0(n)*t_n(n)*SIN(t_n(n)*phi)
       dphi_i = -lb2/mm2 * m
       dphi_l =  lb2/nn2 * nn
       dphi_j = ( DOT_PRODUCT(b1,b2)/(lb2*lb2) - 1.0_DP )*dphi_i - DOT_PRODUCT(b3,b2)/(lb2*lb2)*dphi_l
       dphi_k = ( DOT_PRODUCT(b3,b2)/(lb2*lb2) - 1.0_DP )*dphi_l - DOT_PRODUCT(b1,b2)/(lb2*lb2)*dphi_i
       forces(:,i) = forces(:,i) - dedphi*dphi_i
       forces(:,j) = forces(:,j) - dedphi*dphi_j
       forces(:,k) = forces(:,k) - dedphi*dphi_k
       forces(:,l) = forces(:,l) - dedphi*dphi_l
    END DO
    !
    ! inversions (numerical gradient on 4 atoms, cheap)
    DO n = 1, ninv
       DO q = 1, 4
          p4(:,q) = pos(:,i_ijkl(2,n)) + min_image( pos(:,i_ijkl(q,n)) - pos(:,i_ijkl(2,n)), &
                    cell_, icell_, pbc_ )
       END DO
       e0 = inv_energy( n, p4 )
       energy = energy + e0
       h = 1.0E-5_DP
       DO q = 1, 4
          DO c = 1, 3
             p4(c,q) = p4(c,q) + h ; ep = inv_energy( n, p4 )
             p4(c,q) = p4(c,q) - 2.0_DP*h ; em = inv_energy( n, p4 )
             p4(c,q) = p4(c,q) + h
             forces(c,i_ijkl(q,n)) = forces(c,i_ijkl(q,n)) - (ep-em)/(2.0_DP*h)
          END DO
       END DO
    END DO
    !
    ! Lennard-Jones over periodic images
    DO c = 1, 3
       nmax(c) = 0
       IF ( pbc_(c) ) nmax(c) = CEILING( rcut * norm3( icell_(c,:) ) )
    END DO
    DO i = 1, nat_
       DO j = i, nat_
          IF ( fixed(i) .AND. fixed(j) ) CYCLE
          xij = SQRT( par(atype(i))%x1 * par(atype(j))%x1 )
          dij = SQRT( par(atype(i))%d1 * par(atype(j))%d1 )
          x6 = ( xij/rcut )**6
          ecut = dij*( x6*x6 - 2.0_DP*x6 )
          vec = pos(:,j) - pos(:,i)
          dmin = min_image( vec, cell_, icell_, pbc_ )
          DO n1 = -nmax(1), nmax(1)
             DO n2 = -nmax(2), nmax(2)
                DO n3 = -nmax(3), nmax(3)
                   shift = n1*cell_(:,1) + n2*cell_(:,2) + n3*cell_(:,3)
                   d = dmin + shift
                   r = norm3(d)
                   IF ( r > rcut .OR. r < 1.0E-6_DP ) CYCLE
                   IF ( excl(i,j) .AND. n1 == 0 .AND. n2 == 0 .AND. n3 == 0 ) CYCLE
                   sr6 = ( xij/r )**6
                   e = dij*( sr6*sr6 - 2.0_DP*sr6 ) - ecut
                   g = dij*( -12.0_DP*sr6*sr6 + 12.0_DP*sr6 ) / (r*r)   ! (dE/dr)/r
                   IF ( i == j ) THEN
                      energy = energy + 0.5_DP*e
                   ELSE
                      energy = energy + e
                      forces(:,i) = forces(:,i) + g*d
                      forces(:,j) = forces(:,j) - g*d
                   END IF
                END DO
             END DO
          END DO
       END DO
    END DO
    !
    energy = energy / ev_kcal
    forces = forces / ev_kcal
  END SUBROUTINE uff_compute
  !
  REAL(DP) FUNCTION inv_energy( n, p )
    !! UFF inversion: Y = angle between the j-l bond and the plane i-j-k
    INTEGER, INTENT(IN) :: n
    REAL(DP), INTENT(IN) :: p(3,4)
    REAL(DP) :: rji(3), rjk(3), rjl(3), nrm(3), sy, cy, c2y
    rji = p(:,1) - p(:,2) ; rjk = p(:,3) - p(:,2) ; rjl = p(:,4) - p(:,2)
    nrm = cross( rji, rjk )
    sy = DOT_PRODUCT( nrm, rjl ) / ( norm3(nrm)*norm3(rjl) )
    sy = MAX( -1.0_DP, MIN( 1.0_DP, sy ) )
    cy = SQRT( MAX( 0.0_DP, 1.0_DP - sy*sy ) )
    c2y = 2.0_DP*cy*cy - 1.0_DP
    inv_energy = i_k(n) * ( i_c0(n) + i_c1(n)*cy + i_c2(n)*c2y )
  END FUNCTION inv_energy
  !
END MODULE conf_uff
