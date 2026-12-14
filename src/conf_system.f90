!
! Copyright (C) 2026 conformational.x authors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE conf_system
  !--------------------------------------------------------------------------
  !! System description (Angstrom units): cell, atoms, substrate/adsorbate
  !! partition, constraints, adsorbate topology and rotatable bonds.
  !
  USE kinds,     ONLY : DP
  USE io_global, ONLY : stdout, ionode
  USE conf_util
  IMPLICIT NONE
  SAVE
  !
  INTEGER :: nat = 0, ntyp = 0
  CHARACTER(LEN=6), ALLOCATABLE :: species(:)   ! (ntyp)
  REAL(DP), ALLOCATABLE :: species_mass(:)      ! (ntyp)
  INTEGER,  ALLOCATABLE :: ityp(:), zat(:)      ! (nat)
  CHARACTER(LEN=3), ALLOCATABLE :: elem(:)      ! (nat)
  REAL(DP), ALLOCATABLE :: amass(:)             ! (nat) amu
  REAL(DP), ALLOCATABLE :: pos0(:,:)            ! (3,nat) initial positions, A
  REAL(DP), ALLOCATABLE :: mask(:,:)            ! (3,nat) 1 = free, 0 = fixed
  INTEGER,  ALLOCATABLE :: if_pos_in(:,:)       ! (3,nat) from the input
  LOGICAL,  ALLOCATABLE :: is_ads(:)            ! (nat)
  INTEGER :: nads = 0
  INTEGER,  ALLOCATABLE :: ads(:)               ! (nads) indexes of adsorbate atoms
  REAL(DP) :: cell(3,3), icell(3,3)             ! cell(:,i) = a_i (A)
  LOGICAL  :: pbc(3) = .TRUE.
  REAL(DP) :: normal(3) = (/0.0_DP,0.0_DP,1.0_DP/)
  REAL(DP) :: z_top = 0.0_DP                    ! top of substrate along normal
  !
  ! adsorbate topology (indexes local to the adsorbate, 1..nads)
  INTEGER :: nbond = 0
  INTEGER, ALLOCATABLE :: bonds(:,:)            ! (2,nbond)
  LOGICAL, ALLOCATABLE :: bonded(:,:)           ! (nads,nads)
  INTEGER, ALLOCATABLE :: topo_dist(:,:)        ! (nads,nads) bond graph distance
  INTEGER :: nrot = 0
  INTEGER, ALLOCATABLE :: rot_bond(:,:)         ! (4,nrot): a-b-c-d dihedral (local)
  LOGICAL, ALLOCATABLE :: rot_side(:,:)         ! (nads,nrot): atoms moved by torsion
  !
CONTAINS
  !
  !--------------------------------------------------------------------------
  SUBROUTINE system_from_qe_input()
    !------------------------------------------------------------------------
    !! Build the system from the variables of the standard QE input parser
    !! (module input_parameters), already filled by read_input_file.
    USE input_parameters, ONLY : nat_ => nat, ntyp_ => ntyp, ibrav, celldm, a, b, c, &
                                 cosab, cosac, cosbc, trd_ht, rd_ht, cell_units,   &
                                 atomic_positions, rd_pos, sp_pos, rd_if_pos,       &
                                 atom_label, atom_mass
    USE cell_base,        ONLY : cell_base_init, alat, at
    USE constants,        ONLY : BOHR_RADIUS_ANGS
    USE conf_params,      ONLY : mode, substrate_species, adsorbate_start, adsorbate_end, &
                                 fix_substrate
    INTEGER, EXTERNAL :: atomic_number
    INTEGER :: ia, it, k, ntok
    CHARACTER(LEN=6) :: tok(32)
    LOGICAL :: is_sub
    REAL(DP) :: h
    !
    nat = nat_ ; ntyp = ntyp_
    ALLOCATE( species(ntyp), species_mass(ntyp) )
    ALLOCATE( ityp(nat), zat(nat), elem(nat), amass(nat), pos0(3,nat), mask(3,nat), &
              if_pos_in(3,nat), is_ads(nat) )
    DO it = 1, ntyp
       species(it) = atom_label(it)
       species_mass(it) = atom_mass(it)
    END DO
    !
    CALL cell_base_init( ibrav, celldm, a, b, c, cosab, cosac, cosbc, trd_ht, rd_ht, cell_units )
    cell = at * alat * BOHR_RADIUS_ANGS
    CALL cell_inverse( cell, icell )
    !
    DO ia = 1, nat
       it = sp_pos(ia)
       ityp(ia) = it
       zat(ia) = atomic_number( species(it) )
       elem(ia) = element_symbol( zat(ia) )
       amass(ia) = species_mass(it)
       IF ( amass(ia) <= 0.0_DP ) amass(ia) = standard_mass( zat(ia) )
       SELECT CASE ( TRIM(atomic_positions) )
       CASE ( 'alat' )
          pos0(:,ia) = rd_pos(:,ia) * alat * BOHR_RADIUS_ANGS
       CASE ( 'bohr' )
          pos0(:,ia) = rd_pos(:,ia) * BOHR_RADIUS_ANGS
       CASE ( 'angstrom' )
          pos0(:,ia) = rd_pos(:,ia)
       CASE ( 'crystal' )
          pos0(:,ia) = MATMUL( cell, rd_pos(:,ia) )
       CASE DEFAULT
          CALL errore( 'system_from_qe_input', 'ATOMIC_POSITIONS '//TRIM(atomic_positions)// &
               ' not supported', 1 )
       END SELECT
       if_pos_in(:,ia) = rd_if_pos(:,ia)
    END DO
    !
    ! --- adsorbate / substrate partition
    is_ads = .FALSE.
    IF ( TRIM(mode) == 'molecule' ) THEN
       is_ads = .TRUE.
    ELSE IF ( adsorbate_start > 0 ) THEN
       IF ( adsorbate_end <= 0 ) adsorbate_end = nat
       IF ( adsorbate_start > nat .OR. adsorbate_end > nat .OR. adsorbate_end < adsorbate_start ) &
          CALL errore( 'system_from_qe_input', 'wrong adsorbate_start/adsorbate_end', 1 )
       is_ads(adsorbate_start:adsorbate_end) = .TRUE.
    ELSE
       ntok = 0
       IF ( TRIM(substrate_species) == ' ' ) THEN
          ntok = 1 ; tok(1) = species(ityp(1))
       ELSE
          CALL split_tokens( substrate_species, tok, ntok )
       END IF
       DO ia = 1, nat
          is_sub = .FALSE.
          DO k = 1, ntok
             IF ( TRIM(lower_case(tok(k))) == TRIM(lower_case(species(ityp(ia)))) ) is_sub = .TRUE.
          END DO
          is_ads(ia) = .NOT. is_sub
       END DO
    END IF
    nads = COUNT( is_ads )
    IF ( nads == 0 ) CALL errore( 'system_from_qe_input', 'no adsorbate atoms found', 1 )
    ALLOCATE( ads(nads) )
    k = 0
    DO ia = 1, nat
       IF ( is_ads(ia) ) THEN
          k = k + 1 ; ads(k) = ia
       END IF
    END DO
    !
    ! --- constraints: input if_pos are always honoured
    DO ia = 1, nat
       mask(:,ia) = REAL( if_pos_in(:,ia), DP )
       IF ( .NOT. is_ads(ia) .AND. fix_substrate ) mask(:,ia) = 0.0_DP
    END DO
    !
    ! --- periodicity and surface normal
    pbc = .TRUE.
    IF ( TRIM(mode) == 'molecule' ) pbc = .FALSE.
    normal = cross( cell(:,1), cell(:,2) )
    normal = normal / norm3(normal)
    IF ( DOT_PRODUCT( normal, cell(:,3) ) < 0.0_DP ) normal = -normal
    z_top = -1.0E30_DP
    DO ia = 1, nat
       IF ( is_ads(ia) ) CYCLE
       h = DOT_PRODUCT( pos0(:,ia), normal )
       z_top = MAX( z_top, h )
    END DO
    IF ( z_top < -1.0E29_DP ) z_top = 0.0_DP
    !
    CALL build_topology( pos0 )
    !
  END SUBROUTINE system_from_qe_input
  !
  !--------------------------------------------------------------------------
  SUBROUTINE split_tokens( str, tok, ntok )
    CHARACTER(LEN=*), INTENT(IN) :: str
    CHARACTER(LEN=*), INTENT(OUT) :: tok(:)
    INTEGER, INTENT(OUT) :: ntok
    INTEGER :: i, i0
    CHARACTER(LEN=LEN(str)) :: s
    s = str
    DO i = 1, LEN(s)
       IF ( s(i:i) == ',' .OR. s(i:i) == ';' ) s(i:i) = ' '
    END DO
    ntok = 0 ; i = 1
    DO WHILE ( i <= LEN_TRIM(s) )
       IF ( s(i:i) /= ' ' ) THEN
          i0 = i
          DO WHILE ( i <= LEN_TRIM(s) )
             IF ( s(i:i) == ' ' ) EXIT
             i = i + 1
          END DO
          ntok = ntok + 1
          IF ( ntok > SIZE(tok) ) RETURN
          tok(ntok) = s(i0:i-1)
       END IF
       i = i + 1
    END DO
  END SUBROUTINE split_tokens
  !
  !--------------------------------------------------------------------------
  FUNCTION dvec( pos, i, j ) RESULT(d)
    !! minimum-image vector r_j - r_i
    REAL(DP), INTENT(IN) :: pos(:,:)
    INTEGER, INTENT(IN) :: i, j
    REAL(DP) :: d(3)
    d = min_image( pos(:,j) - pos(:,i), cell, icell, pbc )
  END FUNCTION dvec
  !
  !--------------------------------------------------------------------------
  SUBROUTINE adsorbate_bonds( pos, bmat )
    !! bond matrix of the adsorbate from covalent radii
    USE conf_params, ONLY : bond_scale
    REAL(DP), INTENT(IN) :: pos(:,:)
    LOGICAL, INTENT(OUT) :: bmat(nads,nads)
    INTEGER :: i, j
    REAL(DP) :: d, rc
    bmat = .FALSE.
    DO i = 1, nads
       DO j = i+1, nads
          d = norm3( dvec( pos, ads(i), ads(j) ) )
          rc = bond_scale * ( covalent_radius(zat(ads(i))) + covalent_radius(zat(ads(j))) )
          IF ( d < rc ) THEN
             bmat(i,j) = .TRUE. ; bmat(j,i) = .TRUE.
          END IF
       END DO
    END DO
  END SUBROUTINE adsorbate_bonds
  !
  !--------------------------------------------------------------------------
  SUBROUTINE build_topology( pos )
    !------------------------------------------------------------------------
    REAL(DP), INTENT(IN) :: pos(:,:)
    INTEGER :: i, j, k, b, c, a, d, nb, nc
    LOGICAL, ALLOCATABLE :: side(:)
    INTEGER, ALLOCATABLE :: tmpb(:,:), tmpr(:,:)
    LOGICAL, ALLOCATABLE :: tmps(:,:)
    !
    IF ( ALLOCATED(bonded) ) DEALLOCATE( bonded, topo_dist, bonds )
    IF ( ALLOCATED(rot_bond) ) DEALLOCATE( rot_bond, rot_side )
    ALLOCATE( bonded(nads,nads), topo_dist(nads,nads), side(nads) )
    CALL adsorbate_bonds( pos, bonded )
    nbond = COUNT( bonded ) / 2
    ALLOCATE( bonds(2,MAX(nbond,1)) )
    k = 0
    DO i = 1, nads
       DO j = i+1, nads
          IF ( bonded(i,j) ) THEN
             k = k + 1 ; bonds(:,k) = (/ i, j /)
          END IF
       END DO
    END DO
    !
    ! graph distances (Floyd-Warshall)
    topo_dist = 1000
    DO i = 1, nads
       topo_dist(i,i) = 0
       DO j = 1, nads
          IF ( bonded(i,j) ) topo_dist(i,j) = 1
       END DO
    END DO
    DO k = 1, nads
       DO i = 1, nads
          DO j = 1, nads
             topo_dist(i,j) = MIN( topo_dist(i,j), topo_dist(i,k) + topo_dist(k,j) )
          END DO
       END DO
    END DO
    !
    ! rotatable bonds: b-c, both with another neighbour, not in a ring;
    ! torsions involving only a terminal heavy atom with H (e.g. O-H, CH3)
    ! are kept because hydroxyl orientation matters for adsorption.
    ALLOCATE( tmpr(4,MAX(nbond,1)), tmps(nads,MAX(nbond,1)) )
    nrot = 0
    DO k = 1, nbond
       b = bonds(1,k) ; c = bonds(2,k)
       nb = COUNT( bonded(b,:) ) ; nc = COUNT( bonded(c,:) )
       IF ( nb < 2 .OR. nc < 2 ) CYCLE
       CALL fragment_side( b, c, side )
       IF ( side(b) ) CYCLE              ! b reachable from c without the bond: ring
       ! choose the smaller side to move
       IF ( COUNT(side) > nads - COUNT(side) ) THEN
          ! swap roles: move the b side
          CALL fragment_side( c, b, side )
          i = b ; b = c ; c = i
       END IF
       a = 0 ; d = 0
       DO i = 1, nads
          IF ( bonded(b,i) .AND. i /= c .AND. a == 0 ) a = i
          IF ( bonded(c,i) .AND. i /= b .AND. d == 0 ) d = i
       END DO
       ! prefer heavy atoms as dihedral ends
       DO i = 1, nads
          IF ( bonded(b,i) .AND. i /= c .AND. zat(ads(i)) > 1 ) THEN
             a = i ; EXIT
          END IF
       END DO
       DO i = 1, nads
          IF ( bonded(c,i) .AND. i /= b .AND. zat(ads(i)) > 1 ) THEN
             d = i ; EXIT
          END IF
       END DO
       nrot = nrot + 1
       tmpr(:,nrot) = (/ a, b, c, d /)
       tmps(:,nrot) = side
    END DO
    ALLOCATE( rot_bond(4,MAX(nrot,1)), rot_side(nads,MAX(nrot,1)) )
    IF ( nrot > 0 ) THEN
       rot_bond(:,1:nrot) = tmpr(:,1:nrot)
       rot_side(:,1:nrot) = tmps(:,1:nrot)
    END IF
    DEALLOCATE( tmpr, tmps, side )
    !
  CONTAINS
    SUBROUTINE fragment_side( b0, c0, sd )
      !! atoms reachable from c0 without crossing the bond b0-c0
      INTEGER, INTENT(IN) :: b0, c0
      LOGICAL, INTENT(OUT) :: sd(:)
      INTEGER :: stack(nads), ns, ii, jj
      sd = .FALSE. ; sd(c0) = .TRUE.
      ns = 1 ; stack(1) = c0
      DO WHILE ( ns > 0 )
         ii = stack(ns) ; ns = ns - 1
         DO jj = 1, nads
            IF ( .NOT. bonded(ii,jj) ) CYCLE
            IF ( ii == c0 .AND. jj == b0 ) CYCLE
            IF ( .NOT. sd(jj) ) THEN
               sd(jj) = .TRUE. ; ns = ns + 1 ; stack(ns) = jj
            END IF
         END DO
      END DO
    END SUBROUTINE fragment_side
  END SUBROUTINE build_topology
  !
  !--------------------------------------------------------------------------
  SUBROUTINE system_summary()
    !------------------------------------------------------------------------
    USE conf_params, ONLY : mode
    INTEGER :: k, i
    CHARACTER(LEN=512) :: line
    IF ( .NOT. ionode ) RETURN
    WRITE( stdout, '(/,5X,"System")' )
    WRITE( stdout, '(5X,"------")' )
    WRITE( stdout, '(5X,"number of atoms      = ",I6)' ) nat
    WRITE( stdout, '(5X,"adsorbate atoms      = ",I6)' ) nads
    WRITE( stdout, '(5X,"free coordinates     = ",I6)' ) NINT(SUM(mask))
    WRITE( stdout, '(5X,"cell vectors (A):")' )
    DO k = 1, 3
       WRITE( stdout, '(7X,"a(",I1,") = ",3F12.6)' ) k, cell(:,k)
    END DO
    IF ( TRIM(mode) == 'surface' ) &
       WRITE( stdout, '(5X,"surface normal = ",3F8.4,"   top of substrate = ",F10.4," A")' ) &
            normal, z_top
    line = ' '
    DO k = 1, nbond
       WRITE( line(LEN_TRIM(line)+2:), '(A,I0,"-",A,I0)' ) TRIM(elem(ads(bonds(1,k)))), &
            bonds(1,k), TRIM(elem(ads(bonds(2,k)))), bonds(2,k)
       IF ( LEN_TRIM(line) > 60 ) THEN
          WRITE( stdout, '(7X,"bonds:",A)' ) TRIM(line) ; line = ' '
       END IF
    END DO
    IF ( LEN_TRIM(line) > 0 ) WRITE( stdout, '(7X,"bonds:",A)' ) TRIM(line)
    WRITE( stdout, '(5X,"rotatable bonds      = ",I6)' ) nrot
    DO k = 1, nrot
       WRITE( stdout, '(7X,"dihedral ",I3,": ",4(A,I0,1X),"  (moves ",I0," atoms)")' ) k, &
            ( TRIM(elem(ads(rot_bond(i,k)))), rot_bond(i,k), i = 1, 4 ), COUNT(rot_side(:,k))
    END DO
  END SUBROUTINE system_summary
  !
  !--------------------------------------------------------------------------
  FUNCTION element_symbol( z ) RESULT(s)
    INTEGER, INTENT(IN) :: z
    CHARACTER(LEN=3) :: s
    CHARACTER(LEN=2), PARAMETER :: sym(96) = (/ &
      'H ','He','Li','Be','B ','C ','N ','O ','F ','Ne','Na','Mg','Al','Si','P ','S ', &
      'Cl','Ar','K ','Ca','Sc','Ti','V ','Cr','Mn','Fe','Co','Ni','Cu','Zn','Ga','Ge', &
      'As','Se','Br','Kr','Rb','Sr','Y ','Zr','Nb','Mo','Tc','Ru','Rh','Pd','Ag','Cd', &
      'In','Sn','Sb','Te','I ','Xe','Cs','Ba','La','Ce','Pr','Nd','Pm','Sm','Eu','Gd', &
      'Tb','Dy','Ho','Er','Tm','Yb','Lu','Hf','Ta','W ','Re','Os','Ir','Pt','Au','Hg', &
      'Tl','Pb','Bi','Po','At','Rn','Fr','Ra','Ac','Th','Pa','U ','Np','Pu','Am','Cm' /)
    IF ( z >= 1 .AND. z <= 96 ) THEN
       s = sym(z)
    ELSE
       s = 'X'
    END IF
  END FUNCTION element_symbol
  !
  FUNCTION standard_mass( z ) RESULT(m)
    INTEGER, INTENT(IN) :: z
    REAL(DP) :: m
    SELECT CASE ( z )
    CASE (1) ; m = 1.008_DP
    CASE (6) ; m = 12.011_DP
    CASE (7) ; m = 14.007_DP
    CASE (8) ; m = 15.999_DP
    CASE (78) ; m = 195.084_DP
    CASE DEFAULT ; m = 2.0_DP * z
    END SELECT
  END FUNCTION standard_mass
  !
END MODULE conf_system
