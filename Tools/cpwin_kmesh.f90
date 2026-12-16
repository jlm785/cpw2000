!------------------------------------------------------------!
! This file is distributed as part of the cpw2000 code and   !
! under the terms of the GNU General Public License. See the !
! file `LICENSE' in the root directory of the cpw2000        !
! distribution, or http://www.gnu.org/copyleft/gpl.txt       !
!                                                            !
! The webpage of the cpw2000 code is not yet written         !
!                                                            !
! The cpw2000 code is hosted on GitHub:                      !
!                                                            !
! https://github.com/jlm785/cpw2000                          !
!------------------------------------------------------------!

!>  Filter that reads cpw.in (or another esdf file), chooses a general
!>  Monkhorst-Pack mesh and writes cpw.out, a verbatim copy of the input
!>  where only the kgrid_Monkhorst_Pack block is replaced (the old block
!>  is kept as comments).
!>
!>
!>  \author       claude
!>  \version      5.13
!>  \date         20 November 2026, 22 November 2026, 15 December 2026.
!>  \copyright    GNU Public License v2

program cpwin_kmesh

! Written 20 November 2026. claude
! Prints all the k-points of the chosen mesh in lattice coordinates and
! in coordinates of the conventional cell. 22 November 2026. JLM+claude
! Exact R_cc in the search (was cut at 1.5 target, Gamma chosen instead
! of L for small targets), ties to more points and more shifts. 22 November 2026. JLM+claude
! Search up to 16384 k-points (was 4096, too few for metals), the parameter
! to change is printed when no mesh is found. 22 November 2026. JLM+claude
! Meshes without Gamma are preferred (Si and Ge EOS tests). 22 November 2026. JLM+claude
! Optional Baldereschi mean-value point for a single irreducible point. 22 November 2026. JLM+claude
! Identifies the special points of Chadi and Cohen (fcc, bcc, sc) and credits them. 22 November 2026. JLM+claude
! With tetrahedral bonds R_cc counts the vectors along the <110> zig-zag
! chains at 1/sqrt(2) of their length (k-point errors of Si). 23 November 2026. JLM+claude
! The invariance of the block in the primitive cell of Rede.Superlattice is
! ranked after the number of k-points (was before R_cc). 23 November 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

! The mesh with supercell  A_i = sum_j mpgrid(i,j) a_j  and shift s
! averages exp(i k.R) to  w(R) = cos(2 pi s.m)  if  R = sum_i m_i A_i,
! and to zero otherwise.  The integration error of a periodic function
! f(k) = sum_R f_R exp(i k.R)  is  sum_{R/=0} f_R w(R).
!
! Only meshes invariant under the point group of the parent lattice
! (the lattice of highest symmetry within a strain delta) are
! considered, so that a change of symmetry during a relaxation does not
! change the effective mesh.  The quality of a mesh is R_cc, the length
! of the shortest lattice vectors (a star of the parent group) whose sum
! of w(R) does not vanish (Chadi and Cohen).  For an unshifted mesh it is
! the length of the shortest supercell vector, twice the kgrid_cutoff of
! siesta (Moreno and Soler).
!
! If the bonds are tetrahedral (the nearest neighbours of 90 % of the
! atoms along <111> of the cubic, or face centred tetragonal, conventional
! cell:  diamond, zincblende and their supercells) the vectors along the
! <110> zig-zag chains count 1/sqrt(2) of their length, as the Fourier
! coefficients of the energy decay more slowly along the chains (2 bonds
! per a/sqrt(2) against 4 bonds per a along <100>).  Not for rocksalt
! (bonds along <100>) or fcc metals (not tested).  The k-point errors of bulk Si (LDA, 72 meshes)
! follow  exp(-R_cc/0.55 a)  within a factor 1.8 with this length, and
! only within a factor 3 without it;  the meshes with Gamma of the Si EOS
! tests (n x n x n of the primitive cell, shortest vectors along <110>)
! then follow the law of the meshes without Gamma.
!
! The chosen mesh has R_cc >= target, does not contain Gamma, and has
! the smallest number of irreducible k-points for the symmetry of the
! crystal, then the largest R_cc, the most mesh points, the invariance of
! the same k-points in the primitive cell of Rede.Superlattice (below) and
! the most shifts (cpw does not treat Gamma specially, so a mesh with Gamma
! is not cheaper).  A mesh with Gamma is chosen only if no mesh without Gamma
! reaches the target:  in EOS tests of Si (LDA) and Ge the energy errors
! of the meshes with Gamma were up to 100 times larger than those of the
! meshes without Gamma with the same R_cc.  If the
! Rede.Superlattice block is present (with Rede.NumberOfLatticePlanes)
! the block with the same k-points in the primitive cell of the
! superlattice is also given, for the bulk reference calculations.
!
! At the end all the k-points of the chosen mesh are printed, one per
! line after a line of column titles, in the order of cpw:  lattice
! coordinates of the cell (as in cpw), the coordinates in the
! conventional cell (the cube for fcc, cartesian in units of 2 pi / a)
! of the equivalent point of the first Brillouin zone of the cell, and
! the equivalent irreducible point (* the one kept by cpw).  The conventional cell
! is that of the parent lattice of the primitive cell of
! Rede.Superlattice if present, otherwise of the primitive cell of the
! crystal (found from the pure translations).
!
! If the chosen mesh has a single irreducible k-point the Baldereschi
! mean-value point of the lattice is computed (stars of the parent
! lattice) and the user is asked (with a warning:  it is not invariant)
! whether to use it instead.
!
! If the chosen mesh is one of the special-point sets of Chadi and Cohen
! (D. J. Chadi and M. L. Cohen, Phys. Rev. B 8, 5747 (1973)):  2 or 10
! points (fcc), 2 or 8 (bcc), 4 (sc), or the star of the Baldereschi point
! (1/4,1/4,1/4) of the simple cubic lattice, it is said in the output and
! in the comments of cpw.out.  Their hexagonal sets are not meshes, so they
! are never chosen.
!
! usage:   cpwin_kmesh.exe  [file  [R_cc target in bohr  [delta  [y|n]]]]
!
! defaults: file = cpw.in, the target is asked, delta = 0.05, the
! mean-value point question is asked (the fourth argument answers it).




  use esdf

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! dimensions

  integer                            ::  mxdtyp                          !<  array dimension of types of atoms
  integer                            ::  mxdatm                          !<  array dimension of number of atoms of a given type

! crystal

  real(REAL64)                       ::  alatt                           !<  lattice constant
  real(REAL64)                       ::  adot(3,3)                       !<  metric in direct space in atomic units (Bohr radius)
  integer                            ::  ntype                           !<  number of types of atoms
  integer, allocatable               ::  natom(:)                        !<  number of atoms of type i
  real(REAL64), allocatable          ::  rat(:,:,:)                      !<  lattice coordinates of atom j of type i
  real(REAL64), allocatable          ::  atmass(:)                       !<  atomic mass of atoms of type i
  character(len=2), allocatable      ::  nameat(:)                       !<  chemical symbol for the type i

! Brillouin zone

  real(REAL64)                       ::  emax                            !<  kinetic energy cutoff of plane wave expansion (Hartree).
  integer                            ::  nbandin                         !<  target for number of bands
  integer                            ::  mpgrid0(3,3)                    !<  present block, A_i = sum_j mpgrid(i,j) a_j
  real(REAL64)                       ::  mpshift0(3)                     !<  present shift
  logical                            ::  lbz                             !<  kgrid_Monkhorst_Pack was read

! superlattice

  character(len=250)                 ::  meta_cpw2000                    !<  metadata of rede
  logical                            ::  lrede                           !<  Rede metadata present
  integer                            ::  isl(3,3)                        !<  isl(:,i) line i of Rede.Superlattice
  integer                            ::  islr(3,3)                       !<  line i of Rede.Superlattice, supercell vector i in primitive cell coordinates
  real(REAL64)                       ::  adotpc(3,3)                     !<  metric of the primitive cell of the superlattice

! symmetry

  real(REAL64)                       ::  symtol                          !<  tolerance of the crystal symmetry
  integer                            ::  ntrans                          !<  number of operations of the crystal point group
  integer                            ::  mtrx(3,3,48)                    !<  operations in reciprocal lattice coordinates
  real(REAL64)                       ::  tnp(3,48)                       !<  fractional translations
  integer                            ::  geff                            !<  largest orbit of a k-point (with time reversal)
  integer                            ::  nh                              !<  number of operations of the parent lattice
  integer                            ::  dh(3,3,48)                      !<  operations of the parent lattice, direct lattice coordinates
  real(REAL64)                       ::  strain                          !<  largest strain to the parent lattice
  integer                            ::  nhb                             !<  number of operations of the parent of the primitive cell
  integer                            ::  dhb(3,3,48)                     !<  operations of the parent of the primitive cell
  real(REAL64)                       ::  strainb                         !<  largest strain to that parent

! present mesh

  logical                            ::  linv0, lfound0, linvb0
  real(REAL64)                       ::  mpshc0(3), mpshc1(3), mpshcb(3)
  real(REAL64)                       ::  rcc0, sumw0, rni0, rmax0
  integer                            ::  nk0, nirr0
  integer                            ::  mpgridr(3,3), mpc0(3,3)
  real(REAL64)                       ::  mpshiftr(3)

! new mesh

  real(REAL64)                       ::  rtarget                         !<  target R_cc (bohr)
  real(REAL64)                       ::  delta                           !<  largest strain to the parent lattice
  logical                            ::  lfound1, lbulk1
  logical                            ::  lgamma1                         !<  the chosen mesh contains Gamma
  logical                            ::  lmvp1                           !<  the mean-value point replaces the chosen mesh
  integer, parameter                 ::  NSTP = 6                        !<  stars printed for the mean-value point
  real(REAL64)                       ::  xmvp(3)                         !<  mean-value point, reciprocal lattice coordinates
  real(REAL64)                       ::  rccm, rstm(NSTP), wstm(NSTP)
  integer                            ::  nzerom
  logical                            ::  lfmvp
  integer                            ::  nccord, nccpts                  !<  order and number of points of the Chadi-Cohen set
  character(len=12)                  ::  clat                            !<  cubic lattice of the Chadi-Cohen set
  character(len=8)                   ::  cmvp                            !<  answer to the mean-value point question (argument 4)
  integer                            ::  mpgrid1(3,3), nk1, nirr1, mpc1(3,3)
  real(REAL64)                       ::  mpshift1(3), rcc1
  logical                            ::  lfoundb
  integer                            ::  mpgridb(3,3), nkb, nirrb, mpcb(3,3)
  real(REAL64)                       ::  mpshiftb(3), rccb

! output comments

  integer, parameter                 ::  MXCOM = 30
  integer                            ::  ncom
  character(len=120)                 ::  com(MXCOM)

! primitive and conventional cells for the list of k-points

  integer                            ::  nlp                             !<  number of lattice points of the primitive lattice in the cell
  real(REAL64)                       ::  pmat(3,3)                       !<  p_i = sum_j pmat(i,j) a_j, primitive lattice vectors
  logical                            ::  lcart                           !<  cartesian lattice vectors were read
  real(REAL64)                       ::  avcart(3,3)                     !<  avcart(:,j) cartesian lattice vector j of the file (orientation only)
  real(REAL64)                       ::  cmat(3,3)                       !<  c_i = sum_j cmat(i,j) a_j, conventional lattice vectors
  integer                            ::  ncp                             !<  number of lattice points of the primitive lattice in the conventional cell
  integer                            ::  ibrav                           !<  bravais lattice of the parent (metric_ident numbering)
  logical                            ::  lfct                            !<  body centred tetragonal shown in the face centred setting
  logical                            ::  lconv                           !<  conventional cell found

! <110> rows of nearest neighbours of fcc (zig-zag chains)

  integer                            ::  nchain                          !<  number of directions of the chains (0 or 6)
  real(REAL64)                       ::  chain(3,6)                      !<  directions of the chains, lattice coordinates of the cell
  integer                            ::  mpunit(3,3)                     !<  unit block (mean-value point)
  logical                            ::  linvm, lfoundm
  real(REAL64)                       ::  rccmc, sumwm, rnim, rcc1p
  logical                            ::  ltet                            !<  tetrahedral bonds (diamond, zincblende and their supercells)
  integer                            ::  ntet, nattot                    !<  tetrahedral atoms, all atoms

! other variables

  integer               ::  ipr, nargs, ioerr, idet, nlines
  character(len=200)    ::  fcpwin, carg
  logical               ::  lgeom, lgeom2, lex, linvc
  real(REAL64)          ::  adotc(3,3)
  real(REAL64), allocatable     ::  ratc(:,:,:)
  real(REAL64)          ::  slinv(3,3), xdet
  integer               ::  dc(3,3), adjm(3,3)
  character(len=40)     ::  family

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64

! counters

  integer   ::  i, j, k, l, n


  ipr = 1

! arguments

  fcpwin = 'cpw.in'
  rtarget = -1.0_REAL64
  delta = 0.05_REAL64

  nargs = command_argument_count()
  if(nargs >= 1) call get_command_argument(1, fcpwin)
  if(nargs >= 2) then
    call get_command_argument(2, carg)
    read(carg,*,iostat=ioerr) rtarget
    if(ioerr /= 0) rtarget = -1.0_REAL64
  endif
  cmvp = ' '
  if(nargs >= 3) then
    call get_command_argument(3, carg)
    read(carg,*,iostat=ioerr) delta
    if(ioerr /= 0 .or. delta <= ZERO) delta = 0.05_REAL64
    if(ioerr /= 0 .and. index('yYnN',carg(1:1)) > 0) cmvp = carg(1:8)
  endif
  if(nargs >= 4) call get_command_argument(4, cmvp)

  inquire(file = trim(fcpwin), exist = lex)

  if(.not. lex) then
    write(6,*)
    write(6,*) '  STOPPED in cpwin_kmesh:  file ',trim(fcpwin),' does not exist'
    write(6,*)

    stop 111

  endif

! reads the file

  call size_mxdtyp_mxdatm_esdf(ipr, trim(fcpwin), lgeom,                 &
              mxdtyp, mxdatm)

  if(.not. lgeom) then
    write(6,*)
    write(6,*) '  STOPPED in cpwin_kmesh:  could not get the number of atoms'
    write(6,*) '  from ',trim(fcpwin)
    write(6,*)

    stop 112

  endif

  allocate(natom(mxdtyp))
  allocate(rat(3,mxdatm,mxdtyp))
  allocate(ratc(3,mxdatm,mxdtyp))
  allocate(atmass(mxdtyp))
  allocate(nameat(mxdtyp))

  call esdf_init(trim(fcpwin))

  call read_esdf_crystal(ipr,                                            &
      adot, ntype, natom, nameat, rat,                                   &
      atmass, alatt, lgeom2,                                             &
      mxdtyp, mxdatm)

  call read_esdf_bz(ipr,                                                 &
      emax, nbandin, mpgrid0, mpshift0, lbz)

  call read_esdf_rede(ipr, meta_cpw2000, lrede)

  symtol = 1.0E-5_REAL64
  symtol = esdf_double('SymmTolerance', symtol)

! cartesian lattice vectors (only their orientation is used)

  lcart = .FALSE.
  if(esdf_block('LatticeVectors',nlines)) then
    if(nlines == 3) then
      lcart = .TRUE.
      do j = 1,3
        read(block_data(j),*,iostat=ioerr) (avcart(i,j),i=1,3)
        if(ioerr /= 0) lcart = .FALSE.
      enddo
    endif
  endif

  call esdf_close

  if(.not. lgeom2) then
    write(6,*)
    write(6,*) '  STOPPED in cpwin_kmesh:  could not get the geometry'
    write(6,*) '  from ',trim(fcpwin)
    write(6,*)

    stop 113

  endif

! superlattice matrix, same order as read_esdf_rede

  if(lrede) then
    read(meta_cpw2000,'(3(3i4,2x))',iostat=ioerr)                         &
          (isl(i,1),i=1,3), (isl(i,2),i=1,3), (isl(i,3),i=1,3)
    if(ioerr /= 0) lrede = .FALSE.
    do i = 1,3
    do j = 1,3
      islr(i,j) = isl(j,i)
    enddo
    enddo
    call cpwin_kmesh_adj3(islr, adjm, idet)
    if(idet == 0) then
      lrede = .FALSE.
      write(6,*)
      write(6,*) '  WARNING:  the Rede.Superlattice matrix is singular, ignored'
      write(6,*)
    endif
  endif

  write(6,*)
  write(6,'("  cpwin_kmesh:  ",a)') trim(fcpwin)
  write(6,*)

! symmetry of the crystal

  do j = 1,3
  do i = 1,3
    adotc(i,j) = adot(i,j)
  enddo
  enddo
  do k = 1,mxdtyp
  do j = 1,mxdatm
  do i = 1,3
    ratc(i,j,k) = rat(i,j,k)
  enddo
  enddo
  enddo

  call sym_identify(1, 0, symtol,                                        &
      ntrans, mtrx, tnp,                                                 &
      adotc, ntype, natom, ratc,                                         &
      mxdtyp, mxdatm)

  linvc = .FALSE.
  do n = 1,ntrans
    if(mtrx(1,1,n) == -1 .and. mtrx(2,2,n) == -1 .and. mtrx(3,3,n) == -1 .and.  &
       mtrx(1,2,n) == 0 .and. mtrx(1,3,n) == 0 .and. mtrx(2,1,n) == 0 .and.     &
       mtrx(2,3,n) == 0 .and. mtrx(3,1,n) == 0 .and. mtrx(3,2,n) == 0) linvc = .TRUE.
  enddo
  geff = ntrans
  if(.not. linvc) geff = 2*ntrans

! parent lattice

  call cpwin_kmesh_parent(adot, delta, nh, dh, strain)

  call cpwin_kmesh_family(nh, family)

  write(6,'("  Crystal point group:  ",i3," operations (symmetry tolerance",    &
        & es9.2,")")') ntrans, symtol
  write(6,'("  Parent lattice:       ",a,", ",i3," operations,",                &
        & " largest strain",f8.4," (delta =",f6.3,")")')                         &
        trim(family), nh, strain, delta

! the crystal operations must be operations of the parent lattice,
! direct lattice coordinates  D = (mtrx^-1)^T

  do n = 1,ntrans
    call cpwin_kmesh_adj3(mtrx(:,:,n), adjm, idet)
    do i = 1,3
    do j = 1,3
      dc(i,j) = adjm(j,i)*idet
    enddo
    enddo
    lex = .FALSE.
    do k = 1,nh
      l = 0
      do i = 1,3
      do j = 1,3
        if(dc(i,j) /= dh(i,j,k)) l = 1
      enddo
      enddo
      if(l == 0) lex = .TRUE.
    enddo
    if(.not. lex) then
      write(6,*)
      write(6,*) '  WARNING:  an operation of the crystal is not an operation',  &
                 ' of the parent lattice'
      write(6,*) '  (delta smaller than the symmetry tolerance?)'
      write(6,*)
      exit
    endif
  enddo

! parent lattice of the primitive cell of the superlattice

  adotpc = adot
  nhb = 0
  if(lrede) then
    call cpwin_kmesh_inv3(real(islr,REAL64), slinv, xdet)
    do i = 1,3
    do j = 1,3
      adotpc(i,j) = ZERO
      do k = 1,3
      do l = 1,3
        adotpc(i,j) = adotpc(i,j) + slinv(i,k)*adot(k,l)*slinv(j,l)
      enddo
      enddo
    enddo
    enddo
    call cpwin_kmesh_parent(adotpc, delta, nhb, dhb, strainb)
    call cpwin_kmesh_family(nhb, family)
    write(6,'("  Rede.Superlattice:    ",3(3i4,3x))') ((islr(i,j),j=1,3),i=1,3)
    write(6,'("  Primitive cell:       ",a,", ",i3," operations,",              &
        & " largest strain",f8.4)') trim(family), nhb, strainb
  endif

! primitive cell and conventional cell of its parent lattice

  if(lrede) then
    call cpwin_kmesh_inv3(real(islr,REAL64), pmat, xdet)
  else
    call cpwin_kmesh_primitive(adot, ntype, natom, rat, symtol,          &
        nlp, pmat, mxdtyp, mxdatm)
  endif

  call cpwin_kmesh_conventional(adot, pmat, delta, lcart, avcart,        &
      cmat, ncp, ibrav, lfct, lconv)

! tetrahedral bonds along <111> of a cubic (or face centred tetragonal)
! conventional cell:  zig-zag chains along the <110> rows, c_i +- c_j

  nchain = 0
  chain = ZERO
  ltet = .FALSE.
  if(lconv .and. (ibrav == 1 .or. ibrav == 2 .or. ibrav == 3 .or.        &
                  (ibrav == 5 .and. lfct))) then
    call cpwin_kmesh_tetrahedral(adot, ntype, natom, rat, cmat,          &
        ltet, ntet, nattot, mxdtyp, mxdatm)
  endif
  if(ltet) then
    nchain = 6
    do j = 1,3
      chain(j,1) = cmat(1,j) + cmat(2,j)
      chain(j,2) = cmat(1,j) - cmat(2,j)
      chain(j,3) = cmat(1,j) + cmat(3,j)
      chain(j,4) = cmat(1,j) - cmat(3,j)
      chain(j,5) = cmat(2,j) + cmat(3,j)
      chain(j,6) = cmat(2,j) - cmat(3,j)
    enddo
    write(6,'("  Tetrahedral bonds (",i6," of",i6," atoms):  in R_cc the",    &
       &      " vectors along the <110>")') ntet, nattot
    write(6,'("  zig-zag chains count 1/sqrt(2) of their length")')
  endif
  write(6,*)

! present mesh

  rmax0 = ZERO
  if(lbz) then

    call cpwin_kmesh_reduce(adot, mpgrid0, mpshift0, mpgridr, mpshiftr)
    rmax0 = 1.0E10_REAL64
    do i = 1,3
      xdet = ZERO
      do k = 1,3
      do l = 1,3
        xdet = xdet + mpgridr(i,k)*adot(k,l)*mpgridr(i,l)
      enddo
      enddo
      rmax0 = min(rmax0,sqrt(xdet))
    enddo
    rmax0 = 2.5_REAL64*rmax0
    if(rtarget > ZERO) rmax0 = max(rmax0, 1.5_REAL64*rtarget)

    call cpwin_kmesh_rcc(adot, mpgrid0, mpshift0, nh, dh, rmax0,          &
        nchain, chain, linv0, lfound0, rcc0, sumw0, rni0)

    call cpwin_kmesh_adj3(mpgrid0, adjm, nk0)
    nk0 = abs(nk0)

    call cpwin_kmesh_nirr(adot, mpgrid0, mpshift0, ntrans, mtrx, nirr0)

    write(6,*) '  Present kgrid_Monkhorst_Pack:'
    do i = 1,3
      write(6,'(8x,3(2x,i6),3x,f12.6)') (mpgrid0(i,j),j=1,3), mpshift0(i)
    enddo
    if(lfound0) then
      write(6,'(5x,i6," k-points,",i5," irreducible,  R_cc =",f9.2," bohr")') &
          nk0, nirr0, rcc0
    else
      write(6,'(5x,i6," k-points,",i5," irreducible,  R_cc >",f9.2," bohr")') &
          nk0, nirr0, rcc0
    endif
    if(linv0) then
      write(6,'(5x,"invariant under the parent lattice")')
    else
      if(rni0 < rmax0) then
        write(6,'(5x,"NOT invariant under the parent lattice, first star",   &
          & " with different weights at",f9.2," bohr")') rni0
      else
        write(6,'(5x,"NOT invariant under the parent lattice")')
      endif
    endif
    if(lrede) then
      call cpwin_kmesh_bulk(mpgrid0, mpshift0, islr, adotpc, nhb, dhb,  &
          mpc0, mpshc0, linvb0)
      write(6,'(5x,"same k-points in the primitive cell:",3(3i4,3x),3f6.2)') &
          ((mpc0(i,j),j=1,3),i=1,3), (mpshc0(i),i=1,3)
      if(linvb0) then
        write(6,'(5x,"(invariant under the parent of the primitive cell)")')
      else
        write(6,'(5x,"(NOT invariant under the parent of the primitive cell)")')
      endif
    endif
    write(6,*)

  else

    write(6,*) '  No kgrid_Monkhorst_Pack block in ',trim(fcpwin)
    write(6,*)

  endif

! target

  if(rtarget <= ZERO) then
    write(6,*) '  Enter the target R_cc in bohr'
    if(lbz) write(6,'("  (present mesh R_cc =",f9.2,")")') rcc0
    read(5,*) rtarget
    if(rtarget <= ZERO) then
      write(6,*)
      write(6,*) '  STOPPED in cpwin_kmesh:  the target must be positive'
      write(6,*)

      stop 114

    endif
  endif

  write(6,'("  Target R_cc =",f9.2," bohr.  Largest R_cc for each number",   &
     & " of irreducible k-points:")') rtarget
  write(6,*)

  call cpwin_kmesh_search(adot, nh, dh, ntrans, mtrx, geff,              &
      lrede, islr, adotpc, nhb, dhb, rtarget, nchain, chain,             &
      lfound1, mpgrid1, mpshift1, nk1, nirr1, rcc1, lbulk1,              &
      lfoundb, mpgridb, mpshiftb, nkb, nirrb, rccb)

  if(.not. lfound1) then
    write(6,*)
    write(6,*) '  STOPPED in cpwin_kmesh:  no mesh found that reaches the target'
    write(6,*) '  cpw.out not written'
    write(6,*)

    stop 115

  endif

  write(6,*)
  write(6,*) '  Chosen mesh:'
  write(6,*)
  write(6,'("%block kgrid_Monkhorst_Pack")')
  do i = 1,3
    write(6,'(8x,3(2x,i6),3x,f12.6)')  (mpgrid1(i,j),j=1,3), mpshift1(i)
  enddo
  write(6,'("%endblock kgrid_Monkhorst_Pack")')
  write(6,*)
  write(6,'(5x,i6," k-points,",i5," irreducible,  R_cc =",f9.2," bohr")')   &
      nk1, nirr1, rcc1
  lgamma1 = .TRUE.
  do i = 1,3
    if(abs(mpshift1(i) - nint(mpshift1(i))) > 1.0E-6_REAL64) lgamma1 = .FALSE.
  enddo
  if(lgamma1) write(6,'(5x,"contains Gamma (no mesh without Gamma reaches",   &
       & " the target)")')

! a single irreducible point:  offer the Baldereschi mean-value point

  lmvp1 = .FALSE.
  if(nirr1 == 1) then

    call cpwin_kmesh_mvp(adot, nh, dh, xmvp, nzerom, rccm, NSTP, rstm, wstm, lfmvp)

!   the mean-value point is compared with the chosen mesh without the
!   length of the chains (Baldereschi's shells;  in the Si EOS tests it
!   was 3.6 times better than L, which has the same R_cc with the chains);
!   rccmc is its R_cc with the chains

    rcc1p = rcc1
    rccmc = rccm
    if(lfmvp .and. nchain > 0) then
      call cpwin_kmesh_rcc(adot, mpgrid1, mpshift1, nh, dh, 1.5_REAL64*rcc1, &
          0, chain, linvm, lfoundm, rcc1p, sumwm, rnim)
      if(.not. lfoundm) rcc1p = rcc1
      if(rccm > ZERO) then
        mpunit = 0
        do i = 1,3
          mpunit(i,i) = 1
        enddo
        call cpwin_kmesh_rcc(adot, mpunit, xmvp, nh, dh, rccm*(UM + 1.0E-6_REAL64), &
            nchain, chain, linvm, lfoundm, rccmc, sumwm, rnim)
        if(.not. lfoundm) rccmc = rccm
      endif
    endif

    if(lfmvp) then
      write(6,*)
      write(6,'("   The chosen mesh has a single irreducible k-point.  The",    &
         &      " Baldereschi mean-value point")')
      write(6,'("   of the lattice (A. Baldereschi, Phys. Rev. B 7, 5212",     &
         &      " (1973)) is a single k-point")')
      write(6,'("   (as a mesh:  the unit block with this shift):")')
      write(6,*)
      write(6,'(8x,3f14.8,"   (lattice coordinates)")') (xmvp(i),i=1,3)
      write(6,*)
      write(6,'(5x,"sums of exp(i k.R) over the first stars of the parent",    &
         &      " lattice:")')
      write(6,'(8x,"|R| (bohr) ",6f9.3)') (rstm(i),i=1,NSTP)
      write(6,'(8x,"sum        ",6f9.3)') (wstm(i),i=1,NSTP)
      if(rccm > ZERO) then
        write(6,'(5x,"R_cc =",f9.2," bohr  (chosen mesh",f9.2," bohr)")')     &
            rccm, rcc1p
      else
        write(6,'(5x,"R_cc >",f9.2," bohr  (chosen mesh",f9.2," bohr)")')     &
            -rccm, rcc1p
      endif
      if(nchain > 0) then
        write(6,'(5x,"(without the length of the chains;  with it",f9.2,        &
           &      " and",f9.2," bohr)")') abs(rccmc), rcc1
      endif
    endif

    if(lfmvp .and. abs(rccm) <= rcc1p + 1.0E-6_REAL64) then
      write(6,*)
      write(6,'("   The mean-value point is not better than the chosen",       &
         &      " mesh (same or smaller R_cc).")')
    elseif(lfmvp) then
      write(6,*)
      write(6,'("   WARNING:  the mean-value point is NOT invariant under",     &
         &      " the parent lattice.")')
      write(6,'("   cpw adds its images under the symmetry operations of",      &
         &      " the crystal, so if the")')
      write(6,'("   symmetry changes (relaxation, strain) the set of",          &
         &      " k-points changes and the")')
      write(6,'("   energy and stress jump.  Its position depends on the",      &
         &      " lattice parameters and")')
      write(6,'("   stays fixed in lattice coordinates when the cell",          &
         &      " changes.  A single irreducible")')
      write(6,'("   point is only for rough tests:  in EOS tests of Si",        &
         &      " (LDA) and Ge it was 3 times")')
      write(6,'("   better than L, but a0 was still off by 0.7 and 1.3 %",      &
         &      " (two irreducible points:")')
      write(6,'("   0.13 and 0.05 %).")')
      write(6,*)
      if(cmvp == ' ') then
        write(6,'("   Use the Baldereschi mean-value point instead of the ",    &
           &      "chosen mesh? (y/n, default n)")')
        read(5,'(a)',iostat=ioerr) cmvp
        if(ioerr /= 0) cmvp = 'n'
      else
        write(6,'("   Use the mean-value point (command line answer: ",a,")")') &
            trim(cmvp)
      endif
      cmvp = adjustl(cmvp)
      if(cmvp(1:1) == 'y' .or. cmvp(1:1) == 'Y') lmvp1 = .TRUE.
    else
      write(6,*)
      write(6,*) '  The mean-value point of the lattice was not found'
    endif

    if(lmvp1) then
      mpgrid1 = 0
      do i = 1,3
        mpgrid1(i,i) = 1
        mpshift1(i) = xmvp(i)
      enddo
      nk1 = 1
      rcc1 = abs(rccmc)
      lgamma1 = .FALSE.
      write(6,*)
      write(6,*) '  Chosen:  Baldereschi mean-value point'
      write(6,*)
      write(6,'("%block kgrid_Monkhorst_Pack")')
      do i = 1,3
        write(6,'(8x,3(2x,i6),3x,f12.8)')  (mpgrid1(i,j),j=1,3), mpshift1(i)
      enddo
      write(6,'("%endblock kgrid_Monkhorst_Pack")')
      write(6,*)
    else
      write(6,*)
      write(6,*) '  The chosen mesh is kept'
    endif

  endif

! credit to Chadi and Cohen, and to Baldereschi

  call cpwin_kmesh_chadi_cohen(mpgrid1, mpshift1, cmat, ibrav, lconv,    &
      nccord, nccpts)

  clat = 'fcc'
  if(ibrav == 3) clat = 'bcc'
  if(ibrav == 1) clat = 'simple cubic'
  if(nccord > 0 .and. (ibrav /= 1 .or. nccord == 2)) then
    write(6,*)
    write(6,'(5x,"These k-points are the Chadi-Cohen set of",i3,             &
       &      " points of the ",a," lattice")') nccpts, trim(clat)
    write(6,'(5x,"(D. J. Chadi and M. L. Cohen, Phys. Rev. B 8, 5747",      &
       &      " (1973)).")')
  elseif(nccord > 0) then
    write(6,*)
    write(6,'(5x,"These are the images of the Baldereschi mean-value point",  &
       &      " (1/4,1/4,1/4) of the")')
    write(6,'(5x,"simple cubic lattice (A. Baldereschi, Phys. Rev. B 7,",     &
       &      " 5212 (1973)).")')
  endif

! comments for cpw.out

  ncom = 0
  ncom = ncom + 1
  write(com(ncom),'("# kgrid_Monkhorst_Pack chosen by cpwin_kmesh,",        &
       & " target R_cc =",f9.2," bohr")') rtarget
  ncom = ncom + 1
  write(com(ncom),'("#   R_cc =",f9.2," bohr,",i6," k-points,",i5,           &
       & " irreducible")') rcc1, nk1, nirr1
  if(lgamma1) then
    ncom = ncom + 1
    com(ncom) = '#   contains Gamma (no mesh without Gamma reaches the target)'
  endif
  if(lmvp1) then
    ncom = ncom + 1
    com(ncom) = '#   Baldereschi mean-value point of the lattice, NOT invariant under the parent lattice'
    ncom = ncom + 1
    com(ncom) = '#   (A. Baldereschi, Phys. Rev. B 7, 5212 (1973))'
  endif
  if(nccord > 0 .and. (ibrav /= 1 .or. nccord == 2)) then
    ncom = ncom + 1
    write(com(ncom),'("#   = Chadi-Cohen set of",i3," points of the ",a,       &
       &   " lattice")') nccpts, trim(clat)
    ncom = ncom + 1
    com(ncom) = '#     (D. J. Chadi and M. L. Cohen, Phys. Rev. B 8, 5747 (1973))'
  elseif(nccord > 0) then
    ncom = ncom + 1
    com(ncom) = '#   = images of the Baldereschi mean-value point (1/4,1/4,1/4) of the simple cubic lattice'
    ncom = ncom + 1
    com(ncom) = '#     (A. Baldereschi, Phys. Rev. B 7, 5212 (1973))'
  endif
  call cpwin_kmesh_family(nh, family)
  if(.not. lmvp1) then
    ncom = ncom + 1
    write(com(ncom),'("#   invariant under the ",i2," operations of the",    &
         & " parent lattice (",a,", strain",f7.4,")")') nh, trim(family), strain
  endif
  ncom = ncom + 1
  com(ncom) = '#   R_cc: length of the shortest lattice vectors whose mesh average does not cancel (Chadi and Cohen)'
  if(nchain > 0) then
    ncom = ncom + 1
    com(ncom) = '#         vectors along the <110> zig-zag chains (tetrahedral bonds) count 1/sqrt(2) of their length'
  endif

  if(lrede) then
    call cpwin_kmesh_bulk(mpgrid1, mpshift1, islr, adotpc, nhb, dhb,    &
        mpc1, mpshc1, lbulk1)
    write(6,*)
    write(6,*) '  The same k-points in the primitive cell of Rede.Superlattice:'
    write(6,*)
    do i = 1,3
      write(6,'(8x,3(2x,i6),3x,f12.6)')  (mpc1(i,j),j=1,3), mpshc1(i)
    enddo
    if(lbulk1) then
      write(6,'(5x,"(invariant under the parent of the primitive cell)")')
    else
      write(6,'(5x,"(NOT invariant under the parent of the primitive cell:",  &
          & " for the same k-points the bulk")')
      write(6,'(5x," calculation needs UseSymmetry .false. or the",          &
          & " supercell lattice)")')
    endif
    ncom = ncom + 1
    com(ncom) = '#   same k-points in the primitive cell of Rede.Superlattice:'
    do i = 1,3
      ncom = ncom + 1
      write(com(ncom),'("#",7x,3(2x,i6),3x,f12.6)') (mpc1(i,j),j=1,3), mpshc1(i)
    enddo
    if(lbulk1) then
      ncom = ncom + 1
      com(ncom) = '#   (invariant under the parent lattice of the primitive cell)'
    else
      ncom = ncom + 1
      com(ncom) = '#   (NOT invariant under the parent lattice of the primitive cell)'
    endif

    if(.not. lbulk1 .and. lfoundb) then
      call cpwin_kmesh_bulk(mpgridb, mpshiftb, islr, adotpc, nhb, dhb,  &
          mpcb, mpshcb, linvb0)
      write(6,*)
      write(6,*) '  Cheapest mesh with an invariant block in the primitive cell:'
      write(6,*)
      do i = 1,3
        write(6,'(8x,3(2x,i6),3x,f12.6,8x,3(2x,i6),3x,f6.2)')                &
             (mpgridb(i,j),j=1,3), mpshiftb(i), (mpcb(i,j),j=1,3), mpshcb(i)
      enddo
      write(6,'(5x,i6," k-points,",i5," irreducible,  R_cc =",f9.2," bohr")') &
          nkb, nirrb, rccb
      ncom = ncom + 1
      write(com(ncom),'("#   cheapest alternative with an invariant block",  &
          & " in the primitive cell:",i5," irreducible")') nirrb
      do i = 1,3
        ncom = ncom + 1
        write(com(ncom),'("#",7x,3(2x,i6),3x,f12.6,4x,"(",3i5,f6.2," )")')    &
             (mpgridb(i,j),j=1,3), mpshiftb(i), (mpcb(i,j),j=1,3), mpshcb(i)
      enddo
    endif
  endif

  if(lbz) then
    ncom = ncom + 1
    if(lfound0) then
      write(com(ncom),'("# previous block:  R_cc =",f9.2," bohr,",i6,          &
         & " k-points,",i5," irreducible")') rcc0, nk0, nirr0
    else
      write(com(ncom),'("# previous block:  R_cc >",f9.2," bohr,",i6,          &
         & " k-points,",i5," irreducible")') rcc0, nk0, nirr0
    endif
    ncom = ncom + 1
    if(linv0) then
      com(ncom) = '#   invariant under the parent lattice'
    else
      com(ncom) = '#   NOT invariant under the parent lattice'
    endif
  endif

  call cpwin_kmesh_write(trim(fcpwin), 'cpw.out', mpgrid1, mpshift1,     &
      ncom, com, MXCOM)

  write(6,*)
  write(6,*) '  cpw.out written (copy of ',trim(fcpwin),' with the new block)'
  write(6,*)

! list of the k-points

  call cpwin_kmesh_kpoints(adot, mpgrid1, mpshift1, ntrans, mtrx, nirr1, &
      cmat)

  deallocate(natom, rat, ratc, atmass, nameat)

  stop

end program cpwin_kmesh




!>  Point group of the parent lattice: the largest group of lattice
!>  operations (finite order, integer in the Buerger reduced basis)
!>  whose strain, the largest |eigenvalue| of (O^T O - I)/2 with
!>  O the cartesian matrix of the operation, is below delta.

subroutine cpwin_kmesh_parent(adot, delta, nh, dh, strain)

! Written 20 November 2026. claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  real(REAL64), intent(in)           ::  delta                           !<  largest strain between the lattice and its parent

! output

  integer, intent(out)               ::  nh                              !<  number of operations of the point group of the parent lattice
  integer, intent(out)               ::  dh(3,3,48)                      !<  operations in direct lattice coordinates, n -> dh n for R = sum_j n_j a_j
  real(REAL64), intent(out)          ::  strain                          !<  largest strain of those operations

! local

  integer, parameter         ::  NE = 2                                  !  matrix elements -NE,...,NE in the reduced basis
  integer, parameter         ::  MXCAND = 400
  integer, parameter         ::  MXGRP = 24                              !  largest proper crystallographic point group

  real(REAL64)     ::  adotb(3,3)
  integer          ::  mtb(3,3), mtbinv(3,3), idet
  real(REAL64)     ::  avec(3,3), ainv(3,3), xdet
  real(REAL64)     ::  o(3,3), e(3,3), dev
  integer          ::  g(3,3), gp(3,3), gt(3,3)
  integer          ::  ncand, ntot, ic, idig, iord
  integer          ::  gcand(3,3,MXCAND)
  real(REAL64)     ::  dcand(MXCAND)
  integer, allocatable          ::  mult(:,:)
  integer          ::  ngrp, ngbest, iden
  integer          ::  igrp(MXGRP), igbest(MXGRP)
  real(REAL64)     ::  dgrp, dgbest
  logical          ::  lok, lnew

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64

! counters

  integer   ::  i, j, k, l, m, n, ip, iq


  call metric_buerger(adot, adotb, mtb)

! exact lattice vectors of the reduced metric (Cholesky, avec^T avec = adotb)

  do j = 1,3
  do i = 1,3
    avec(i,j) = ZERO
  enddo
  enddo
  avec(1,1) = sqrt(adotb(1,1))
  avec(1,2) = adotb(1,2) / avec(1,1)
  avec(1,3) = adotb(1,3) / avec(1,1)
  avec(2,2) = sqrt(adotb(2,2) - avec(1,2)*avec(1,2))
  avec(2,3) = (adotb(2,3) - avec(1,2)*avec(1,3)) / avec(2,2)
  avec(3,3) = sqrt(adotb(3,3) - avec(1,3)*avec(1,3) - avec(2,3)*avec(2,3))

  call cpwin_kmesh_inv3(avec, ainv, xdet)

! proper operations of finite order with small strain

  ncand = 0
  ntot = (2*NE+1)**9
  do ic = 0,ntot-1
    idig = ic
    do j = 1,3
    do i = 1,3
      g(i,j) = mod(idig,2*NE+1) - NE
      idig = idig / (2*NE+1)
    enddo
    enddo

    idet = g(1,1)*(g(2,2)*g(3,3) - g(3,2)*g(2,3))                        &
         + g(2,1)*(g(3,2)*g(1,3) - g(1,2)*g(3,3))                        &
         + g(3,1)*(g(1,2)*g(2,3) - g(2,2)*g(1,3))
    if(idet /= 1) cycle

!   O = avec g avec^-1,  strain = max |O^T O - 1| / 2

    do j = 1,3
    do i = 1,3
      o(i,j) = ZERO
      do k = 1,3
      do l = 1,3
        o(i,j) = o(i,j) + avec(i,k)*g(k,l)*ainv(l,j)
      enddo
      enddo
    enddo
    enddo
    do j = 1,3
    do i = 1,3
      e(i,j) = o(1,i)*o(1,j) + o(2,i)*o(2,j) + o(3,i)*o(3,j)
    enddo
    e(j,j) = e(j,j) - UM
    enddo
    call cpwin_kmesh_symeig_max(e, dev)
    dev = dev / 2
    if(dev > delta) cycle

!   finite order (1, 2, 3, 4 or 6)

    gp = g
    iord = 0
    do n = 1,6
      lok = .TRUE.
      do j = 1,3
      do i = 1,3
        if(i == j .and. gp(i,j) /= 1) lok = .FALSE.
        if(i /= j .and. gp(i,j) /= 0) lok = .FALSE.
      enddo
      enddo
      if(lok) then
        iord = n
        exit
      endif
      gt = matmul(gp,g)
      gp = gt
    enddo
    if(iord == 0 .or. iord == 5) cycle

    if(ncand == MXCAND) then
      write(6,*)
      write(6,*) '  STOPPED in cpwin_kmesh_parent:  too many candidates'
      write(6,*) '  decrease delta'
      write(6,*)

      stop 116

    endif

    ncand = ncand + 1
    gcand(:,:,ncand) = g
    dcand(ncand) = dev

  enddo

! multiplication table

  allocate(mult(ncand,ncand))

  iden = 0
  do ip = 1,ncand
    lok = .TRUE.
    do j = 1,3
    do i = 1,3
      if(i == j .and. gcand(i,j,ip) /= 1) lok = .FALSE.
      if(i /= j .and. gcand(i,j,ip) /= 0) lok = .FALSE.
    enddo
    enddo
    if(lok) iden = ip
  enddo

  do ip = 1,ncand
  do iq = 1,ncand
    gp = matmul(gcand(:,:,ip),gcand(:,:,iq))
    mult(ip,iq) = 0
    do m = 1,ncand
      lok = .TRUE.
      do j = 1,3
      do i = 1,3
        if(gp(i,j) /= gcand(i,j,m)) lok = .FALSE.
      enddo
      enddo
      if(lok) then
        mult(ip,iq) = m
        exit
      endif
    enddo
  enddo
  enddo

! largest group generated by two candidates (all proper crystallographic
! point groups have at most two generators), ties: smallest strain

  ngbest = 1
  igbest(1) = iden
  dgbest = ZERO

  do ip = 1,ncand
  do iq = ip,ncand

    ngrp = 1
    igrp(1) = iden
    if(ip /= iden) then
      ngrp = ngrp + 1
      igrp(ngrp) = ip
    endif
    if(iq /= iden .and. iq /= ip) then
      ngrp = ngrp + 1
      igrp(ngrp) = iq
    endif

    lok = .TRUE.
    do
      lnew = .FALSE.
      do k = 1,ngrp
      do l = 1,ngrp
        m = mult(igrp(k),igrp(l))
        if(m == 0) then
          lok = .FALSE.
          exit
        endif
        if(.not. any(igrp(1:ngrp) == m)) then
          if(ngrp == MXGRP) then
            lok = .FALSE.
            exit
          endif
          ngrp = ngrp + 1
          igrp(ngrp) = m
          lnew = .TRUE.
        endif
      enddo
      if(.not. lok) exit
      enddo
      if(.not. lok .or. .not. lnew) exit
    enddo

    if(lok) then
      dgrp = ZERO
      do k = 1,ngrp
        dgrp = max(dgrp,dcand(igrp(k)))
      enddo
      if(ngrp > ngbest .or. (ngrp == ngbest .and. dgrp < dgbest)) then
        ngbest = ngrp
        igbest(1:ngrp) = igrp(1:ngrp)
        dgbest = dgrp
      endif
    endif

  enddo
  enddo

  deallocate(mult)

! adds the inversion and goes back to the input basis, n = mtb n'

  call cpwin_kmesh_adj3(mtb, mtbinv, idet)

  nh = 2*ngbest
  do k = 1,ngbest
    g = gcand(:,:,igbest(k))
    gp = matmul(mtb,matmul(g,mtbinv))
    dh(:,:,k) = gp
    dh(:,:,ngbest+k) = -gp
  enddo

  strain = dgbest

  return

end subroutine cpwin_kmesh_parent




!>  Name of the crystal family from the order of the holohedry

subroutine cpwin_kmesh_family(nh, family)

! Written 20 November 2026. claude

  implicit none

  integer, intent(in)                ::  nh                              !<  order of the holohedry
  character(len=40), intent(out)     ::  family                          !<  crystal family

  select case(nh)
    case(48)
      family = 'cubic'
    case(24)
      family = 'hexagonal'
    case(16)
      family = 'tetragonal'
    case(12)
      family = 'rhombohedral'
    case(8)
      family = 'orthorhombic'
    case(4)
      family = 'monoclinic'
    case(2)
      family = 'triclinic'
    case default
      family = 'unknown'
  end select

  return

end subroutine cpwin_kmesh_family




!>  Checks if the supercell lattice of the mesh is invariant under the
!>  operations dh, and returns the operations in supercell coordinates,
!>  xh = M^-T dh M^T  (R = sum_i m_i A_i -> m' = xh m).

subroutine cpwin_kmesh_lsinv(mpgrid, nh, dh, linv, xh)

! Written 20 November 2026. claude

  implicit none

! input

  integer, intent(in)                ::  mpgrid(3,3)                     !<  supercell of the mesh,  A_i = sum_j mpgrid(i,j) a_j
  integer, intent(in)                ::  nh                              !<  number of operations
  integer, intent(in)                ::  dh(3,3,48)                      !<  operations in direct lattice coordinates

! output

  logical, intent(out)               ::  linv                            !<  supercell lattice invariant
  integer, intent(out)               ::  xh(3,3,48)                      !<  operations in supercell coordinates

! local

  integer          ::  mt(3,3), adjt(3,3), idet, y(3,3)

! counters

  integer   ::  i, j, k

  do j = 1,3
  do i = 1,3
    mt(i,j) = mpgrid(j,i)
  enddo
  enddo

  call cpwin_kmesh_adj3(mt, adjt, idet)

  linv = .FALSE.
  if(idet == 0) return

  do k = 1,nh
    y = matmul(adjt,matmul(dh(:,:,k),mt))
    do j = 1,3
    do i = 1,3
      if(mod(y(i,j),idet) /= 0) return
      xh(i,j,k) = y(i,j) / idet
    enddo
    enddo
  enddo

  linv = .TRUE.

  return

end subroutine cpwin_kmesh_lsinv




!>  Checks if the shift (in units of the reciprocal vectors of the
!>  supercell) is invariant,  xh^T s - s  integer for all operations.

subroutine cpwin_kmesh_shiftinv(nh, xh, mpshift, linv)

! Written 20 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  nh                              !<  number of operations
  integer, intent(in)                ::  xh(3,3,48)                      !<  operations in supercell coordinates
  real(REAL64), intent(in)           ::  mpshift(3)                      !<  shift of the mesh

! output

  logical, intent(out)               ::  linv                            !<  shift invariant

! local

  real(REAL64)     ::  v

! parameters

  real(REAL64), parameter    ::  EPS = 1.0E-6_REAL64

! counters

  integer   ::  j, k

  linv = .FALSE.
  do k = 1,nh
    do j = 1,3
      v = xh(1,j,k)*mpshift(1) + xh(2,j,k)*mpshift(2) + xh(3,j,k)*mpshift(3) - mpshift(j)
      if(abs(v - nint(v)) > EPS) return
    enddo
  enddo
  linv = .TRUE.

  return

end subroutine cpwin_kmesh_shiftinv




!>  Quality of a mesh:  R_cc, the radius of the shortest star (parent
!>  group) of lattice vectors whose sum of w(R) = <exp(i k.R)> does not
!>  vanish, and the radius of the shortest star where w(R) is not
!>  constant (only for a mesh that is not invariant).

subroutine cpwin_kmesh_rcc(adot, mpgrid, mpshift, nh, dh, rmax,          &
    nchain, chain, linv, lfound, rcc, sumw, rni)

! Written 20 November 2026. claude
! Vectors along the chains count FCHAIN of their length. 23 November 2026. JLM+claude

! The radius of a star is the smallest effective length of its members,
! |R| or FCHAIN |R| for R along a chain, so vectors are enumerated up to
! rmax / FCHAIN when there are chains;  rmax, rcc and rni are effective
! lengths.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  mpgrid(3,3)                     !<  supercell of the mesh,  A_i = sum_j mpgrid(i,j) a_j
  real(REAL64), intent(in)           ::  mpshift(3)                      !<  shift of the mesh
  integer, intent(in)                ::  nh                              !<  number of operations of the parent lattice
  integer, intent(in)                ::  dh(3,3,48)                      !<  operations in direct lattice coordinates
  real(REAL64), intent(in)           ::  rmax                            !<  largest radius searched
  integer, intent(in)                ::  nchain                          !<  number of directions of the chains (0: none)
  real(REAL64), intent(in)           ::  chain(3,6)                      !<  directions of the chains, lattice coordinates of the cell

! output

  logical, intent(out)               ::  linv                            !<  mesh invariant under the parent group
  logical, intent(out)               ::  lfound                          !<  a non-vanishing star was found within rmax
  real(REAL64), intent(out)          ::  rcc                             !<  radius of the first non-vanishing star (rmax if not found)
  real(REAL64), intent(out)          ::  sumw                            !<  sum of w(R) in that star
  real(REAL64), intent(out)          ::  rni                             !<  radius of the first star with different w(R) (huge if none)

! local

  logical          ::  llat, lshift
  integer          ::  xh(3,3,48), ops(3,3,48)
  integer          ::  mt(3,3), adjt(3,3), idet
  real(REAL64)     ::  gb(3,3), gbinv(3,3), xdet
  integer          ::  mm(3)
  logical, allocatable  ::  visited(:,:,:)
  integer          ::  p(3), q(3), y(3), mem(3,48), nm
  real(REAL64)     ::  r2, rq, rstar, sw, w, wmin, wmax
  logical          ::  lnew, lin
  real(REAL64)     ::  rmaxe                                             !  largest length enumerated
  real(REAL64)     ::  xr(3), cr(3), xr2, d2

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  EPS = 1.0E-6_REAL64
  real(REAL64), parameter    ::  PI = 3.14159265358979323846_REAL64
  real(REAL64), parameter    ::  FCHAIN = 0.70710678118654752_REAL64     !  effective length of a vector along a chain (1/sqrt(2), Si)

! counters

  integer   ::  i, j, k, l, h, i1, i2, i3, ic


  call cpwin_kmesh_lsinv(mpgrid, nh, dh, llat, xh)
  lshift = .FALSE.
  if(llat) call cpwin_kmesh_shiftinv(nh, xh, mpshift, lshift)
  linv = llat .and. lshift

  do j = 1,3
  do i = 1,3
    mt(i,j) = mpgrid(j,i)
  enddo
  enddo
  call cpwin_kmesh_adj3(mt, adjt, idet)

! enumerates the supercell lattice if invariant, otherwise the lattice

  if(llat) then
    do j = 1,3
    do i = 1,3
      gb(i,j) = ZERO
      do k = 1,3
      do l = 1,3
        gb(i,j) = gb(i,j) + mpgrid(i,k)*adot(k,l)*mpgrid(j,l)
      enddo
      enddo
    enddo
    enddo
    ops(:,:,1:nh) = xh(:,:,1:nh)
  else
    gb = adot
    ops(:,:,1:nh) = dh(:,:,1:nh)
  endif

  rmaxe = rmax
  if(nchain > 0) rmaxe = rmax / FCHAIN

  call cpwin_kmesh_inv3(gb, gbinv, xdet)
  do i = 1,3
    mm(i) = int(1.25_REAL64*rmaxe*sqrt(abs(gbinv(i,i)))) + 1
  enddo

  allocate(visited(-mm(1):mm(1),-mm(2):mm(2),-mm(3):mm(3)))
  visited = .FALSE.

  lfound = .FALSE.
  rcc = rmax
  sumw = ZERO
  rni = 1.0E30_REAL64

  do i3 = -mm(3),mm(3)
  do i2 = -mm(2),mm(2)
  do i1 = -mm(1),mm(1)
    if(i1 == 0 .and. i2 == 0 .and. i3 == 0) cycle
    if(visited(i1,i2,i3)) cycle
    p(1) = i1
    p(2) = i2
    p(3) = i3
    r2 = ZERO
    do j = 1,3
    do i = 1,3
      r2 = r2 + p(i)*gb(i,j)*p(j)
    enddo
    enddo
    if(r2 > rmaxe*rmaxe) cycle

!   the star of p

    nm = 0
    sw = ZERO
    wmin = 1.0E30_REAL64
    wmax = -1.0E30_REAL64
    rstar = 1.0E30_REAL64
    do h = 1,nh
      do i = 1,3
        q(i) = ops(i,1,h)*p(1) + ops(i,2,h)*p(2) + ops(i,3,h)*p(3)
      enddo
      lnew = .TRUE.
      do k = 1,nm
        if(q(1) == mem(1,k) .and. q(2) == mem(2,k) .and. q(3) == mem(3,k)) then
          lnew = .FALSE.
          exit
        endif
      enddo
      if(.not. lnew) cycle
      nm = nm + 1
      mem(:,nm) = q
      lin = .TRUE.
      do i = 1,3
        if(abs(q(i)) > mm(i)) lin = .FALSE.
      enddo
      if(lin) visited(q(1),q(2),q(3)) = .TRUE.

      if(llat) then
        w = cos(2*PI*(mpshift(1)*q(1) + mpshift(2)*q(2) + mpshift(3)*q(3)))
      else
        do i = 1,3
          y(i) = adjt(i,1)*q(1) + adjt(i,2)*q(2) + adjt(i,3)*q(3)
        enddo
        if(mod(y(1),idet) == 0 .and. mod(y(2),idet) == 0 .and. mod(y(3),idet) == 0) then
          w = cos(2*PI*(mpshift(1)*(y(1)/idet) + mpshift(2)*(y(2)/idet) +           &
                        mpshift(3)*(y(3)/idet)))
        else
          w = ZERO
        endif
      endif

      sw = sw + w
      wmin = min(wmin,w)
      wmax = max(wmax,w)
      rq = ZERO
      do j = 1,3
      do i = 1,3
        rq = rq + q(i)*gb(i,j)*q(j)
      enddo
      enddo
      rq = sqrt(rq)

!     along a chain?  (parallel in lattice coordinates of the cell)

      if(nchain > 0) then
        if(llat) then
          do j = 1,3
            xr(j) = q(1)*mpgrid(1,j) + q(2)*mpgrid(2,j) + q(3)*mpgrid(3,j)
          enddo
        else
          do j = 1,3
            xr(j) = q(j)
          enddo
        endif
        xr2 = xr(1)*xr(1) + xr(2)*xr(2) + xr(3)*xr(3)
        do ic = 1,nchain
          cr(1) = xr(2)*chain(3,ic) - xr(3)*chain(2,ic)
          cr(2) = xr(3)*chain(1,ic) - xr(1)*chain(3,ic)
          cr(3) = xr(1)*chain(2,ic) - xr(2)*chain(1,ic)
          d2 = chain(1,ic)*chain(1,ic) + chain(2,ic)*chain(2,ic) + chain(3,ic)*chain(3,ic)
          if(cr(1)*cr(1) + cr(2)*cr(2) + cr(3)*cr(3) <= 1.0E-12_REAL64*xr2*d2) then
            rq = FCHAIN*rq
            exit
          endif
        enddo
      endif

      rstar = min(rstar,rq)
    enddo

    if(abs(sw) > EPS .and. rstar < rcc) then
      rcc = rstar
      sumw = sw
      lfound = .TRUE.
    endif
    if(wmax - wmin > EPS .and. rstar < rni) rni = rstar

  enddo
  enddo
  enddo

  deallocate(visited)

  return

end subroutine cpwin_kmesh_rcc




!>  Buerger reduced basis of the supercell of the mesh (same mesh),
!>  A'_j = sum_i A_i mtb(i,j),  s'_j = sum_i mtb(i,j) s_i  (modulo 1),
!>  then rows ordered for a positive determinant and a large diagonal.

subroutine cpwin_kmesh_reduce(adot, mpgrid, mpshift, mpgridr, mpshiftr)

! Written 20 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  mpgrid(3,3)                     !<  supercell of the mesh,  A_i = sum_j mpgrid(i,j) a_j
  real(REAL64), intent(in)           ::  mpshift(3)                      !<  shift of the mesh

! output

  integer, intent(out)               ::  mpgridr(3,3)                    !<  reduced supercell of the mesh
  real(REAL64), intent(out)          ::  mpshiftr(3)                     !<  shift in the reduced basis

! local

  real(REAL64)     ::  gs(3,3), gsb(3,3)
  integer          ::  mtb(3,3)

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  EPS = 1.0E-8_REAL64

! counters

  integer   ::  i, j, k, l

  do j = 1,3
  do i = 1,3
    gs(i,j) = ZERO
    do k = 1,3
    do l = 1,3
      gs(i,j) = gs(i,j) + mpgrid(i,k)*adot(k,l)*mpgrid(j,l)
    enddo
    enddo
  enddo
  enddo

  call metric_buerger(gs, gsb, mtb)

  do j = 1,3
    do l = 1,3
      mpgridr(j,l) = 0
      do i = 1,3
        mpgridr(j,l) = mpgridr(j,l) + mtb(i,j)*mpgrid(i,l)
      enddo
    enddo
    mpshiftr(j) = ZERO
    do i = 1,3
      mpshiftr(j) = mpshiftr(j) + mtb(i,j)*mpshift(i)
    enddo
    mpshiftr(j) = mpshiftr(j) - floor(mpshiftr(j) + EPS)
    if(abs(mpshiftr(j)) < EPS) mpshiftr(j) = ZERO
  enddo

  call cpwin_kmesh_pretty(mpgridr, mpshiftr)

  return

end subroutine cpwin_kmesh_reduce




!>  Number of irreducible k-points (as in cpw, with time reversal)

subroutine cpwin_kmesh_nirr(adot, mpgrid, mpshift, ntrans, mtrx, nirr)

! Written 20 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  mpgrid(3,3)                     !<  supercell of the mesh,  A_i = sum_j mpgrid(i,j) a_j
  real(REAL64), intent(in)           ::  mpshift(3)                      !<  shift of the mesh
  integer, intent(in)                ::  ntrans                          !<  number of operations of the crystal point group
  integer, intent(in)                ::  mtrx(3,3,48)                    !<  operations in reciprocal lattice coordinates

! output

  integer, intent(out)               ::  nirr                            !<  number of irreducible k-points

! local

  integer          ::  nx, ny, nz, kmat(3,3)
  real(REAL64)     ::  sx, sy, sz

  call kgrid_box(mpgrid, mpshift, nx, ny, nz, sx, sy, sz, kmat)

  call size_mxdnrk(nx,ny,nz, sx,sy,sz, kmat, adot, ntrans, mtrx, nirr)

  return

end subroutine cpwin_kmesh_nirr




!>  Same k-points in the primitive cell of the superlattice (reduced
!>  basis), and invariance under the parent lattice of the primitive cell.

subroutine cpwin_kmesh_bulk(mpgrid, mpshift, islr, adotpc, nhb, dhb,     &
    mpc, mpshiftc, linvb)

! Written 20 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mpgrid(3,3)                     !<  supercell of the mesh in superlattice coordinates
  real(REAL64), intent(in)           ::  mpshift(3)                      !<  shift of the mesh
  integer, intent(in)                ::  islr(3,3)                       !<  line i: superlattice vector i in primitive cell coordinates
  real(REAL64), intent(in)           ::  adotpc(3,3)                     !<  metric of the primitive cell
  integer, intent(in)                ::  nhb                             !<  number of operations of the parent of the primitive cell
  integer, intent(in)                ::  dhb(3,3,48)                     !<  operations in primitive cell coordinates

! output

  integer, intent(out)               ::  mpc(3,3)                        !<  supercell of the mesh in primitive cell coordinates
  real(REAL64), intent(out)          ::  mpshiftc(3)                     !<  shift in that basis
  logical, intent(out)               ::  linvb                           !<  invariant under the parent of the primitive cell

! local

  integer          ::  xh(3,3,48), mpc0(3,3)
  logical          ::  llat, lshift

  mpc0 = matmul(mpgrid,islr)

  call cpwin_kmesh_reduce(adotpc, mpc0, mpshift, mpc, mpshiftc)

  call cpwin_kmesh_lsinv(mpc, nhb, dhb, llat, xh)
  lshift = .FALSE.
  if(llat) call cpwin_kmesh_shiftinv(nhb, xh, mpshiftc, lshift)
  linvb = llat .and. lshift

  return

end subroutine cpwin_kmesh_bulk




!>  Equivalent block with the rows permuted and with signs changed so that
!>  the determinant is positive and the diagonal as large as possible
!>  (the same mesh, a row -A_i has the shift -s_i).

subroutine cpwin_kmesh_pretty(mpgrid, mpshift)

! Written 20 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input and output

  integer, intent(inout)             ::  mpgrid(3,3)                     !<  supercell of the mesh
  real(REAL64), intent(inout)        ::  mpshift(3)                      !<  shift of the mesh

! local

  integer          ::  iperm(3,6), m(3,3), mbest(3,3), adj(3,3), idet
  real(REAL64)     ::  s(3), sbest(3)
  integer          ::  npos, nsum, nneg, nposb, nsumb, nnegb, isg
  logical          ::  lbetter

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  EPS = 1.0E-8_REAL64

! counters

  integer   ::  i, j, ip, is

  data iperm / 1,2,3,  1,3,2,  2,1,3,  2,3,1,  3,1,2,  3,2,1 /

  nposb = -1
  nsumb = 0
  nnegb = 0
  mbest = mpgrid
  sbest = mpshift

  do ip = 1,6
  do is = 0,7
    do i = 1,3
      isg = 1
      if(mod(is/(2**(i-1)),2) == 1) isg = -1
      do j = 1,3
        m(i,j) = isg*mpgrid(iperm(i,ip),j)
      enddo
      s(i) = isg*mpshift(iperm(i,ip))
      s(i) = s(i) - floor(s(i) + EPS)
      if(abs(s(i)) < EPS) s(i) = ZERO
    enddo

    call cpwin_kmesh_adj3(m, adj, idet)
    if(idet <= 0) cycle

    npos = 0
    nsum = 0
    nneg = 0
    do i = 1,3
      if(m(i,i) > 0) npos = npos + 1
      nsum = nsum + m(i,i)
      do j = 1,3
        if(m(i,j) < 0) nneg = nneg + 1
      enddo
    enddo

    lbetter = .FALSE.
    if(npos > nposb) then
      lbetter = .TRUE.
    elseif(npos == nposb) then
      if(nsum > nsumb) then
        lbetter = .TRUE.
      elseif(nsum == nsumb .and. nneg < nnegb) then
        lbetter = .TRUE.
      endif
    endif

    if(lbetter) then
      nposb = npos
      nsumb = nsum
      nnegb = nneg
      mbest = m
      sbest = s
    endif
  enddo
  enddo

  mpgrid = mbest
  mpshift = sbest

  return

end subroutine cpwin_kmesh_pretty




!>  Search of invariant meshes (Hermite normal forms of the supercell,
!>  shifts 0 or 1/2) with R_cc >= target, without Gamma if possible, and
!>  the smallest number of irreducible k-points.  Prints the Pareto front
!>  (best R_cc for each number of irreducible k-points).

subroutine cpwin_kmesh_search(adot, nh, dh, ntrans, mtrx, geff,          &
    lrede, islr, adotpc, nhb, dhb, rtarget, nchain, chain,               &
    lfound1, mpgrid1, mpshift1, nk1, nirr1, rcc1, lbulk1,                &
    lfoundb, mpgridb, mpshiftb, nkb, nirrb, rccb)

! Written 20 November 2026. claude
! Exact R_cc, ties, NCAP 16384, meshes without Gamma preferred. 22 November 2026. JLM+claude
! Chains of fcc in R_cc, invariance in the primitive cell ranked after the
! number of points. 23 November 2026. JLM+claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  nh                              !<  number of operations of the parent lattice
  integer, intent(in)                ::  dh(3,3,48)                      !<  operations of the parent lattice (direct lattice coordinates)
  integer, intent(in)                ::  ntrans                          !<  number of operations of the crystal point group
  integer, intent(in)                ::  mtrx(3,3,48)                    !<  operations of the crystal (reciprocal lattice coordinates)
  integer, intent(in)                ::  geff                            !<  largest orbit of a k-point
  logical, intent(in)                ::  lrede                           !<  superlattice information present
  integer, intent(in)                ::  islr(3,3)                       !<  line i: superlattice vector i in primitive cell coordinates
  real(REAL64), intent(in)           ::  adotpc(3,3)                     !<  metric of the primitive cell of the superlattice
  integer, intent(in)                ::  nhb                             !<  number of operations of the parent of the primitive cell
  integer, intent(in)                ::  dhb(3,3,48)                     !<  operations in primitive cell coordinates
  real(REAL64), intent(in)           ::  rtarget                         !<  target R_cc
  integer, intent(in)                ::  nchain                          !<  number of directions of the chains (0: none)
  real(REAL64), intent(in)           ::  chain(3,6)                      !<  directions of the chains, lattice coordinates of the cell

! output

  logical, intent(out)               ::  lfound1                         !<  a mesh was found
  integer, intent(out)               ::  mpgrid1(3,3)                    !<  chosen mesh
  real(REAL64), intent(out)          ::  mpshift1(3)                     !<  chosen shift
  integer, intent(out)               ::  nk1                             !<  number of k-points
  integer, intent(out)               ::  nirr1                           !<  number of irreducible k-points
  real(REAL64), intent(out)          ::  rcc1                            !<  R_cc of the chosen mesh
  logical, intent(out)               ::  lbulk1                          !<  invariant block in the primitive cell
  logical, intent(out)               ::  lfoundb                         !<  a mesh with invariant block in the primitive cell was found
  integer, intent(out)               ::  mpgridb(3,3)                    !<  cheapest such mesh
  real(REAL64), intent(out)          ::  mpshiftb(3)                     !<  its shift
  integer, intent(out)               ::  nkb                             !<  number of k-points
  integer, intent(out)               ::  nirrb                           !<  number of irreducible k-points
  real(REAL64), intent(out)          ::  rccb                            !<  R_cc

! local

  integer, parameter         ::  NCAP = 16384                            !  largest number of k-points (increase for larger R_cc)
  integer, parameter         ::  MXDSHAPE = 32                           !  largest determinant of a stored shape
  integer, parameter         ::  MXSHAPE = 5000                          !  largest number of stored shapes

  integer          ::  nfull                                             !  complete search up to nfull k-points
  integer          ::  nmaxs                                             !  search stops after nmaxs k-points
  integer          ::  nshape
  integer, allocatable          ::  ishape(:,:,:)
  integer, allocatable          ::  dshape(:)
  real(REAL64)     ::  rrun, rrung
  integer          ::  m(3,3), xh(3,3,48)
  integer          ::  ia, ic, ifz, ib, id, ie, iq, nsc, nr, nk, nlast
  logical          ::  llat
  logical          ::  lgam1, lgamb                                      !  the chosen meshes contain Gamma
  logical          ::  lgrow                                             !  a mesh with Gamma was printed

! Pareto fronts, best mesh for each number of irreducible points,
! last index 1 for meshes without Gamma, 2 for meshes with Gamma

  real(REAL64), allocatable     ::  bestr(:,:)
  integer, allocatable          ::  bestm(:,:,:,:)
  real(REAL64), allocatable     ::  bests(:,:,:)
  integer, allocatable          ::  bestnk(:,:)
  logical, allocatable          ::  bestlb(:,:)
  character(len=1) ::  cb

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64
  real(REAL64), parameter    ::  EPS = 1.0E-6_REAL64

! counters

  integer   ::  i, j, n

  nfull = 128
  if(nh < 8) nfull = 48

  nshape = 0
  nmaxs = NCAP

  allocate(ishape(3,3,MXSHAPE), dshape(MXSHAPE))
  allocate(bestr(NCAP,2), bestm(3,3,NCAP,2), bests(3,NCAP,2), bestnk(NCAP,2), bestlb(NCAP,2))
  bestr = -UM
  bestlb = .FALSE.
  bestnk = 0

  lfound1 = .FALSE.
  lfoundb = .FALSE.
  lbulk1 = .FALSE.
  lgam1 = .FALSE.
  lgamb = .FALSE.
  nirr1 = 0
  nirrb = 0
  nk1 = 0
  nkb = 0
  rcc1 = ZERO
  rccb = ZERO
  mpgrid1 = 0
  mpgridb = 0
  mpshift1 = ZERO
  mpshiftb = ZERO

  do nk = 1,NCAP

    if(nk > nmaxs) exit

    if(nk <= nfull) then

!     all Hermite normal forms (a 0 0 / b c 0 / d e f), 0 <= b,d < a, 0 <= e < c

      do ia = 1,nk
        if(mod(nk,ia) /= 0) cycle
        do ic = 1,nk/ia
          if(mod(nk/ia,ic) /= 0) cycle
          ifz = nk/(ia*ic)
          do ib = 0,ia-1
          do id = 0,ia-1
          do ie = 0,ic-1
            m(1,1) = ia
            m(1,2) = 0
            m(1,3) = 0
            m(2,1) = ib
            m(2,2) = ic
            m(2,3) = 0
            m(3,1) = id
            m(3,2) = ie
            m(3,3) = ifz
            call cpwin_kmesh_search_try()
          enddo
          enddo
          enddo
        enddo
      enddo

    else

!     scaled shapes  n Q

      do iq = 1,nshape
        if(mod(nk,dshape(iq)) /= 0) cycle
        nr = nk / dshape(iq)
        nsc = nint(real(nr,REAL64)**(UM/3))
        if(nsc < 2 .or. nsc*nsc*nsc /= nr) cycle
        m = nsc*ishape(:,:,iq)
        call cpwin_kmesh_search_try()
      enddo

    endif

  enddo

! Pareto front of the meshes without Gamma up to the chosen mesh (complete
! up to there), and the meshes with Gamma that have a larger R_cc than
! all those with as many or fewer irreducible points

  write(6,'("   irred      N    R_cc(bohr)      kgrid_Monkhorst_Pack (lines)",  &
       &   "               shift")')

  nlast = NCAP
  if(lfound1) nlast = nirr1
  rrun = ZERO
  rrung = ZERO
  lgrow = .FALSE.
  do n = 1,nlast
    if(bestr(n,1) > rrun + EPS) then
      rrun = bestr(n,1)
      cb = ' '
      if(bestlb(n,1)) cb = 'B'
      write(6,'(2x,i6,i7,4x,f9.2,4x,3(3i4,2x),2x,3f5.2,2x,a1)')           &
          n, bestnk(n,1), bestr(n,1), ((bestm(i,j,n,1),j=1,3),i=1,3),      &
          (bests(i,n,1),i=1,3), cb
    endif
    if(bestr(n,2) > max(rrun,rrung) + EPS) then
      rrung = bestr(n,2)
      lgrow = .TRUE.
      cb = ' '
      if(bestlb(n,2)) cb = 'B'
      write(6,'(2x,i6,i7,4x,f9.2,4x,3(3i4,2x),2x,3f5.2,2x,a1,1x,"G")')    &
          n, bestnk(n,2), bestr(n,2), ((bestm(i,j,n,2),j=1,3),i=1,3),      &
          (bests(i,n,2),i=1,3), cb
    endif
  enddo
  if(lgrow) then
    write(6,*)
    write(6,'("   G: the mesh contains Gamma, it is chosen only if no mesh",  &
       &      " without Gamma reaches the target")')
  endif
  if(lrede) then
    write(6,*)
    write(6,*) '  B: the same k-points in the primitive cell form an invariant mesh'
  endif

  if(.not. lfound1) then
    write(6,*)
    write(6,'("   The search is limited to meshes with at most",i7,           &
       &      " k-points,")') NCAP
    write(6,'("   change the parameter NCAP in subroutine",                  &
       &      " cpwin_kmesh_search to go higher.")')
  endif

  deallocate(ishape, dshape)
  deallocate(bestr, bestm, bests, bestnk, bestlb)

  return

  contains


!   tries all invariant shifts for the supercell m

    subroutine cpwin_kmesh_search_try()

      implicit none

      integer          ::  mr(3,3), mpc(3,3)
      real(REAL64)     ::  s(3), sr(3), sc(3)
      logical          ::  linv, lfound, lbulk, lbetter, lgood
      logical          ::  lgam                                          !  the mesh contains Gamma (shift 0)
      logical          ::  lno1, lnob                                    !  cannot be better than the chosen meshes
      real(REAL64)     ::  rcc, sumw, rni, rdom, r2, amin
      integer          ::  nirr, nlow, nz, nz1, k, ix, it, ig, n1, nb
      integer          ::  t(3)

      call cpwin_kmesh_lsinv(m, nh, dh, llat, xh)
      if(.not. llat) return

      if(nk <= MXDSHAPE .and. nshape < MXSHAPE) then
        nshape = nshape + 1
        ishape(:,:,nshape) = m
        dshape(nshape) = nk
      endif

      do it = 0,7
        t(1) = mod(it,2)
        t(2) = mod(it/2,2)
        t(3) = mod(it/4,2)

!       shift invariance, xh^T t - t even

        lgood = .TRUE.
        do k = 1,nh
          do j = 1,3
            ix = xh(1,j,k)*t(1) + xh(2,j,k)*t(2) + xh(3,j,k)*t(3) - t(j)
            if(mod(ix,2) /= 0) lgood = .FALSE.
          enddo
          if(.not. lgood) exit
        enddo
        if(.not. lgood) cycle

        do i = 1,3
          s(i) = t(i) / 2.0_REAL64
        enddo

!       with shifts 0 or 1/2 the mesh contains Gamma only for the zero shift

        lgam = (it == 0)
        ig = 1
        if(lgam) ig = 2

        call cpwin_kmesh_reduce(adot, m, s, mr, sr)

!       shortest supercell vector (the shortest vector of the reduced basis)

        amin = 1.0E30_REAL64
        do i = 1,3
          r2 = ZERO
          do k = 1,3
          do ix = 1,3
            r2 = r2 + mr(i,k)*adot(k,ix)*mr(i,ix)
          enddo
          enddo
          amin = min(amin,sqrt(r2))
        enddo

        if(nchain > 0) then

!         with shifts 0 or 1/2 w = +-1 is constant on the stars of the
!         supercell lattice, so the star of A_min does not cancel and
!         R_cc <= |A_min|  (vectors up to |A_min|/FCHAIN are searched)

          call cpwin_kmesh_rcc(adot, mr, sr, nh, dh, amin*(UM + EPS),    &
              nchain, chain, linv, lfound, rcc, sumw, rni)

        elseif(nh == 2) then

!         only +-1:  stars {R,-R} never cancel, R_cc is the shortest
!         supercell vector

          rcc = amin

        else

!         with shifts 0 or 1/2 every vector of the star of 2 A_min has
!         w = 1, so R_cc <= 2 |A_min| and the search up to there is exact

          call cpwin_kmesh_rcc(adot, mr, sr, nh, dh, 2*amin*(UM + EPS),  &
              nchain, chain, linv, lfound, rcc, sumw, rni)

        endif

!       lower bound of the number of irreducible points

        nlow = (nk + geff - 1) / geff

!       dominated (not on its Pareto front and below the target)

        rdom = -UM
        do k = 1,nlow
          rdom = max(rdom,bestr(k,ig))
        enddo
        if(rcc < rtarget .and. rcc <= rdom + EPS) cycle

!       cannot be better than the chosen meshes (a mesh without Gamma is
!       better than any mesh with Gamma)

        lno1 = lfound1 .and. nlow > nirr1 .and. (lgam .or. .not. lgam1)
        lnob = lfoundb .and. nlow > nirrb .and. (lgam .or. .not. lgamb)
        if(rcc >= rtarget .and. lno1) then
          if(.not. lrede) cycle
          if(lnob) cycle
        endif

        call cpwin_kmesh_nirr(adot, mr, sr, ntrans, mtrx, nirr)

        lbulk = .FALSE.
        if(lrede) call cpwin_kmesh_bulk(mr, sr, islr, adotpc, nhb, dhb, mpc, sc, lbulk)

!       Pareto fronts

        lbetter = .FALSE.
        if(rcc > bestr(nirr,ig) + EPS) then
          lbetter = .TRUE.
        elseif(abs(rcc - bestr(nirr,ig)) <= EPS) then
          if(nk > bestnk(nirr,ig)) then
            lbetter = .TRUE.
          elseif(nk == bestnk(nirr,ig) .and. lbulk .and. .not. bestlb(nirr,ig)) then
            lbetter = .TRUE.
          endif
        endif
        if(lbetter) then
          bestr(nirr,ig) = rcc
          bestm(:,:,nirr,ig) = mr
          bests(:,nirr,ig) = sr
          bestnk(nirr,ig) = nk
          bestlb(nirr,ig) = lbulk
        endif

        if(rcc < rtarget) cycle

        nz = 0
        nz1 = 0
        do i = 1,3
          if(abs(sr(i)) > EPS) nz = nz + 1
          if(abs(mpshift1(i)) > EPS) nz1 = nz1 + 1
        enddo

!       without Gamma, then smallest nirr, larger R_cc, more points (denser
!       sampling for the same cost, cpw has no special treatment of Gamma),
!       invariant in the primitive cell, more shifts.  The invariance in the
!       primitive cell comes after the number of points:  for the same cost
!       a second plane of k-points (in-plane 3x3, 1 -> 2 planes for Si6Ge6
!       [001]) reduced the error of the energy of Si 4.5 times, and the
!       strained substrate does not have the symmetry of the cube anyway.

        lbetter = .FALSE.
        if(.not. lfound1) then
          lbetter = .TRUE.
        elseif(lgam1 .and. .not. lgam) then
          lbetter = .TRUE.
        elseif(lgam .eqv. lgam1) then
          if(nirr < nirr1) then
            lbetter = .TRUE.
          elseif(nirr == nirr1) then
            if(rcc > rcc1 + EPS) then
              lbetter = .TRUE.
            elseif(abs(rcc - rcc1) <= EPS) then
              if(nk > nk1) then
                lbetter = .TRUE.
              elseif(nk == nk1) then
                if(lbulk .and. .not. lbulk1) then
                  lbetter = .TRUE.
                elseif((lbulk .eqv. lbulk1) .and. nz > nz1) then
                  lbetter = .TRUE.
                endif
              endif
            endif
          endif
        endif

        if(lbetter) then
          lfound1 = .TRUE.
          mpgrid1 = mr
          mpshift1 = sr
          nk1 = nk
          nirr1 = nirr
          rcc1 = rcc
          lbulk1 = lbulk
          lgam1 = lgam
        endif

        if(lbulk) then
          lbetter = .FALSE.
          if(.not. lfoundb) then
            lbetter = .TRUE.
          elseif(lgamb .and. .not. lgam) then
            lbetter = .TRUE.
          elseif(lgam .eqv. lgamb) then
            if(nirr < nirrb) then
              lbetter = .TRUE.
            elseif(nirr == nirrb .and. rcc > rccb + EPS) then
              lbetter = .TRUE.
            endif
          endif
          if(lbetter) then
            lfoundb = .TRUE.
            mpgridb = mr
            mpshiftb = sr
            nkb = nk
            nirrb = nirr
            rccb = rcc
            lgamb = lgam
          endif
        endif

!       new end of the search (no mesh with more points can have fewer
!       irreducible points;  while the chosen mesh has Gamma the search
!       goes on for a mesh without Gamma)

        n1 = NCAP
        if(.not. lgam1) n1 = min(NCAP, nirr1*geff)
        nmaxs = n1
        if(lrede) then
          if(lfoundb) then
            nb = NCAP
            if(.not. lgamb) nb = min(NCAP, nirrb*geff)
            nmaxs = max(n1, nb)
          else
            nmaxs = NCAP
            if(.not. lgam1) nmaxs = min(NCAP, 4*nirr1*geff)
          endif
        endif

      enddo

      return

    end subroutine cpwin_kmesh_search_try

end subroutine cpwin_kmesh_search




!>  Writes a verbatim copy of the input file where only the block
!>  kgrid_Monkhorst_Pack is replaced (the old block becomes comments).
!>  If there is no block the new one is added at the end.

subroutine cpwin_kmesh_write(fin, fout, mpgrid, mpshift, ncom, com, mxcom)

! Written 20 November 2026. claude
! Shift with 10 decimals if not 0 or 1/2 (mean-value point). 22 November 2026. JLM+claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  character(len=*), intent(in)       ::  fin                             !<  input file
  character(len=*), intent(in)       ::  fout                            !<  output file
  integer, intent(in)                ::  mpgrid(3,3)                     !<  new block
  real(REAL64), intent(in)           ::  mpshift(3)                      !<  new shift
  integer, intent(in)                ::  mxcom                           !<  dimension of com
  integer, intent(in)                ::  ncom                            !<  number of comment lines
  character(len=*), intent(in)       ::  com(mxcom)                      !<  comment lines

! local

  integer                            ::  io
  character(len=:), allocatable      ::  line
  character(len=:), allocatable      ::  lines(:)
  integer, allocatable               ::  lens(:)
  integer                            ::  nl, lmax, ios
  integer                            ::  istart, iend
  character(len=80)                  ::  t1, t2
  logical                            ::  lhalf                           !  shifts are 0 or 1/2

! counters

  integer   ::  i, j

  io = 21

! reads all the lines (the input may be the output file)

  open(unit = io, file = fin, status = 'OLD', form = 'FORMATTED', action = 'READ')

  nl = 0
  lmax = 1
  do
    call cpwin_kmesh_getline(io, line, ios)
    if(ios /= 0) exit
    nl = nl + 1
    lmax = max(lmax,len(line))
  enddo

  rewind(io)

  allocate(character(len=lmax) :: lines(nl))
  allocate(lens(nl))

  do i = 1,nl
    call cpwin_kmesh_getline(io, line, ios)
    lens(i) = len(line)
    lines(i) = line
  enddo

  close(unit = io)

! finds the block

  istart = 0
  iend = 0
  do i = 1,nl
    call cpwin_kmesh_tokens(lines(i)(1:lens(i)), t1, t2)
    if(istart == 0) then
      if(t1 == '%block' .and. t2 == 'kgridmonkhorstpack') istart = i
    elseif(iend == 0) then
      if(t1 == '%endblock') iend = i
    endif
  enddo
  if(iend == 0) istart = 0

! writes

  open(unit = io, file = fout, status = 'REPLACE', form = 'FORMATTED')

  if(istart > 0) then
    do i = 1,istart-1
      write(io,'(a)') lines(i)(1:lens(i))
    enddo
  else
    do i = 1,nl
      write(io,'(a)') lines(i)(1:lens(i))
    enddo
    write(io,*)
  endif

  do i = 1,ncom
    write(io,'(a)') trim(com(i))
  enddo

  if(istart > 0) then
    do i = istart,iend
      write(io,'("# ",a)') lines(i)(1:lens(i))
    enddo
  endif

  lhalf = .TRUE.
  do i = 1,3
    if(abs(2*mpshift(i) - nint(2*mpshift(i))) > 1.0E-9_REAL64) lhalf = .FALSE.
  enddo

  write(io,'("%block kgrid_Monkhorst_Pack")')
  do i = 1,3
    if(lhalf) then
      write(io,'(8x,3(2x,i6),3x,f12.6)')  (mpgrid(i,j),j=1,3), mpshift(i)
    else
      write(io,'(8x,3(2x,i6),3x,f14.10)')  (mpgrid(i,j),j=1,3), mpshift(i)
    endif
  enddo
  write(io,'("%endblock kgrid_Monkhorst_Pack")')

  if(istart > 0) then
    do i = iend+1,nl
      write(io,'(a)') lines(i)(1:lens(i))
    enddo
  endif

  close(unit = io)

  deallocate(lines, lens)

  return

  contains


!   reads a line of any length (non-advancing input)

    subroutine cpwin_kmesh_getline(io, line, ios)

      implicit none

      integer, intent(in)                            ::  io                  !<  tape number
      character(len=:), allocatable, intent(out)     ::  line                !<  the line, without the end of record
      integer, intent(out)                           ::  ios                 !<  0 if a line was read

      character(len=256)    ::  buf
      integer               ::  nsz

      line = ''
      do
        read(io,'(a)',advance='NO',size=nsz,iostat=ios) buf
        if(nsz > 0) line = line // buf(1:nsz)
        if(is_iostat_eor(ios)) then
          ios = 0
          return
        endif
        if(is_iostat_end(ios)) then
          if(len(line) > 0) ios = 0
          return
        endif
        if(ios /= 0) return
      enddo

    end subroutine cpwin_kmesh_getline

end subroutine cpwin_kmesh_write




!>  First two tokens of a line, reduced as the esdf labels
!>  (comments removed, lower case, without '.', '_' and '-')

subroutine cpwin_kmesh_tokens(line, t1, t2)

! Written 20 November 2026. claude

  implicit none

  character(len=*), intent(in)       ::  line                            !<  line of the file
  character(len=*), intent(out)      ::  t1                              !<  first token
  character(len=*), intent(out)      ::  t2                              !<  second token

  integer          ::  n, i, k, ic, ntok
  character(len=1) ::  c
  logical          ::  lsep, lin

  t1 = ' '
  t2 = ' '

  n = len(line)
  do i = 1,len(line)
    if(line(i:i) == '#' .or. line(i:i) == ';' .or. line(i:i) == '!') then
      n = i - 1
      exit
    endif
  enddo

  ntok = 0
  lin = .FALSE.
  k = 0
  do i = 1,n
    c = line(i:i)
    lsep = (c == ' ' .or. c == char(9) .or. c == '=' .or. c == ':')
    if(lsep) then
      if(lin) then
        lin = .FALSE.
        if(ntok == 2) exit
      endif
      cycle
    endif
    if(.not. lin) then
      lin = .TRUE.
      ntok = ntok + 1
      k = 0
    endif
    if(c == '.' .or. c == '_' .or. c == '-') cycle
    ic = ichar(c)
    if(ic >= ichar('A') .and. ic <= ichar('Z')) c = char(ic - ichar('A') + ichar('a'))
    k = k + 1
    if(ntok == 1 .and. k <= len(t1)) t1(k:k) = c
    if(ntok == 2 .and. k <= len(t2)) t2(k:k) = c
  enddo

  return

end subroutine cpwin_kmesh_tokens




!>  Prints all the k-points of a mesh, one per line after a line with
!>  the column titles, in the order generated by cpw (kgrid_box, int_pnt):
!>  lattice coordinates of the cell (0 <= k_i < 1, as in cpw), the
!>  coordinates in the reciprocal vectors of the conventional cell of the
!>  equivalent point closest to Gamma (first Brillouin zone of the cell;
!>  for a cubic cell the cartesian components in units of 2 pi / a), and
!>  the irreducible k-point (cpw numbering) to which it is equivalent,
!>  with * for the point that cpw keeps as the irreducible one.

subroutine cpwin_kmesh_kpoints(adot, mpgrid, mpshift, ntrans, mtrx,      &
    nirr, cmat)

! Written 22 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  mpgrid(3,3)                     !<  supercell of the mesh,  A_i = sum_j mpgrid(i,j) a_j
  real(REAL64), intent(in)           ::  mpshift(3)                      !<  shift of the mesh
  integer, intent(in)                ::  ntrans                          !<  number of operations of the crystal point group
  integer, intent(in)                ::  mtrx(3,3,48)                    !<  operations in reciprocal lattice coordinates
  integer, intent(in)                ::  nirr                            !<  number of irreducible k-points (size_mxdnrk)
  real(REAL64), intent(in)           ::  cmat(3,3)                       !<  c_i = sum_j cmat(i,j) a_j, conventional lattice vectors

! local

  integer          ::  nx, ny, nz, kmat(3,3), nrk, irr
  real(REAL64)     ::  sx, sy, sz, xb(3), xk(3), xt(3), xc(3), xcb(3)
  real(REAL64)     ::  ainv(3,3), xdet, d2, d2b
  logical          ::  lbetter, lrep
  character(len=1) ::  crep
  real(REAL64), allocatable          ::  rk(:,:), wgk(:)
  integer, allocatable               ::  nband(:), indk(:,:), kmap(:,:,:,:)

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  EPS = 1.0E-8_REAL64
  integer, parameter         ::  NSH = 3                                 !  range of the search of the first Brillouin zone

! counters

  integer   ::  i, j, k, l, m, i1, i2, i3


  call kgrid_box(mpgrid, mpshift, nx, ny, nz, sx, sy, sz, kmat)

! irreducible points as in cpw

  allocate(rk(3,nirr), wgk(nirr), nband(nirr), indk(6,nirr))
  allocate(kmap(3,nx,ny,nz))

  call int_pnt(1, nx,ny,nz, sx,sy,sz, kmat, 0,                           &
      adot, ntrans, mtrx,                                                &
      nrk, rk, wgk, nband, indk, kmap,                                   &
      nirr, 1)

! inverse metric for the length of k (lattice coordinates, units of 2 pi)

  call cpwin_kmesh_inv3(adot, ainv, xdet)

  write(6,'(7x,"lattice coordinates",11x,"conventional cell coordinates",  &
         & 6x,"irr")')

! same points and order as int_pnt

  do i = 1,nx
  do j = 1,ny
  do k = 1,nz
    xb(1) = ((i-1) + sx) / nx
    xb(2) = ((j-1) + sy) / ny
    xb(3) = ((k-1) + sz) / nz
    do l = 1,3
      xk(l) = kmat(l,1)*xb(1) + kmat(l,2)*xb(2) + kmat(l,3)*xb(3)
      xk(l) = xk(l) - floor(xk(l) + EPS)
      if(abs(xk(l)) < EPS) xk(l) = ZERO
    enddo

!   equivalent irreducible point, * if it is this one

    irr = kmap(1,i,j,k)
    lrep = .TRUE.
    do l = 1,3
      xt(l) = xk(l) - rk(l,irr)
      if(abs(xt(l) - nint(xt(l))) > 1.0E-6_REAL64) lrep = .FALSE.
    enddo
    crep = ' '
    if(lrep) crep = '*'

!   closest to Gamma, ties broken by the largest conventional coordinates

    d2b = -1.0_REAL64
    do i1 = -NSH,NSH
    do i2 = -NSH,NSH
    do i3 = -NSH,NSH
      xt(1) = xk(1) + i1
      xt(2) = xk(2) + i2
      xt(3) = xk(3) + i3
      d2 = ZERO
      do l = 1,3
      do m = 1,3
        d2 = d2 + xt(l)*ainv(l,m)*xt(m)
      enddo
      enddo
      do l = 1,3
        xc(l) = cmat(l,1)*xt(1) + cmat(l,2)*xt(2) + cmat(l,3)*xt(3)
      enddo
      lbetter = .FALSE.
      if(d2b < ZERO) then
        lbetter = .TRUE.
      elseif(d2 < d2b - EPS*d2b) then
        lbetter = .TRUE.
      elseif(d2 <= d2b + EPS*d2b) then
        if(xc(1) > xcb(1) + EPS) then
          lbetter = .TRUE.
        elseif(xc(1) > xcb(1) - EPS) then
          if(xc(2) > xcb(2) + EPS) then
            lbetter = .TRUE.
          elseif(xc(2) > xcb(2) - EPS) then
            if(xc(3) > xcb(3) + EPS) lbetter = .TRUE.
          endif
        endif
      endif
      if(lbetter) then
        d2b = d2
        xcb = xc
      endif
    enddo
    enddo
    enddo
    do l = 1,3
      if(abs(xcb(l)) < EPS) xcb(l) = ZERO
    enddo

    write(6,'(3f10.6,4x,3f10.6,3x,i5,a1)') (xk(l),l=1,3), (xcb(l),l=1,3), irr, crep
  enddo
  enddo
  enddo

  deallocate(rk, wgk, nband, indk, kmap)

  return

end subroutine cpwin_kmesh_kpoints




!>  Conventional cell of the parent lattice (highest symmetry within a
!>  strain delta) of a primitive cell, in lattice coordinates of the cell.
!>  The parent metric is identified with metric_ident.  A body centred
!>  tetragonal lattice is given in the face centred setting when that
!>  cell is closer to a cube (strained fcc).  Among the settings related
!>  by the proper operations of the parent, the one whose vectors are
!>  closest to the cartesian axes of the file is chosen.

subroutine cpwin_kmesh_conventional(adot, pmat, delta, lcart, avcart,   &
    cmat, ncp, ibrav, lfct, lconv)

! Written 22 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  real(REAL64), intent(in)           ::  pmat(3,3)                       !<  p_i = sum_j pmat(i,j) a_j, primitive lattice vectors
  real(REAL64), intent(in)           ::  delta                           !<  largest strain to the parent lattice
  logical, intent(in)                ::  lcart                           !<  cartesian lattice vectors are known
  real(REAL64), intent(in)           ::  avcart(3,3)                     !<  avcart(:,j) cartesian lattice vector j (orientation only)

! output

  real(REAL64), intent(out)          ::  cmat(3,3)                       !<  c_i = sum_j cmat(i,j) a_j, conventional lattice vectors
  integer, intent(out)               ::  ncp                             !<  number of lattice points of the primitive lattice in the conventional cell
  integer, intent(out)               ::  ibrav                           !<  bravais lattice of the parent (metric_ident numbering)
  logical, intent(out)               ::  lfct                            !<  body centred tetragonal shown in the face centred setting
  logical, intent(out)               ::  lconv                           !<  conventional cell found

! local

  real(REAL64)     ::  adotp(3,3), adots(3,3), adotnig(3,3), adotout(3,3)
  real(REAL64)     ::  avec(3,3), aconv(3,3), avecnig(3,3), avninv(3,3)
  real(REAL64)     ::  cc(3,3), pcr(3,3), xdet, strainp, err
  real(REAL64)     ::  ls2(3), l2(3), alen, clen, v(3), score, best
  integer          ::  nhp, dhp(3,3,48), mtotal(3,3)
  integer          ::  ipc(3,3), pv(3,3), pbest(3,3), adj(3,3), idet
  integer          ::  ia, ib, ic, ilex
  logical          ::  lbetter

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64

! counters

  integer   ::  i, j, k, l, n


  lconv = .FALSE.
  lfct = .FALSE.
  ibrav = 0
  ncp = 1
  do j = 1,3
  do i = 1,3
    cmat(i,j) = ZERO
  enddo
  cmat(j,j) = UM
  enddo

! metric of the primitive cell, its parent and the symmetrized metric

  do j = 1,3
  do i = 1,3
    adotp(i,j) = ZERO
    do k = 1,3
    do l = 1,3
      adotp(i,j) = adotp(i,j) + pmat(i,k)*adot(k,l)*pmat(j,l)
    enddo
    enddo
  enddo
  enddo

  call cpwin_kmesh_parent(adotp, delta, nhp, dhp, strainp)

  do j = 1,3
  do i = 1,3
    adots(i,j) = ZERO
  enddo
  enddo
  do n = 1,nhp
    do j = 1,3
    do i = 1,3
      do k = 1,3
      do l = 1,3
        adots(i,j) = adots(i,j) + dhp(k,i,n)*adotp(k,l)*dhp(l,j,n)
      enddo
      enddo
    enddo
    enddo
  enddo
  do j = 1,3
  do i = 1,3
    adots(i,j) = adots(i,j) / nhp
  enddo
  enddo

! conventional cell of metric_ident,  rows of P = C^T Mtotal in primitive coordinates

  call metric_ident(adots, adotnig, adotout, ibrav, mtotal,              &
      avec, aconv, avecnig, 1.0E-6_REAL64, 0)

  if(ibrav < 1 .or. ibrav > 14) return

  call cpwin_kmesh_inv3(avecnig, avninv, xdet)
  cc = matmul(avninv, aconv)
  err = ZERO
  do k = 1,3
  do j = 1,3
    pcr(j,k) = ZERO
    do i = 1,3
      pcr(j,k) = pcr(j,k) + cc(i,j)*mtotal(i,k)
    enddo
    ipc(j,k) = nint(pcr(j,k))
    err = max(err, abs(pcr(j,k) - ipc(j,k)))
  enddo
  enddo

  call cpwin_kmesh_adj3(ipc, adj, idet)
  if(err > 1.0E-4_REAL64 .or. idet == 0) return

  if(idet < 0) then
    ipc = -ipc
    idet = -idet
  endif

! body centred tetragonal: c is the vector of different length

  if(ibrav == 5) then
    do i = 1,3
      ls2(i) = ZERO
      l2(i) = ZERO
      do k = 1,3
      do l = 1,3
        ls2(i) = ls2(i) + ipc(i,k)*adots(k,l)*ipc(i,l)
        l2(i) = l2(i) + ipc(i,k)*adotp(k,l)*ipc(i,l)
      enddo
      enddo
    enddo
    if(abs(ls2(1) - ls2(2)) < 1.0E-6_REAL64*ls2(1)) then
      ia = 1
      ib = 2
      ic = 3
    elseif(abs(ls2(2) - ls2(3)) < 1.0E-6_REAL64*ls2(2)) then
      ia = 2
      ib = 3
      ic = 1
    else
      ia = 3
      ib = 1
      ic = 2
    endif
    alen = sqrt((l2(ia) + l2(ib))/2)
    clen = sqrt(l2(ic))
    if(abs(log(clen/(alen*sqrt(2*UM)))) < abs(log(clen/alen))) then
      lfct = .TRUE.
      do k = 1,3
        pv(1,k) = ipc(ia,k) + ipc(ib,k)
        pv(2,k) = ipc(ib,k) - ipc(ia,k)
        pv(3,k) = ipc(ic,k)
      enddo
      idet = 2*idet
    else
      do k = 1,3
        pv(1,k) = ipc(ia,k)
        pv(2,k) = ipc(ib,k)
        pv(3,k) = ipc(ic,k)
      enddo
    endif
    ipc = pv
  endif

  ncp = idet

! setting closest to the cartesian axes of the file, ties (or no
! cartesian vectors) broken by the lexicographic order of the integer
! matrix, so the choice does not depend on the order of the operations

  pbest = ipc
  best = -10*UM
  do n = 1,nhp
    call cpwin_kmesh_adj3(dhp(:,:,n), adj, idet)
    if(idet /= 1) cycle
    pv = matmul(ipc, transpose(dhp(:,:,n)))
    score = ZERO
    if(lcart) then
      do i = 1,3
        do l = 1,3
          v(l) = ZERO
          do k = 1,3
          do j = 1,3
            v(l) = v(l) + pv(i,j)*pmat(j,k)*avcart(l,k)
          enddo
          enddo
        enddo
        score = score + v(i) / sqrt(v(1)*v(1) + v(2)*v(2) + v(3)*v(3))
      enddo
    endif
    lbetter = .FALSE.
    if(score > best + 1.0E-6_REAL64) then
      lbetter = .TRUE.
    elseif(score > best - 1.0E-6_REAL64) then
      ilex = 0
      do i = 1,3
      do j = 1,3
        if(ilex == 0 .and. pv(i,j) /= pbest(i,j)) then
          ilex = -1
          if(pv(i,j) > pbest(i,j)) ilex = 1
        endif
      enddo
      enddo
      if(ilex == 1) lbetter = .TRUE.
    endif
    if(lbetter) then
      best = score
      pbest = pv
    endif
  enddo

! in lattice coordinates of the cell

  do j = 1,3
  do i = 1,3
    cmat(i,j) = ZERO
    do k = 1,3
      cmat(i,j) = cmat(i,j) + pbest(i,k)*pmat(k,j)
    enddo
  enddo
  enddo

  lconv = .TRUE.

  return

end subroutine cpwin_kmesh_conventional




!>  Tetrahedral bonds:  the nearest neighbours of the atoms are along the
!>  <111> directions of the conventional cell (diamond, zincblende and
!>  their supercells, with zig-zag chains along <110>).

subroutine cpwin_kmesh_tetrahedral(adot, ntype, natom, rat, cmat,         &
    ltet, ntet, nattot, mxdtyp, mxdatm)

! Written 23 November 2026. claude

! The nearest neighbours of an atom are the atoms (all types and images)
! within FNN times its shortest distance.  The atom is tetrahedral if it
! has 1 to 4 of them, all along <111> of the conventional cell (the three
! components of the bond in conventional coordinates have the same
! absolute value within TOL).  The crystal is tetrahedral if at least
! 90 % of the atoms are.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of number of atoms of a given type

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  lattice coordinates of atom j of type i
  real(REAL64), intent(in)           ::  cmat(3,3)                       !<  c_i = sum_j cmat(i,j) a_j, conventional lattice vectors

! output

  logical, intent(out)               ::  ltet                            !<  tetrahedral bonds
  integer, intent(out)               ::  ntet                            !<  number of tetrahedral atoms
  integer, intent(out)               ::  nattot                          !<  number of atoms

! local

  real(REAL64)     ::  ainv(3,3), cinv(3,3), xdet
  real(REAL64)     ::  r0, d2, d2min, v(3), x(3), xm
  integer          ::  nb(3), nn
  logical          ::  lok

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  FNN = 1.15_REAL64                       !  nearest neighbours within FNN times the shortest distance
  real(REAL64), parameter    ::  TOL = 0.25_REAL64                       !  relative tolerance of the <111> directions

! counters

  integer   ::  i, j, it, ia, jt, ja, i1, i2, i3, ipass


  call cpwin_kmesh_inv3(adot, ainv, xdet)
  call cpwin_kmesh_inv3(cmat, cinv, xdet)

! the shortest distance is at most the shortest lattice vector

  r0 = sqrt(min(adot(1,1), adot(2,2), adot(3,3)))
  do i = 1,3
    nb(i) = ceiling(FNN*r0*sqrt(ainv(i,i))) + 1
  enddo

  nattot = 0
  ntet = 0
  do it = 1,ntype
  do ia = 1,natom(it)
    nattot = nattot + 1

!   pass 1 the shortest distance, pass 2 the nearest neighbours

    d2min = 1.0E30_REAL64
    nn = 0
    lok = .TRUE.
    do ipass = 1,2
      do jt = 1,ntype
      do ja = 1,natom(jt)
        do i1 = -nb(1),nb(1)
        do i2 = -nb(2),nb(2)
        do i3 = -nb(3),nb(3)
          do i = 1,3
            v(i) = rat(i,ja,jt) - rat(i,ia,it)
            v(i) = v(i) - nint(v(i))
          enddo
          v(1) = v(1) + i1
          v(2) = v(2) + i2
          v(3) = v(3) + i3
          d2 = ZERO
          do j = 1,3
          do i = 1,3
            d2 = d2 + v(i)*adot(i,j)*v(j)
          enddo
          enddo
          if(d2 < 1.0E-8_REAL64) cycle
          if(ipass == 1) then
            d2min = min(d2min,d2)
          elseif(d2 <= FNN*FNN*d2min) then
            nn = nn + 1
            do i = 1,3
              x(i) = v(1)*cinv(1,i) + v(2)*cinv(2,i) + v(3)*cinv(3,i)
            enddo
            xm = (abs(x(1)) + abs(x(2)) + abs(x(3))) / 3
            do i = 1,3
              if(abs(abs(x(i)) - xm) > TOL*xm) lok = .FALSE.
            enddo
          endif
        enddo
        enddo
        enddo
      enddo
      enddo
    enddo

    if(lok .and. nn >= 1 .and. nn <= 4) ntet = ntet + 1

  enddo
  enddo

  ltet = (nattot > 0 .and. 10*ntet >= 9*nattot)

  return

end subroutine cpwin_kmesh_tetrahedral




!>  Primitive cell of the crystal from its pure translations (lattice
!>  translations of the crystal that are not lattice vectors of the cell).
!>  The primitive vectors  p_i = sum_j pmat(i,j) a_j  are Buerger reduced.

subroutine cpwin_kmesh_primitive(adot, ntype, natom, rat, tol,           &
    nlp, pmat, mxdtyp, mxdatm)

! Written 22 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of number of atoms of a given type

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  lattice coordinates of atom j of type i
  real(REAL64), intent(in)           ::  tol                             !<  tolerance in lattice coordinates

! output

  integer, intent(out)               ::  nlp                             !<  number of lattice points in the cell (1 if primitive)
  real(REAL64), intent(out)          ::  pmat(3,3)                       !<  p_i = sum_j pmat(i,j) a_j, primitive lattice vectors

! local

  real(REAL64), allocatable          ::  tr(:,:)
  integer, allocatable               ::  iv(:,:)
  integer          ::  ntref, nv, imin, iq, itmp, mtb(3,3)
  real(REAL64)     ::  t(3), d, xdet
  real(REAL64)     ::  adotp(3,3), adotb(3,3), ptmp(3,3), pinv(3,3)
  logical          ::  lok, lfound, lred

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64

! counters

  integer   ::  i, j, k, l, m, nt


  do j = 1,3
  do i = 1,3
    pmat(i,j) = ZERO
  enddo
  pmat(j,j) = UM
  enddo

! candidates from the type with fewest atoms

  ntref = 1
  do nt = 2,ntype
    if(natom(nt) < natom(ntref)) ntref = nt
  enddo

  allocate(tr(3,natom(ntref)))

  nlp = 0
  do j = 1,natom(ntref)
    do i = 1,3
      t(i) = rat(i,j,ntref) - rat(i,1,ntref)
      t(i) = t(i) - floor(t(i) + tol)
      if(abs(t(i)) < tol) t(i) = ZERO
    enddo

!   every atom must be translated into an atom of the same type

    lok = .TRUE.
    do nt = 1,ntype
      do k = 1,natom(nt)
        lfound = .FALSE.
        do l = 1,natom(nt)
          lfound = .TRUE.
          do i = 1,3
            d = rat(i,l,nt) - rat(i,k,nt) - t(i)
            if(abs(d - nint(d)) > tol) lfound = .FALSE.
          enddo
          if(lfound) exit
        enddo
        if(.not. lfound) then
          lok = .FALSE.
          exit
        endif
      enddo
      if(.not. lok) exit
    enddo

    if(lok) then
      nlp = nlp + 1
      tr(:,nlp) = t(:)
    endif
  enddo

  if(nlp > 1) then

!   lattice generated by the cell vectors and the translations,
!   in units of 1/nlp (nlp t is a lattice vector of the cell)

    nv = 3 + nlp - 1
    allocate(iv(nv,3))
    do j = 1,3
      do i = 1,3
        iv(i,j) = 0
      enddo
      iv(j,j) = nlp
    enddo
    lok = .TRUE.
    do m = 2,nlp
      do j = 1,3
        iv(m+2,j) = nint(nlp*tr(j,m))
        if(abs(nlp*tr(j,m) - iv(m+2,j)) > 0.01_REAL64) lok = .FALSE.
      enddo
    enddo

!   integer row reduction (Euclid), the first three rows become a basis

    if(lok) then
      do j = 1,3
        do
          imin = 0
          do i = j,nv
            if(iv(i,j) /= 0) then
              if(imin == 0) then
                imin = i
              elseif(abs(iv(i,j)) < abs(iv(imin,j))) then
                imin = i
              endif
            endif
          enddo
          if(imin == 0) then
            lok = .FALSE.
            exit
          endif
          if(imin /= j) then
            do k = 1,3
              itmp = iv(j,k)
              iv(j,k) = iv(imin,k)
              iv(imin,k) = itmp
            enddo
          endif
          lred = .FALSE.
          do i = j+1,nv
            iq = iv(i,j) / iv(j,j)
            if(iq /= 0) then
              do k = 1,3
                iv(i,k) = iv(i,k) - iq*iv(j,k)
              enddo
            endif
            if(iv(i,j) /= 0) lred = .TRUE.
          enddo
          if(.not. lred) exit
        enddo
        if(.not. lok) exit
      enddo
    endif

    if(lok) then
      do j = 1,3
      do i = 1,3
        pmat(i,j) = real(iv(i,j),REAL64) / nlp
      enddo
      enddo
      call cpwin_kmesh_inv3(pmat, pinv, xdet)
      if(abs(abs(xdet)*nlp - UM) > 1.0E-6_REAL64) lok = .FALSE.
      if(xdet < ZERO) then
        do j = 1,3
          pmat(1,j) = -pmat(1,j)
        enddo
      endif
    endif

    if(lok) then

!     Buerger reduction,  p'_j = sum_i p_i mtb(i,j)

      do j = 1,3
      do i = 1,3
        adotp(i,j) = ZERO
        do k = 1,3
        do l = 1,3
          adotp(i,j) = adotp(i,j) + pmat(i,k)*adot(k,l)*pmat(j,l)
        enddo
        enddo
      enddo
      enddo

      call metric_buerger(adotp, adotb, mtb)

      do j = 1,3
      do i = 1,3
        ptmp(i,j) = ZERO
        do k = 1,3
          ptmp(i,j) = ptmp(i,j) + mtb(k,i)*pmat(k,j)
        enddo
      enddo
      enddo
      pmat = ptmp

    else

      write(6,*)
      write(6,'("  WARNING in cpwin_kmesh:  could not build the primitive",  &
          & " cell from",i5," pure translations,")') nlp
      write(6,*) '  the cell is used as primitive cell'
      write(6,*)
      nlp = 1
      do j = 1,3
      do i = 1,3
        pmat(i,j) = ZERO
      enddo
      pmat(j,j) = UM
      enddo

    endif

    deallocate(iv)

  endif

  deallocate(tr)

  return

end subroutine cpwin_kmesh_primitive




!>  Largest absolute value of the eigenvalues of a real symmetric 3x3
!>  matrix (closed form, trigonometric solution of the cubic)

subroutine cpwin_kmesh_symeig_max(e, emax)

! Written 20 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

  real(REAL64), intent(in)           ::  e(3,3)                          !<  symmetric matrix
  real(REAL64), intent(out)          ::  emax                            !<  largest |eigenvalue|

  real(REAL64)     ::  p1, p2, p, q, r, phi, b(3,3), detb
  real(REAL64)     ::  ev1, ev2, ev3

  real(REAL64), parameter    ::  UM = 1.0_REAL64
  real(REAL64), parameter    ::  PI = 3.14159265358979323846_REAL64

  integer   ::  i, j

  p1 = e(1,2)*e(1,2) + e(1,3)*e(1,3) + e(2,3)*e(2,3)
  q = (e(1,1) + e(2,2) + e(3,3)) / 3
  p2 = (e(1,1)-q)*(e(1,1)-q) + (e(2,2)-q)*(e(2,2)-q) + (e(3,3)-q)*(e(3,3)-q) + 2*p1
  p = sqrt(p2/6)

  if(p < 1.0E-14_REAL64) then
    emax = abs(q)
    return
  endif

  do j = 1,3
  do i = 1,3
    b(i,j) = e(i,j) / p
  enddo
  b(j,j) = b(j,j) - q/p
  enddo
  detb = b(1,1)*(b(2,2)*b(3,3) - b(2,3)*b(3,2))                          &
       - b(1,2)*(b(2,1)*b(3,3) - b(2,3)*b(3,1))                          &
       + b(1,3)*(b(2,1)*b(3,2) - b(2,2)*b(3,1))
  r = detb / 2
  r = max(-UM,min(UM,r))
  phi = acos(r) / 3

  ev1 = q + 2*p*cos(phi)
  ev3 = q + 2*p*cos(phi + 2*PI/3)
  ev2 = 3*q - ev1 - ev3

  emax = max(abs(ev1),abs(ev2),abs(ev3))

  return

end subroutine cpwin_kmesh_symeig_max




!>  Adjugate and determinant of an integer 3x3 matrix,  m adj = det I

subroutine cpwin_kmesh_adj3(m, adj, idet)

! Written 20 November 2026. claude

  implicit none

  integer, intent(in)                ::  m(3,3)                          !<  matrix
  integer, intent(out)               ::  adj(3,3)                        !<  adjugate
  integer, intent(out)               ::  idet                            !<  determinant

  adj(1,1) = m(2,2)*m(3,3) - m(2,3)*m(3,2)
  adj(1,2) = m(1,3)*m(3,2) - m(1,2)*m(3,3)
  adj(1,3) = m(1,2)*m(2,3) - m(1,3)*m(2,2)
  adj(2,1) = m(2,3)*m(3,1) - m(2,1)*m(3,3)
  adj(2,2) = m(1,1)*m(3,3) - m(1,3)*m(3,1)
  adj(2,3) = m(1,3)*m(2,1) - m(1,1)*m(2,3)
  adj(3,1) = m(2,1)*m(3,2) - m(2,2)*m(3,1)
  adj(3,2) = m(1,2)*m(3,1) - m(1,1)*m(3,2)
  adj(3,3) = m(1,1)*m(2,2) - m(1,2)*m(2,1)

  idet = m(1,1)*adj(1,1) + m(1,2)*adj(2,1) + m(1,3)*adj(3,1)

  return

end subroutine cpwin_kmesh_adj3




!>  Inverse and determinant of a real 3x3 matrix

subroutine cpwin_kmesh_inv3(a, ainv, det)

! Written 20 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

  real(REAL64), intent(in)           ::  a(3,3)                          !<  matrix
  real(REAL64), intent(out)          ::  ainv(3,3)                       !<  inverse
  real(REAL64), intent(out)          ::  det                             !<  determinant

  integer   ::  i, j

  ainv(1,1) = a(2,2)*a(3,3) - a(2,3)*a(3,2)
  ainv(1,2) = a(1,3)*a(3,2) - a(1,2)*a(3,3)
  ainv(1,3) = a(1,2)*a(2,3) - a(1,3)*a(2,2)
  ainv(2,1) = a(2,3)*a(3,1) - a(2,1)*a(3,3)
  ainv(2,2) = a(1,1)*a(3,3) - a(1,3)*a(3,1)
  ainv(2,3) = a(1,3)*a(2,1) - a(1,1)*a(2,3)
  ainv(3,1) = a(2,1)*a(3,2) - a(2,2)*a(3,1)
  ainv(3,2) = a(1,2)*a(3,1) - a(1,1)*a(3,2)
  ainv(3,3) = a(1,1)*a(2,2) - a(1,2)*a(2,1)

  det = a(1,1)*ainv(1,1) + a(1,2)*ainv(2,1) + a(1,3)*ainv(3,1)

  do j = 1,3
  do i = 1,3
    ainv(i,j) = ainv(i,j) / det
  enddo
  enddo

  return

end subroutine cpwin_kmesh_inv3




!>  Baldereschi mean-value point of the lattice:  the k-point where the
!>  sums of exp(i k.R) over the first stars of lattice vectors (stars of
!>  the parent lattice group) vanish, for as many stars as possible, and
!>  where the next star sum is smallest (A. Baldereschi, Phys. Rev. B 7,
!>  5212 (1973);  V. Stevanovic, arXiv:2405.00925 for any lattice).

subroutine cpwin_kmesh_mvp(adot, nh, dh, xmvp, nzero, rccm, nst, rst, wst, lmvp)

! Written 22 November 2026. claude

! The first stars are made zero one by one (Levenberg-Marquardt from a grid
! of starting points).  When the set where they vanish is a curve or a
! surface, the next star sum is made stationary on it.  Among the starting
! points the result with the most zeros, then the smallest following star
! sums, then the point closest to Gamma is kept.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  nh                              !<  number of operations of the parent lattice
  integer, intent(in)                ::  dh(3,3,48)                      !<  operations of the parent lattice (direct lattice coordinates)
  integer, intent(in)                ::  nst                             !<  number of stars reported

! output

  real(REAL64), intent(out)          ::  xmvp(3)                         !<  mean-value point, reciprocal lattice coordinates (0 <= x < 1)
  integer, intent(out)               ::  nzero                           !<  number of first star sums that vanish
  real(REAL64), intent(out)          ::  rccm                            !<  R_cc of the point (negative: larger than rst(nst))
  real(REAL64), intent(out)          ::  rst(nst)                        !<  radii of the first stars
  real(REAL64), intent(out)          ::  wst(nst)                        !<  star sums at the mean-value point
  logical, intent(out)               ::  lmvp                            !<  a point was found

! local

  integer, parameter         ::  MS = 6                                  !  largest number of stars made zero + 1
  integer, parameter         ::  NG = 8                                  !  starting points NG**3

  real(REAL64)     ::  ainv(3,3), adotb(3,3), xdet, rmin, rmax, r2
  integer          ::  mtb(3,3), nb(3), nv, nstar, iv, jv, ig, n(3), m(3)
  integer          ::  nbox
  integer, allocatable          ::  nvec(:,:), ibox(:), istar(:), mstar(:), ord(:)
  real(REAL64), allocatable     ::  rvec(:), rad(:)
  integer, allocatable          ::  ivs(:), iofs(:)                      !  members of the stars in order
  logical          ::  lok, lall
  integer          ::  ns                                                !  stars used (nst + 1 at least MS + 1)
  integer          ::  i1, i2, i3, mok, mbest, mode, meq
  real(REAL64)     ::  xk(3), xt(3), xbest(3), wk(48), wb(48), d2, d2b
  logical          ::  lfirst

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64
  real(REAL64), parameter    ::  PI = 3.14159265358979323846_REAL64
  real(REAL64), parameter    ::  EPS = 1.0E-6_REAL64

! counters

  integer   ::  i, j, k, l, it

  lmvp = .FALSE.
  nzero = 0
  rccm = ZERO
  xmvp = ZERO
  rst = ZERO
  wst = ZERO

  ns = max(nst, MS+1)

  call cpwin_kmesh_inv3(adot, ainv, xdet)
  call metric_buerger(adot, adotb, mtb)
  rmin = sqrt(min(adotb(1,1), adotb(2,2), adotb(3,3)))

! stars of the parent group (vectors kept up to 1.1 rmax for strained parents)

  rmax = 2.5_REAL64*rmin
  do it = 1,20

    do i = 1,3
      nb(i) = ceiling(1.1_REAL64*rmax*sqrt(ainv(i,i)))
    enddo
    nbox = (2*nb(1)+1)*(2*nb(2)+1)*(2*nb(3)+1)
    allocate(ibox(nbox))
    ibox = 0

    nv = 0
    do i1 = -nb(1),nb(1)
    do i2 = -nb(2),nb(2)
    do i3 = -nb(3),nb(3)
      if(i1 == 0 .and. i2 == 0 .and. i3 == 0) cycle
      n(1) = i1
      n(2) = i2
      n(3) = i3
      if(cpwin_r2(n) <= 1.21_REAL64*rmax*rmax) nv = nv + 1
    enddo
    enddo
    enddo

    allocate(nvec(3,nv), rvec(nv), istar(nv), ord(nv))
    nv = 0
    do i1 = -nb(1),nb(1)
    do i2 = -nb(2),nb(2)
    do i3 = -nb(3),nb(3)
      if(i1 == 0 .and. i2 == 0 .and. i3 == 0) cycle
      n(1) = i1
      n(2) = i2
      n(3) = i3
      r2 = cpwin_r2(n)
      if(r2 <= 1.21_REAL64*rmax*rmax) then
        nv = nv + 1
        nvec(:,nv) = n
        rvec(nv) = sqrt(r2)
        ibox(cpwin_ib(n)) = nv
      endif
    enddo
    enddo
    enddo

!   order by length (stable)

    do i = 1,nv
      ord(i) = i
    enddo
    do i = 2,nv
      j = ord(i)
      k = i - 1
      do while(k >= 1)
        if(rvec(ord(k)) <= rvec(j) + EPS) exit
        ord(k+1) = ord(k)
        k = k - 1
      enddo
      ord(k+1) = j
    enddo

!   orbits, stars with the shortest member within rmax and all members found

    istar = 0
    nstar = 0
    allocate(mstar(nv), rad(nv))
    do i = 1,nv
      iv = ord(i)
      if(istar(iv) /= 0) cycle
      if(rvec(iv) > rmax) exit
      nstar = nstar + 1
      mstar(nstar) = 0
      rad(nstar) = ZERO
      lall = .TRUE.
      do ig = 1,nh
        do j = 1,3
          m(j) = dh(j,1,ig)*nvec(1,iv) + dh(j,2,ig)*nvec(2,iv) + dh(j,3,ig)*nvec(3,iv)
        enddo
        jv = 0
        if(abs(m(1)) <= nb(1) .and. abs(m(2)) <= nb(2) .and. abs(m(3)) <= nb(3)) then
          jv = ibox(cpwin_ib(m))
        endif
        if(jv == 0) then
          lall = .FALSE.
        elseif(istar(jv) == 0) then
          istar(jv) = nstar
          mstar(nstar) = mstar(nstar) + 1
          rad(nstar) = rad(nstar) + rvec(jv)
        endif
      enddo
      rad(nstar) = rad(nstar) / mstar(nstar)
      if(.not. lall) then
        nstar = nstar - 1
        exit
      endif
    enddo

    if(nstar >= ns) exit

    deallocate(ibox, nvec, rvec, istar, ord, mstar, rad)
    rmax = 1.25_REAL64*rmax

  enddo

  if(nstar < ns) then
    if(allocated(ibox)) deallocate(ibox, nvec, rvec, istar, ord, mstar, rad)
    return
  endif

! members of the first ns stars

  allocate(iofs(ns+1), ivs(nv))
  iofs(1) = 0
  do k = 1,ns
    iofs(k+1) = iofs(k) + mstar(k)
  enddo
  l = 0
  do k = 1,ns
    do iv = 1,nv
      if(istar(iv) == k) then
        l = l + 1
        ivs(l) = iv
      endif
    enddo
  enddo

! search from a grid of starting points

  lfirst = .TRUE.
  mbest = 0
  xbest = ZERO
  wb = ZERO
  d2b = ZERO

  do i1 = 0,NG-1
  do i2 = 0,NG-1
  do i3 = 0,NG-1

    xk(1) = (i1 + 0.37_REAL64) / NG
    xk(2) = (i2 + 0.37_REAL64) / NG
    xk(3) = (i3 + 0.37_REAL64) / NG

!   zero the first stars one by one

    mok = 0
    do meq = 1,MS-1
      xt = xk
      mode = 1
      call cpwin_lm(xt, mode, meq, lok)
      if(.not. lok) exit
      xk = xt
      mok = meq
    enddo
    if(mok == 0) cycle

!   next star sum stationary on the set where the first mok vanish

    if(mok < MS-1) then
      if(cpwin_rank(xk, mok) < 3) then
        xt = xk
        mode = 2
        call cpwin_lm(xt, mode, mok, lok)
        if(lok) xk = xt
      endif
    endif

!   closest to Gamma

    call cpwin_first_bz(xk, d2)

    do k = 1,ns
      wk(k) = abs(cpwin_w(xk, k))
    enddo

    lok = .FALSE.
    if(lfirst) then
      lok = .TRUE.
    elseif(mok > mbest) then
      lok = .TRUE.
    elseif(mok == mbest) then
      lok = cpwin_better()
    endif

    if(lok) then
      lfirst = .FALSE.
      mbest = mok
      xbest = xk
      wb(1:ns) = wk(1:ns)
      d2b = d2
    endif

  enddo
  enddo
  enddo

  if(.not. lfirst) then

!   simple fractions (multiples of 1/48) if the star sums stay as good

    xt = xbest
    do i = 1,3
      if(abs(48*xt(i) - nint(48*xt(i))) < 48*1.0E-5_REAL64) xt(i) = nint(48*xt(i)) / 48.0_REAL64
    enddo
    lok = .TRUE.
    do k = 1,ns
      if(k <= mbest) then
        if(abs(cpwin_w(xt, k)) > 1.0E-9_REAL64) lok = .FALSE.
      else
        if(abs(cpwin_w(xt, k)) > wb(k) + 1.0E-6_REAL64) lok = .FALSE.
      endif
    enddo
    if(lok) xbest = xt

    lmvp = .TRUE.
    nzero = mbest
    do i = 1,3
      xmvp(i) = xbest(i) - floor(xbest(i) + 1.0E-10_REAL64)
      if(abs(xmvp(i)) < 1.0E-10_REAL64) xmvp(i) = ZERO
    enddo
    do k = 1,nst
      rst(k) = rad(k)
      wst(k) = cpwin_w(xbest, k)
      if(abs(wst(k)) < 1.0E-8_REAL64) wst(k) = ZERO
    enddo
    rccm = -rad(nst)
    do k = 1,nst
      if(abs(wst(k)) > EPS) then
        rccm = rad(k)
        exit
      endif
    enddo
  endif

  deallocate(ibox, nvec, rvec, istar, ord, mstar, rad, iofs, ivs)

  return

  contains


!   length squared of the lattice vector n

    function cpwin_r2(n)

      implicit none
      real(REAL64)      ::  cpwin_r2
      integer, intent(in)   ::  n(3)
      integer   ::  i, j

      cpwin_r2 = ZERO
      do i = 1,3
      do j = 1,3
        cpwin_r2 = cpwin_r2 + n(i)*adot(i,j)*n(j)
      enddo
      enddo

    end function cpwin_r2


!   position of n in the box

    function cpwin_ib(n)

      implicit none
      integer           ::  cpwin_ib
      integer, intent(in)   ::  n(3)

      cpwin_ib = 1 + (n(1)+nb(1)) + (2*nb(1)+1)*((n(2)+nb(2)) + (2*nb(2)+1)*(n(3)+nb(3)))

    end function cpwin_ib


!   sum of cos(2 pi k.R) over star k

    function cpwin_w(x, ks)

      implicit none
      real(REAL64)      ::  cpwin_w
      real(REAL64), intent(in)  ::  x(3)
      integer, intent(in)       ::  ks
      integer   ::  l, iv

      cpwin_w = ZERO
      do l = iofs(ks)+1,iofs(ks+1)
        iv = ivs(l)
        cpwin_w = cpwin_w + cos(2*PI*(x(1)*nvec(1,iv) + x(2)*nvec(2,iv) + x(3)*nvec(3,iv)))
      enddo

    end function cpwin_w


!   gradient of the star sum

    subroutine cpwin_dw(x, ks, g)

      implicit none
      real(REAL64), intent(in)  ::  x(3)
      integer, intent(in)       ::  ks
      real(REAL64), intent(out) ::  g(3)
      real(REAL64)     ::  s
      integer   ::  l, iv, j

      g = ZERO
      do l = iofs(ks)+1,iofs(ks+1)
        iv = ivs(l)
        s = -2*PI*sin(2*PI*(x(1)*nvec(1,iv) + x(2)*nvec(2,iv) + x(3)*nvec(3,iv)))
        do j = 1,3
          g(j) = g(j) + s*nvec(j,iv)
        enddo
      enddo

    end subroutine cpwin_dw


!   projector on the directions along which the first meq star sums do not change

    subroutine cpwin_null(x, meq, p, nnull)

      implicit none
      real(REAL64), intent(in)  ::  x(3)
      integer, intent(in)       ::  meq
      real(REAL64), intent(out) ::  p(3,3)
      integer, intent(out)      ::  nnull
      real(REAL64)     ::  g(3), a(3,3), ev(3), vec(3,3), tol
      integer   ::  k, i, j

      a = ZERO
      do k = 1,meq
        call cpwin_dw(x, k, g)
        do i = 1,3
        do j = 1,3
          a(i,j) = a(i,j) + g(i)*g(j)
        enddo
        enddo
      enddo
      call cpwin_kmesh_jacobi3(a, ev, vec)
      tol = 1.0E-8_REAL64*max(UM, maxval(ev))
      p = ZERO
      nnull = 0
      do k = 1,3
        if(ev(k) < tol) then
          nnull = nnull + 1
          do i = 1,3
          do j = 1,3
            p(i,j) = p(i,j) + vec(i,k)*vec(j,k)
          enddo
          enddo
        endif
      enddo

    end subroutine cpwin_null


    function cpwin_rank(x, meq)

      implicit none
      integer           ::  cpwin_rank
      real(REAL64), intent(in)  ::  x(3)
      integer, intent(in)       ::  meq
      real(REAL64)     ::  p(3,3)
      integer   ::  nnull

      call cpwin_null(x, meq, p, nnull)
      cpwin_rank = 3 - nnull

    end function cpwin_rank


!   residuals:  mode 1, the first meq star sums;  mode 2, also the part of
!   the gradient of star meq+1 along the set where they vanish

    subroutine cpwin_res(x, mode, meq, nr, r)

      implicit none
      real(REAL64), intent(in)  ::  x(3)
      integer, intent(in)       ::  mode, meq
      integer, intent(out)      ::  nr
      real(REAL64), intent(out) ::  r(MS+3)
      real(REAL64)     ::  p(3,3), g(3)
      integer   ::  k, nnull

      do k = 1,meq
        r(k) = cpwin_w(x, k)
      enddo
      nr = meq
      if(mode == 2) then
        call cpwin_null(x, meq, p, nnull)
        call cpwin_dw(x, meq+1, g)
        do k = 1,3
          r(meq+k) = p(k,1)*g(1) + p(k,2)*g(2) + p(k,3)*g(3)
        enddo
        nr = meq + 3
      endif

    end subroutine cpwin_res


!   Levenberg-Marquardt for the residuals of cpwin_res

    subroutine cpwin_lm(x, mode, meq, lok)

      implicit none
      real(REAL64), intent(inout)  ::  x(3)
      integer, intent(in)          ::  mode, meq
      logical, intent(out)         ::  lok
      real(REAL64)     ::  r(MS+3), rn(MS+3), rj(MS+3,3), xn(3), g(3)
      real(REAL64)     ::  a(3,3), b(3), aa(3,3), ainv3(3,3), dx(3), c, cn, rmu, sc, det
      real(REAL64)     ::  h
      integer   ::  nr, it, itry, i, j, k

      h = 1.0E-7_REAL64
      rmu = 1.0E-6_REAL64
      call cpwin_res(x, mode, meq, nr, r)
      c = sum(r(1:nr)*r(1:nr))
      lok = .FALSE.

      do it = 1,100

        if(maxval(abs(r(1:nr))) < 1.0E-12_REAL64) exit

!       jacobian (analytic for mode 1)

        if(mode == 1) then
          do k = 1,meq
            call cpwin_dw(x, k, g)
            rj(k,:) = g
          enddo
        else
          do j = 1,3
            xn = x
            xn(j) = xn(j) + h
            call cpwin_res(xn, mode, meq, nr, rn)
            rj(1:nr,j) = (rn(1:nr) - r(1:nr)) / h
          enddo
        endif

        do i = 1,3
          b(i) = ZERO
          do k = 1,nr
            b(i) = b(i) + rj(k,i)*r(k)
          enddo
          do j = 1,3
            a(i,j) = ZERO
            do k = 1,nr
              a(i,j) = a(i,j) + rj(k,i)*rj(k,j)
            enddo
          enddo
        enddo
        sc = max(UM, (a(1,1) + a(2,2) + a(3,3))/3)

        do itry = 1,30
          aa = a
          do i = 1,3
            aa(i,i) = aa(i,i) + rmu*sc
          enddo
          call cpwin_kmesh_inv3(aa, ainv3, det)
          do i = 1,3
            dx(i) = -(ainv3(i,1)*b(1) + ainv3(i,2)*b(2) + ainv3(i,3)*b(3))
          enddo
          xn = x + dx
          call cpwin_res(xn, mode, meq, nr, rn)
          cn = sum(rn(1:nr)*rn(1:nr))
          if(cn < c) then
            x = xn
            r(1:nr) = rn(1:nr)
            c = cn
            rmu = max(rmu/10, 1.0E-12_REAL64)
            exit
          endif
          rmu = 10*rmu
        enddo
        if(itry > 30) exit

      enddo

      lok = maxval(abs(r(1:nr))) < 1.0E-10_REAL64

    end subroutine cpwin_lm


!   equivalent point closest to Gamma (shifts -2...2, metric of the
!   reciprocal lattice in units of 2 pi)

    subroutine cpwin_first_bz(x, d2)

      implicit none
      real(REAL64), intent(inout)  ::  x(3)
      real(REAL64), intent(out)    ::  d2
      real(REAL64)     ::  y(3), z(3), dz
      integer   ::  j1, j2, j3, i, j

      do i = 1,3
        y(i) = x(i) - floor(x(i))
      enddo
      d2 = -UM
      do j1 = -2,2
      do j2 = -2,2
      do j3 = -2,2
        z(1) = y(1) + j1
        z(2) = y(2) + j2
        z(3) = y(3) + j3
        dz = ZERO
        do i = 1,3
        do j = 1,3
          dz = dz + z(i)*ainv(i,j)*z(j)
        enddo
        enddo
        if(d2 < ZERO .or. dz < d2 - 1.0E-10_REAL64) then
          d2 = dz
          x = z
        endif
      enddo
      enddo
      enddo

    end subroutine cpwin_first_bz


!   smaller following star sums (wk) than the best (wb), then closer to
!   Gamma, then the lexicographically larger point

    function cpwin_better()

      implicit none
      logical           ::  cpwin_better
      integer   ::  k, i

      cpwin_better = .FALSE.
      do k = mok+1,ns
        if(wk(k) < wb(k) - 1.0E-6_REAL64) then
          cpwin_better = .TRUE.
          return
        elseif(wk(k) > wb(k) + 1.0E-6_REAL64) then
          return
        endif
      enddo
      if(d2 < d2b - 1.0E-8_REAL64) then
        cpwin_better = .TRUE.
        return
      elseif(d2 > d2b + 1.0E-8_REAL64) then
        return
      endif
      do i = 1,3
        if(xk(i) > xbest(i) + 1.0E-6_REAL64) then
          cpwin_better = .TRUE.
          return
        elseif(xk(i) < xbest(i) - 1.0E-6_REAL64) then
          return
        endif
      enddo

    end function cpwin_better

end subroutine cpwin_kmesh_mvp




!>  Eigenvalues and eigenvectors of a 3x3 symmetric matrix (Jacobi rotations)

subroutine cpwin_kmesh_jacobi3(a, ev, vec)

! Written 22 November 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

  real(REAL64), intent(in)           ::  a(3,3)                          !<  symmetric matrix
  real(REAL64), intent(out)          ::  ev(3)                           !<  eigenvalues
  real(REAL64), intent(out)          ::  vec(3,3)                        !<  eigenvectors (columns)

  real(REAL64)     ::  b(3,3), theta, t, c, s, tau, off, bpq
  integer          ::  p, q, k, it

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64

  b = a
  vec = ZERO
  do k = 1,3
    vec(k,k) = UM
  enddo

  do it = 1,50
    off = b(1,2)*b(1,2) + b(1,3)*b(1,3) + b(2,3)*b(2,3)
    if(off <= 1.0E-30_REAL64*max(UM, b(1,1)*b(1,1) + b(2,2)*b(2,2) + b(3,3)*b(3,3))) exit
    do p = 1,2
    do q = p+1,3
      bpq = b(p,q)
      if(abs(bpq) < tiny(UM)) cycle
      theta = (b(q,q) - b(p,p)) / (2*bpq)
      t = sign(UM, theta) / (abs(theta) + sqrt(theta*theta + UM))
      c = UM / sqrt(t*t + UM)
      s = t*c
      tau = s / (UM + c)
      b(p,p) = b(p,p) - t*bpq
      b(q,q) = b(q,q) + t*bpq
      b(p,q) = ZERO
      b(q,p) = ZERO
      do k = 1,3
        if(k /= p .and. k /= q) then
          off = b(k,p)
          b(k,p) = off - s*(b(k,q) + tau*off)
          b(k,q) = b(k,q) + s*(off - tau*b(k,q))
          b(p,k) = b(k,p)
          b(q,k) = b(k,q)
        endif
      enddo
      do k = 1,3
        off = vec(k,p)
        vec(k,p) = off - s*(vec(k,q) + tau*off)
        vec(k,q) = vec(k,q) + s*(off - tau*vec(k,q))
      enddo
    enddo
    enddo
  enddo

  do k = 1,3
    ev(k) = b(k,k)
  enddo

  return

end subroutine cpwin_kmesh_jacobi3




!>  Identifies the Chadi-Cohen special points (D. J. Chadi and M. L. Cohen,
!>  Phys. Rev. B 8, 5747 (1973)) of the fcc, bcc and simple cubic lattices,
!>  and the images of the Baldereschi mean-value point (1/4,1/4,1/4) of the
!>  simple cubic lattice (A. Baldereschi, Phys. Rev. B 7, 5212 (1973)).

subroutine cpwin_kmesh_chadi_cohen(mpgrid, mpshift, cmat, ibrav, lconv,  &
    norder, npts)

! Written 22 November 2026. claude

! Only the sets of the paper are labelled:  2 and 10 points (fcc), 2 and 8
! points (bcc), 4 points (sc).  With all their images they are the points
! whose cartesian coordinates (units of 2 pi / a) are all odd multiples of
! 1 / 2^(n+1), n = 1 (2 points) or n = 2 (10, 8 and 4 points), e.g.
! (3/4,1/4,1/4), (1/4,1/4,1/4) and (7/8,3/8,1/8) ... (1/8,1/8,1/8) for fcc
! (also J. Rogan and M. Lagos, Phil. Mag. B 81, 551 (2001)).  The mesh
! (with its images by the reciprocal lattice of the cell) is that set if
! it has 8^n points per (2 pi / a)^3, its offset has odd multiples of
! 1 / 2^(n+1) and its generators multiples of 1 / 2^n.  For the simple
! cubic lattice n = 1 is the star of the Baldereschi point (1/4,1/4,1/4).
! The hexagonal sets of the paper (3, 6 and 12 points) are not meshes
! (in-plane coordinates in ninths, the set with its images is not a
! lattice coset), so they cannot be chosen and are not tested.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mpgrid(3,3)                     !<  supercell of the mesh,  A_i = sum_j mpgrid(i,j) a_j
  real(REAL64), intent(in)           ::  mpshift(3)                      !<  shift of the mesh
  real(REAL64), intent(in)           ::  cmat(3,3)                       !<  conventional coordinates of a k-point = cmat . lattice coordinates
  integer, intent(in)                ::  ibrav                           !<  Bravais lattice of the conventional cell (1 sc, 2 fcc, 3 bcc)
  logical, intent(in)                ::  lconv                           !<  conventional cell found

! output

  integer, intent(out)               ::  norder                          !<  order n of the Chadi-Cohen set, 0 if not one
  integer, intent(out)               ::  npts                            !<  number of points of the set (full cubic symmetry)

! local

  real(REAL64)     ::  minv(3,3), xdet, dc, ratio, f, x0(3), y(3)
  real(REAL64)     ::  cdum(3,3)
  integer          ::  nn, nk, m2

! parameters

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  EPS = 1.0E-6_REAL64

! counters

  integer   ::  i, j, k, n

  norder = 0
  npts = 0

  if(.not. lconv) return
  if(ibrav < 1 .or. ibrav > 3) return

  call cpwin_kmesh_inv3(real(mpgrid,REAL64), minv, xdet)
  nk = nint(abs(xdet))
  call cpwin_kmesh_inv3(cmat, cdum, dc)
  dc = abs(dc)
  if(dc < EPS) return

! 8^n points per (2 pi / a)^3

  ratio = nk / dc
  nn = 0
  do n = 1,10
    if(abs(ratio - 8.0_REAL64**n) < EPS*8.0_REAL64**n) nn = n
  enddo
  if(nn == 0 .or. nn > 2) return

  f = 2.0_REAL64**nn

! generators (columns of mpgrid^-1) multiples of 1 / 2^n

  do k = 1,3
    do i = 1,3
      y(i) = ZERO
      do j = 1,3
        y(i) = y(i) + cmat(i,j)*minv(j,k)
      enddo
      if(abs(f*y(i) - nint(f*y(i))) > EPS) return
    enddo
  enddo

! offset odd multiples of 1 / 2^(n+1)

  do j = 1,3
    x0(j) = minv(j,1)*mpshift(1) + minv(j,2)*mpshift(2) + minv(j,3)*mpshift(3)
  enddo
  do i = 1,3
    y(i) = cmat(i,1)*x0(1) + cmat(i,2)*x0(2) + cmat(i,3)*x0(3)
    if(abs(2*f*y(i) - nint(2*f*y(i))) > EPS) return
    m2 = nint(2*f*y(i))
    if(mod(abs(m2),2) /= 1) return
  enddo

  norder = nn
  m2 = 2**(nn-1)
  if(ibrav == 2) then
    npts = m2*(2*m2 + 1)*(m2 + 1) / 3
  elseif(ibrav == 3) then
    npts = m2*(m2 + 1)*(m2 + 2) / 3
  elseif(nn == 1) then
    npts = 1
  else
    npts = 4
  endif

  return

end subroutine cpwin_kmesh_chadi_cohen
