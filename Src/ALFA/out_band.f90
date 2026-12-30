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

!>  This subroutine calculates the band structure along a path
!>  It uses a full diagonalization in the plane-wave basis,
!>  or a diagonalization in the atomic orbital basis.
!>  Files band.agr, band_so.agr, band.gp and band_so.gp,
!>  (band_ao* or band_aojc* for the atomic orbitals)
!>  for later ploting with gnuplot and xmgrace are written
!>  Circuit for band structure is defined in BAND_LINES.DAT
!>
!>  \author       Jose Luis Martins
!>  \version      5.14
!>  \date         8 may 2004, 30 December 2026.
!>  \copyright    GNU Public License v2

  subroutine out_band(diag_type, title, subtitle,                        &
      emax, flgdal, flgpsd, epspsi, icmax, ztot, efermi,                 &
      adot, ntype, natom, rat,                                           &
      ng, kgv, phase, conj,                                              &
      ns, inds, kmax, indv, ek,                                          &
      sfact, icmplx,                                                     &
      veff, lgks, vtau,                                                  &
      nqnl, delqnl, vkb, nkb,                                            &
      latorb, n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,         &
      mxdtyp, mxdatm, mxdgve, mxdnst, mxdlqp, mxdcub, mxdlao, mxdset)

! version 4.42. 8 may 2004. jlm
! modified 11 february 2008 (read from file). JLM
! modified September 5, 2012 (f90, circuit). jlm
! modified October 18, 2013 (band index permutations). jlm
! modified January 8, 2013 (new interface). jlm
! modified, dimensions vkb, March 31, 2014. jlm
! modified (title,subtitle) xmgrace plot. 4 August 2012. JLM
! modified 4.7X November 2015. JLM
! modified 7 November 2018. Bug, use ljump in match state. JLM
! modified 1 August 2019. Reduce memory use, documentation. JLM
! modified February 2020, out_band_match, lkpg. JLM
! modified, ifail, 18 February 2020. JLM
! Modified h_kb_dia_all, 7 June 2020. JLM
! Modified, vmax, vmin, 27 November 2020. JLM
! Modified, efermi, 29 November 2021. JLM
! Modified, iguess, indentation, 11 November 2023. JLM
! Modified, ztot in out_band_circuit_size. 26 July 2024. JLM
! Modified, rk in out_band_eref, 13 August 2025. JLM
! Increase dimension of label. 17 September 2025. JLM
! Modified size_kmscr. 24 September 2026. JLM+claude
! Generalized Kohn-Sham meta-GGA, lgks and vtau arguments, vtau in the fft mesh. 7 October 2026. JLM+claude
! pot_local with name of the quantity (printing). 12 October 2026. JLM+claude
! esmear = 0 in h_kb_dia_all (no kinetic energy smearing in post-processing). 15 October 2026. JLM+claude
! Several atomic basis sets, n_bsets, jbset, mxdset. 16 October 2026. JLM+claude WARNING NEW API
! diag_type, diagonalization in atomic orbitals. 20 October 2026. JLM+claude WARNING NEW API
! nkb, vkb with 2*(LMAX+1) projector channels (0:2*LMAX+1, second projector of l in l+LMAX+1). 20 December 2026. claude
! Spin-orbit perturbation, then Jacobi-Ritz iterations in the full basis to an estimated error epspsi. 30 December 2026. JLM+claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)
  integer, parameter          :: LMAX = 3                                !  hard coded max ang. mom.


! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of number of atoms of a given type
  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
  integer, intent(in)                ::  mxdnst                          !<  array dimension for g-space stars
  integer, intent(in)                ::  mxdlqp                          !<  array dimension for local potential
  integer, intent(in)                ::  mxdcub                          !<  array dimension for 3-index g-space
  integer, intent(in)                ::  mxdlao                          !<  array dimension of orbital per atom type
  integer, intent(in)                ::  mxdset                          !<  array dimension for number of atomic basis sets

  character(len=4), intent(in)       ::  diag_type                       !<  diagonalization, 'pw  ' plane-waves, 'ao  ' atomic orbitals, 'aojc' atomic orbitals and single iteration Jacobi correction

  character(len=50), intent(in)      ::  title                           !<  title for plots
  character(len=140), intent(in)     ::  subtitle                        !<  subtitle for plots

  real(REAL64), intent(in)           ::  emax                            !<  largest kinetic energy included in hamiltonian diagonal. (hartree).
  character(len=4), intent(in)       ::  flgdal                          !<  dual approximation if equal to 'DUAL'
  character(len=6), intent(in)       ::  flgpsd                          !<  type of pseudopotential
  real(REAL64), intent(in)           ::  epspsi                          !<  requested precision of the eigenvectors
  integer, intent(in)                ::  icmax                           !<  maximum number of iterations for diagonalization
  real(REAL64), intent(in)           ::  ztot                            !<  total charge density (electrons/cell)
  real(REAL64), intent(in)           ::  efermi                          !<  eigenvalue of highest occupied state (T=0) or fermi energy (T/=0), Hartree

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  k-th component (in lattice coordinates) of the position of the n-th atom of type i

  integer, intent(in)                ::  ng                              !<  total number of g-vectors with length less than gmax
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  i-th component (reciprocal lattice coordinates) of the n-th g-vector ordered by stars of increasing length
  complex(REAL64), intent(in)        ::  phase(mxdgve)                   !<  phase factor of G-vector n
  real(REAL64), intent(in)           ::  conj(mxdgve)                    !<  is -1 if one must take the complex conjugate of x*phase

  integer, intent(in)                ::  ns                              !<  number os stars with length less than gmax
  integer, intent(in)                ::  inds(mxdgve)                    !<  star to which g-vector n belongs
  integer, intent(in)                ::  kmax(3)                         !<  max value of |kgv(i,n)|
  integer, intent(in)                ::  indv(mxdcub)                    !<  kgv(i,indv(jadd)) is the g-vector associated with jadd. jadd is defined by the g-vector components and kmax
  real(REAL64), intent(in)           ::  ek(mxdnst)                      !<  kinetic energy (hartree) of g-vectors in star j

  complex(REAL64), intent(in)        ::  sfact(mxdtyp,mxdnst)            !<  structure factor
  integer, intent(in)                ::  icmplx                          !<  indicates if the structure factor is complex

  complex(REAL64), intent(in)        ::  veff(mxdnst)                    !<  ionic potential (local+Hartree+XC) for the prototype g-vector in star j
  logical, intent(in)                ::  lgks                            !<  generalized Kohn-Sham meta-GGA (vtau term)
  complex(REAL64), intent(in)        ::  vtau(mxdnst)                    !<  d (rho eps_xc) / d tau for the prototype g-vector in star j (only used if lgks)

  integer, intent(in)                ::  nqnl(mxdtyp)                    !<  number of points for the non-local pseudopotential interpolation
  real(REAL64), intent(in)           ::  delqnl(mxdtyp)                  !<  step used in the interpolation
  real(REAL64), intent(in)           ::  vkb(-2:mxdlqp,0:2*LMAX+1,-1:1,mxdtyp)  !<  (1/q**l) * KB nonlocal pseudo. for atom k, ang. mom. l. (not normalized to vcell, hartree)
  integer, intent(in)                ::  nkb(0:2*LMAX+1,-1:1,mxdtyp)     !<  KB pseudo.  normalization for atom k, ang. mom. l

  logical, intent(in)                ::  latorb                          !<  indicates if all atoms have information about atomic orbitals
  integer, intent(in)                ::  n_bsets(mxdtyp)                 !<  number of basis sets for atom k
  integer, intent(in)                ::  jbset(mxdtyp)                   !<  basis set chosen for atom k
  integer, intent(in)                ::  norbat(mxdset,mxdtyp)           !<  number of atomic orbitals for basis set nb and atom k
  integer, intent(in)                ::  nqwf(mxdtyp)                    !<  number of points for wavefunction interpolation for atom k
  real(REAL64), intent(in)           ::  delqwf(mxdtyp)                  !<  step used in the wavefunction interpolation for atom k
  real(REAL64), intent(in)           ::  wvfao(-2:mxdlqp,mxdlao,mxdset,mxdtyp)  !<  wavefunction for atom k, basis nb, ang. mom. l
  integer, intent(in)                ::  lorb(mxdlao,mxdset,mxdtyp)      !<  angular momentum of orbital n of basis nb of atom k

! allocatable arrays for Brillouin zone path

  integer                            ::  nlines                          !  number of lines in reciprocal space
  integer, allocatable               ::  nkstep(:)                       !  number of steps in line
  logical, allocatable               ::  ljump(:)                        !  indicates if the new line contains a jump from the preceeding
  integer                            ::  nvert                           !  number of vertical lines in plot
  real(REAL64), allocatable          ::  xcvert(:)                       !  x coordinate of vertical line
  real(REAL64), allocatable          ::  xk(:)                           !  x coordinate of k-point in plot
  real(REAL64), allocatable          ::  rk(:,:)                         !  x coordinate of k-point in plot
  real(REAL64), allocatable          ::  e_of_k(:,:)                     !  band energies of k-point in plot
  real(REAL64), allocatable          ::  e_of_k_so(:,:)                  !  spin-orbit band energies of k-point in plot
  character(len=10), allocatable     ::  label(:)                        !  label of symmetry k-points
  real(REAL64), allocatable          ::  xklab(:)                        !  x coordinate of label

! allocatable arrays with larger scope

  real(REAL64), allocatable          ::  ei(:)                           !  eigenvalue no. i. (hartree)
  real(REAL64), allocatable          ::  ei_so(:)                        !  spin-orbit eigenvalue (hartree)
  real(REAL64), allocatable          ::  hdiag(:)                        !  hamiltonian diagonal
  integer, allocatable               ::  isort(:)                        !  g-vector associated with row/column i of hamiltonian
  integer, allocatable               ::  isort_so(:)                     !  g-vector associated with row/column i of spin-orbit hamiltonian
  real(REAL64), allocatable          ::  qmod(:)                         !  length of k+g-vector of row/column i
  real(REAL64), allocatable          ::  ekpg(:)                         !  kinetic energy (hartree) of k+g-vector of row/column i
  complex(REAL64), allocatable       ::  psi(:,:)                        !  |psi> component j of eigenvector i (guess on input)
  complex(REAL64), allocatable       ::  hpsi(:,:)                       !  H | psi>
  real(REAL64), allocatable          ::  ekpsi(:)                        !  kinetic energy of eigenvector i. (hartree)
  real(REAL64), allocatable          ::  vscr(:)                         !  screened potential in the fft real space mesh
  real(REAL64), allocatable          ::  vtaumsh(:)                      !  vtau in the fft real space mesh (only used if lgks)
  complex(REAL64), allocatable       ::  psi_so(:,:)                     !  component j of eigenvector i (guess on input)
  real(REAL64), allocatable          ::  ekpsi_so(:)                     !  kinetic energy of eigenvector i. (hartree)
  complex(REAL64), allocatable       ::  hpsi_so(:,:)                    !  H | psi_so>
  real(REAL64), allocatable          ::  vscr_sp(:,:)                    !  vscr with spin components (only the first)
  real(REAL64), allocatable          ::  vtau_sp(:,:)                    !  vtaumsh with spin components (only the first)
  complex(REAL64), allocatable       ::  anlsp(:,:)                      !  KB projectors in spin representation
  real(REAL64), allocatable          ::  xnlkbsp(:)                      !  KB normalization

! local variables

  integer           ::  mxdscr         !  array dimension for screening potential

  integer           ::  iguess         !  guess eigenvectors are available
  integer           ::  ifail          !  if ifail=0 the ditsp_c16 was successfull. Otherwise ifail indicates the number of correct digits.

  integer           ::  mxddim         !  array dimension for the hamiltonian
  integer           ::  mxdbnd         !  array dimension for the number of bands
  integer           ::  mxdwrk         !  array dimension for fft transform workspace

  integer           ::  mtxd           !  dimension of the hamiltonian
  integer           ::  neig           !  number of eigenvectors required (maybe modified on output)
  real(REAL64)      ::  rkpt(3)        !  j-th component in lattice coordinates of the k-point
  integer           ::  kmscr(7)       !  max value of kgv(i,n) used for the potential fft mesh
  integer           ::  idshift        !  shift of the fft mesh, used /= 0 only in highly banked memory.

  real(REAL64)      ::  vmax, vmin     !  maximum and minimum values of vscr
  real(REAL64)      ::  vtmax, vtmin                                     !  maximum and minimum values of vtau

  real(REAL64)      ::  eref           !  reference energy for plot
  integer           ::  nocc           !  number of occupied states (different color) or recycled
  integer           ::  nstyle         !  choice of plot style

  integer           ::  irk,nrka
  integer           ::  iotape
  character(len=5)  ::  labelk
  integer           ::  ipr,nrk2,nd
  integer           ::  nsfft(3)

  integer           ::  nextline       !  indicates next line on band circuit
  integer           ::  nl             !  keeps track of next lines

  integer           ::  norbtot        !  number of atomic orbitals in the unit cell
  character(len=9)  ::  froot          !  root of the file names

  integer           ::  nanl, nanlso, nanlsp                             !  number of KB projectors
  integer           ::  mxdasp         !  array dimension of the number of projectors with spin-orbit
  logical           ::  lnewanl        !  anlsp has been recalculated (not used in default implementation)
  logical           ::  lhpsiso        !  hpsi_so is H |psi_so> (after the first Ritz iteration)
  integer           ::  nout           !  number of eigenvectors from diag_jacobi_ritz_spin_c16, negative if error
  integer           ::  nritz          !  number of Ritz iterations for spin-orbit
  integer           ::  nchk           !  number of spin-orbit states converged to epspsi
  real(REAL64)      ::  xmax           !  largest estimated error of the lowest nchk spin-orbit eigenvalues

! constants

  real(REAL64), parameter     :: ZERO = 0.0_REAL64

  integer, parameter       :: NRITZMAX = 100                          !  maximum number of Ritz iterations for spin-orbit
  integer, parameter       :: NJAC = 3                                !  Jacobi iterations in each Ritz iteration
  integer, parameter       :: NBUF = 3                                !  top bands not in the convergence test (buffer)

  real(REAL64), parameter  :: XSC = 1.000_REAL64                     !  criteria for reduced vector size
!  real(REAL64), parameter  :: XSC = 0.99_REAL64                     !  Use this value or even smaller if you have problems with memory

! counters

  integer    ::  j, jr


  if(diag_type /= 'pw  ' .and. .not. latorb) then
    write(6,*)
    write(6,*) '  The pseudopotential files do not have atomic orbitals'
    write(6,*) '  No band structure calculated'
    write(6,*)

    return

  endif

  froot = 'band'
  if(diag_type == 'ao  ') froot = 'band_ao'
  if(diag_type == 'aojc') froot = 'band_aojc'

! calculates local potential in fft mesh


  idshift = 0
  call size_kmscr(kmax, flgdal, 2, idshift, kmscr)

  call size_fft(kmscr, nsfft, mxdscr, mxdwrk)

  allocate(vscr(mxdscr))
  allocate(vtaumsh(mxdscr))
  vtaumsh(:) = ZERO

  ipr = 1

  call pot_local(ipr, 'local potential',                                 &
      vscr, vmax, vmin, veff, kmscr, kmax,                               &
      ng, kgv, phase, conj, ns, inds,                                    &
      mxdscr, mxdgve, mxdnst)

! vtau in the fft mesh (generalized Kohn-Sham meta-GGA)

  if(lgks) then
    call pot_local(ipr, 'KE density potential',                          &
        vtaumsh, vtmax, vtmin, vtau, kmscr, kmax,                        &
        ng, kgv, phase, conj, ns, inds,                                  &
        mxdscr, mxdgve, mxdnst)
  endif


  iotape = 13
  call out_band_circuit_size('BAND_LINES.DAT', iotape, 1, adot, ztot,    &
                   neig, nrk2, nlines, nvert)

  allocate(xk(nrk2))
  allocate(rk(3,nrk2))
  allocate(xcvert(nvert))
  allocate(ljump(nlines))
  allocate(nkstep(nlines))
  allocate(label(nvert+nlines))
  allocate(xklab(nvert+nlines))

  call out_band_get_circuit('BAND_LINES.DAT', iotape, 1, adot,           &
                   xk, rk, xcvert, ljump, nkstep, label, xklab,          &
                   neig, nrk2, nlines, nvert)

! with atomic orbitals the number of bands is at most the number of orbitals

  if(diag_type /= 'pw  ') then
    call size_nbaslcao(ntype, natom, n_bsets, jbset, norbat, lorb,       &
        norbtot, mxdtyp, mxdlao, mxdset)
    if(neig > norbtot) then
      neig = norbtot
      write(6,*)
      write(6,'("   Not enough atomic orbitals, the number of bands ",   &
          &     "is reduced to ",i5)') neig
      write(6,*)
    endif
  endif

  allocate(e_of_k(neig,nrk2))
  allocate(e_of_k_so(2*neig,nrk2))

! finds mxddim, mxdbnd

  mxdbnd = neig

  mxddim = 1
  do irk=1,nrk2

!   loop over k-points

    do j=1,3
      rkpt(j) = rk(j,irk)
    enddo

    call size_mtxd(emax, rkpt, adot, ng, kgv, nd)

    if(nd > mxddim) mxddim = nd

  enddo

! allocates arrays

  allocate(ei(mxdbnd))
  allocate(ei_so(2*mxdbnd))
  allocate(hdiag(mxddim))
  allocate(isort(mxddim))
  allocate(qmod(mxddim))
  allocate(ekpg(mxddim))
  allocate(psi(mxddim,mxdbnd))
  allocate(hpsi(mxddim,mxdbnd))
  allocate(ekpsi(mxdbnd))

  allocate(isort_so(2*mxddim))
  allocate(psi_so(2*mxddim,2*mxdbnd))
  allocate(ekpsi_so(2*mxdbnd))

  allocate(hpsi_so(2*mxddim,2*mxdbnd))
  allocate(vscr_sp(mxdscr,1))
  allocate(vtau_sp(mxdscr,1))
  vscr_sp(:,1) = vscr(:)
  vtau_sp(:,1) = vtaumsh(:)



  iguess = 0
  nextline = 1
  nl = 1

  do irk=1,nrk2

!   loop over k-points

    do j=1,3
      rkpt(j) = rk(j,irk)
    enddo

    write(6,*)
    write(6,'("  Working on k-point ",i7,"  out of ", i7)') irk,nrk2
    write(6,*)

    nocc = neig

    call h_kb_dia_all(diag_type, emax, ZERO, rkpt, neig, nocc,           &
        flgpsd, ipr, ifail, icmax, iguess, epspsi,                       &
        ng, kgv, phase, conj, ns, inds, kmax, indv, ek,                  &
        sfact, veff, icmplx,                                             &
        nqnl, delqnl, vkb, nkb,                                          &
        ntype, natom, rat, adot,                                         &
        mtxd, hdiag, isort, qmod, ekpg, .FALSE.,                         &
        psi, hpsi, ei,                                                   &
        vscr, kmscr,                                                     &
        lgks, vtau, vtaumsh,                                             &
        latorb, n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,       &
        mxdtyp, mxdatm, mxdgve, mxdnst, mxdcub, mxdlqp, mxddim,          &
        mxdbnd, mxdscr, mxdlao, mxdset)


    call kinetic_energy(neig, mtxd, ekpg, psi, ekpsi,                    &
        mxddim, mxdbnd)

    ipr = 1
    nrka = -1
    call print_eig(ipr, irk, labelk, nrka, rkpt,                         &
        mtxd, icmplx, neig, psi,                                         &
        adot, ei, ekpsi, isort, kgv,                                     &
        mxddim, mxdbnd, mxdgve)


    call spin_orbit_perturb(rkpt, mtxd, isort,                           &
        neig, psi, ei, ei_so, psi_so, .TRUE.,                            &
        ng, kgv,                                                         &
        nqnl, delqnl, vkb, nkb,                                          &
        ntype, natom, rat, adot,                                         &
        mxdtyp, mxdatm, mxdlqp, mxddim, mxdbnd, mxdgve)

!   Jacobi-Ritz iterations of the 2*neig spin-orbit states in the full basis (perturbation
!   in the neig scalar relativistic bands is not converged for heavy atoms), until the
!   estimated error of the eigenvalues of the lowest 2*(neig-NBUF) states is below epspsi
!   (diag_jacobi_error_spin_c16).  The top NBUF bands are a buffer, not tested: they
!   converge slowly where band neig is close to band neig+1.

    call size_proj_nl_kb(ntype, natom, nkb, nanl, nanlso, nanlsp,        &
        mxdtyp)

    mxdasp = nanlsp
    allocate(anlsp(2*mxddim,mxdasp))
    allocate(xnlkbsp(mxdasp))

    call proj_nl_kb_so_c16(rkpt, mtxd, isort,                            &
        nanlsp,                                                          &
        ng, kgv,                                                         &
        nqnl, delqnl, vkb, nkb,                                          &
        ntype, natom, rat, adot,                                         &
        anlsp, xnlkbsp,                                                  &
        mxdtyp, mxdatm, mxdlqp, mxddim, mxdasp, mxdgve)

    nchk = 2*(neig - NBUF)
    if(nchk < 2) nchk = 2*neig

    lnewanl = .TRUE.
    lhpsiso = .FALSE.
    nritz = 0
    xmax = ZERO

    do jr = 1,NRITZMAX

      call diag_jacobi_ritz_spin_c16(mtxd, 2*neig, ei_so,                &
          psi_so, hpsi_so, lhpsiso, nout,                                &
          NJAC, 1, epspsi,                                               &
          ng, kgv,                                                       &
          ekpg, isort, vscr_sp, kmscr, 1,                                &
          lgks, vtau_sp, rkpt, adot,                                     &
          anlsp, xnlkbsp, nanlsp, lnewanl,                               &
          mxddim, 2*mxdbnd, mxdasp, mxdgve, mxdscr, 1)

      if(nout < 0) then
        write(6,*)
        write(6,*) '  WARNING: diagonalization failed in the spin-orbit iterations'

        exit

      endif

      lhpsiso = .TRUE.
      nritz = jr

      call diag_jacobi_error_spin_c16(xmax, nchk, mtxd, psi_so, hpsi_so, &
          ekpg, mxddim, 2*mxdbnd)

      if(xmax < epspsi) exit

    enddo

    deallocate(anlsp)
    deallocate(xnlkbsp)

    write(6,*)
    write(6,'("  spin-orbit: ",i4," Ritz iterations, estimated error ",  &
        &     e10.2," (epspsi = ",e10.2,", lowest ",i4,                  &
        &     " states)")') nritz, xmax, epspsi, nchk
    if(xmax >= epspsi) then
      write(6,*) '  WARNING: spin-orbit eigenvalues not converged'
    endif

    ipr = 1
    nrka = -1

    if(ipr == 2) then
      call kinetic_energy_so(neig, mtxd, ekpg, psi_so, ekpsi_so,         &
          mxddim, mxdbnd)
    endif

    call print_eig_so(ipr, irk, labelk, nrka, rkpt,                      &
        mtxd, neig, psi_so,                                              &
        adot, ei_so, ekpsi_so, isort, kgv,                               &
        mxddim, mxdbnd, mxdgve)



    call out_band_match(irk, nlines, ljump, nkstep,                      &
         neig, icmplx, XSC,                                              &
         mtxd, psi, isort, psi_so, ei, ei_so,                            &
         e_of_k, e_of_k_so, nrk2,                                        &
         mxddim, mxdbnd)

  enddo

! writes the output files for xmgrace and gnuplot

  iotape = 15
  nstyle = 2

  call out_band_eref(neig, nrk2, rk, ztot, efermi, 2, 1, e_of_k, eref, nocc)

  call out_band_gnuplot(trim(froot)//'.gp', iotape,                      &
         neig, nrk2, xk, e_of_k, eref,                                   &
         nvert, xcvert, nlines, ljump, nkstep, label, xklab)

  call out_band_xmgrace(trim(froot)//'.agr', iotape,                     &
         title, subtitle, nstyle,                                        &
         neig, nrk2, xk, e_of_k, eref, nocc,                             &
         nvert, xcvert, nlines, ljump, nkstep, label, xklab)

  call out_band_eref(neig, nrk2, rk, ztot, efermi, 1, 1, e_of_k_so, eref, nocc)

  call out_band_gnuplot(trim(froot)//'_so.gp', iotape,                   &
       2*neig, nrk2, xk, e_of_k_so, eref,                                &
       nvert, xcvert, nlines, ljump, nkstep, label, xklab)

  call out_band_xmgrace(trim(froot)//'_so.agr', iotape,                  &
       title, subtitle, nstyle,                                          &
       2*neig, nrk2, xk, e_of_k_so, eref, nocc,                          &
       nvert, xcvert, nlines, ljump, nkstep, label, xklab)


  deallocate(nkstep)
  deallocate(ljump)

  deallocate(xcvert)
  deallocate(xk)
  deallocate(rk)
  deallocate(e_of_k)
  deallocate(label)
  deallocate(xklab)

  deallocate(vscr)
  deallocate(vtaumsh)

  deallocate(ei)
  deallocate(hdiag)
  deallocate(isort)
  deallocate(qmod)
  deallocate(ekpg)
  deallocate(psi)
  deallocate(ekpsi)

  deallocate(psi_so)
  deallocate(ekpsi_so)

  deallocate(hpsi_so)
  deallocate(vscr_sp)
  deallocate(vtau_sp)

  return

end subroutine out_band
