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

!>  Calculates the effective mass for a given k-vector
!>  and direction (effective mass tensor for non-degenerate levels)
!>  using a Berry topological tools.
!>
!>  \author       Jose Luis Martins
!>  \version      5.14
!>  \date         9 November 2023. 20 December 2026.
!>  \copyright    GNU Public License v2

subroutine out_mass_berry(ioreplay,                                      &
    emax, flgdal, flgpsd, iguess, epspsi, icmax, ztot,                   &
    adot, ntype, natom, rat,                                             &
    ng, kgv, phase, conj,                                                &
    ns, inds, kmax, indv, ek,                                            &
    sfact, icmplx,                                                       &
    veff, lgks, vtau,                                                    &
    nqnl, delqnl, vkb, nkb,                                              &
    latorb, n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,           &
    mxdtyp, mxdatm, mxdgve, mxdnst, mxdlqp, mxdcub, mxdlao, mxdset)

! Written 9 November 2023. JLM
! Modified, API berry_effective_mass. March 5 2024. JLM
! Modified, dimensions (t)bcurv, (t)qmetric. 4 April 2024. JLM
! Complex tensors. 11 April 2024. JLM
! Print k-point in cpw_pp_get_k_vector, 24 September 2025. JLM
! Modified size_kmscr. 24 September 2026. JLM+claude
! Constants updated to CODATA 2022 (HARTREE). 3 October 2026. JLM+claude
! Generalized Kohn-Sham meta-GGA, lgks and vtau arguments, vtau in the fft mesh. 7 October 2026. JLM+claude
! Generalized Kohn-Sham meta-GGA, vtau in berry_derivative(_spin) and spin-orbit hamiltonians. 8 October 2026. JLM+claude
! vtau_sp (as vscr_sp) passed to the spin-orbit routines. 12 October 2026. JLM+claude
! pot_local with name of the quantity (printing). 12 October 2026. JLM+claude
! esmear = 0 in h_kb_dia_all (no kinetic energy smearing in post-processing). 15 October 2026. JLM+claude
! Several atomic basis sets, n_bsets, jbset, mxdset. 16 October 2026. JLM+claude WARNING NEW API
! 1 + vtau positive definite with spin components (xc_vtau_spin_min). 15 December 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer
! nkb, vkb with 2*(LMAX+1) projector channels (0:2*LMAX+1, second projector of l in l+LMAX+1). 20 December 2026. claude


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

  integer, intent(in)                ::  ioreplay                        !<  tape number for reproducing calculations

  real(REAL64), intent(in)           ::  emax                            !<  largest kinetic energy included in hamiltonian diagonal. (hartree).
  character(len=4), intent(in)       ::  flgdal                          !<  dual approximation if equal to 'DUAL'
  character(len=6), intent(in)       ::  flgpsd                          !<  type of pseudopotential
  integer, intent(in)                ::  iguess                          !<  if guess eigenvectors are available, iguess = 1, otherwise iguess = 0
  real(REAL64), intent(in)           ::  epspsi                          !<  requested precision of the eigenvectors
  integer, intent(in)                ::  icmax                           !<  maximum number of iterations for diagonalization
  real(REAL64)                       ::  ztot                            !<  total charge density (electrons/cell)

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
  real(REAL64), intent(in)           ::  vkb(-2:mxdlqp,0:2*LMAX+1,-1:1,mxdtyp)  !<  (1/q**l) * KB nonlocal pseudo. for atom k, ang. mom. l. normalized to vcell, hartree
  integer, intent(in)                ::  nkb(0:2*LMAX+1,-1:1,mxdtyp)     !<  KB pseudo.  normalization for atom k, ang. mom. l

  logical, intent(in)                ::  latorb                          !<  indicates if all atoms have information about atomic orbitals
  integer, intent(in)                ::  n_bsets(mxdtyp)                 !<  number of basis sets for atom k
  integer, intent(in)                ::  jbset(mxdtyp)                   !<  basis set chosen for atom k
  integer, intent(in)                ::  norbat(mxdset,mxdtyp)           !<  number of atomic orbitals for basis set nb and atom k
  integer, intent(in)                ::  nqwf(mxdtyp)                    !<  number of points for wavefunction interpolation for atom k
  real(REAL64), intent(in)           ::  delqwf(mxdtyp)                  !<  step used in the wavefunction interpolation for atom k
  real(REAL64), intent(in)           ::  wvfao(-2:mxdlqp,mxdlao,mxdset,mxdtyp)  !<  wavefunction for atom k, basis nb, ang. mom. l
  integer, intent(in)                ::  lorb(mxdlao,mxdset,mxdtyp)      !<  angular momentum of orbital n of basis nb of atom k

! allocatable arrays with larger scope

  real(REAL64), allocatable          ::  ei(:)                           !  eigenvalue no. i. (hartree)
  real(REAL64), allocatable          ::  hdiag(:)                        !  hamiltonian diagonal
  integer, allocatable               ::  isort(:)                        !  g-vector associated with row/column i of hamiltonian
  real(REAL64), allocatable          ::  qmod(:)                         !  length of k+g-vector of row/column i
  real(REAL64), allocatable          ::  ekpg(:)                         !  kinetic energy (hartree) of k+g-vector of row/column i
  complex(REAL64), allocatable       ::  psi(:,:)                        !  component j of eigenvector i
  complex(REAL64), allocatable       ::  hpsi(:,:)                       !  H | psi>

  real(REAL64), allocatable          ::  vscr(:)                         !  screened potential in the fft real space mesh
  real(REAL64), allocatable          ::  vtaumsh(:)                      !  vtau in the fft real space mesh (only used if lgks)

  integer, allocatable               ::  levdeg(:)                       !  degeneracy of energy level
  integer, allocatable               ::  leveigs(:,:)                    !  states belonging to level

  real(REAL64), allocatable          ::  deidxk(:)                       !  derivative of energy
  real(REAL64), allocatable          ::  d2eidxk2(:)                     !  second derivative of energy

  complex(REAL64), allocatable       ::  dhdkpsi(:,:,:)                  !  d H d k | psi>
  complex(REAL64), allocatable       ::  dpsidk(:,:,:)                   !  d |psi> / d k
  complex(REAL64), allocatable       ::  psidhdkpsi(:,:,:,:)             !  <psi_n| d H / d k |psi_m> for each energy level (lattice coordinates)

  complex(REAL64), allocatable       ::  tmass(:,:,:,:,:)                !  Tensor of the inverse effective mass (lattice coordinates)

  complex(REAL64), allocatable       ::  tfqg(:,:,:,:,:)                 !<  Tensor F quantum geomtric, curvature and metric, (lattice coordinates)
  complex(REAL64), allocatable       ::  tgammamf(:,:,:,:,:)             !<  Tensor Gamma-F, orbital magnetization and contribution to effective mass (lattice coordinates)
  complex(REAL64), allocatable       ::  td2hdk2(:,:,:,:,:)              !<  <psi| d^2 H / d k^2 |psi> (lattice coordinates)

  real(REAL64), allocatable          ::  ei_pert(:)                      !  eigenvalue no. i. (hartree) spin-orbit perturbation
  real(REAL64), allocatable          ::  ei_sp(:)                        !  eigenvalue no. i. (hartree)

  complex(REAL64), allocatable       ::  psi_sp(:,:)                     !  component j of eigenvector i
  complex(REAL64), allocatable       ::  hpsi_sp(:,:)                    !  H | psi>

  real(REAL64), allocatable          ::  vscr_sp(:,:)
  real(REAL64), allocatable          ::  vtau_sp(:,:)                    !  vtau with spin components, as vscr_sp (only used if lgks)

  real(REAL64), allocatable          ::  xpoint(:,:)

  complex(REAL64), allocatable       ::  hamk_so(:,:)                    !  hamiltonian matrix with spin-orbit
  real(REAL64), allocatable          ::  eiall_so(:)                     !  energies
  complex(REAL64), allocatable       ::  vecall_so(:,:)                  !  wave-functions

! local variables

  integer           ::  mxdscr                                           !  array dimension for screening potential
  integer           ::  mxdlev                                           !  array dimension for number of levels
  integer           ::  mxddeg                                           !  array dimension for number of levels

  integer           ::  ifail                                            !  if ifail=0 the ditsp_c16 was successfull. Otherwise ifail indicates the number of correct digits.

  integer           ::  mxddim                                           !  array dimension for the hamiltonian
  integer           ::  mxdbnd                                           !  array dimension for the number of bands
  integer           ::  mxdwrk                                           !  array dimension for fft transform workspace

  integer           ::  mtxd                                             !  dimension of the hamiltonian
  integer           ::  neig                                             !  number of eigenvectors
  integer           ::  kmscr(7)                                         !  max value of kgv(i,n) used for the potential fft mesh
  integer           ::  idshift                                          !  shift of the fft mesh, used /= 0 only in highly banked memory.

  real(REAL64)      ::  vmax, vmin                                       !  maximum and minimum values of vscr
  real(REAL64)      ::  vtmax, vtmin                                     !  maximum and minimum values of vtau
  real(REAL64)      ::  vtsmin                                           !  minimum of the smallest eigenvalue of vtau with spin

  integer           ::  ipr
  integer           ::  nsfft(3)
  real(REAL64)      ::  rkcar(3)

  real(REAL64)      ::  rkpt(3)
  character(len=20) ::  typeofk

  real(REAL64)      ::  xk(3)
  real(REAL64)      ::  xrk

  character(len=1)  ::  yesno_dir, yesno_so, yesno

  real(REAL64)      ::  bdot(3,3), vcell
  real(REAL64)      ::  avec(3,3), bvec(3,3)

  integer           ::  nlevel              !  number of energy levels (not counting degeneracies)
  integer           ::  maxdeg              !  maximum number of degeneracies

  integer           ::  neigin              !  initial value of neig
  integer           ::  nocc

  integer           ::  nsp, mxdnsp
  integer           ::  njac, nritz

  integer           ::  nlin, npoint
  integer           ::  itape
  integer           ::  jband

  character(len=16) ::  filename

  integer           ::  imethod, imethod2
  integer           ::  info

! constants

  real(REAL64), parameter     ::  ZERO = 0.0_REAL64 , UM = 1.0_REAL64

  real(REAL64), parameter     ::  EPS = 1.0E-14_REAL64
  real(REAL64), parameter     ::  TOL = 1.0E-8_REAL64
  real(REAL64), parameter     ::  HARTREE = 27.211386246_REAL64

! counters

  integer    ::  i, j, k, n
  integer    ::  nl, nk, mk


! hard coded values

  njac = 1
  nritz = 120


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


  write(6,*)
  write(6,'(" enter number of bands (greater than ~",i4,")")') nint(ztot/2)
  read(5,*) neig
  write(ioreplay,*) neig,'   initial desired number of bands'

! allow for degeneracies

  neigin = neig+5
  mxdbnd = neigin+1

! gets the k-point

  call adot_to_bdot(adot,vcell,bdot)

  typeofk = 'reference k-point'

  call cpw_pp_get_k_vector(rkpt, rkcar, adot, typeofk, ioreplay)


  call size_mtxd(emax, rkpt, adot, ng, kgv, mxddim)

  mxddim = mxddim + 30

! finds mxddim, mxdbnd

! allocates arrays

  allocate(ei(mxdbnd))
  allocate(hdiag(mxddim))
  allocate(isort(mxddim))
  allocate(qmod(mxddim))
  allocate(ekpg(mxddim))
  allocate(psi(mxddim,mxdbnd))
  allocate(hpsi(mxddim,mxdbnd))

  nocc = neigin

  ipr = 1

  call h_kb_dia_all('pw  ', emax, ZERO, rkpt, neigin, nocc,              &
      flgpsd, ipr, ifail, icmax, iguess, epspsi,                         &
      ng, kgv, phase, conj, ns, inds, kmax, indv, ek,                    &
      sfact, veff, icmplx,                                               &
      nqnl, delqnl, vkb, nkb,                                            &
      ntype, natom, rat, adot,                                           &
      mtxd, hdiag, isort, qmod, ekpg, .FALSE.,                           &
      psi, hpsi, ei,                                                     &
      vscr, kmscr,                                                       &
      lgks, vtau, vtaumsh,                                               &
      latorb, n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,         &
      mxdtyp, mxdatm, mxdgve, mxdnst, mxdcub, mxdlqp, mxddim,            &
      mxdbnd, mxdscr, mxdlao, mxdset)

! energy levels.  first finds dimensions. recalculates neig according to degeneracies.

  write(6,*)
  write(6,*) '   Do you wan the results with spin-orbit (y/n)'
  write(6,*)

  read(5,*) yesno_so

  write(ioreplay,*) yesno_so,'   with spin-orbit'

  if(yesno_so == 'y' .or. yesno_so == 'Y') then


!   choose method for spin-orbitals

    write(6,*)
    write(6,*) '   How do you wanto to treat the reference wave-functions?'
    write(6,*)
    write(6,*) '   (1) Full diagonalization of the spin-orbit hamiltonian'
    write(6,*) '       Recommended if you can afford to diagonalize a matrix'
    write(6,'("       of size ",i6," by ",i6)') 2*mtxd,2*mtxd
    write(6,*) '   (2) Iterative diagonalization of the spin-orbit hamiltonian'
    write(6,*) '   (3) First order perturbation in spin-orbit'
    write(6,*)
    write(6,*) '   Enter your choice 1-3'
    write(6,*)

    read(5,*) imethod

    write(ioreplay,*) imethod,'   spin-orbit method'

    if(imethod < 1 .or. imethod > 3) then
      write(6,*)
      write(6,*) '   Wrong value, enter method again 1,2,3'
      write(6,*)

      read(5,*) imethod

      write(ioreplay,*) imethod2,'   spin-orbit method again'

      if(imethod < 1 .or. imethod > 3) then
        if(mtxd < 1000) then
          write(6,*) '   Wrong value again, using full diagonalization'
          imethod = 1
        else
          write(6,*) '   Wrong value again, using iterative diagonalization'
          imethod = 2
        endif
      endif

    endif


    allocate(ei_pert(2*mxdbnd))
    allocate(ei_sp(2*mxdbnd))
    allocate(psi_sp(2*mxddim,2*mxdbnd))
    allocate(hpsi_sp(2*mxddim,2*mxdbnd))

    nsp = 1
    mxdnsp = 1

    allocate(vscr_sp(mxdscr,mxdnsp))
    allocate(vtau_sp(mxdscr,mxdnsp))

    vscr_sp(:,1) = vscr(:)
    vtau_sp(:,:) = ZERO
    vtau_sp(:,1) = vtaumsh(:)

!   the kinetic operator with vtau must be positive definite

    if(lgks) then

      call xc_vtau_spin_min(vtau_sp, nsp, kmscr, vtsmin, mxdscr, mxdnsp)

      if(UM + vtsmin <= ZERO) then
        write(6,*)
        write(6,'("   STOPPED in out_mass_berry:  1 + vtau is not positive ",  &
           &      "definite, smallest eigenvalue of vtau = ",f14.6)') vtsmin
        write(6,*)

        stop 99

      endif

    endif

    if(imethod == 1) then

      allocate(hamk_so(2*mxddim,2*mxddim))
      allocate(eiall_so(2*mxddim))
      allocate(vecall_so(2*mxddim,2*mxddim))

      call hamilt_kb_alt_so(rkpt, mtxd, isort, qmod, ekpg,               &
           hamk_so,                                                      &
           ng, kgv, phase, conj, inds, kmax, indv,                       &
           veff, nqnl, delqnl, vkb, nkb,                                 &
           lgks, vtau, ek,                                               &
           ntype, natom, rat, adot,                                      &
           mxdtyp, mxdatm, mxdgve, mxdnst, mxdcub, mxdlqp, mxddim, 2*mxddim)

      call diag_c16(2*mtxd, hamk_so, eiall_so, vecall_so, 2*mxddim, info)

      if(info /= 0) then
        write(6,*)
        write(6,*) '   Stopped in out_mass_berry.  Failed diagonalization'
        write(6,*) '   info = ',info

        stop 10

      endif

      do n = 1,2*neig
        ei_sp(n) = eiall_so(n)
        psi_sp(:,n) = vecall_so(:,n)
      enddo

      deallocate(hamk_so)
      deallocate(eiall_so)
      deallocate(vecall_so)

    elseif(imethod == 2) then

      call diag_improve_psi_spin(rkpt, mtxd, neig, njac, nritz, TOL,     &
          ei, psi,                                                       &
          ei_pert, ei_sp, psi_sp, hpsi_sp,                               &
          ng, kgv,                                                       &
          ekpg, isort, vscr_sp, kmscr, nsp,                              &
          lgks, vtau_sp,                                                 &
          nqnl, delqnl, vkb, nkb,                                        &
          ntype, natom, rat, adot,                                       &
          mxdtyp, mxdatm, mxdlqp, mxddim, mxdbnd, mxdgve, mxdscr, mxdnsp)

    elseif(imethod == 3) then

      call spin_orbit_perturb(rkpt, mtxd, isort,                         &
          neig, psi, ei, ei_pert, psi_sp, .TRUE.,                        &
          ng, kgv,                                                       &
          nqnl, delqnl, vkb, nkb,                                        &
          ntype, natom, rat, adot,                                       &
          mxdtyp, mxdatm, mxdlqp, mxddim, mxdbnd, mxdgve)

      ei_sp(:) = ei_pert(:)

    else

      write(6,*) '   Stopped in out_mass_berry.  paranoid check!'

      stop 11

    endif

!   now finds degeneracies

    allocate(levdeg(1))
    allocate(leveigs(1,1))

    neig = 2*neig
    neigin = neig

    call berry_degeneracy(.TRUE., neigin, neig, ei_sp, TOL,              &
           nlevel, maxdeg, levdeg, leveigs,                              &
           2*mxdbnd, 1, 1)

    mxdlev = nlevel
    mxddeg = maxdeg

    deallocate(levdeg)
    deallocate(leveigs)

    allocate(levdeg(mxdlev))
    allocate(leveigs(mxdlev,mxddeg))

!   fills the information

    call berry_degeneracy(.FALSE., neigin, neig, ei_sp, TOL,             &
           nlevel, maxdeg, levdeg, leveigs,                              &
           2*mxdbnd, mxdlev, mxddeg)

    write(6,*)
    write(6,'("   The system has ",i5," levels")') nlevel
    do n = 1,nlevel
      write(6,*)
      write(6,'("  Level ",i5," has degeneracy ",i3)') n, levdeg(n)
      write(6,*)
      do j = 1,levdeg(n)
        write(6,'(f12.6)') ei_sp(leveigs(n,j))*HARTREE
      enddo
    enddo
    write(6,*)

!   get berry quantities.  starts with allocations.

    allocate(dhdkpsi(2*mxddim,2*mxdbnd,3))
    allocate(dpsidk(2*mxddim,2*mxdbnd,3))

    allocate(psidhdkpsi(mxddeg,mxddeg,3,mxdlev))

    allocate(tfqg(3,3,mxddeg,mxddeg,mxdlev))
    allocate(tgammamf(3,3,mxddeg,mxddeg,mxdlev))
    allocate(td2hdk2(3,3,mxddeg,mxddeg,mxdlev))

!     allocate(tbcurv(mxddeg,mxddeg,3,3,mxdlev))
!     allocate(tmag(mxddeg,mxddeg,3,3,mxdlev))
    allocate(tmass(mxddeg,mxddeg,3,3,mxdlev))
!     allocate(tqmetric(mxddeg,mxddeg,3,3,mxdlev))

    call berry_derivative_spin(rkpt, mtxd, neig, isort, ekpg, .TRUE.,    &
      nlevel, levdeg, leveigs,                                           &
      psi_sp, ei_sp,                                                     &
      dhdkpsi, dpsidk, psidhdkpsi, tfqg, tgammamf, td2hdk2,              &
      ng, kgv,                                                           &
      vscr_sp, kmscr, nsp,                                               &
      lgks, vtau_sp,                                                     &
      nqnl, delqnl, vkb, nkb,                                            &
      ntype, natom, rat, adot,                                           &
      mxdtyp, mxdatm, mxdlqp, mxddim, 2*mxdbnd, mxdgve, mxdscr,          &
      mxdlev, mxddeg, mxdnsp)

    do nl = 1,nlevel
    do nk = 1,levdeg(nl)
    do mk = 1,levdeg(nl)
    do i = 1,3
    do j = 1,3
      tmass(nk,mk,i,j,nl) =                                              &
          - tgammamf(i,j,nk,mk,nl) - conjg(tgammamf(i,j,mk,nk,nl))       &
          + (td2hdk2(i,j,nk,mk,nl) + conjg(td2hdk2(i,j,mk,nk,nl))) / 2
    enddo
    enddo
    enddo
    enddo
    enddo

    deallocate(tfqg)
    deallocate(tgammamf)
    deallocate(td2hdk2)

    deallocate(ei_pert)
    deallocate(psi_sp)
    deallocate(hpsi_sp)
    deallocate(vscr_sp)
    deallocate(vtau_sp)

    allocate(deidxk(2*mxdbnd))
    allocate(d2eidxk2(2*mxdbnd))

  else

    allocate(levdeg(1))
    allocate(leveigs(1,1))

    call berry_degeneracy(.TRUE., neigin, neig, ei, TOL,                 &
           nlevel, maxdeg, levdeg, leveigs,                              &
           mxdbnd, 1, 1)

    mxdlev = nlevel
    mxddeg = maxdeg

    deallocate(levdeg)
    deallocate(leveigs)

    allocate(levdeg(mxdlev))
    allocate(leveigs(mxdlev,mxddeg))

!   fills the information

    call berry_degeneracy(.FALSE., neigin, neig, ei, TOL,                &
           nlevel, maxdeg, levdeg, leveigs,                              &
           mxdbnd, mxdlev, mxddeg)

    write(6,*)
    write(6,'("   The system has ",i5," levels")') nlevel
    do n = 1,nlevel
      write(6,*)
      write(6,'("  Level ",i5," has degeneracy ",i3)') n, levdeg(n)
      write(6,*)
      do j = 1,levdeg(n)
        write(6,'(f12.6)') ei(leveigs(n,j))*HARTREE
      enddo
    enddo
    write(6,*)

!   get berry quantities.  starts with allocations.

    allocate(dhdkpsi(mxddim,mxdbnd,3))
    allocate(dpsidk(mxddim,mxdbnd,3))

    allocate(psidhdkpsi(mxddeg,mxddeg,3,mxdlev))

    allocate(tfqg(3,3,mxddeg,mxddeg,mxdlev))
    allocate(tgammamf(3,3,mxddeg,mxddeg,mxdlev))
    allocate(td2hdk2(3,3,mxddeg,mxddeg,mxdlev))

!     allocate(tbcurv(mxddeg,mxddeg,3,3,mxdlev))
!     allocate(tmag(mxddeg,mxddeg,3,3,mxdlev))
    allocate(tmass(mxddeg,mxddeg,3,3,mxdlev))
!     allocate(tqmetric(mxddeg,mxddeg,3,3,mxdlev))


    call berry_derivative(rkpt, mtxd, neig, isort, ekpg, .TRUE.,         &
      nlevel, levdeg, leveigs,                                           &
      psi, ei,                                                           &
      dhdkpsi, dpsidk, psidhdkpsi, tfqg, tgammamf, td2hdk2,              &
      ng, kgv,                                                           &
      vscr, kmscr,                                                       &
      lgks, vtaumsh,                                                     &
      nqnl, delqnl, vkb, nkb,                                            &
      ntype, natom, rat, adot,                                           &
      mxdtyp, mxdatm, mxdlqp, mxddim, mxdbnd, mxdgve, mxdscr,            &
      mxdlev, mxddeg)

    do nl = 1,nlevel
    do nk = 1,levdeg(nl)
    do mk = 1,levdeg(nl)
    do i = 1,3
    do j = 1,3
      tmass(nk,mk,i,j,nl) =                                              &
          - tgammamf(i,j,nk,mk,nl) - conjg(tgammamf(i,j,mk,nk,nl))       &
          + (td2hdk2(i,j,nk,mk,nl) + conjg(td2hdk2(i,j,mk,nk,nl))) / 2
    enddo
    enddo
    enddo
    enddo
    enddo

    deallocate(tfqg)
    deallocate(tgammamf)
    deallocate(td2hdk2)

    allocate(deidxk(mxdbnd))
    allocate(d2eidxk2(mxdbnd))

  endif

! masses along chosen directions

  write(6,*)
  write(6,*) '  Do you want to see the masses in particular directions? (y/n)'
  write(6,*)

  read(5,*) yesno
  write(ioreplay,*) yesno,'      particular directions'

  if(yesno == 'y' .or. yesno == 'Y') then

!   loop over directions

    do i = 1,1000

      typeofk = 'direction in k-space'

      call cpw_pp_get_k_vector(xk, rkcar, adot, typeofk, ioreplay)

      write(6,*)
      write(6,*) '  coordinates of the chosen k-direction:'
      write(6,*) '      lattice coord.                  cartesian coord.'
      write(6,*)
      write(6,'(4x,3f9.4,5x,3f9.4)') (xk(j),j=1,3), (rkcar(j),j=1,3)
      write(6,*)

!     renormalizes xk

      xrk = ZERO
      do j = 1,3
      do k = 1,3
        xrk = xrk + xk(k)*bdot(k,j)*xk(j)
      enddo
      enddo
      if(xrk < EPS) THEN
        write(6,*)
        write(6,*) '  vector zero not allowed, using (1,0,0)'
        write(6,*)
        xk(1) = UM
        xk(2) = ZERO
        xk(3) = ZERO
      endif

      if(yesno_so == 'y' .or. yesno_so == 'Y') then

        call berry_band_velocity(xk, adot, psidhdkpsi, deidxk,           &
            nlevel, levdeg, leveigs,                                     &
            2*mxdbnd, mxdlev, mxddeg)

        call berry_effective_mass(xk, adot, psidhdkpsi, tmass,           &
            d2eidxk2,                                                    &
            nlevel, levdeg, leveigs,                                     &
            2*mxdbnd, mxdlev, mxddeg)

        write(6,*)
        write(6,*) '   Results from topological Berry quantities'
        write(6,*)

        call out_mass_print(neig, ei_sp, deidxk, d2eidxk2,               &
            2*mxdbnd)


      else

        call berry_band_velocity(xk, adot, psidhdkpsi, deidxk,           &
            nlevel, levdeg, leveigs,                                     &
            mxdbnd, mxdlev, mxddeg)

        call berry_effective_mass(xk, adot, psidhdkpsi, tmass,           &
            d2eidxk2,                                                    &
            nlevel, levdeg, leveigs,                                     &
            mxdbnd, mxdlev, mxddeg)

        write(6,*)
        write(6,*) '   Results from topological Berry quantities'
        write(6,*)

        call out_mass_print(neig, ei, deidxk, d2eidxk2,                  &
            mxdbnd)

      endif

      write(6,*)
      write(6,*) '  Do you want another direction? (y/n)'
      write(6,*)

      read(5,*) yesno_dir
      write(ioreplay,*) yesno_dir,'      New direction'


      if(yesno_dir /= 'y' .and. yesno_dir /= 'Y') exit

    enddo

  endif

!

  write(6,*)
  write(6,*) '  Do you want to generate data to plot all directions? (y/n)'
  write(6,*)

  read(5,*) yesno
  write(ioreplay,*) yesno,'      plot all directions'


  if(yesno == 'y' .or. yesno == 'Y') then

    write(6,*)
    write(6,*) '  The Mathematica commands to get the plots could be:'
    write(6,*)
    write(6,*) '  data = Import["path to directory/band_0xyz.dat","Table"]'
    write(6,*) '  ListSurfacePlot3D[data, MaxPlotPoints -> 50]'
    write(6,*)


    nlin = 51
    allocate(xpoint(3,4*nlin*nlin))

    itape = 20

    call berry_mass_directions(nlin, adot, npoint, xpoint)

    call adot_to_avec_sym(adot,avec,bvec)

    do n = 1,1000

      write(6,*)
      write(6,*) '  Which band you want to plot?'
      write(6,*) '  Enter 0 to exit'
      write(6,*)

      read(5,*) jband
      write(ioreplay,*) jband,'      band choice'

      if(jband < 0 .or. jband > neig) then
        write(6,*)
        write(6,*) '  Wrong choice, exiting'
        jband = 0
      endif

      if(jband == 0) exit

      if(jband < 10) then
        write(filename,'(a5,"000",i1)') 'band_',jband
      elseif(jband < 100) then
        write(filename,'(a5,"00",i2)') 'band_',jband
      elseif(jband < 1000) then
        write(filename,'(a5,"0",i3)') 'band_',jband
      elseif(jband < 10000) then
        write(filename,'(a5,i4)') 'band_',jband
      else
        filename = 'band_'
      endif

      if(yesno_so == 'y' .or. yesno_so == 'Y') then
        filename = adjustl(trim(filename)) // '_so.dat'
      else
        filename = adjustl(trim(filename)) // '.dat'
      endif

      open(unit = itape, file = filename, form="formatted")

      do i = 1,npoint

        do j = 1,3
          xk(j) = ZERO
          do k = 1,3
            xk(j) = xk(j) + bvec(j,k)*xpoint(k,i)
          enddo
        enddo

        if(yesno_so == 'y' .or. yesno_so == 'Y') then

          call berry_effective_mass(xpoint(:,i), adot, psidhdkpsi, tmass,    &
              d2eidxk2,                                                      &
              nlevel, levdeg, leveigs,                                       &
              2*mxdbnd, mxdlev, mxddeg)

          write(itape,'(3f16.8)') (xk(k)*abs(d2eidxk2(jband)),k=1,3)

        else

          call berry_effective_mass(xpoint(:,i), adot, psidhdkpsi, tmass,    &
              d2eidxk2,                                                      &
              nlevel, levdeg, leveigs,                                       &
              mxdbnd, mxdlev, mxddeg)

          write(itape,'(3f16.8)') (xk(k)*abs(d2eidxk2(jband)),k=1,3)

        endif

      enddo

      close(unit = itape)

    enddo

    deallocate(xpoint)

  endif

  deallocate(vscr)
  deallocate(vtaumsh)

  deallocate(ei)
  deallocate(hdiag)

  deallocate(isort)
  deallocate(qmod)
  deallocate(ekpg)

  deallocate(psi)
  deallocate(hpsi)

  deallocate(levdeg)
  deallocate(leveigs)

  deallocate(dhdkpsi)
  deallocate(dpsidk)
  deallocate(psidhdkpsi)

  deallocate(tmass)

  deallocate(deidxk)
  deallocate(d2eidxk2)

  if(yesno_so == 'y' .or. yesno_so == 'Y') deallocate(ei_sp)

  return

end subroutine out_mass_berry
