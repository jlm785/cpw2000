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

!>  calculates the hamiltonian for one k-point and diagonalizes
!>  either in a plane wave basis basis
!>  or in an LCAO basis.
!>  Includes the generalized Kohn-Sham term of meta-GGA.
!>
!>
!>  \author       Carlos Loia reis, Jose Luis Martins
!>  \version      5.13
!>  \date         May 2020. 20 December 2026.
!>  \copyright    GNU Public License v2

subroutine h_kb_dia_all(diag_type, emax, esmear, rkpt, neig, nocc,       &
  flgpsd, ipr, ifail, icmax, iguess, epspsi,                             &
  ng, kgv, phase, conj, ns, inds, kmax, indv, ek,                        &
  sfact, veff, icmplx,                                                   &
  nqnl, delqnl, vkb, nkb,                                                &
  ntype, natom, rat, adot,                                               &
  mtxd, hdiag, isort, qmod, ekpg, lkpg,                                  &
  psi, hpsi, ei,                                                         &
  vscr, kmscr,                                                           &
  lgks, vtau, vtaumsh,                                                   &
  latorb, n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,             &
  mxdtyp, mxdatm, mxdgve, mxdnst, mxdcub, mxdlqp, mxddim,                &
  mxdbnd, mxdscr, mxdlao, mxdset)

! Adapted May 2020. CLR
! Modified, latorb, 7 June 2020. JLM
! Added nocc for future use. 12 June 2020. JLM
! Modified, norbtot bug, 30 November 2020. JLM
! Modified, k-point far from 1st BZ, 30 January 2021. JLM
! default value of ifail. 11 November 2023. JLM
! Modified, generalized Kohn-Sham meta-GGA (lgks, vtau, vtaumsh). 7 October 2026. JLM+claude
! esmear, smearing of the kinetic energy cutoff (kinetic_smear). 15 October 2026. JLM+claude WARNING NEW API
! Several atomic basis sets, n_bsets, jbset, mxdset. 16 October 2026. JLM+claude WARNING NEW API
! h_kb_dia_ao without icmplx. 23 October 2026. JLM+claude
! nocc used, empty states converged to looser tolerances. 24 October 2026. JLM+claude
! neig may increase to include the degeneracy of the last level (within mxdbnd), the caller decides. 24 October 2026. JLM+claude
! ipr passed to h_kb_dia_ao (conditioning of the overlap). 31 October 2026. JLM+claude
! extra atomic orbital guess vectors, up to a gap of the atomic orbital spectrum, eiao of h_kb_dia_ao. 5 December 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer
! nkb, vkb with 2*(LMAX+1) projector channels (0:2*LMAX+1, second projector of l in l+LMAX+1). 20 December 2026. claude

! The atomic orbital eigenvalues may come in a different order than the
! plane-wave ones, and a relevant state may be missing
! from the first neig atomic orbital vectors.  The first diagonalization
! (iguess = 0) carries nguess >= neig vectors, up to the first gap of the
! atomic orbital spectrum (before the Jacobi correction) larger than twice
! the mean level spacing of the requested states (or the largest gap up to
! 2*neig), and only the first neig (plus degeneracy) are returned.
! The Jacobi correction is done on 2*neig vectors (matrix of dimension 4*neig).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)
  integer, parameter          :: LMAX = 3                                !  hard coded max ang. mom.

! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of number of atoms of a given type
  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
  integer, intent(in)                ::  mxdnst                          !<  array dimension for g-space stars
  integer, intent(in)                ::  mxdcub                          !<  array dimension for 3-index g-space
  integer, intent(in)                ::  mxdlqp                          !<  array dimension for local potential
  integer, intent(in)                ::  mxddim                          !<  array dimension of plane-waves
  integer, intent(in)                ::  mxdbnd                          !<  array dimension for number of bands
  integer, intent(in)                ::  mxdscr                          !<  array dimension for vscr
  integer, intent(in)                ::  mxdlao                          !<  array dimension of orbital per atom type
  integer, intent(in)                ::  mxdset                          !<  array dimension for number of atomic basis sets

  character(len=4), intent(in)       ::  diag_type                       !<  selects diagonalization, 'pw  ','ao  ','aojc'

  real(REAL64), intent(in)           ::  emax                            !<  largest kinetic energy included in hamiltonian diagonal. (hartree).
  real(REAL64), intent(in)           ::  esmear                          !<  smearing of the kinetic energy cutoff (hartree), no smearing if zero
  real(REAL64), intent(in)           ::  rkpt(3)                         !<  component in lattice coordinates of the k-point
  integer, intent(in)                ::  nocc                            !<  number of occupied eigenvectors, converged to epspsi, empty states are looser (see ditsp_weight).  nocc = neig converges all to epspsi
  character(len=6), intent(in)       ::  flgpsd                          !<  type of pseudopotential

  integer, intent(in)                ::  ipr                             !<  print control. 0 no printing, 2 lots of stuff
  integer, intent(in)                ::  icmax                           !<  maximum value of outer iteration
  integer, intent(in)                ::  iguess                          !<  tells if guess eigenvectors are available
  real(REAL64), intent(in)           ::  epspsi                          !<  requested precision of the eigenvectors

  integer, intent(in)                ::  ng                              !<  total number of g-vectors with length less than gmax
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  i-th component (reciprocal lattice coordinates) of the n-th g-vector ordered by stars of increasing length
  complex(REAL64), intent(in)        ::  phase(mxdgve)                   !<  real part of the phase factor of G-vector n
  real(REAL64), intent(in)           ::  conj(mxdgve)                    !<  is -1 if one must take the complex conjugate of x*phase

  integer, intent(in)                ::  ns                              !<  number os stars with length less than gmax
  integer, intent(in)                ::  inds(mxdgve)                    !<  star to which g-vector n belongs
  integer, intent(in)                ::  kmax(3)                         !<  max value of kgv(i,n)
  integer, intent(in)                ::  indv(mxdcub)                    !<  kgv(i,indv(jadd)) is the g-vector associated with jadd. jadd is defined by the g-vector components and kmax
  real(REAL64), intent(in)           ::  ek(mxdnst)                      !<  kinetic energy (hartree) of g-vectors in star j

  complex(REAL64), intent(in)        ::  sfact(mxdtyp,mxdnst)            !<  real part of the structure factor
  integer, intent(in)                ::  icmplx                          !<  indicates if the structure factor is complex
  complex(REAL64), intent(in)        ::  veff(mxdnst)                    !<  real part of the ionic potential (hartree) for the prototype g-vector in star j

  integer, intent(in)                ::  nqnl(mxdtyp)                    !<  number of points for the non-local pseudopotential interpolation
  real(REAL64), intent(in)           ::  delqnl(mxdtyp)                  !<  step used in the interpolation
  real(REAL64), intent(in)           ::  vkb(-2:mxdlqp,0:2*LMAX+1,-1:1,mxdtyp)  !<  (1/q**l) * kb nonlocal pseudo. for atom k, ang. mom. l. normalized to vcell, hartree
  integer, intent(in)                ::  nkb(0:2*LMAX+1,-1:1,mxdtyp)     !<   kb pseudo.  normalization for atom k, ang. mom. l

  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  k-th component (in lattice coordinates) of the position of the n-th atom of type i
  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space

  real(REAL64), intent(in)           ::  vscr(mxdscr)                    !<  screened potential in the fft real space mesh and fft mesh size
  integer, intent(in)                ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential fft mesh

  logical, intent(in)                ::  lgks                            !<  generalized Kohn-Sham meta-GGA (vtau term)
  complex(REAL64), intent(in)        ::  vtau(mxdnst)                    !<  d (rho eps_xc) / d tau for the prototype G-vector (only used if lgks)
  real(REAL64), intent(in)           ::  vtaumsh(mxdscr)                 !<  d (rho eps_xc) / d tau in the fft real space mesh (only used if lgks)

  logical, intent(in)                ::  lkpg                            !<  If true use the previous G-vectors (same mtxd and isort)

  logical, intent(in)                ::  latorb                          !<  indicates if all atoms have information about atomic orbitals
  integer, intent(in)                ::  n_bsets(mxdtyp)                 !<  number of basis sets for atom k
  integer, intent(in)                ::  jbset(mxdtyp)                   !<  basis set chosen for atom k
  integer, intent(in)                ::  norbat(mxdset,mxdtyp)           !<  number of atomic orbitals for basis set nb and atom k
  integer, intent(in)                ::  nqwf(mxdtyp)                    !<  number of points for wavefunction interpolation for atom k
  real(REAL64), intent(in)           ::  delqwf(mxdtyp)                  !<  step used in the wavefunction interpolation for atom k
  real(REAL64), intent(in)           ::  wvfao(-2:mxdlqp,mxdlao,mxdset,mxdtyp)  !<  wavefunction for atom k, basis nb, ang. mom. l
  integer, intent(in)                ::  lorb(mxdlao,mxdset,mxdtyp)      !<  angular momentum of orbital n of basis nb of atom k


  real(REAL64)                       ::  veffr1
  real(REAL64)                       ::  vtaur1                          !  average value of vtau


! input and output

  integer, intent(inout)             ::  neig                            !<  number of eigenvectors (requested on input, increased to complete the last degenerate level within mxdbnd on output)
  complex(REAL64), intent(inout)     ::  psi(mxddim,mxdbnd)              !<  component j of eigenvector i (guess on input)

  integer, intent(inout)             ::  mtxd                            !<  dimension of the hamiltonian
  integer, intent(inout)             ::  isort(mxddim)                   !<  g-vector associated with row/column i of hamiltonian

! output

  integer, intent(out)               ::  ifail                           !<  if ifail=0 ditsp_c16 was successfull. Otherwise ifail indicates the number of correct digits.

  real(REAL64), intent(out)          ::  ei(mxdbnd)                      !<  eigenvalues (Hartree)
  real(REAL64), intent(out)          ::  hdiag(mxddim)                   !<  hamiltonian diagonal
  real(REAL64), intent(out)          ::  qmod(mxddim)                    !<  length of k+g-vector of row/column i
  real(REAL64), intent(out)          ::  ekpg(mxddim)                    !<  kinetic energy (hartree) of k+g-vector of row/column i

  complex(REAL64), intent(out)       ::  hpsi(mxddim,mxdbnd)             !<  component j of eigenvector i (guess on input)

! allocatable local arrays

  integer, allocatable               ::  isort_tr(:)
  real(REAL64), allocatable          ::  wgt(:)                          !  weight of the squared error of eigenvector n

  complex(REAL64), allocatable       ::  psig(:,:)                       !  eigenvectors of the first diagonalization, with the extra guess vectors
  complex(REAL64), allocatable       ::  hpsig(:,:)                      !  H | psig >
  real(REAL64), allocatable          ::  eig(:)                          !  eigenvalues of the first diagonalization
  real(REAL64), allocatable          ::  eiao(:)                         !  eigenvalues in the atomic basis before the Jacobi correction

! local variables

  integer        ::  iguess_local
  logical        ::  lhpsi
  real(REAL64)   ::  xmax
  integer        ::  norbtot
  integer        ::  neig_req                                            !  requested number of eigenvectors (neig may increase for degeneracies)
  integer        ::  neig_guess                                          !  number of eigenvectors of the atomic orbital guess
  integer        ::  nao                                                 !  requested number of atomic orbital vectors
  integer        ::  nguess                                              !  number of guess vectors used in the first diagonalization
  integer        ::  mxdbg                                               !  array dimension of psig
  integer        ::  ndeg                                                !  neig_req plus the degeneracy of the last level
  real(REAL64)   ::  gapmin, gap, gapbig                                 !  gaps of the atomic orbital spectrum
  real(REAL64)   ::  epsa                                                !  criterion of degeneracy

  logical        ::  lkshift                                             !  shift is needed
  real(REAL64)   ::  qualpsi                                             !  estimate of the quality of psi after applying the shift.  1 good, 0 terrible.

  real(REAL64)   ::  rk_tmp(3)
  integer        ::  kgshift(3)

  integer        ::  mtxd_tr


! parameters

  real(REAL64), parameter    ::  UM = 1.0_REAL64

! counter

  integer        ::  i, j


  ifail = 0

  neig_req = neig


! deals with k-points far away from the 1st Brillouin zone

  allocate(isort_tr(mxddim))

  call h_kb_dia_check_k(emax, rkpt,                                      &
      lkshift, qualpsi, mtxd_tr, isort_tr,                               &
      ng, kgv, adot, kmscr,                                              &
      mxdgve, mxddim)

  if(lkshift) then
    write(6,*)
    write(6,'("   WARNING    in h_kb_dia_all.  k-point ", 3f10.3,        &
       &  "   was shifted")') (rkpt(i),i=1,3)
    write(6,'("   Energies will be accurate, quality of wave-functions", &
       &  "   is (0--1): ",f10.3)') qualpsi
    write(6,*)
    do i = 1,3
      kgshift(i) = nint(rkpt(i))
      rk_tmp(i) = rkpt(i) - UM*kgshift(i)
    enddo
  else
    do i = 1,3
      kgshift(i) = 0
      rk_tmp(i) = rkpt(i)
    enddo
  endif


  lhpsi = .FALSE.

  iguess_local = 0

  veffr1 = real(veff(1),REAL64)
  vtaur1 = real(vtau(1),REAL64)

  if(diag_type == "pw  ") then

    norbtot = 0
    if(latorb) then
      call size_nbaslcao(ntype, natom, n_bsets, jbset,                   &
           norbat, lorb, norbtot,                                        &
           mxdtyp, mxdlao, mxdset)
    endif
    iguess_local = iguess

    if(iguess == 0 .and. latorb .and. neig <= norbtot) then

!     atomic orbital guess with up to 2*neig vectors

      nao = min(2*neig, norbtot)
      neig_guess = nao
      mxdbg = max(nao + 5, mxdbnd)

      allocate(psig(mxddim,mxdbg), hpsig(mxddim,mxdbg), eig(mxdbg))
      allocate(eiao(mxdbg))

      lhpsi = .TRUE.

      call h_kb_dia_ao(emax, esmear, rk_tmp, neig_guess, flgpsd,         &
          'AOJC  ', 0, veffr1, lhpsi,                                    &
          ng, kgv,                                                       &
          nqnl, delqnl, vkb, nkb,                                        &
          n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,             &
          ntype, natom, rat, adot,                                       &
          mtxd, hdiag, isort, qmod, ekpg, lkpg,                          &
          psig, hpsig, eig, eiao,                                        &
          vscr, kmscr,                                                   &
          lgks, vtaur1, vtaumsh,                                         &
          mxdtyp, mxdatm, mxdgve, mxdlqp, mxddim, mxdbg, mxdscr,         &
          mxdlao, mxdset)

!     number of guess vectors from the gaps of the atomic orbital spectrum

      gapmin = 2*(eiao(neig) - eiao(1)) / max(neig-1,1)
      nguess = neig
      gapbig = -UM
      do j = neig,nao-1
        gap = eiao(j+1) - eiao(j)
        if(gap > gapbig) then
          gapbig = gap
          nguess = j
        endif
        if(gap >= gapmin) exit
      enddo

      if(ipr > 0) write(6,'("   atomic orbital guess at k = ",3f9.4,  &
          &  "   neig = ",i5,"   guess vectors = ",i5)') rk_tmp, neig, nguess

      call h_kb_dia(emax, esmear, rk_tmp, nguess, nocc, flgpsd,          &
          ipr, ifail, icmax, 1, epspsi,                                  &
          ng, kgv, phase, conj, ns, inds, kmax, indv, ek,                &
          sfact, veff, icmplx,                                           &
          nqnl, delqnl, vkb, nkb,                                        &
          ntype, natom, rat, adot,                                       &
          mtxd, hdiag, isort, qmod, ekpg, lkpg,                          &
          psig, hpsig, eig,                                              &
          vscr, kmscr,                                                   &
          lgks, vtau, vtaumsh,                                           &
          mxdtyp, mxdatm, mxdgve, mxdnst, mxdcub, mxdlqp, mxddim, mxdbg, &
          mxdscr)

!     returns the requested states and the degeneracy of the last level
!     (same criterion as ditsp, with the converged eigenvalues)

      epsa = max(epspsi, abs(eig(neig_req) - eig(1)) / (50*neig_req))
      ndeg = neig_req
      do i = neig_req+1,min(nguess,mxdbnd)
        if(eig(i) - eig(i-1) > epsa) exit
        ndeg = i
      enddo
      neig = ndeg

      do i = 1,neig
        call zcopy(mtxd, psig(:,i), 1, psi(:,i), 1)
        call zcopy(mtxd, hpsig(:,i), 1, hpsi(:,i), 1)
        ei(i) = eig(i)
      enddo

      deallocate(psig, hpsig, eig)
      deallocate(eiao)

    else

      call h_kb_dia(emax, esmear, rk_tmp, neig, nocc, flgpsd,            &
          ipr, ifail, icmax, iguess_local, epspsi,                       &
          ng, kgv, phase, conj, ns, inds, kmax, indv, ek,                &
          sfact, veff, icmplx,                                           &
          nqnl, delqnl, vkb, nkb,                                        &
          ntype, natom, rat, adot,                                       &
          mtxd, hdiag, isort, qmod, ekpg, lkpg,                          &
          psi, hpsi, ei,                                                 &
          vscr, kmscr,                                                   &
          lgks, vtau, vtaumsh,                                           &
          mxdtyp, mxdatm, mxdgve, mxdnst, mxdcub, mxdlqp, mxddim, mxdbnd,&
          mxdscr)

    endif

    if(ifail /= 0) then
      allocate(wgt(mxdbnd))
      call ditsp_weight(nocc, neig_req, epspsi, wgt, mxdbnd)
      call ditsp_error(xmax, neig, mtxd, psi, hpsi, wgt,                 &
          mxddim, mxdbnd)

      if(xmax > 4.0*epspsi*epspsi) then
        write(6,*)
        write(6,*) '  WARNING       WARNING:   After h_kb_dia '
        write(6,*) '  The estimated error in energy has an accuracy'
        write(6,'("  of ",f8.1," digits")') -log10(xmax)
        write(6,*)

        if(ifail < 4) then
          write(6,*)
          write(6,*) '  STOPPED   in h_kb_dia_all.'
          write(6,*) '  sqrt(xmax), epspsi = ', sqrt(xmax), epspsi
          write(6,*)

          stop 39

        endif

      endif

      deallocate(wgt)

    endif

  elseif(diag_type == "aojc") then

    allocate(eiao(mxdbnd))

    call h_kb_dia_ao(emax, esmear, rk_tmp, neig, flgpsd, 'AOJC  ', ipr,  &
        veffr1, lhpsi,                                                   &
        ng, kgv,                                                         &
        nqnl, delqnl, vkb, nkb,                                          &
        n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,               &
        ntype, natom, rat, adot,                                         &
        mtxd, hdiag, isort, qmod, ekpg, lkpg,                            &
        psi, hpsi, ei, eiao,                                             &
        vscr, kmscr,                                                     &
        lgks, vtaur1, vtaumsh,                                           &
        mxdtyp, mxdatm, mxdgve, mxdlqp, mxddim, mxdbnd, mxdscr, mxdlao,  &
        mxdset)

    deallocate(eiao)

  elseif(diag_type == "ao  ") then

    allocate(eiao(mxdbnd))

    call h_kb_dia_ao(emax, esmear, rk_tmp, neig, flgpsd, 'AO    ', ipr,  &
        veffr1, lhpsi,                                                   &
        ng, kgv,                                                         &
        nqnl, delqnl, vkb, nkb,                                          &
        n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,               &
        ntype, natom, rat, adot,                                         &
        mtxd, hdiag, isort, qmod, ekpg, lkpg,                            &
        psi, hpsi, ei, eiao,                                             &
        vscr, kmscr,                                                     &
        lgks, vtaur1, vtaumsh,                                           &
        mxdtyp, mxdatm, mxdgve, mxdlqp, mxddim, mxdbnd, mxdscr, mxdlao,  &
        mxdset)

    deallocate(eiao)

  endif

  if(lkshift .and. .not. lkpg) then

    call psi_translate(neig, kgshift,                                    &
        mtxd, isort, psi, mtxd_tr, isort_tr,                             &
        kgv,                                                             &
        mxddim, mxdbnd, mxdgve)

    mtxd = mtxd_tr
    isort(1:mtxd) = isort_tr(1:mtxd)

  endif

  deallocate(isort_tr)

  return

end subroutine h_kb_dia_all
