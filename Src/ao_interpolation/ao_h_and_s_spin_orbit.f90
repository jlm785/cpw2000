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

!>  Calculates the hamiltonian and overlap for one k-point
!>  with non-orthogonal atomic orbitals. Spin-Orbit version.
!>
!>  \author       Carlos Loia Reis
!>  \version      5.13
!>  \date         before 2015. 29 December 2026.
!>  \copyright    GNU Public License v2

subroutine ao_h_and_s_spin_orbit(emax, rkpt, nbaslcao, flgpsd,           &
    ng, kgv,                                                             &
    veff,                                                                &
    nqnl, delqnl, vkb, nkb,                                              &
    ntype, natom, rat, adot,                                             &
!    mtxd, hdiag, isort, qmod, ekpg,                                      &
    n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,                   &
    psi, hpsi,                                                           &
    Hao, S, dh0drk,                                                      &
    vscr, kmscr,                                                         &
    lgks, vtaumsh,                                                       &
    mxdtyp, mxdatm, mxdgve, mxdnst, mxdlqp, mxddim, mxdorb,              &
    mxdscr, mxdlao, mxdset)

! Written by Carlos Loia Reis adapting previous code.
! Modified 25 November 2015. JLM
! Modified    November 2018.  CLR (dh0drk computaion in ao's)
! Modified 30 March 2020. Adaptation to 4.95. CLR
! Modified 25 May 2020, Documentation, cleanup. JLM
! Modified, hamilt_pw, 6 June 2020. JLM
! Modified, qmod-->ekpg in hk_psi. 13 February 2021. JLM
! Modified, nanlspin, 30 November 2023. JLM
! Modified, ao_atomic_orbital, 6 October 2024. JLM
! Modified, removed mxdbnd, hdiag, etc... from API. 1 November 2024. JLM
! Generalized Kohn-Sham meta-GGA, hk_psi_driver_c16 and vtau in dh0drk. 8 October 2026. JLM+claude
! esmear = 0 in hamilt_pw (no kinetic energy smearing in post-processing). 15 October 2026. JLM+claude
! Several atomic basis sets, n_bsets, jbset, mxdset. 16 October 2026. JLM+claude WARNING NEW API
! icmplx removed (atomic_orbital_c16 without inversion symmetric combinations). 23 October 2026. JLM+claude WARNING NEW API
! ev_fake set to zero (was undefined, only dh0drk is used). 9 November 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer
! nkb, vkb with 2*(LMAX+1) projector channels (0:2*LMAX+1, second projector of l in l+LMAX+1). 20 December 2026. claude
! dh0drk in the spinor order of Hao and S (it was in the order of kdotp_matrix_so_convert,
!   spin up in 2*i-1, wrong spin-orbit part of dh0drk). 29 December 2026. JLM+claude
!
! Spinor order of the atomic orbital basis (psi_in, hpsi_in, S, Hao, dh0drk, and bas_so in
! ao_interpolation_prepare): column 2*i-1 is orbital i with spin down and column 2*i orbital i
! with spin up, the opposite of the bands (2*n-1 spin up, kdotp_matrix_so_convert).
! The plane-wave components keep the order of psi_sp (row 2*j-1 spin up, row 2*j spin down).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)
  integer, parameter          :: LMAX = 3                                !  hard coded max ang. mom.

! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of number of atoms of a given type
  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
  integer, intent(in)                ::  mxdnst                          !<  array dimension for g-space stars
  integer, intent(in)                ::  mxdlqp                          !<  array dimension for local potential
  integer, intent(in)                ::  mxddim                          !<  array dimension of plane-waves
  integer, intent(in)                ::  mxdscr                          !<  array dimension of vscr
  integer, intent(in)                ::  mxdorb                          !<  array dimension for atomic orbitals
  integer, intent(in)                ::  mxdlao                          !<  array dimension of orbital per atom type
  integer, intent(in)                ::  mxdset                          !<  array dimension for number of atomic basis sets

  real(REAL64), intent(in)           ::  emax                            !<  largest kinetic energy included in hamiltonian diagonal. (hartree).
  real(REAL64), intent(in)           ::  rkpt(3)                         !<  component in lattice coordinates of the k-point
  character(len=6), intent(in)       ::  flgpsd                          !<  type of pseudopotential

  integer, intent(in)                ::  ng                              !<  total number of g-vectors with length less than gmax
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  i-th component (reciprocal lattice coordinates) of the n-th g-vector ordered by stars of increasing length
  complex(REAL64), intent(in)        ::  veff(mxdnst)                    !<  real part of the ionic potential (hartree) for the prototype g-vector in star j

  integer, intent(in)                ::  nqnl(mxdtyp)                    !<  number of points for the non-local pseudopotential interpolation
  real(REAL64), intent(in)           ::  delqnl(mxdtyp)                  !<  step used in the interpolation
  real(REAL64), intent(in)           ::  vkb(-2:mxdlqp,0:2*LMAX+1,-1:1,mxdtyp)  !<  (1/q**l) * kb nonlocal pseudo. for atom k, ang. mom. l. normalized to vcell, hartree
  integer, intent(in)                ::  nkb(0:2*LMAX+1,-1:1,mxdtyp)     !<  kb pseudo.  normalization for atom k, ang. mom. l

  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  k-th component (in lattice coordinates) of the position of the n-th atom of type i
  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space

  real(REAL64), intent(in)           ::  vscr(mxdscr)                    !<  screened potential in the fft real space mesh
  logical, intent(in)                ::  lgks                            !<  generalized Kohn-Sham meta-GGA (vtau term)
  real(REAL64), intent(in)           ::  vtaumsh(mxdscr)                 !<  d (rho eps_xc) / d tau in the fft real space mesh (only used if lgks)
  integer, intent(in)                ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential fft mesh

  integer, intent(in)                ::  n_bsets(mxdtyp)                 !<  number of basis sets for atom k
  integer, intent(in)                ::  jbset(mxdtyp)                   !<  basis set chosen for atom k
  integer, intent(in)                ::  norbat(mxdset,mxdtyp)           !<  number of atomic orbitals for basis set nb and atom k
  integer, intent(in)                ::  nqwf(mxdtyp)                    !<  number of points for wavefunction interpolation for atom k
  real(REAL64), intent(in)           ::  delqwf(mxdtyp)                  !<  step used in the wavefunction interpolation for atom k
  integer , intent(in)               ::  lorb(mxdlao,mxdset,mxdtyp)      !<  angular momentum of orbital n of basis nb of atom k
  real(REAL64), intent(in)           ::  wvfao(-2:mxdlqp,mxdlao,mxdset,mxdtyp)  !<  (1/q**l) * wavefunction for atom k, basis nb, ang. mom. l (unnormalized to vcell)

! output

  integer, intent(out)               ::  nbaslcao                        !<  number of lcao basis vectors
  complex(REAL64), intent(out)       ::  psi(mxddim,mxdorb)              !<  component j of eigenvector i
  complex(REAL64), intent(out)       ::  hpsi(mxddim,mxdorb)             !<  component j of eigenvector i

  complex(REAL64), intent(out)       ::  Hao(2*mxdorb,2*mxdorb)          !<  hamiltonian in non-orthogonal atomic orbitals
  complex(REAL64), intent(out)       ::  S(2*mxdorb,2*mxdorb)            !<  overlap matrix of non-orthogonal atomic orbitals
  complex(REAL64), intent(out)       ::  dh0drk(2*mxdorb,2*mxdorb,3)     !<  d <Psi|H|Psi> d k

! local allocatable arrays

  complex(REAL64), allocatable       ::  h0(:,:)                         ! <Psi|H|Psi> without spin-orbit
  complex(REAL64), allocatable       ::  d2h0drk2(:,:,:,:)               ! d^2 <Psi|H|Psi> d k^2
  real(REAL64), allocatable          ::  ev_fake(:)
  integer, allocatable               ::  infolcao(:,:)                   !  information about the original atomic orbital.  (type of atom, atom of that type, n,l,m)

  real(REAL64), allocatable          ::  xnlkb(:)
  complex(REAL64), allocatable       ::  anlga(:,:)

  complex(REAL64), allocatable       ::  anlspin(:,:)                    !   KB projectors without spin-orbit
  complex(REAL64), allocatable       ::  anlso(:,:)                      !   KB projectors with spin-orbit
  real(REAL64), allocatable          ::  xnlkbspin(:)                    !   KB normalization without spin-orbit
  real(REAL64), allocatable          ::  xnlkbso(:)                      !   KB normalization with spin-orbit

  complex(REAL64), allocatable       ::  psi_in(:,:)                     !  component j of eigenvector i (guess on input)
  complex(REAL64), allocatable       ::  hpsi_in(:,:)                    !  component j of eigenvector i (guess on input)

  real(REAL64), allocatable          ::  hdiag(:)                        !  hamiltonian diagonal
  integer, allocatable               ::  isort(:)                        !  g-vector associated with row/column i of hamiltonian
  real(REAL64), allocatable          ::  qmod(:)                         !  length of k+g-vector of row/column i
  real(REAL64), allocatable          ::  ekpg(:)                         !  kinetic energy (hartree) of k+g-vector of row/column i

! local varaibles

  integer       ::  mtxd                                                 !  dimension of the hamiltonian
  integer       ::  nder
  logical       ::  lkplusg                                              !  If true use the previous G-vectors (same mtxd and isort)

  logical       ::  lnewanl                                              !  indicates that anlga has been recalculated (not used in default implementation)
  integer       ::  mxdanl, mxdaso
  integer       ::  nanl, nanlso, nanlspin
  real(REAL64)  ::  veffr1
  complex(REAL64)  ::  ctmp

! constants

  real(REAL64), parameter     ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64
  complex(REAL64), parameter  ::  C_ZERO = cmplx(ZERO,ZERO,REAL64)
  complex(REAL64), parameter  ::  C_UM = cmplx(UM,ZERO,REAL64)

! counters

  integer :: i, j, n


  allocate(h0(2*mxdorb,2*mxdorb))
  allocate(ev_fake(2*mxdorb))
  ev_fake(:) = ZERO


  if(flgpsd /= 'PSEUKB') then
    write(6,*)
    write(6,'("   stopped in hkbdia: wrong pseudo ",a6)') flgpsd

    stop 87

  endif

  veffr1 = real(veff(1),REAL64)

  call size_proj_nl_kb(ntype, natom, nkb, nanl, nanlso, nanlspin,        &
      mxdtyp)

  mxdanl = nanl
  allocate(xnlkb(mxdanl))
  allocate(anlga(mxddim,mxdanl))

  mxdaso = nanlso

  allocate(anlspin(2*mxddim,2*mxdanl))
  allocate(anlso(2*mxddim,mxdaso))
  allocate(xnlkbspin(2*mxdanl))
  allocate(xnlkbso(mxdaso))

  allocate(hdiag(mxddim))
  allocate(isort(mxddim))
  allocate(qmod(mxddim))
  allocate(ekpg(mxddim))

  lkplusg = .false.

  call hamilt_pw(emax, ZERO, rkpt, lkplusg, veffr1, nanl,                &
      mtxd, isort, qmod, ekpg, hdiag,                                    &
      ng, kgv,                                                           &
      nqnl, delqnl, vkb, nkb,                                            &
      ntype, natom, rat, adot,                                           &
      anlga, xnlkb,                                                      &
      mxdtyp, mxdatm, mxdlqp, mxddim, mxdanl, mxdgve)

! SHOULD MODERNIZE THIS CALL ONLY USED AS PERTURBATION

  call proj_nl_kb_so_old_c16(rkpt, mtxd, isort, nanl, nanlso,            &
      ng, kgv,                                                           &
      nqnl, delqnl, vkb, nkb,                                            &
      ntype, natom, rat, adot,                                           &
      anlspin, anlso, xnlkbspin, xnlkbso,                                &
      mxdtyp, mxdatm, mxdlqp, mxddim, mxdanl, mxdaso, mxdgve)

  lnewanl = .TRUE.

  allocate(infolcao(5,mxdorb))

  call atomic_orbital_c16(rkpt, mtxd, isort,                             &
      nbaslcao, psi, infolcao,                                           &
      ng, kgv,                                                           &
      n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,                 &
      ntype, natom, rat, adot,                                           &
      mxdtyp, mxdatm, mxdlqp, mxddim, mxdorb, mxdgve, mxdlao, mxdset)

  deallocate(infolcao)

  allocate(psi_in(2*mxddim,2*nbaslcao))
  allocate(hpsi_in(2*mxddim,2*nbaslcao))

  do i=1,nbaslcao
  do j=1,mtxd

    psi_in(2*j-1, 2*i   ) = psi(j,i)
    psi_in(2*j  , 2*i   ) = C_ZERO
    psi_in(2*j-1, 2*i-1 ) = C_ZERO
    psi_in(2*j  , 2*i-1 ) = psi(j,i)

  enddo
  enddo

  call zgemm('c','n', 2*nbaslcao, 2*nbaslcao, 2*mtxd,  C_UM,psi_in,      &
      2*mxddim, psi_in, 2*mxddim, C_ZERO, S, 2*mxdorb)

! call with zero projectors

  call hk_psi_driver_c16(lgks, mtxd, nbaslcao, psi, hpsi, lnewanl,       &
      ng, kgv, rkpt, adot,                                               &
      ekpg, isort, vscr, vtaumsh, kmscr,                                 &
      anlga, xnlkb, 0,                                                   &
      mxddim, mxdorb, mxdanl, mxdgve, mxdscr)

  do i=1,nbaslcao
  do j=1,mtxd

    hpsi_in(2*j-1, 2*i   ) = hpsi(j,i)
    hpsi_in(2*j  , 2*i   ) = C_ZERO
    hpsi_in(2*j-1, 2*i-1 ) = C_ZERO
    hpsi_in(2*j  , 2*i-1 ) = hpsi(j,i)

  enddo
  enddo

  call hk_psi_nl_c16(2*mtxd, 2*nbaslcao, psi_in, hpsi_in,                &
      anlso, xnlkbso, nanlso, .TRUE.,                                    &
      2*mxddim, 2*mxdorb, mxdaso)


  nder = 1
  allocate(d2h0drk2(1,1,1,1))

  call kdotp_matrix_so_pert(mtxd, mxdorb, psi, ev_fake, rkpt, isort, nder,     &
      h0, dh0drk, d2h0drk2,                                              &
      ng, kgv,                                                           &
      ntype, natom, rat, adot,                                           &
      nqnl, delqnl, vkb, nkb,                                            &
      lgks, vtaumsh, kmscr,                                              &
      mxdtyp, mxdatm, mxdlqp, mxddim, mxdorb, mxdgve, mxdscr)

  call kdotp_matrix_so_convert(mxdorb, h0, dh0drk, d2h0drk2, nder,       &
      mxdorb)

! kdotp_matrix_so_convert has spin up in 2*i-1, Hao and S have spin up in 2*i

  do n = 1,3
    do j = 1,nbaslcao
    do i = 1,nbaslcao
      ctmp = dh0drk(2*i-1,2*j-1,n)
      dh0drk(2*i-1,2*j-1,n) = dh0drk(2*i  ,2*j  ,n)
      dh0drk(2*i  ,2*j  ,n) = ctmp
      ctmp = dh0drk(2*i-1,2*j  ,n)
      dh0drk(2*i-1,2*j  ,n) = dh0drk(2*i  ,2*j-1,n)
      dh0drk(2*i  ,2*j-1,n) = ctmp
    enddo
    enddo
  enddo

  deallocate(d2h0drk2)

  call zgemm('c','n', 2*nbaslcao, 2*nbaslcao, 2*mtxd, C_UM, hpsi_in,     &
      2*mxddim, psi_in, 2*mxddim, C_ZERO, Hao, 2*mxdorb)


  deallocate(xnlkb)
  deallocate(anlga)

  deallocate(anlspin)
  deallocate(anlso)
  deallocate(xnlkbspin)
  deallocate(xnlkbso)

  deallocate(hdiag)
  deallocate(isort)
  deallocate(qmod)
  deallocate(ekpg)

  deallocate(psi_in)
  deallocate(hpsi_in)

  deallocate(h0)
  deallocate(ev_fake)

  return

end subroutine ao_h_and_s_spin_orbit
