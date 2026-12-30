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

!>  Matrix elements of dH/dk at one k-point between the states without
!>  spin-orbit and between the spin-orbit states (spin-orbit in perturbation
!>  theory in the space of the neig states), with the spin-orbit energies,
!>  for the optical properties.  Prints the energies with and without spin-orbit.
!>
!>  \author       Carlos Loia reis, Jose Luis Martins, claude
!>  \version      5.14
!>  \date         30 December 2026.
!>  \copyright    GNU Public License v2

subroutine out_opt_so_pert(ipr, irk, rkpt, mtxd, icmplx, neig, psi, ei,  &
    isort, ekpg,                                                         &
    dh0drk, ei_so, dhso0drk,                                             &
    ng, kgv,                                                             &
    ntype, natom, rat, adot,                                             &
    nqnl, delqnl, vkb, nkb,                                              &
    lgks, vtaumsh, kmscr,                                                &
    mxdtyp, mxdatm, mxdlqp, mxddim, mxdbnd, mxdgve, mxdscr)

! Written 30 December 2026, from out_opt and out_opt_glk. claude
!
! dh0drk(m,n,j) = <psi_m| dH/drk_j |psi_n>, rk in lattice coordinates (kdotp_matrix).
! kdotp_matrix_so_pert and kdotp_matrix_so_convert give the hamiltonian with spin-orbit, hso0,
! and its derivative, dhso0drk, in the basis of the 2*neig products psi(:,n) x spin (2*n-1 spin
! up, 2*n spin down).  hso0 is diagonalized, hso0 vec_so = vec_so ei_so, and dhso0drk is rotated
! to vec_so^+ dhso0drk vec_so, as in out_band_onek, so that the energies ei_so and the matrix
! elements dhso0drk belong to the same spin-orbit states.
! spin_orbit_perturb diagonalizes the same matrix.  It is called for print_eig_so and, if ipr > 1,
! for the spin-orbit wave-functions (kinetic energies and components that are printed).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)
  integer, parameter          :: LMAX = 3                                !  hard coded max ang. mom.

! array dimensions

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of number of atoms of a given type
  integer, intent(in)                ::  mxdlqp                          !<  array dimension for local potential
  integer, intent(in)                ::  mxddim                          !<  array dimension of plane-waves
  integer, intent(in)                ::  mxdbnd                          !<  array dimension for number of bands
  integer, intent(in)                ::  mxdgve                          !<  array dimension of G-space vectors
  integer, intent(in)                ::  mxdscr                          !<  array dimension of vtaumsh

! input

  integer, intent(in)                ::  ipr                             !<  print option, 0 no printing, 1 eigenvalues, 2 eigenv+kin energy, >2 also components of eigenvectors (print_eig)
  integer, intent(in)                ::  irk                             !<  number of the k-point (header printed if irk = 1)
  real(REAL64), intent(in)           ::  rkpt(3)                         !<  k-point reciprocal lattice coordinates

  integer, intent(in)                ::  mtxd                            !<  wavefunction dimension
  integer, intent(in)                ::  icmplx                          !<  indicates if the structure factor is complex
  integer, intent(in)                ::  neig                            !<  number of wavefunctions
  complex(REAL64), intent(in)        ::  psi(mxddim,mxdbnd)              !<  wavefunctions without spin-orbit
  real(REAL64), intent(in)           ::  ei(mxdbnd)                      !<  eigenvalues without spin-orbit (Hartree)
  integer, intent(in)                ::  isort(mxddim)                   !<  G-vector corresponding to coefficient i of wavefunction
  real(REAL64), intent(in)           ::  ekpg(mxddim)                    !<  kinetic energy (hartree) of k+g-vector of row/column i

  integer, intent(in)                ::  ng                              !<  size of g-space
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  G-vectors in reciprocal lattice coordinates

  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  lattice coordinates of atom j of type i
  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in real space

  integer, intent(in)                ::  nqnl(mxdtyp)                    !<  number of points for pseudo interpolation for atom k
  real(REAL64), intent(in)           ::  delqnl(mxdtyp)                  !<  step used in the pseudo interpolation for atom k
  real(REAL64), intent(in)           ::  vkb(-2:mxdlqp,0:2*LMAX+1,-1:1,mxdtyp)  !<  (1/q**l) * KB nonlocal pseudo. for atom k, ang. mom. l. normalized to vcell, hartree
  integer, intent(in)                ::  nkb(0:2*LMAX+1,-1:1,mxdtyp)     !<  KB pseudo.  normalization for atom k, ang. mom. l

  logical, intent(in)                ::  lgks                            !<  generalized Kohn-Sham meta-GGA (vtau term)
  real(REAL64), intent(in)           ::  vtaumsh(mxdscr)                 !<  d (rho eps_xc) / d tau in the fft real space mesh (only used if lgks)
  integer, intent(in)                ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential fft mesh and fft mesh size

! output

  complex(REAL64), intent(out)       ::  dh0drk(mxdbnd,mxdbnd,3)         !<  d <Psi|H|Psi> d k without spin-orbit
  real(REAL64), intent(out)          ::  ei_so(2*mxdbnd)                 !<  spin-orbit eigenvalues (Hartree)
  complex(REAL64), intent(out)       ::  dhso0drk(2*mxdbnd,2*mxdbnd,3)   !<  d <Psi|H|Psi> d k between the spin-orbit states

! local allocatable arrays

  real(REAL64), allocatable          ::  ekpsi(:)                        !  kinetic energy of eigenvector i. (hartree)
  real(REAL64), allocatable          ::  ekpsi_so(:)                     !  kinetic energy of spin-orbit eigenvector i. (hartree), if ipr = 2
  complex(REAL64), allocatable       ::  psi_so(:,:)                     !  spin-orbit wavefunctions, if ipr > 1

  complex(REAL64), allocatable       ::  h0(:,:)                         !  <Psi|H|Psi> without spin-orbit
  complex(REAL64), allocatable       ::  d2h0drk2(:,:,:,:)               !  d^2 <Psi|H|Psi> d k^2 (not computed, nder = 1)

  complex(REAL64), allocatable       ::  hso0(:,:)                       !  <Psi|H|Psi> with spin-orbit
  complex(REAL64), allocatable       ::  d2hso0drk2(:,:,:,:)             !  d^2 <Psi|H|Psi> d k^2 (not computed, nder = 1)
  complex(REAL64), allocatable       ::  vec_so(:,:)                     !  eigenvectors of hso0 (spin-orbit states in the basis psi x spin)
  complex(REAL64), allocatable       ::  tmp1(:,:), tmp2(:,:)            !  work arrays for the rotation of dhso0drk

! local variables

  integer                            ::  nder                            !  order of the derivatives
  integer                            ::  info                            !  error flag of diag_c16
  logical                            ::  lpsiso                          !  if true spin_orbit_perturb calculates psi_so
  integer                            ::  nrka                            !  nrka < 0, k-point without label
  character(len=5)                   ::  labelk                          !  label of the k-point (not used)

! constants

  real(REAL64), parameter            ::  ZERO = 0.0_REAL64
  real(REAL64), parameter            ::  UM = 1.0_REAL64
  complex(REAL64), parameter         ::  C_ZERO = cmplx(ZERO,ZERO,REAL64)
  complex(REAL64), parameter         ::  C_UM = cmplx(UM,ZERO,REAL64)

! counters

  integer    ::  i, j, k


  allocate(ekpsi(mxdbnd))
  allocate(ekpsi_so(2*mxdbnd))
  allocate(psi_so(2*mxddim,2*mxdbnd))
  allocate(h0(mxdbnd,mxdbnd))
  allocate(hso0(2*mxdbnd,2*mxdbnd))
  allocate(vec_so(2*mxdbnd,2*mxdbnd))
  allocate(tmp1(2*mxdbnd,2*mxdbnd))
  allocate(tmp2(2*mxdbnd,2*mxdbnd))

  nrka = -1
  labelk = '     '
  lpsiso = .FALSE.
  if(ipr > 1) lpsiso = .TRUE.

! without spin-orbit

  nder = 1
  allocate(d2h0drk2(1,1,3,3))

  call kdotp_matrix(mtxd, neig, psi, ei, rkpt, isort, nder,              &
      h0, dh0drk, d2h0drk2,                                              &
      ng, kgv,                                                           &
      ntype, natom, rat, adot,                                           &
      nqnl, delqnl, vkb, nkb,                                            &
      lgks, vtaumsh, kmscr,                                              &
      mxdtyp, mxdatm, mxdlqp, mxddim, mxdbnd, mxdgve, mxdscr)

  deallocate(d2h0drk2)

  call kinetic_energy(neig, mtxd, ekpg, psi, ekpsi,                      &
      mxddim, mxdbnd)

  call print_eig(ipr, irk, labelk, nrka, rkpt,                           &
      mtxd, icmplx, neig, psi,                                           &
      adot, ei, ekpsi, isort, kgv,                                       &
      mxddim, mxdbnd, mxdgve)

! spin-orbit energies for printing

  call spin_orbit_perturb(rkpt, mtxd, isort,                             &
      neig, psi, ei, ei_so, psi_so, lpsiso,                              &
      ng, kgv,                                                           &
      nqnl, delqnl, vkb, nkb,                                            &
      ntype, natom, rat, adot,                                           &
      mxdtyp, mxdatm, mxdlqp, mxddim, mxdbnd, mxdgve)

  if(ipr == 2) then
    call kinetic_energy_so(neig, mtxd, ekpg, psi_so, ekpsi_so,           &
        mxddim, mxdbnd)
  endif

  call print_eig_so(ipr, irk, labelk, nrka, rkpt,                        &
      mtxd, neig, psi_so,                                                &
      adot, ei_so, ekpsi_so, isort, kgv,                                 &
      mxddim, mxdbnd, mxdgve)

! with spin-orbit, in the basis psi x spin

  nder = 1
  allocate(d2hso0drk2(1,1,3,3))

  call kdotp_matrix_so_pert(mtxd, neig, psi, ei, rkpt, isort, nder,      &
      hso0, dhso0drk, d2hso0drk2,                                        &
      ng, kgv,                                                           &
      ntype, natom, rat, adot,                                           &
      nqnl, delqnl, vkb, nkb,                                            &
      lgks, vtaumsh, kmscr,                                              &
      mxdtyp, mxdatm, mxdlqp, mxddim, mxdbnd, mxdgve, mxdscr)

  call kdotp_matrix_so_convert(neig, hso0, dhso0drk, d2hso0drk2,         &
      nder,                                                              &
      mxdbnd)

  deallocate(d2hso0drk2)

! spin-orbit states: energies and dH/dk in the same basis

  call diag_c16(2*neig, hso0, ei_so, vec_so, 2*mxdbnd, info)

  if(info /= 0) then
    write(6,*) '  Stopped in out_opt_so_pert:  diag_c16 failed'

    stop 23

  endif

  do k = 1,3
    do j = 1,2*neig
    do i = 1,2*neig
      tmp1(i,j) = dhso0drk(i,j,k)
    enddo
    enddo
    call zgemm('n','n', 2*neig, 2*neig, 2*neig, C_UM, tmp1,              &
         2*mxdbnd, vec_so, 2*mxdbnd, C_ZERO, tmp2, 2*mxdbnd)
    call zgemm('c','n', 2*neig, 2*neig, 2*neig, C_UM, vec_so,            &
         2*mxdbnd, tmp2, 2*mxdbnd, C_ZERO, tmp1, 2*mxdbnd)
    do j = 1,2*neig
    do i = 1,2*neig
      dhso0drk(i,j,k) = tmp1(i,j)
    enddo
    enddo
  enddo

  deallocate(ekpsi)
  deallocate(ekpsi_so)
  deallocate(psi_so)
  deallocate(h0)
  deallocate(hso0)
  deallocate(vec_so)
  deallocate(tmp1)
  deallocate(tmp2)

  return

end subroutine out_opt_so_pert
