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

!>  Calculates the self consistent potential and charge
!>  for kb pseudopotential with either an atomic orbital
!>  or plane wave basis set.
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         October 1993, 27 November 2026, 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine cpw_scf(flgaopw, iprglob, iguess, kmscr, kmeshxc,             &
      efermi, elects, exc, strxc, ealpha, lkpg, lsafescf,                &
      dims_, crys_, flags_, pwexp_, recip_, acc_, xc_, strfac_,          &
      vcomp_, pseudo_, atorb_, kpoint_, hamallk_, psiallk_,              &
      total_, ewald_, chdens_, psding_, filename_, spaceg_)


! version 4.0. 19 october 1993. jlm
! version 4.2  25 february 1999. jlm
! modified 17 april 1999
! modified (4f) 21 february 2000. jlm
! modified (chd) 24 july 2002. jlm
! modified (mixer_bfgs) 17 april 2006. jlm
! modified (average potential) 28 september 2013. jlm
! modified 19 november 2013. veffr(1). jlm
! Modified c19, f90, etc. October 2015. JLM
! Modified kmscr, 28 October 2015. JLM
! Modified lkplusg, October 2018. JLM
! Modified, documentations, 5 August 2019. JLM
! Modified, types, December 2019.  JLM
! Modified, dimension of ei, 18 February 2020. JLM
! Modified, h_kb_diag_all, 7 June 2020. JLM
! Modified, new test of mixer failure. 28 November 2020. JLM
! Modified, Warning for exceeded iterations. 14 December 2021. JLM
! Modified, indentation, avoid infinite loop on mixer failure. 2 and 9 April 2025. JLM
! Modified, reintroduced Broyden miximng. 29 September 2025. JLM
! Modified, itmix=-1 indicates restarting. 2 October 2025. JLM
! Modified, option to read/write wave-functions from/to disk. 12 October 2025. JLM
! Modified, do not use oldenergy if E_xc is not calculated. 14 October 2025. JLM
! Modified, calls xc_author_info, 22 November 2025. JLM
! Modified, do not keep data from first iteration if kinetic energy density is used. 25 November 2025. JLM
! Modified, cleanup of mixer at the end of self-consistency. 12 February 2026. JLM
! Modified size_kmscr. 24 September 2026. JLM+claude
! Modified, spaceg_ in input and passed to cpw_scf_loop_rho for tau_by_fft_stress. 29 September 2026. JLM+claude
!   xc on the mesh of the potential, dtau_dbdot to v_hartree_xc.  1 October 2026. JLM+claude
! kinetic_density_tfvw renamed tau_tfvw_stress. 3 October 2026. JLM+claude
! Meta-GGA tau from the wave-functions and core (no Thomas-Fermi-von Weizsacker
!   correction, options A and B removed), vtau from v_hartree_xc. 6 October 2026. JLM+claude
! Generalized Kohn-Sham meta-GGA: vtau in the hamiltonian, energy correction,
!   linear mixing and convergence of vtau. 6 October 2026. JLM+claude
! Anderson mixing of vtau. 7 October 2026. JLM+claude
! vcomp_%vtau is the input vtau of the hamiltonian (as veff), output in vtauout. 7 October 2026. JLM+claude
! pot_local with name of the quantity (printing). 12 October 2026. JLM+claude
! Logical assignments written as if statements. 12 October 2026. JLM+claude
! dtau_dadot (d tau / d adot at fixed volume) instead of dtau_dbdot. 13 October 2026. JLM+claude
! psding_ (pseudopotential quantities in G-space for the crystal). 14 October 2026. JLM+claude WARNING NEW API
! vtau also restarted when the mixing is restarted. 15 October 2026. JLM+claude
! Restart from lowest energy potential (no pmix), else in energy test, itmix = 1
!   in first iteration of meta-GGA. 15 October 2026. JLM+claude
! Restart after a jump of the potential uses vhxcoutlow, no repeated diagonalization. 15 October 2026. JLM+claude
! Harris-Foulkes etauvold with vtauin and tau of the previous iteration (was one iteration late). 9 November 2026. Lukas Bauer
! tau only for 1:ns (tauc_g, tau_val undefined above ns after a cell change). 9 November 2026. JLM+claude
! kmeshxc, mesh for exchange and correlation (MeshCutoff), local potential of H|psi>
!   from the first ns_wf stars. 27 November 2026. JLM+claude WARNING NEW API
! dtau_dadot (cpw_scf_loop_dtau) only once after the self-consistent loop,
!   to recalculate strxc. 6 December 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

  use cpw_variables

  implicit none

!  integer, parameter :: REAL64 = selected_real_kind(12)

! input

  type(dims_t)                       ::  dims_                           !<  array dimensions

!  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
!  integer, intent(in)                ::  mxdatm                          !<  array dimension of number of atoms of a given type
!  integer, intent(in)                ::  mxdlqp                          !<  array dimension for local potential
!  integer, intent(in)                ::  mxddim                          !<  array dimension of plane-waves
!  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
!  integer, intent(in)                ::  mxdnst                          !<  array dimension for g-space stars
!  integer, intent(in)                ::  mxdcub                          !<  array dimension for 3-index g-space
!  integer, intent(in)                ::  mxdnrk                          !<  size of k-points
!  integer, intent(in)                Text[expr,coords]::  mxdbnd                          !<  array dimension for number of bands
!  integer, intent(in)                ::  mxdlao                          !<  array dimension of orbital per atom type

  type(crys_t)                       ::  crys_                           !<  crystal structure

!  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in real space
!  integer, intent(in)                ::  ntype                           !<  number of types of atoms
!  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
!  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  lattice coordinates of atom j of type i

  type(flags_t)                      ::  flags_                          !<  computational flags

!  character(len=6), intent(in)       ::  flgpsd                          !<  type of pseudopotential
!  character(len=6), intent(in)       ::  flgscf                          !<  type of self consistent calculation '    PW','AO    ','AOJC  ','AOJCPW'
!  character(len=6), intent(in)       ::  flgmix                          !<  type of scf mixing.

  type(pwexp_t)                      ::  pwexp_                          !<  plane-wave expansion choices

  type(spaceg_t)                     ::  spaceg_                         !<  space group information

!  real(REAL64), intent(in)           ::  emax                            !<  largest kinetic energy included in hamiltonian diagonal. (hartree).
!  real(REAL64), intent(in)           ::  teleck                          !<  electronic temperature (in Kelvin)
!  logical, intent(in)                ::  lkplusg                         !<  If true use the previous G-vectors (same mtxd and isort)

  type(recip_t)                      ::  recip_                          !<  reciprocal space information

!  integer, intent(in)                ::  ng                              !<  total number of g-vectors with length less than gmax
!  integer, intent(in)                ::  kgv(3,dims_%mxdgve)             !<  i-th component (reciprocal lattice coordinates) of the n-th g-vector ordered by stars of increasing length
!  complex(REAL64), intent(in)        ::  phase(dims_%mxdgve)             !<  real part of the phase factor of G-vector n
!  real(REAL64), intent(in)           ::  conj(dims_%mxdgve)              !<  is -1 if one must take the complex conjugate of x*phase

!  integer, intent(in)                ::  ns                              !<  number os stars with length less than gmax
!  integer, intent(in)                ::  inds(dims_%mxdgve)              !<  star to which g-vector n belongs
!  integer, intent(in)                ::  kmax(3)                         !<  max value of kgv(i,n)
!  integer, intent(in)                ::  indv(dims_%mxdcub)              !<  kgv(i,indv(jadd)) is the g-vector associated with jadd. jadd is defined by the g-vector components and kmax
!  integer, intent(in)                ::  mstar(dims_%mxdnst)             !<  number of G-vectors in the j-th star
!  real(REAL64), intent(in)           ::  ek(dims_%mxdnst)                !<  kinetic energy (hartree) of g-vectors in star j

  type(xc_t)                         ::  xc_                             !<  exchange and correlation choice

!  character(len=*), intent(in)       ::  author                          !<  type of xc wanted (ca=pz , pbe, tbl)
!  real(REAL64), intent(in)           ::  tblaha                          !<  Tran-Blaha constant

  type(acc_t)                        ::  acc_                            !<  accuracy parameters

!  integer, intent(in)                ::  itmax                           !<  maximum number of iterations
!  integer                            ::  icdiagmax                       !<  maximum number of diagonalization  outer iterations
!  real(REAL64), intent(in)           ::  epscv                           !<  convergence criteria for PW calculations
!  real(REAL64), intent(in)           ::  epscvao                         !<  convergence criteria for AO calculations
!  real(REAL64), intent(in)           ::  epspsi                          !<  requested precision of the eigenvectors

  type(kpoint_t)                     ::  kpoint_                         !<  k-point data

!  integer, intent(in)                ::  nrk                             !<  number of k-points for integration in the irreducible wedge of the brillouin zone
!  real(REAL64), intent(in)           ::  rk(3,dims_%mxdnrk)               !<  component in lattice coordinates of the k-point in the mesh
!  real(REAL64), intent(in)           ::  wgk(dims_%mxdnrk)                !<  weight in the integration of k-point

!  integer, intent(inout)             ::  nband(dims_%mxdnrk)              !<  number of bands for each k-points

  type(strfac_t)                     ::  strfac_                         !<  structure factors

!  complex(REAL64), intent(in)        ::  sfact(dims_%mxdtyp,dims_%mxdnst)!<  real part of the structure factor
!  integer, intent(in)                ::  icmplx                          !<  indicates if the structure factor is complex

  type(pseudo_t)                     ::  pseudo_                          !<  pseudo-potential (Kleinman-Bylander)
  type(psding_t)                     ::  psding_                         !<  pseudopotential quantities in G-space for the crystal

!  CHECK THE CONSISTENCY   NQ <----> NQNL,  DELQ <----> DELQNL

!  integer, intent(in)                ::  nqnl(dims_%mxdtyp)                !<  number of points for the non-local pseudopotential interpolation
!  real(REAL64), intent(in)           ::  delqnl(dims_%mxdtyp)              !<  step used in the interpolation
!  real(REAL64), intent(in)  ::   vkb(-2:dims_%mxdlqp,0:3,-1:1,dims_%mxdtyp)!<  (1/q**l) * kb nonlocal pseudo. for atom k, ang. mom. l. normalized to vcell, hartree
!  integer, intent(in)                ::  nkb(0:3,-1:1,dims_%mxdtyp)        !<   kb pseudo.  normalization for atom k, ang. mom. l

!  real(REAL64), intent(in)           ::  ztot                            !<  total charge density (electrons/cell)

  type(atorb_t)                      ::  atorb_                          !<  atomic orbitals in G-space

!  integer, intent(in)                ::  norbat(dims_%mxdtyp)            !<  number of atomic orbitals for atom k
!  integer, intent(in)                ::  nqwf(dims_%mxdtyp)              !<  number of points for wavefunction interpolation for atom k
!  real(REAL64), intent(in)           ::  delqwf(dims_%mxdtyp)            !<  step used in the wavefunction interpolation for atom k
!  real(REAL64), intent(in)      ::  wvfao(-2:dims_%mxdlqp,dims_%mxdlao,dims_%mxdtyp)  !<  wavefunction for atom k, ang. mom. l (normalized to vcell)
!  integer, intent(in)                ::  lorb(dims_%mxdlao,dims_%mxdtyp) !<  angular momentum of orbital n of atom k

  type(enfrst_t)                     ::  total_                          !<  Total energy force stress

!  real(REAL64), intent(out)          ::  energy                          !<  total electronic(+ewald) energy.

  type(enfrst_t)                     ::  ewald_                          !<  Ewald energy force stress

!  real(REAL64), intent(in)           ::  enerew                          !<  Ewald energy

  type(vcomp_t)                      ::  vcomp_                          !<  Componemts of local potential

!  complex(REAL64), intent(in)        :: vion(dims_%mxdnst)               !<  ionic potential for the prototype G-vector in star j

!  complex(REAL64), intent(inout)     ::  vhar(dims_%mxdnst)              !<  Hartree potential for the prototype G-vector
!  complex(REAL64), intent(inout)     ::  vxc(dims_%mxdnst)               !<  exchange+correlation potential for the prototype G-vector

!  complex(REAL64), intent(out)       ::  veff(dims_%mxdnst)              !<  effective potential (local+Hartree+XC) for the prototype g-vector in star j

  type(chdens_t)                     ::  chdens_                         !<  charge densities

!  complex(REAL64), intent(inout)     ::  den(dims_%mxdnst)               !<  total charge density for the prototype G-vector
!  complex(REAL64), intent(in)        ::  denc(dims_%mxdnst)              !<  core charge density for the prototype G-vector

  type(hamallk_t)                    ::  hamallk_                        !<  hamiltonian size and indexation for all k-points

!  integer, intent(inout)             ::  mtxd_allk(dims_%mxdnrk)         !<  dimension of the hamiltonian for k-point n
!  integer,  intent(inout)            ::  isort_allk(dims_%mxddim,dims_%mxdnrk)  !<  G-vector associated with k+G vector i of hamiltonian for k-point n

  type(psiallk_t)                    ::  psiallk_                        !<  psi for all k-points

!  complex(REAL64), intent(inout)     :: psi_allk(dims_%mxddim,dims_%mxdbnd,dims_%mxdnrk)  !<  eigenvectors for all k-points

!  real(REAL64), intent(out)          ::  eig_allk(dims_%mxdnrk*dims_%mxdbnd)    !<  eigenvalue j, for all the k-points
!  real(REAL64), intent(out)          ::  occ_allk(dims_%mxdnrk*dims_%mxdbnd)    !<  fractional ocupation of level j, for all the k-points

  type(filename_t)                   ::  filename_                       !<  filenames

!  character(len=200)                 ::  pseudo_path                   !<  path to pseudopotentials
!  character(len=50)                  ::  pseudo_suffix                 !<  suffix for the pseudopotentials
!  integer                            ::  itape_pseudo                  !<  tape number to read pseudo
!  character(len=200)                 ::  save_psi_path                 !<  path to save psi files to disk
!  integer                            ::  itape_save_psi                !<  tape number to read and write psi.  If < 10 (default 0) do not use.


  real(REAL64), intent(in)           ::  ealpha                          !<  alpha term. (G=0)

  integer, intent(in)                ::  iprglob                         !<  Global printing level

  character(len=2), intent(in)       ::  flgaopw                         !<  type of calculation 'AO' or 'PW

! input and output

  integer, intent(inout)             ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential FFT mesh of H|psi> and fft mesh size
  integer, intent(in)                ::  kmeshxc(7)                      !<  max value of kgv(i,n) used for the FFT mesh of exchange and correlation and fft mesh size

  integer, intent(inout)             ::  iguess                          !<  tells if guess eigenvectors are available

  logical, intent(in)                ::  lkpg                            !<  If true use the previous G-vectors (same mtxd and isort)



! output

  real(REAL64), intent(out)          ::  efermi                          !<  Fermi energy (or highest occupied state)
  real(REAL64), intent(out)          ::  elects                          !<  electronic temperature*entropy (hartree)
  real(REAL64), intent(out)          ::  exc                             !<  total XC energy (int rho * e_XC in Hartree).
  real(REAL64), intent(out)          ::  strxc(3,3)                      !<  contribution of xc to the stress tensor (contravariant,Hartree)

  logical,  intent(out)              ::  lsafescf                        !<  is true if self-consistency was reached.

! local allocatable arrays

!  complex(REAL64), allocatable       ::  psi(:,:)

  complex(REAL64), allocatable       ::  vhxc(:)                         !  Hartre+xc potential that enters the diagonalization or after mixing
  complex(REAL64), allocatable       ::  vhxcout(:)                      !  Hartre+xc potential that comes out of the diagonalization
  complex(REAL64), allocatable       ::  delvhxc(:)                      !  After mixing vhxc = vhxc + delvhxc for next iteration

  complex(REAL64), allocatable       ::  rholap(:)
  complex(REAL64), allocatable       ::  tau(:)                          !  "kinetic energy density"
  complex(REAL64), allocatable       ::  tau_val(:)                      !  "kinetic energy density" for valence
  real(REAL64), allocatable          ::  dtau_dadot(:,:,:)               !  d tau / d adot at fixed volume for the tau passed to v_hartree_xc

  complex(REAL64), allocatable       ::  vhar_str(:), vxc_str(:)         !  outputs of v_hartree_xc not used after the loop (stress)
  complex(REAL64), allocatable       ::  vtau_str(:)                     !  output of v_hartree_xc not used after the loop (stress)
  real(REAL64)                       ::  exc_str, rhovxc_str             !  outputs of v_hartree_xc not used after the loop (stress)

  real(REAL64), allocatable          ::  ekl(:)                          !  kinetic energy of wave-function j, for all the k-points

  real(REAL64), allocatable          ::  vscr(:)                         !  screened potential in the FFT real space mesh

! generalized Kohn-Sham meta-GGA

  logical                            ::  lgks                            !  generalized Kohn-Sham (tau from the wave-functions)
  character(len=4)                   ::  xcbase                          !  meta-GGA functional used in xc_mgga
  character(len=4)                   ::  tausrc                          !  source of tau
  complex(REAL64), allocatable       ::  vtauin(:)                       !  input d (rho eps_xc) / d tau used in the hamiltonian (stars)
  complex(REAL64), allocatable       ::  vtauout(:)                      !  output d (rho eps_xc) / d tau from v_hartree_xc (stars)
  real(REAL64), allocatable          ::  vtaumsh(:)                      !  vtauin in the FFT real space mesh
  complex(REAL64), allocatable       ::  tauold(:)                       !  tau of the wave-functions of the previous iteration (stars)
  real(REAL64)                       ::  etauv                           !  int vtauin * tau of the wave-functions
  real(REAL64)                       ::  etauvold                        !  int vtauin * tau of the previous iteration (Harris-Foulkes)
  real(REAL64)                       ::  errvtau                         !  maximum change of vtau
  real(REAL64)                       ::  vtmax, vtmin                    !  maximum and minimum of vtau
  complex(REAL64), allocatable       ::  vtaumem(:,:)                    !  history of the Anderson mixing of vtau
  real(REAL64), parameter            ::  BETATAU = 0.5_REAL64            !  mixing coefficient of vtau
  integer, parameter                 ::  IDTAU = 3                       !  Anderson mixing of vtau with two previous iterations
  integer                            ::  itmixtau                        !  cycle number for the vtau mixer, itmixtau = 2 (re)starts the history
  complex(REAL64), allocatable       ::  vtaulow(:)                      !  vtau that entered the diagonalization that yelded the lowest energy
  complex(REAL64), allocatable       ::  vtauoutlow(:)                   !  vtau that came out of the diagonalization that yelded the lowest energy

  complex(REAL64), allocatable       ::  vhxclow(:)                      !  Hartre+xc potential that entered the diagonalization that yelded the lowest energy
  complex(REAL64), allocatable       ::  vhxcoutlow(:)                   !  Hartre+xc potential that came out of the diagonalization that yelded the lowest energy


! other variables

  integer                ::  mxdscr                                      !  array dimension for vscr
  integer                ::  mxdsxc                                      !  array dimension for the mesh of exchange and correlation

  integer                ::  mxdupd                                      !  array dimension for Jacobian update of scf potential
  integer                ::  mxdscf                                      !  array dimension of old scf-iteration information

  real(REAL64)           ::  epsconv                                     !  convergence criteria PW/AO

  integer                ::  minifail                                    !  minimum value of non-zero ifail, or 100 if all ifail is 0

  real(REAL64)           ::  vmax, vmin                                  !  maximum and minimum values of vscr
  real(REAL64)           ::  vmaxold, vminold                            !  old values of vmax,vmin
  integer                ::  nfailmix                                    !  number of mixer failures detected
  integer                ::  maxnfailmix                                 !  maximum number of corrections to mixer failures

  real(REAL64)           ::  eband                                       !  band energy (Hartree)
  real(REAL64)           ::  ektot                                       !  electron kinetic energy (Hartree)
  real(REAL64)           ::  bandwid                                     !  occupied band width estimate (Hartree)
  real(REAL64)           ::  penngap                                     !  Penn gap estimate (Hartree)
  real(REAL64)           ::  rhovxc                                      !  correction for XC energy (int rho * v_XC in Hartree).
  real(REAL64)           ::  errvhxc                                     !  maximum value of abs(vhxcout(i) - vhxc(i))

  integer                ::  ipr, iconv

  integer                ::  nsfft(3)
  integer                ::  mxdwrk

  real(REAL64)           ::  oldenergy                                   !  energy of the previous iteration
  real(REAL64)           ::  enerlow                                     !  lowest energy in previous scf iterations
  real(REAL64)           ::  emix                                        !  energy of the input potential of the mixer
  logical                ::  ljump                                       !  mixer restarted in this iteration after a jump of the potential
  real(REAL64)           ::  eharrfou                                    !  total energy of the Harris-Weinert-Foulkes functional

  integer                ::  itmix                                       !  iteration number for mixer, itmix = -1 indicates a reset.
  integer                ::  itlow                                       !  iteration number with lower energy
  integer                ::  itmixabs                                    !  abs(itmix)

  real(REAL64)           ::  tin, tout


  logical                ::  lxccalc                                     !  exchange energy calculated.  False in Tran-Blaha, etc...
  logical                ::  lxclda, lxcgga, lxcmgga, lxcmggavxc         !  family of xc functionals
  logical                ::  lxcgrad, lxclap, lxctau, lxctb09            !  properties of xc functionals
  logical                ::  lkincalc                                    !  Indicates that the kinetic energy density has been calculated.

! counters

  integer       ::  i
  integer       ::  iter

! parameters

  real(REAL64), parameter     ::  ZERO = 0.0_REAL64
  real(REAL64), parameter     ::  UM = 1.0_REAL64
  real(REAL64), parameter     ::  DELTA = 1.0_REAL64                     !  criterium for divergence  HARD CODED HARD CODED
  complex(REAL64), parameter  ::  C_ZERO = cmplx(ZERO,ZERO,REAL64)
  real(REAL64), parameter     ::  EPS = 1.0E-10_REAL64


! You can reduce mxdupd,mxdscf in the unlikey case this takes too much
! memory (linear in number of atoms, only relevant for very old machines)

  mxdupd = max(dims_%mxdnst/10,min(dims_%mxdnst,100))

!  mxdupd = dims_%mxdnst

  mxdscf = min(acc_%itmax,20)

! mixing maybe restarted if problems are detected, but not too many times

  nfailmix = 0
  maxnfailmix = min(max(1,mxdscf/5),10)

! properties of xc functionals

  call xc_author_family(xc_%author, lxclda, lxcgga, lxcmgga, lxcmggavxc)

  call xc_author_tau(xc_%author, xcbase, tausrc)
  lgks = .FALSE.
  if(lxcmgga .and. tausrc == 'PSI ') lgks = .TRUE.

  call xc_author_info(xc_%author, lxcgrad, lxclap, lxctau, lxctb09, lxccalc)

  lkincalc = .FALSE.

! allocations

  allocate(ekl(dims_%mxdnrk*dims_%mxdbnd))

  allocate(vhxc(dims_%mxdnst))
  allocate(vhxcout(dims_%mxdnst))
  allocate(delvhxc(dims_%mxdnst))

  allocate(vhxclow(dims_%mxdnst))
  allocate(vhxcoutlow(dims_%mxdnst))

  call size_fft(kmscr,nsfft,mxdscr,mxdwrk)
  call size_fft(kmeshxc,nsfft,mxdsxc,mxdwrk)

  allocate(vscr(mxdscr))

  do i=1,recip_%ns
    vhxc(i) = vcomp_%vxc(i) + vcomp_%vhar(i)
  enddo

! vtau (zero in the first iteration, as tau is not yet known)

  allocate(vtauin(dims_%mxdnst))
  allocate(vtauout(dims_%mxdnst))
  allocate(tauold(dims_%mxdnst))
  allocate(vtaumsh(mxdscr))
  allocate(vtaumem(dims_%mxdnst,4))
  allocate(vtaulow(dims_%mxdnst))
  allocate(vtauoutlow(dims_%mxdnst))
  do i = 1,recip_%ns
    vtauin(i) = C_ZERO
    tauold(i) = C_ZERO
    vtaulow(i) = C_ZERO
    vtauoutlow(i) = C_ZERO
  enddo
  vtaumem(:,:) = C_ZERO
  vtaumsh(:) = ZERO
  etauv = ZERO
  etauvold = ZERO

  if(flags_%flgscf /= '    PW' .and. flags_%flgscf /= 'AO    ' .and.     &
     flags_%flgscf /= 'AOJC  ' .and. flags_%flgscf /= 'AOJCPW') then

    write(6,*)
    write(6,'("    STOPPED in scf_kb_c16:   unknown type ",              &
       &      " of scf flag  ",a6)') flags_%flgscf

    stop 15

  endif


  if(flgaopw == 'PW') then
    epsconv = acc_%epscv
  elseif(flgaopw == 'AO') then
    epsconv = acc_%epscvao
  endif


  call zesec(tin)

! start of self-consistent cycles
! *******************************

  lsafescf = .FALSE.
  itmix = 1
  itlow = 0
  itmixtau = 2

  do iter = 1,acc_%itmax

!   do until convergence

!   calculates local potential in fft mesh


    do i=1,recip_%ns
      vcomp_%veff(i) = vcomp_%vion(i) + vhxc(i)
    enddo

    ipr = 0
    if(iprglob > 1) ipr = 1
    if(iprglob == 4) ipr = 2


    call pot_local(ipr, 'local potential',                               &
        vscr, vmax, vmin, vcomp_%veff, kmscr, recip_%kmax_wf,            &
        recip_%ng_wf, recip_%kgv, recip_%phase, recip_%conj,             &
        recip_%ns_wf, recip_%inds,                                       &
        mxdscr, dims_%mxdgve, dims_%mxdnst)

!   checks if there is a problem, restart the convergence procedure

!   With functionals with kinetic energy density, first iteration is
!   with a different functional.  Mixer starts again in second iteration.

    if(iter == 2 .and. lxctau) itmix =  1

    ljump = .FALSE.

    if(itmix > 2) then
      if((abs(vmin-vminold) > DELTA .or. abs(vmax-vmaxold) > DELTA)      &
              .and. itmix /= itlow+1) then

        if(nfailmix < maxnfailmix) then

          write(6,*)
          write(6,'("   Restarted in cpw_scf:  cycle is diverging",      &
             &      " local potential jumped by",g14.6)')                &
                    max(abs(vmin-vminold),abs(vmax-vmaxold))

          nfailmix = nfailmix + 1
          ljump = .TRUE.

!         restarts the mixers (itmix = -1, smaller mixing coefficients) from
!         the input and output potentials of the lowest energy iteration,
!         which becomes the first iteration of the new mixer history.
!         No diagonalization is repeated.

          do i = 1,recip_%ns
            vhxc(i) = vhxclow(i)
          enddo
          do i = 1,recip_%ns
            vhxcout(i) = vhxcoutlow(i)
          enddo

          if(flags_%flgmix == 'BROYD1') then

            call mixer_broyden1_c16(-1, crys_%adot, pseudo_%ztot,        &
                recip_%ng, recip_%phase, recip_%conj, recip_%ns,         &
                recip_%mstar, recip_%ek,                                 &
                vhxc, vhxcout, delvhxc,                                  &
                dims_%mxdgve, dims_%mxdnst, mxdupd, mxdscf)

          else

            call mixer_bfgs_c16(-1, lxccalc, crys_%adot, pseudo_%ztot,   &
                bandwid, penngap, enerlow,                               &
                recip_%ng, recip_%phase, recip_%conj, recip_%ns,         &
                recip_%mstar, recip_%ek,                                 &
                vhxc, vhxcout, delvhxc,                                  &
                dims_%mxdgve, dims_%mxdnst, mxdupd, mxdscf)

          endif

          do i = 2,recip_%ns
            vhxc(i) = vhxc(i) + delvhxc(i)
          enddo
          vhxc(1) = vhxcout(1)

!         same for vtau, restarts its mixing history

          if(lgks) then

            do i = 1,recip_%ns
              vtauin(i) = vtaulow(i)
            enddo
            do i = 1,recip_%ns
              vtauout(i) = vtauoutlow(i)
            enddo

            call mixer_anderson_c16(2, IDTAU, BETATAU,                   &
                vtauout, vtauin, vtaumem,                                &
                recip_%ns, recip_%mstar, dims_%mxdnst)
            itmixtau = 3

          endif

!         this iteration is the second of the new mixer history

          itmix = 2
          itlow = 1

          do i=1,recip_%ns
            vcomp_%veff(i) = vcomp_%vion(i) + vhxc(i)
          enddo

          call pot_local(ipr, 'local potential',                         &
              vscr, vmax, vmin, vcomp_%veff, kmscr, recip_%kmax_wf,      &
              recip_%ng_wf, recip_%kgv, recip_%phase, recip_%conj,       &
              recip_%ns_wf, recip_%inds,                                 &
              mxdscr, dims_%mxdgve, dims_%mxdnst)

          else

            write(6,'("   STOPPED in cpw_scf:  cycle is diverging",      &
               &      " local potential jumped by",g14.6)')              &
                      max(abs(vmin-vminold),abs(vmax-vmaxold))
            write(6,'("   and maximum number of restarts exceeded")')

            stop 16

        endif

      endif
    endif

    vmaxold = vmax
    vminold = vmin

!   vtau used in the hamiltonian (as veff, saved for post-processing)

    do i=1,recip_%ns
      vcomp_%vtau(i) = vtauin(i)
    enddo

!   vtau in the fft mesh, 1 + vtau must be positive

    if(lgks) then

      call pot_local(0, 'KE density potential',                          &
          vtaumsh, vtmax, vtmin, vtauin, kmscr,  recip_%kmax_wf,         &
          recip_%ng_wf, recip_%kgv, recip_%phase,                        &
          recip_%conj, recip_%ns_wf, recip_%inds,                        &
          mxdscr, dims_%mxdgve, dims_%mxdnst)

      if(UM + vtmin <= ZERO) then
        write(6,*)
        write(6,'("   STOPPED in cpw_scf:  1 + vtau is not positive, ",  &
           &      "minimum of vtau = ",f14.6)') vtmin
        write(6,*)

        stop 17

      endif

    endif

!   first loop over k-points. calculate wave-function psi and related quantities


    call cpw_scf_loop_psi(iprglob, iter, minifail,                       &
        flgaopw, iguess,  lkpg,                                          &
        kmscr, vscr, ekl,                                                &
        lgks, vtauin, vtaumsh,                                           &
        dims_, crys_, flags_, pwexp_, recip_, acc_, strfac_,             &
        vcomp_, pseudo_, atorb_, kpoint_, hamallk_, psiallk_, filename_, &
        mxdscr)


!   finds the fermi level

    ipr = iprglob

    call fermi_level(psiallk_%eig_allk, pseudo_%ztot ,pwexp_%teleck,     &
        kpoint_%nrk, kpoint_%wgk, kpoint_%nband,                         &
        psiallk_%occ_allk, efermi, eband, elects, bandwid, penngap,      &
        dims_%mxdnrk, dims_%mxdbnd)

    call print_fermi_occup(ipr, psiallk_%eig_allk, pwexp_%teleck,        &
        kpoint_%nrk, kpoint_%wgk, kpoint_%nband,                         &
        psiallk_%occ_allk, efermi, eband, elects, bandwid, penngap,      &
        dims_%mxdnrk, dims_%mxdbnd)

!  calculates the Harris-Foulkes functional energy

!   The input density of the Harris-Foulkes functional is the density
!   of the previous iteration (chdens_%den, exc), so the double counting
!   term is int vtauin * tau of the previous iteration (tauold), with the
!   vtauin of this iteration's hamiltonian.

    etauvold = ZERO
    if(lgks) then
      etauvold = real(vtauin(1),REAL64)*real(tauold(1),REAL64)
      do i = 2,recip_%ns
        etauvold = etauvold + recip_%mstar(i)*real(vtauin(i)*conjg(tauold(i)),REAL64)
      enddo
    endif

    if(abs(itmix) /= 1 .and. .not. ljump) then
      call harris_weinert_foulkes(eharrfou, eband, etauvold, exc,        &
          ewald_%energy,                                                 &
          recip_%ns, recip_%mstar, recip_%ek,                            &
          vhxc, chdens_%den,                                             &
          crys_%adot,                                                    &
          dims_%mxdnst)
    endif

!   initializes charge density

    do i=1,recip_%ns
      chdens_%den(i) = C_ZERO
    enddo

    allocate(tau(dims_%mxdnst))
    allocate(tau_val(dims_%mxdnst))
    allocate(dtau_dadot(3,3,mxdsxc))
    dtau_dadot(:,:,:) = ZERO

    if(lxctau) then
      do i = 1,recip_%ns
        tau(i) = C_ZERO
        tau_val(i) = C_ZERO
      enddo
      lkincalc = .TRUE.
    endif

!   second loop over k-points, calculates charge density rho (and tau)


    call cpw_scf_loop_rho(ektot, ekl, lxctau, tau_val,                   &
        dims_, crys_, recip_, kpoint_, hamallk_, psiallk_,               &
        chdens_, filename_)

!   calculates laplacian of rho

    allocate(rholap(dims_%mxdnst))

    if(lxclap) then

      call lap_rho(chdens_%den, rholap, crys_%adot,                      &
          recip_%ng, recip_%kgv, recip_%phase, recip_%conj, recip_%ns,   &
          recip_%inds, recip_%mstar,                                     &
          dims_%mxdgve, dims_%mxdnst)


    endif

!   tau of the wave-functions and of the core.  For meta-GGA
!   generalized Kohn-Sham (tau from the wave-functions) the dependence
!   of tau on the metric is used in the stress.  dtau_dadot is only for
!   the wave-functions, the core tau contribution to forces and stress
!   (psding_%tnc, psding_%dtauc) is in for_str_local_force/stress.
!   In the iterations dtau_dadot = 0, strxc is recalculated after the loop.

    if(lxctau) then
      if(lxcmgga) then
        tau(1:recip_%ns) = tau_val(1:recip_%ns) + psding_%tauc_g(1:recip_%ns)
      else
        tau(1:recip_%ns) = tau_val(1:recip_%ns)
      endif
    endif

!   calculates the screening potential

    ipr = 0
    if(iprglob > 1) ipr = 1
    if(iprglob == 4) ipr = 2

    call v_hartree_xc(ipr, xc_%author, xc_%tblaha, lkincalc,             &
        crys_%adot, kmeshxc, exc, strxc, rhovxc,                         &
        vcomp_%vhar, vcomp_%vxc, vtauout,                                &
        chdens_%den, psding_%denc, rholap, tau, dtau_dadot,              &
        recip_%ng, recip_%kgv, recip_%phase, recip_%conj, recip_%ns,     &
        recip_%inds, recip_%kmax, recip_%mstar, recip_%ek,               &
        dims_%mxdgve, dims_%mxdnst, mxdsxc)

!   int vtau * tau of the wave-functions, for the total energy.
!   tau is kept in tauold for the Harris-Foulkes of the next iteration.

    etauv = ZERO
    if(lgks) then
      etauv = real(vtauin(1),REAL64)*real(tau_val(1),REAL64)
      do i = 2,recip_%ns
        etauv = etauv + recip_%mstar(i)*real(vtauin(i)*conjg(tau_val(i)),REAL64)
      enddo
      do i = 1,recip_%ns
        tauold(i) = tau_val(i)
      enddo
    endif

    deallocate(tau)
    deallocate(tau_val)
    deallocate(dtau_dadot)
    deallocate(rholap)

    do i=1,recip_%ns
      vhxcout(i) = vcomp_%vxc(i) + vcomp_%vhar(i)
    enddo

!   calculates the total energy and checks for convergence

    ipr = 0
    if(iprglob == 1) ipr = -5
    if(iprglob == 2) ipr = -20
    if(iprglob > 2) ipr = 20

    if(iter /= 1) oldenergy = total_%energy

    itmixabs = abs(itmix)
    if(ljump) itmixabs = 1
    call total_ks_energy(ipr, strfac_%icmplx, iter, itmixabs, eharrfou,  &
        iconv, errvhxc, epsconv,                                         &
        total_%energy, eband, etauv, ektot, exc, ealpha, ewald_%energy,  &
        recip_%ng, recip_%kgv, recip_%ns, recip_%mstar, recip_%ek,       &
        vcomp_%vion, vhxc, vhxcout, chdens_%den,                         &
        pseudo_%ztot, crys_%adot,                                        &
        dims_%mxdgve, dims_%mxdnst)

!   convergence of vtau

    if(lgks) then
      errvtau = ZERO
      do i = 1,recip_%ns
        errvtau = max(errvtau, abs(vtauout(i) - vtauin(i)))
      enddo
      if(errvtau > epsconv) iconv = 0
      if(iprglob > 1) then
        write(6,'("  maximum change of vtau = ",es12.4,"   etauv = ",f16.8)') errvtau, etauv
      endif
    endif

!   detects problems in convergence

    if(abs(itmix) == 1) then

      enerlow = total_%energy
      itlow = itmix
      do i = 1,recip_%ns
        vhxclow(i) = vhxc(i)
      enddo
      do i = 1,recip_%ns
        vhxcoutlow(i) = vhxcout(i)
      enddo
      if(lgks) then
        do i = 1,recip_%ns
          vtaulow(i) = vtauin(i)
          vtauoutlow(i) = vtauout(i)
        enddo
      endif

    else

      if(lxccalc) then

        if(total_%energy < enerlow) then

          enerlow = total_%energy
          itlow = itmix
          do i = 1,recip_%ns
            vhxclow(i) = vhxc(i)
          enddo
          do i = 1,recip_%ns
            vhxcoutlow(i) = vhxcout(i)
          enddo
          if(lgks) then
            do i = 1,recip_%ns
              vtaulow(i) = vtauin(i)
              vtauoutlow(i) = vtauout(i)
            enddo
          endif

        elseif(oldenergy < total_%energy - 0.01*abs(oldenergy)           &
               .and. itmix > 2) then

          if(nfailmix < maxnfailmix) then

            write(6,*)
            write(6,'("   Restarted in cpw_scf:  cycle is diverging",    &
               &      " energy increased by",g14.6)') total_%energy - oldenergy

            itmix = -1
            itlow = 1
            nfailmix = nfailmix + 1

!           restarts from the lowest energy potentials.  The cycle is not
!           repeated as the mixer restarts with smaller mixing coefficients.

            do i = 1,recip_%ns
              vhxc(i) = vhxclow(i)
            enddo
            do i = 1,recip_%ns
              vhxcout(i) = vhxcoutlow(i)
            enddo

            if(lgks) then
              do i = 1,recip_%ns
                vtauin(i) = vtaulow(i)
              enddo
              do i = 1,recip_%ns
                vtauout(i) = vtauoutlow(i)
              enddo
              itmixtau = 2
            endif

          else

            write(6,*)
            write(6,'("   STOPPED in cpw_scf:  cycle is diverging",      &
               &      " energy increased by",g14.6)') total_%energy - oldenergy
            write(6,'("   and maximum number of restarts exceeded")')

            stop 18

          endif

        endif

      endif

    endif

!   accelarates self-consistency

    ipr = 0
    if(iprglob == 4) ipr = 1

    emix = total_%energy
    if(itmix == -1) emix = enerlow

    if(flags_%flgmix == 'BROYD1') then

      call mixer_broyden1_c16(itmix, crys_%adot, pseudo_%ztot,           &
          recip_%ng, recip_%phase, recip_%conj, recip_%ns,               &
          recip_%mstar, recip_%ek,                                       &
          vhxc, vhxcout, delvhxc,                                        &
          dims_%mxdgve, dims_%mxdnst, mxdupd, mxdscf)

    else

      call mixer_bfgs_c16(itmix, lxccalc, crys_%adot, pseudo_%ztot,      &
          bandwid, penngap, emix,                                        &
          recip_%ng, recip_%phase, recip_%conj, recip_%ns,               &
          recip_%mstar, recip_%ek,                                       &
          vhxc, vhxcout, delvhxc,                                        &
          dims_%mxdgve, dims_%mxdnst, mxdupd, mxdscf)

    endif

    do i = 2,recip_%ns
      vhxc(i) = vhxc(i) + delvhxc(i)
    enddo


!   average potential

    vhxc(1) = vhxcout(1)

!   Anderson mixing of vtau (including G=0).  The history is restarted
!   in the second iteration, as the first one starts with vtau = 0,
!   and when the mixing of vhxc is restarted.

    if(lgks) then
      if(iter <= 2) itmixtau = 2
      call mixer_anderson_c16(itmixtau, IDTAU, BETATAU,                  &
          vtauout, vtauin, vtaumem,                                      &
          recip_%ns, recip_%mstar, dims_%mxdnst)
      itmixtau = itmixtau + 1
    endif


    call zesec(tout)
    if(iprglob > 1) then
      write(6,'("  computing time for iteration ",i5,3x,f12.3)')         &
           iter,tout-tin
    endif
    tin = tout

    if(iconv == 1 .and. iter > 1) exit

!   end of self consistent loop

    itmix = abs(itmix) + 1

  enddo

! d tau / d adot of the wave-functions (sum over the full k-mesh) is only
! needed for the exchange and correlation stress.  It is calculated once,
! with the wave-functions of the last iteration, and strxc is recalculated
! with the density and tau (tauold) of the last iteration.  The other
! outputs of v_hartree_xc are those of the last iteration and are not kept.

  if(lgks) then

    allocate(tau(dims_%mxdnst))
    allocate(rholap(dims_%mxdnst))
    allocate(dtau_dadot(3,3,mxdsxc))
    allocate(vhar_str(dims_%mxdnst))
    allocate(vxc_str(dims_%mxdnst))
    allocate(vtau_str(dims_%mxdnst))

    call cpw_scf_loop_dtau(kmeshxc, dtau_dadot, mxdsxc,                  &
        dims_, crys_, spaceg_, recip_, kpoint_, hamallk_, psiallk_,      &
        filename_)

    if(lxclap) then

      call lap_rho(chdens_%den, rholap, crys_%adot,                      &
          recip_%ng, recip_%kgv, recip_%phase, recip_%conj, recip_%ns,   &
          recip_%inds, recip_%mstar,                                     &
          dims_%mxdgve, dims_%mxdnst)

    endif

    tau(1:recip_%ns) = tauold(1:recip_%ns) + psding_%tauc_g(1:recip_%ns)

    call v_hartree_xc(0, xc_%author, xc_%tblaha, lkincalc,               &
        crys_%adot, kmeshxc, exc_str, strxc, rhovxc_str,                 &
        vhar_str, vxc_str, vtau_str,                                     &
        chdens_%den, psding_%denc, rholap, tau, dtau_dadot,              &
        recip_%ng, recip_%kgv, recip_%phase, recip_%conj, recip_%ns,     &
        recip_%inds, recip_%kmax, recip_%mstar, recip_%ek,               &
        dims_%mxdgve, dims_%mxdnst, mxdsxc)

    deallocate(tau)
    deallocate(rholap)
    deallocate(dtau_dadot)
    deallocate(vhar_str)
    deallocate(vxc_str)
    deallocate(vtau_str)

  endif

! cleanup of mixer

  if(flags_%flgmix == 'BROYD1') then

    call mixer_broyden1_c16( -2, crys_%adot, pseudo_%ztot,             &
        recip_%ng, recip_%phase, recip_%conj, recip_%ns,               &
        recip_%mstar, recip_%ek,                                       &
        vhxc, vhxcout, delvhxc,                                        &
        dims_%mxdgve, dims_%mxdnst, mxdupd, mxdscf)

  else

    call mixer_bfgs_c16( -2 , lxccalc, crys_%adot, pseudo_%ztot,       &
        bandwid, penngap, total_%energy,                               &
        recip_%ng, recip_%phase, recip_%conj, recip_%ns,               &
        recip_%mstar, recip_%ek,                                       &
        vhxc, vhxcout, delvhxc,                                        &
        dims_%mxdgve, dims_%mxdnst, mxdupd, mxdscf)

  endif

  deallocate(ekl)

  deallocate(vhxc)
  deallocate(vhxcout)
  deallocate(delvhxc)

  deallocate(vhxclow)
  deallocate(vhxcoutlow)

  deallocate(vscr)
  deallocate(vtauin)
  deallocate(vtauout)
  deallocate(tauold)
  deallocate(vtaumsh)
  deallocate(vtaumem)
  deallocate(vtaulow)
  deallocate(vtauoutlow)

! if self-consistency not reached

  if(iconv == 0) then
    write(6,*)
    write(6,'("   WARNING:  scf_kb_c16   maximum number of ",       &
       &      "iterations exceeded: ",i6)') acc_%itmax
    write(6,*)
  else
    if(minifail == 100) then
      lsafescf = .TRUE.
    elseif(minifail > 3) then
      lsafescf = .TRUE.
      write(6,*)
      write(6,'("   WARNING:  diagonalization had only ",i3,        &
         &      " accurate digits")') minifail
      write(6,*)
    endif
  endif

  return

end subroutine cpw_scf

