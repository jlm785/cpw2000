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


!>  Define main variables and types for main cpw program
!>
!>  \author       Jose Luis Martins and many others
!>  \version      5.13
!>  \date         November   2019, 14 December 2026.
!>  \copyright    GNU Public License v2

module cpw_variables

! vcomp_%vtau, vtau for the generalized Kohn-Sham meta-GGA. 6 October 2026. JLM+claude
! pseudo_%tnc, pseudo_%dtauc, core tau in forces and stress. 6 October 2026. JLM+claude
! pseudo_t split, psding_t with the pseudopotential quantities in the crystal,
!   denc and tauc_g moved from chdens_t, nq, delq, vkb renamed nqnl, delqnl, vkbraw. 14 October 2026. JLM+claude
! pwexp_%esmear, smearing of the kinetic energy cutoff. 15 October 2026. JLM+claude
! filename_%file_restart, filename_%iotape_restart. 16 October 2026. JLM+claude
! atorb_t with several atomic basis sets (old new_atorb_t), jbset. 16 October 2026. JLM+claude
! kpoint_%mpgrid, kpoint_%mpshift, kpoint_%kmat, general Monkhorst-Pack mesh. 19 November 2026. JLM+claude
! pwexp_%emesh, pwexp_%lmesh (MeshCutoff), recip_%ng_wf, ns_wf, kmax_wf, flags_%flgold,
!   pseudo_%iecut (suggested cutoffs). 27 November 2026. JLM+claude
! pwexp_%lxcmesh removed. 8 December 2026. JLM+claude
! moldyn_%strtol, criterion for the stress. 14 December 2026. JLM+claude


  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)


! dimensions

  type  ::  dims_t

    integer                            ::  mxdtyp                        !<  array dimension of types of atoms
    integer                            ::  mxdatm                        !<  array dimension of number of atoms of a given type

    integer                            ::  mxdgve                        !<  array dimension for g-space vectors
    integer                            ::  mxdnst                        !<  array dimension for g-space stars
    integer                            ::  mxdcub                        !<  array dimension for 3-index g-space

    integer                            ::  mxdlqp                        !<  array dimension for local potential

    integer                            ::  mxdset                        !<  array dimension for number of basis sets
    integer                            ::  mxdlao                        !<  array dimension of orbital per atom type

    integer                            ::  mxdnrk                        !<  array dimension for number of k-points

    integer                            ::  mxdbnd                        !<  array dimension for the number of bands
    integer                            ::  mxddim                        !<  array dimension for the hamiltonian
    integer                            ::  mxdsml                        !<  array dimension for the small hamiltonian

  end type dims_t


! computational flags

  type  ::  flags_t

    character(len=4)                   ::  flgdal                        !<  controls use of dual approximation
    character(len=6)                   ::  flgscf                        !<  type of self consistent field and diagonalization
    character(len=6)                   ::  flgpsd                        !<  type of pseudopotential
    character(len=6)                   ::  flgcal                        !<  type of calculation
    character(len=6)                   ::  flgold                        !<  type of calculation of the restarted run if flgcal = RSTRT, otherwise flgcal
    character(len=6)                   ::  flgkeat                       !<  adds keating force field correction to energy
    character(len=6)                   ::  flgmix                        !<  choice of potential mixing

  end type flags_t


! crystal structure

  type  ::  crys_t

    real(REAL64)                       ::  alatt                         !<  lattice constant

    real(REAL64)                       ::  adot(3,3)                     !<  metric in direct space in atomic units (Bohr radius)

    integer                            ::  ntype                         !<  number of types of atoms
    integer, allocatable               ::  natom(:)                      !<  number of atoms of type i
    real(REAL64), allocatable          ::  rat(:,:,:)                    !<  lattice coordinates of atom j of type i
    real(REAL64), allocatable          ::  atmass(:)                     !<  atomic mass of atoms of type i
    character(len=2), allocatable      ::  nameat(:)                     !<  chemical symbol for the type i

  end type crys_t


! exchange and correlation choice

  type  ::  xc_t

    character(len=4)                   ::  author                        !<  type of xc wanted (ca=pz , pw92 , pbe,...)
    real(REAL64)                       ::  tblaha                        !<  Tran-Blaha constant

  end type xc_t

! plane-wave expansion

  type  ::  pwexp_t

    real(REAL64)                       ::  emax                          !<  kinetic energy cutoff of plane wave expansion (Hartree).
    real(REAL64)                       ::  esmear                        !<  smearing of the kinetic energy cutoff (Hartree), no smearing if zero
    real(REAL64)                       ::  ecutxcmesh                    !<  largest G^2/2 (Hartree) on the mesh for exchange and correlation (MeshCutoff), <= 0 in cpw.in: set from the pseudopotentials
    real(REAL64)                       ::  teleck                        !<  Temperature of electrons (kelvin)

    integer                            ::  nbandin                       !<  target for number of bands

    logical                            ::  lkplusg                       !<  If true use the previous G-vectors (same mtxd and isort) when epskplusg > error
    real(REAL64)                       ::  epskplusg                     !<  criteria for switching to fixed k+G

  end type pwexp_t


! accuracy parameters

  type  ::  acc_t

    integer                            ::  itmax                         !<  maximum number of self-consistent iterations
    integer                            ::  icdiagmax                     !<  maximum number of diagonalization  outer iterations
    real(REAL64)                       ::  epscv                         !<  convergence criterium for self-consistency
    real(REAL64)                       ::  epscvao                       !<  convergence criterium for self-consistency in atomic orbitals
    real(REAL64)                       ::  epspsi                        !<  convergence criterium for diagonalization

  end type acc_t


! space group information

  type  ::  spaceg_t

    integer                            ::  ntrans                        !<  number of symmetry operations in the factor group
    integer                            ::  mtrx(3,3,48)                  !<  rotation matrix (in reciprocal lattice coordinates) for the k-th symmetry operation
    real(REAL64)                       ::  tnp(3,48)                     !<  2*pi* i-th component (in lattice coordinates) of the fractional translation vector of the k-th symmetry operation

  end type spaceg_t


! reciprocal space

  type  ::  recip_t

!    real(REAL64)                       ::  emax                          !<  kinetic energy cutoff of plane wave expansion (Hartree).
    integer                            ::  ng                            !<  total number of G-vectors with length less than gmax
    integer, allocatable               ::  kgv(:,:)                      !<  i-th component (reciprocal lattice coordinates) of the n-th G-vector ordered by stars of increasing length
    complex(REAL64), allocatable       ::  phase(:)                      !<  phase factor of G-vector n
    real(REAL64), allocatable          ::  conj(:)                       !<  is -1 if one must take the complex conjugate of x*phase
    integer                            ::  ns                            !<  number os stars with length less than gmax
    integer, allocatable               ::  inds(:)                       !<  star to which G-vector n belongs
    integer                            ::  kmax(3)                       !<  max value of |kgv(i,n)|
    integer                            ::  ng_wf                         !<  number of G-vectors with G^2/2 <= 4*emax (density of the wave-functions, local potential in H), ng_wf = ng without MeshCutoff
    integer                            ::  ns_wf                         !<  number of stars with G^2/2 <= 4*emax, the first ns_wf stars
    integer                            ::  kmax_wf(3)                    !<  max value of |kgv(i,n)| for n <= ng_wf
    integer, allocatable               ::  indv(:)                       !<  kgv(i,indv(jadd)) is the G-vector associated with jadd. jadd is defined by the g-vector components and kmax
    real(REAL64), allocatable          ::  ek(:)                         !<  kinetic energy (hartree) of g-vectors in star j
    integer, allocatable               ::  mstar(:)                      !<  number of G-vectors in the j-th star
    integer, allocatable               ::  izstar(:)                     !<  is 0 if the phase=0    NOT USED

  end type recip_t


! pseudo-potential, as read from the atomic files (independent of the atomic positions)

  type  ::  pseudo_t

!   pseudo-potential (Kleinman-Bylander)

    real(REAL64)                       ::  ealraw                        !<  G=0 contrib. to the total energy. (non norm. to vcell, Hartree)
    real(REAL64), allocatable          ::  vloc(:,:)                     !<  local pseudopotential for atom k (Hartree)
    real(REAL64), allocatable          ::  dcor(:,:)                     !<  core charge density for atom k
    real(REAL64), allocatable          ::  dval(:,:)                     !<  valence charge density for atom k
    real(REAL64), allocatable          ::  tauc_q(:,:)                   !<  partial core kinetic energy density (hartree/bohr^3) for atom k

    real(REAL64), allocatable          ::  zv(:)                         !<  Valence of atom with type i
    real(REAL64)                       ::  ztot                          !<  total charge density (electrons/cell)

    integer, allocatable               ::  nqnl(:)                       !<  number of points for pseudo interpolation for atom k
    real(REAL64), allocatable          ::  delqnl(:)                     !<  step used in the interpolation for atom k
    integer, allocatable               ::  nkb(:,:,:)                    !<  KB pseudo.  normalization for atom k, ang. mom. l-1
    real(REAL64), allocatable          ::  vkbraw(:,:,:,:)               !<  (1/q**l) * KB nonlocal pseudo. for atom k, ang. mom. l-1 (not normalized to vcell, Hartree)

    integer, allocatable               ::  iecut(:,:)                    !<  suggested cutoffs (Hartree) in the file of atom k: bands, pressure, partial core tau (mesh), -1 if absent

  end type pseudo_t


! pseudopotential quantities in G-space for the crystal (set by v_first, depend on the atomic positions)

  type  ::  psding_t

    real(REAL64), allocatable          ::  vql(:,:)                      !<  local pseudopotential for atom type i and prototype g-vector in star j
    complex(REAL64), allocatable       ::  dvql(:)                       !<  derivative of the local pseudopotential for the prototype g-vector in star j

    complex(REAL64), allocatable       ::  denc(:)                       !<  core charge density for the prototype G-vector in star j
    real(REAL64), allocatable          ::  dnc(:,:)                      !<  core charge for atom type i and prototype g-vector in star j
    complex(REAL64), allocatable       ::  ddc(:)                        !<  derivative of the core charge for the prototype g-vector in star j

    complex(REAL64), allocatable       ::  tauc_g(:)                     !<  partial core kinetic energy density (hartree/bohr^3) for prototype g-vector in star j
    real(REAL64), allocatable          ::  tnc(:,:)                      !<  partial core kinetic energy density for atom type i and prototype g-vector in star j
    complex(REAL64), allocatable       ::  dtauc(:)                      !<  derivative of the partial core kinetic energy density for the prototype g-vector in star j



  end type psding_t


! structure factors

  type  ::  strfac_t

    integer                            ::  icmplx                        !<  indicates if the structure factor is complex
    complex(REAL64), allocatable       ::  sfact(:,:)                    !<  structure factor for atom k and star i

  end type strfac_t


! charge densities

  type  ::  chdens_t

    complex(REAL64), allocatable       ::  den(:)                        !<  total charge density for the prototype G-vector in star j
    complex(REAL64), allocatable       ::  dens(:)                       !<  spherical atomic valence charge density for the prototype G-vector in star j
    complex(REAL64), allocatable       ::  dend(:)                       !<  bonding charge density from previous md step
    complex(REAL64), allocatable       ::  dend1(:)                      !<  bonding charge density from second previous md step

  end type chdens_t


! local potential contributions

  type  ::  vcomp_t

    complex(REAL64), allocatable       ::  vion(:)                       !<  ionic potential for the prototype G-vector in star j
    complex(REAL64), allocatable       ::  vhar(:)                       !<  Hartree potential for the prototype G-vector in star j
    complex(REAL64), allocatable       ::  vxc(:)                        !<  Hartree+exchange+correlation potential for the prototype G-vector in star j
    complex(REAL64), allocatable       ::  vtau(:)                       !<  d (rho eps_xc) / d tau (generalized Kohn-Sham meta-GGA) for the prototype G-vector in star j
    complex(REAL64), allocatable       ::  veff(:)                       !<  Effective potential for the prototype G-vector in star j

  end type vcomp_t


! atomic orbitals in G-space

  type  ::  atorb_t

    logical                            ::  latorb                        !<  indicates if all atoms have information about atomic orbitals

    integer, allocatable               ::  nqwf(:)                       !<  number of points for wavefunction interpolation for atom k
    real(REAL64), allocatable          ::  delqwf(:)                     !<  step used in the wavefunction interpolation for atom k

    integer, allocatable               ::  n_bsets(:)                    !<  number of basis sets for each atom k
    integer, allocatable               ::  jbset(:)                      !<  basis set chosen for atom k (clamped to 1...n_bsets where used)
    integer, allocatable               ::  norbat(:,:)                   !<  number of atomic orbitals for basis set nb and atom k
    integer, allocatable               ::  lorb(:,:,:)                   !<  angular momentum of orbital n of basis nb and atom k
    real(REAL64), allocatable          ::  wvfao(:,:,:,:)                !<  wavefunction for atom k, basis nb, ang. mom. l

  end type atorb_t


! k-point data

  type  ::  kpoint_t

    integer                            ::  mpgrid(3,3)                   !<  supercell of the Monkhorst-Pack mesh,  A_i = sum_j mpgrid(i,j) a_j  (line i of kgrid_Monkhorst_Pack)
    real(REAL64)                       ::  mpshift(3)                    !<  shift of the Monkhorst-Pack mesh in units of the reciprocal vectors of the supercell

    integer                            ::  nx, ny, nz                    !<  size of the integration mesh in k-space (nx*ny*nz), in box coordinates (see kgrid_box)
    real(REAL64)                       ::  sx, sy, sz                    !<  offset of the integration mesh (usually 0.5), in box coordinates
    integer                            ::  kmat(3,3)                     !<  rk = kmat (((i-1)+sx)/nx, ((j-1)+sy)/ny, ((k-1)+sz)/nz), identity for a diagonal mpgrid

    integer                            ::  nrk                           !<  number of k-points for integration in the irreducible wedge of the brillouin zone
    real(REAL64), allocatable          ::  rk(:,:)                       !<  j-th component (reciprocal lattice coordinates) of the i-th k-point in the integration mesh
    real(REAL64), allocatable          ::  wgk(:)                        !<  weight in the integration of k-point i (sum_i w(i) = 1)
    integer, allocatable               ::  nband(:)                      !<  number of bands considered for k-point i
    integer, allocatable               ::  indk(:,:)                     !<  index of the six k-points neighbouring k-point i
    integer, allocatable               ::  kmap(:,:,:,:)                 !<  kmap(1,...) corresponding k-point, kmap(2,...) = 1 additional inversion, kmap(3,...) symmetry operation

  end type kpoint_t


! hamiltonian size and indexation for all k-points

  type  ::  hamallk_t

    integer, allocatable               ::  mtxd_allk(:)                  !<  dimension of the hamiltonian for k-point n
    integer, allocatable               ::  isort_allk(:,:)               !<  G-vector associated with k+G vector i of hamiltonian for k-point n

  end type hamallk_t


! psi for all k-points

  type  ::  psiallk_t

    real(REAL64), allocatable          ::  eig_allk(:)                   !<  eigenvalue j, for all the k-points
    real(REAL64), allocatable          ::  occ_allk(:)                   !<  fractional ocupation of level j, for all the k-points
    complex(REAL64), allocatable       ::  psi_allk(:,:,:)               !<  eigenvectors for all k-points

  end type psiallk_t


! molecular dynamics variables

  type  ::  moldyn_t

    integer                            ::  nstep                         !<  number of molecular dynamics or maximum minimization steps
    integer                            ::  iseed                         !<  seed for random number generator
    real(REAL64)                       ::  tstep                         !<  timestep in atomic units (2.4x10^17 s)
    real(REAL64)                       ::  tempinik                      !<  initial temperature in k (Maxwell distribution)
    real(REAL64)                       ::  ekin                          !<  kinetic energy of the nuclei (atomic units)
    real(REAL64), allocatable          ::  vat(:,:,:)                    !<  d rat / d t  velocity in lattice coordinates of atom j of type i
    real(REAL64), allocatable          ::  rat1(:,:,:)                   !<  previous value of lattice coordinates of atom j of type i
    real(REAL64), allocatable          ::  frc1(:,:,:)                   !<  previous value of force on atom j of type i
    real(REAL64)                       ::  beta                          !<  friction coefficient/mass (in a.u.)
    real(REAL64)                       ::  tempk                         !<  ionic temperature (in Kelvin)

    real(REAL64)                       ::  pgtol                         !<  criteria for force convergence (hartree/bohr)
    real(REAL64)                       ::  strtol                        !<  criteria for stress convergence (hartree/bohr^3)
    real(REAL64)                       ::  dxmax                         !<  maximum step size in forces and stresses

  end type moldyn_t


! variational cell shape variables

  type  ::  vcsdyn_t

    real(REAL64)                       ::  celmas                        !<  fictitious cell mass (atomic units)
    real(REAL64)                       ::  ekcell                        !<  fictitious cell kinetic energy
    real(REAL64)                       ::  vadot(3,3)                    !<  d adot / d t  rate of change of metric
    real(REAL64)                       ::  adot1(3,3)                    !<  previous metric
    real(REAL64)                       ::  frcel1(3,3)                   !<  previous fictitious cell force

    real(REAL64)                       ::  press                         !<  external pressure (Hartree/Bohr**3)
    real(REAL64)                       ::  strext(3,3)                   !<  external stress tensor in covariant lattice coordinates (Hartree/Bohr^3)

  end type vcsdyn_t


! energy force stress

  type  ::  enfrst_t

    real(REAL64)                       ::  energy                        !<  Eenergy (Hartree)
    real(REAL64), allocatable          ::  force(:,:,:)                  !<  d energy / d rat,  force on the n-th atom of type i (contravarian components, hartree/bohr)
    real(REAL64)                       ::  stress(3,3)                   !<  d energy / d adot,  stress tensor (contravariant)

  end type enfrst_t

! filenames

  type  ::  filename_t

    character(len=200)                 ::  pseudo_path                   !<  path to pseudopotentials
    character(len=50)                  ::  pseudo_suffix                 !<  suffix for the pseudopotentials
    integer                            ::  itape_pseudo                  !<  tape number to read pseudo
    character(len=200)                 ::  save_psi_path                 !<  path to save psi files to disk
    integer                            ::  itape_save_psi                !<  tape number to read and write psi.  If < 10 (default 0) do not use.
    character(len=200)                 ::  file_restart                  !<  name of the file with the restart information
    integer                            ::  iotape_restart                !<  tape number for the restart file

  end type filename_t


end module cpw_variables
