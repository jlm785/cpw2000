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

!>  Prepares the data for the self-consistency iterations
!>  Initial potential etc...
!>
!>  \author       José Luís Martins
!>  \version      5.13
!>  \date         around 2020, 27 November 2026.
!>  \copyright    GNU Public License v2

subroutine cpw_scf_prepare(ealpha, iprglob, newcalc,                     &
     nsave, chdsave, kmeshxc,                                            &
     exc, strxc, rhovxc,                                                 &
     dims_, crys_, recip_, strfac_, pseudo_, psding_, chdens_,           &
     vcomp_, flags_, ewald_, xc_)

! Adapted from the code without cpw_variables. around 2020. JLM
! New variable for v_Hartree_xc. Indentation. 24 November 2025. JLM
! core kinetic energy density, 15 April 2026. JLM
! kmscr and dtau_dbdot for v_hartree_xc (mesh of the potential). 1 October 2026. JLM+claude
! vcomp_%vtau, vtau for the generalized Kohn-Sham meta-GGA. 6 October 2026. JLM+claude
! pseudo_%tnc, pseudo_%dtauc from v_first. 6 October 2026. JLM+claude
! dtau_dadot (d tau / d adot at fixed volume) instead of dtau_dbdot. 13 October 2026. JLM+claude
! psding_ (pseudopotential quantities in G-space for the crystal). 14 October 2026. JLM+claude WARNING NEW API
! pseudo_%nq, pseudo_%delq, pseudo_%vkb renamed nqnl, delqnl, vkbraw. 14 October 2026. JLM+claude
! kmeshxc, mesh for exchange and correlation (MeshCutoff) instead of kmscr. 27 November 2026. JLM+claude

  use cpw_variables

  implicit none

  type(dims_t)                       ::  dims_                           !<  array dimensions
  type(crys_t)                       ::  crys_                           !<  crystal structure
  type(flags_t)                      ::  flags_                          !<  computational flags
  type(recip_t)                      ::  recip_                          !<  reciprocal space information
  type(strfac_t)                     ::  strfac_                         !<  structure factors
  type(chdens_t)                     ::  chdens_                         !<  charge densities
  type(vcomp_t)                      ::  vcomp_                          !<  Componemts of local potential
  type(pseudo_t)                     ::  pseudo_                         !<  pseudo-potential (Kleinman-Bylander)
  type(psding_t)                     ::  psding_                         !<  pseudopotential quantities in G-space for the crystal
  type(enfrst_t)                     ::  ewald_                          !<  Ewald energy force stress
  type(xc_t)                         ::  xc_                             !<  exchange and correlation choice

  integer, intent(in)                ::  iprglob                         !<  controls the amount of printing by subroutines
  real(REAL64), intent(out)          ::  ealpha                          !<  G=0 contribution to the total energy (Hartree)
  logical, intent(in)                ::  newcalc                         !<  indicates that it is a new calculation (equivalent iter = ist0+1)

  integer, intent(in)                ::  nsave(3)                        !<  dimensions of chdsave
  integer, intent(in)                ::  kmeshxc(7)                      !<  max value of kgv(i,n) used for the fft mesh of exchange and correlation and fft mesh size
  complex(REAL64), intent(inout)     ::                                  &
       chdsave(-nsave(1):nsave(1),-nsave(2):nsave(2),-nsave(3):nsave(3)) !<  quantity in reciprocal point i,j,k

  real(REAL64), intent(out)          ::  exc                             !<  Exchange and correlation energy (Hartree)
  real(REAL64), intent(out)          ::  rhovxc                          !<  Integral of rho times vxc (Hartree)
  real(REAL64), intent(out)          ::  strxc(3,3)                      !<  d exc / d adot,  exchange and correlatio contribution to stress tensor (contravariant components)

  integer      ::  ipr

  complex(REAL64), allocatable        ::  rholap(:)                      !  Laplacian of charge density
  complex(REAL64), allocatable        ::  tau(:)                         !  Kinetic energy density (whatever that means)
  real(REAL64), allocatable           ::  dtau_dadot(:,:,:)              !  d tau / d adot at fixed volume on the mesh of the potential (not used here)

  integer       ::  mxdscr, mxdwrk, nsfft(3)                             !  size of the mesh of the potential

  integer       ::  i

  real(REAL64), parameter  ::  ZERO = 0.0D0
  complex(REAL64), parameter  ::  C_ZERO = cmplx(ZERO,ZERO,REAL64)

! output through data structures:

! sfact(mxdtyp,mxdnst), icmplx
! ealpha, vion(mxdnst), denc(mxdnst), dens(mxdnst), tauc_g(mxdnst)
! vql(mxdtyp,mxdnst), dnc(mxdtyp,mxdnst), dvql(mxdnst)
! ddc(mxdnst), tnc(mxdtyp,mxdnst), dtauc(mxdnst)
! enerew, forcew(3,mxdatm,mxdtyp), strew(3,3)
! den, dend
! exc, rhovxc, strxc(3,3), vhar(mxdnst), vxc(mxdnst), vtau(mxdnst)


! calculates the structure factors

  call structure_factor(strfac_%sfact, strfac_%icmplx,                   &
      recip_%ng, recip_%kgv, recip_%phase, recip_%conj, recip_%inds,     &
      crys_%ntype, crys_%natom, crys_%rat,                               &
      dims_%mxdtyp, dims_%mxdatm, dims_%mxdgve, dims_%mxdnst)


! Starting quantities on G-vectors


  call v_first(recip_%ns, recip_%ek, strfac_%sfact, ealpha,              &
      pseudo_%ealraw, pseudo_%nqnl, pseudo_%delqnl, pseudo_%vloc,        &
      pseudo_%dcor, pseudo_%dval, pseudo_%tauc_q,                        &
      crys_%ntype, crys_%adot,                                           &
      vcomp_%vion, psding_%denc, chdens_%dens, psding_%tauc_g,           &
      psding_%vql, psding_%dvql, psding_%dnc, psding_%ddc,               &
      psding_%tnc, psding_%dtauc,                                        &
      dims_%mxdtyp, dims_%mxdlqp, dims_%mxdnst)



! Ewald sums

  call ewald_sum(ewald_%energy, ewald_%force, ewald_%stress,             &
      crys_%adot, crys_%ntype, crys_%natom, crys_%rat, pseudo_%zv,       &
      dims_%mxdtyp, dims_%mxdatm)


  ipr = 0
  if(iprglob > 2) ipr = 1

  call print_energy(ipr, 'Ewald', ewald_%energy, ewald_%force,           &
      ewald_%stress,                                                     &
      crys_%adot, crys_%ntype, crys_%natom, crys_%nameat,                &
      dims_%mxdtyp, dims_%mxdatm)


! density extrapolation

  call move_extrapol_density(newcalc, flags_%flgcal,                     &
      nsave, chdsave,                                                    &
      chdens_%dens, chdens_%dend, chdens_%dend1, chdens_%den,            &
      recip_%ng, recip_%kgv, recip_%phase, recip_%conj,                  &
      recip_%ns, recip_%mstar,                                           &
      dims_%mxdgve, dims_%mxdnst)


! initial xc potential

  allocate(rholap(dims_%mxdnst))
  allocate(tau(dims_%mxdnst))

  call size_fft(kmeshxc, nsfft, mxdscr, mxdwrk)
  allocate(dtau_dadot(3,3,mxdscr))

  dtau_dadot(:,:,:) = ZERO

  do i = 1,recip_%ns
    tau(i) = C_ZERO
    rholap(i) = C_ZERO
  enddo

  ipr = 0
  if(iprglob > 1) ipr = 1

  call v_hartree_xc(ipr, xc_%author, xc_%tblaha, .FALSE., crys_%adot,    &
      kmeshxc, exc, strxc, rhovxc,                                       &
      vcomp_%vhar, vcomp_%vxc, vcomp_%vtau,                              &
      chdens_%den, psding_%denc, rholap, tau, dtau_dadot,                &
      recip_%ng, recip_%kgv, recip_%phase, recip_%conj, recip_%ns,       &
      recip_%inds, recip_%kmax, recip_%mstar, recip_%ek,                 &
      dims_%mxdgve, dims_%mxdnst, mxdscr)

  deallocate(rholap)
  deallocate(tau)
  deallocate(dtau_dadot)

  return

end subroutine cpw_scf_prepare
