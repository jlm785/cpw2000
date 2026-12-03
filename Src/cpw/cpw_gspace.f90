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

!>  Driver subroutine for gspace, including allocation deallocation management.
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         Before February 2020. 27 November 2026.
!>  \copyright    GNU Public License v2

  subroutine cpw_gspace(iprglob, kmscr, kmeshxc,                         &
     dims_, crys_, spaceg_, pwexp_, recip_, strfac_, psding_,            &
     chdens_, vcomp_, flags_)

! Written before February 2020.
! Indentation, core kinetic energy density, 15 April 2026. JLM
! Modified size_kmscr. 24 September 2026. JLM+claude
! vcomp_%vtau, vtau for the generalized Kohn-Sham meta-GGA. 6 October 2026. JLM+claude
! pseudo_%tnc, pseudo_%dtauc. 6 October 2026. JLM+claude
! psding_ (pseudopotential quantities in G-space for the crystal). 14 October 2026. JLM+claude WARNING NEW API (replaces pseudo_)
! MeshCutoff: sphere max(4*emax, ecutxcmesh), recip_%ng_wf, ns_wf, kmax_wf, kmscr for H|psi>
!   from kmax_wf, kmeshxc for exchange and correlation. 27 November 2026. JLM+claude WARNING NEW API

! Without MeshCutoff the sphere is G^2/2 <= 4*emax, ng_wf = ng, ns_wf = ns,
! and the same mesh (kmscr, dual approximation or not) is used for H|psi>
! and for exchange and correlation (kmeshxc = kmscr).
! With MeshCutoff the stars go up to G^2/2 <= max(4*emax, ecutxcmesh), so that
! the core charge and core kinetic energy density are sampled on the
! finer mesh kmeshxc, while the density of the wave-functions and H|psi>
! only use the first ns_wf stars and the mesh kmscr.

  use cpw_variables

  implicit none

  type(dims_t)                       ::  dims_                           !<  array dimensions
  type(crys_t)                       ::  crys_                           !<  crystal structure
  type(flags_t)                      ::  flags_                          !<  computational flags
  type(pwexp_t)                      ::  pwexp_                          !<  plane-wave expansion choices
  type(recip_t)                      ::  recip_                          !<  reciprocal space information
  type(strfac_t)                     ::  strfac_                         !<  structure factors
  type(chdens_t)                     ::  chdens_                         !<  charge densities
  type(vcomp_t)                      ::  vcomp_                          !<  Componemts of local potential
  type(psding_t)                     ::  psding_                         !<  pseudopotential quantities in G-space for the crystal
  type(spaceg_t)                     ::  spaceg_                         !<  space group information

  integer, intent(in)                ::  iprglob                         !<  controls the amount of printing by subroutines

  integer      ::  ipr
  integer, intent(out)               ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential FFT mesh of H|psi> (DUAL APPROXIMATION TYPE) and fft mesh size
  integer, intent(out)               ::  kmeshxc(7)                      !<  max value of kgv(i,n) used for the FFT mesh of exchange and correlation and fft mesh size

  logical, save         ::  lfirst = .TRUE.                              !  first time run
  integer               ::  maxgve,maxnst,maxcub                         !  provisional array dimensions
  real(REAL64)          ::  esph                                         !  the sphere of G-vectors is G^2/2 <= 4*esph


  esph = pwexp_%emax
  if(pwexp_%lxcmesh) esph = max(pwexp_%emax, pwexp_%ecutxcmesh/4)

  call size_g_space(esph, crys_%adot,                                    &
      spaceg_%ntrans, spaceg_%mtrx,                                      &
      maxgve, maxnst, maxcub)

  if(lfirst) then

    lfirst = .FALSE.

    dims_%mxdgve = maxgve
    dims_%mxdnst = maxnst
    dims_%mxdcub = maxcub

    allocate(recip_%kgv(3,dims_%mxdgve))
    allocate(recip_%inds(dims_%mxdgve))
    allocate(recip_%phase(dims_%mxdgve))
    allocate(recip_%conj(dims_%mxdgve))
    allocate(recip_%indv(dims_%mxdcub))
    allocate(recip_%mstar(dims_%mxdnst))
    allocate(recip_%izstar(dims_%mxdnst))
    allocate(recip_%ek(dims_%mxdnst))

    allocate(strfac_%sfact(dims_%mxdtyp,dims_%mxdnst))

    allocate(psding_%vql(dims_%mxdtyp,dims_%mxdnst))
    allocate(psding_%dnc(dims_%mxdtyp,dims_%mxdnst))
    allocate(psding_%dvql(dims_%mxdnst))
    allocate(psding_%ddc(dims_%mxdnst))
    allocate(psding_%tnc(dims_%mxdtyp,dims_%mxdnst))
    allocate(psding_%dtauc(dims_%mxdnst))

    allocate(chdens_%den(dims_%mxdnst))
    allocate(psding_%denc(dims_%mxdnst))
    allocate(psding_%tauc_g(dims_%mxdnst))
    allocate(chdens_%dens(dims_%mxdnst))
    allocate(chdens_%dend(dims_%mxdnst))
    allocate(chdens_%dend1(dims_%mxdnst))

    allocate(vcomp_%vion(dims_%mxdnst))
    allocate(vcomp_%vhar(dims_%mxdnst))
    allocate(vcomp_%vxc(dims_%mxdnst))
    allocate(vcomp_%vtau(dims_%mxdnst))
    allocate(vcomp_%veff(dims_%mxdnst))

  else

    if(maxgve > dims_%mxdgve) then

      dims_%mxdgve = maxgve

      deallocate(recip_%kgv)
      deallocate(recip_%inds)
      deallocate(recip_%phase)
      deallocate(recip_%conj)

      allocate(recip_%kgv(3,dims_%mxdgve))
      allocate(recip_%inds(dims_%mxdgve))
      allocate(recip_%phase(dims_%mxdgve))
      allocate(recip_%conj(dims_%mxdgve))


    endif

    if(maxcub > dims_%mxdcub) then

      dims_%mxdcub = maxcub

      deallocate(recip_%indv)
      allocate(recip_%indv(dims_%mxdcub))

    endif

    if(maxnst > dims_%mxdnst) then

      dims_%mxdnst = maxnst

      deallocate(recip_%mstar)
      deallocate(recip_%izstar)
      deallocate(recip_%ek)


      deallocate(strfac_%sfact)

      deallocate(psding_%vql)
      deallocate(psding_%dnc)
      deallocate(psding_%dvql)
      deallocate(psding_%ddc)
      deallocate(psding_%tnc)
      deallocate(psding_%dtauc)

      deallocate(chdens_%den)
      deallocate(psding_%denc)
      deallocate(psding_%tauc_g)
      deallocate(chdens_%dens)
      deallocate(chdens_%dend)
      deallocate(chdens_%dend1)

      deallocate(vcomp_%vion)
      deallocate(vcomp_%vhar)
      deallocate(vcomp_%vxc)
      deallocate(vcomp_%vtau)
      deallocate(vcomp_%veff)

      allocate(recip_%mstar(dims_%mxdnst))
      allocate(recip_%izstar(dims_%mxdnst))
      allocate(recip_%ek(dims_%mxdnst))

      allocate(strfac_%sfact(dims_%mxdtyp,dims_%mxdnst))

      allocate(psding_%vql(dims_%mxdtyp,dims_%mxdnst))
      allocate(psding_%dnc(dims_%mxdtyp,dims_%mxdnst))
      allocate(psding_%dvql(dims_%mxdnst))
      allocate(psding_%ddc(dims_%mxdnst))
      allocate(psding_%tnc(dims_%mxdtyp,dims_%mxdnst))
      allocate(psding_%dtauc(dims_%mxdnst))

      allocate(chdens_%den(dims_%mxdnst))
      allocate(psding_%denc(dims_%mxdnst))
      allocate(psding_%tauc_g(dims_%mxdnst))
      allocate(chdens_%dens(dims_%mxdnst))
      allocate(chdens_%dend(dims_%mxdnst))
      allocate(chdens_%dend1(dims_%mxdnst))

      allocate(vcomp_%vion(dims_%mxdnst))
      allocate(vcomp_%vhar(dims_%mxdnst))
      allocate(vcomp_%vxc(dims_%mxdnst))
      allocate(vcomp_%vtau(dims_%mxdnst))
      allocate(vcomp_%veff(dims_%mxdnst))

    endif

  endif

  ipr = 0
  if(iprglob > 0) ipr = 1
  if(iprglob == 4) ipr = 2

  call g_space(ipr, esph,                                                &
      crys_%adot, spaceg_%ntrans, spaceg_%mtrx, spaceg_%tnp,             &
      recip_%ng, recip_%kgv, recip_%phase, recip_%conj,                  &
      recip_%inds, recip_%kmax, recip_%indv, recip_%ns, recip_%mstar,    &
      recip_%ek, recip_%izstar,                                          &
      dims_%mxdgve, dims_%mxdnst, dims_%mxdcub)



! sphere of the density of the wave-functions

  if(pwexp_%lxcmesh) then
    call g_space_wf(pwexp_%emax,                                         &
        recip_%ng, recip_%kgv, recip_%ns, recip_%inds, recip_%ek,        &
        recip_%mstar,                                                    &
        recip_%ng_wf, recip_%ns_wf, recip_%kmax_wf,                      &
        dims_%mxdgve, dims_%mxdnst)
  else
    recip_%ng_wf = recip_%ng
    recip_%ns_wf = recip_%ns
    recip_%kmax_wf(1) = recip_%kmax(1)
    recip_%kmax_wf(2) = recip_%kmax(2)
    recip_%kmax_wf(3) = recip_%kmax(3)
  endif

! mesh for H|psi> (dual space method) and for exchange and correlation

  call size_kmscr(recip_%kmax_wf, flags_%flgdal, 2, 0, kmscr)

  if(pwexp_%lxcmesh) then
    call size_kmeshxc(pwexp_%ecutxcmesh, crys_%adot, recip_%kmax_wf, 2, kmeshxc)
  else
    kmeshxc(:) = kmscr(:)
  endif

  if(pwexp_%lxcmesh .and. iprglob > 0) then
    write(6,*)
    write(6,'("   MeshCutoff ",f10.2," hartree, plane-wave cutoff ",     &
       &      f10.2," hartree")') pwexp_%ecutxcmesh, pwexp_%emax
    write(6,'("   stars ",i10," (",i10," for the wave-functions),",      &
       &      "  G-vectors ",i10," (",i10,")")')                         &
              recip_%ns, recip_%ns_wf, recip_%ng, recip_%ng_wf
    write(6,'("   FFT mesh for H|psi> ",3i5,",  for exchange and ",      &
       &      "correlation ",3i5)') kmscr(4), kmscr(5), kmscr(6),        &
              kmeshxc(4), kmeshxc(5), kmeshxc(6)
    write(6,*)
  endif

  return

end subroutine cpw_gspace
