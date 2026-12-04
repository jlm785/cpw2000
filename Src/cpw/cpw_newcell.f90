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

!>  Performs required steps when a new primitive cell
!>  appears in a minimization/molecular dynamics simulation
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         Before February 2020, 4 December 2026.
!>  \copyright    GNU Public License v2


subroutine cpw_newcell(lfixmesh, lkpg, symkip, iprglob, symtol,          &
     kmscr, kmeshxc, lnewnrk,                                            &
     dims_, recip_, crys_, spaceg_, pwexp_, strfac_, psding_,            &
     chdens_, vcomp_, flags_, kpoint_, atorb_,                           &
     hamallk_, psiallk_, filename_)

! Written from previous code before February 2020 (November 2019?). JLM
! Modified, option to read/write wave-functions from/to disk. 12 October 2025. JLM
! psding_ (pseudopotential quantities in G-space for the crystal). 14 October 2026. JLM+claude WARNING NEW API (replaces pseudo_)
! Symmetry operations must be exact for the new metric, which is not symmetrized, otherwise disable lkpg. 19 November 2026. JLM+claude
! kmeshxc, mesh for exchange and correlation (MeshCutoff). 27 November 2026. JLM+claude WARNING NEW API
! lfixmesh, keeps the G-vectors of the density and the FFT meshes. 4 December 2026. JLM+claude WARNING NEW API

! With lfixmesh the G-vectors of the density, the mesh of H|psi> and the
! mesh of exchange and correlation are those of the previous cell.
! The plane-waves of the wave-functions are also kept (lkpg) only if
! the kinetic energy cutoff is not smeared.  With the smearing they can
! change without steps in the energy, and the stress includes the
! effect of a constant cutoff (Pulay stress).


  use cpw_variables

  implicit none

  type(dims_t)                       ::  dims_                           !<  array dimensions
  type(recip_t)                      ::  recip_                          !<  reciprocal space information
  type(crys_t)                       ::  crys_                           !<  crystal structure
  type(spaceg_t)                     ::  spaceg_                         !<  space group information
  type(pwexp_t)                      ::  pwexp_                          !<  plane-wave expansion choices
  type(strfac_t)                     ::  strfac_                         !<  structure factors
  type(chdens_t)                     ::  chdens_                         !<  charge densities
  type(vcomp_t)                      ::  vcomp_                          !<  Componemts of local potential
  type(psding_t)                     ::  psding_                         !<  pseudopotential quantities in G-space for the crystal
  type(kpoint_t)                     ::  kpoint_                         !<  k-point data
  type(atorb_t)                      ::  atorb_                          !<  atomic orbitals in G-space
  type(hamallk_t)                    ::  hamallk_                        !<  hamiltonian size and indexation for all k-points
  type(psiallk_t)                    ::  psiallk_                        !<  psi for all k-points
  type(flags_t)                      ::  flags_                          !<  computational flags
  type(filename_t)                   ::  filename_                       !<  filenames

  logical, intent(inout)             ::  lfixmesh                        !<  If true keep the G-vectors of the density and the FFT meshes
  logical, intent(out)               ::  lkpg                            !<  If true use the previous G-vectors (same mtxd and isort)
  integer, intent(inout)             ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential FFT mesh of H|psi> (DUAL APPROXIMATION TYPE)
  integer, intent(inout)             ::  kmeshxc(7)                      !<  max value of kgv(i,n) used for the FFT mesh of exchange and correlation (MeshCutoff)
  logical, intent(inout)             ::  lnewnrk                         !<  new number of k-points


  integer, intent(in)                ::  iprglob                         !<  controls the amount of printing by subroutines
  logical, intent(in)                ::  symkip                          !<  calculate symmetry
  real(REAL64), intent(in)           ::  symtol                          !<  tolerance for symmetry recognition

! local variables

  integer              ::  ipr
  real(REAL64)         ::  tol
  integer              ::  isym

  integer              ::  istatus                                       !  istatus = 0, successful; 1 not closed; 2 no inverse; 3 inconsistent with atomic positions

  real(REAL64)         ::  adotnew(3,3)

  real(REAL64)         ::  vcell, bdot(3,3)                              !  cell volume, metric in reciprocal space
  real(REAL64)         ::  scal, tmp

! parameters

  real(REAL64), parameter  ::  ZERO = 0.0_REAL64
  real(REAL64), parameter  ::  TOLMET = 1.0E-10_REAL64                   !  The input structure was cleaned of noise with symtol.  From then on the metric is exact and a larger tolerance accepts operations of a nearby more symmetric lattice

! counters

  integer              ::  i, j, k, l, n


! do not adjust adot for symmetry

  adotnew(:,:) = crys_%adot(:,:)

  if(lfixmesh) then

    ipr = 0
    tol = symtol

    call sym_test(ipr, tol, istatus,                                     &
        spaceg_%ntrans, spaceg_%mtrx, spaceg_%tnp,                       &
        crys_%ntype, crys_%natom, crys_%rat, adotnew,                    &
        dims_%mxdtyp, dims_%mxdatm)

    if(istatus /= 0 .and. istatus /= 3) then
      lfixmesh = .FALSE.
      write(6,*)
      write(6,*)   '  Switched off the fixed mesh mode, symmetry'
      write(6,*)
    endif

  endif

! the operations must leave the new metric invariant

  if(lfixmesh) then

    call adot_to_bdot(crys_%adot, vcell, bdot)

    scal = maxval(abs(bdot))

    do n = 1,spaceg_%ntrans
      do j = 1,3
      do i = 1,3
        tmp = -bdot(i,j)
        do l = 1,3
        do k = 1,3
          tmp = tmp + spaceg_%mtrx(k,i,n)*bdot(k,l)*spaceg_%mtrx(l,j,n)
        enddo
        enddo
        if(abs(tmp) > TOLMET*scal) lfixmesh = .FALSE.
      enddo
      enddo
    enddo

    if(.not. lfixmesh) then
      write(6,*)
      write(6,*)   '  Switched off the fixed mesh mode, symmetry'
      write(6,*)
    endif

  endif

  lkpg = lfixmesh .and. pwexp_%esmear <= ZERO

  if(lfixmesh) then

    call gsp_update_ek(recip_%ns, recip_%mstar, recip_%ek,               &
        recip_%kgv, crys_%adot,                                          &
        dims_%mxdgve, dims_%mxdnst)

!   hamiltonian matrix dimensions (same k-points)

    if(.not. lkpg) then
      call cpw_size_alloc_hampsi(.FALSE., dims_,                         &
          crys_, kpoint_, pwexp_, recip_, atorb_,                        &
          hamallk_, psiallk_, filename_)
    endif

  else

!   calculates the symmetry operations

    isym = 0
    if(symkip) isym = 1
    ipr = 0
    tol = min(symtol, TOLMET)
    if(iprglob > 0) ipr = 1

    call sym_identify(isym, ipr, tol,                                    &
        spaceg_%ntrans, spaceg_%mtrx, spaceg_%tnp,                       &
        adotnew, crys_%ntype, crys_%natom, crys_%rat,                    &
        dims_%mxdtyp, dims_%mxdatm)


!   reconstructs reciprocal space and allocates/deallocates recip_, strfac_, psding_, chdens_, vcomp_


    call cpw_gspace(iprglob, kmscr, kmeshxc,                             &
        dims_, crys_, spaceg_, pwexp_, recip_, strfac_, psding_,         &
        chdens_, vcomp_, flags_)


!   calculates integration k-points

    call cpw_bzint(iprglob, lnewnrk,                                     &
        dims_, kpoint_, crys_, spaceg_,pwexp_)



!   hamiltonian matrix dimensions

!    maxdim = 0

    call cpw_size_alloc_hampsi(lnewnrk, dims_,                           &
        crys_, kpoint_, pwexp_, recip_, atorb_,                          &
        hamallk_, psiallk_, filename_)


  endif

  return

end subroutine cpw_newcell
