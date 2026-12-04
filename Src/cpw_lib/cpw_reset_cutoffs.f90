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

!>  Sets the plane-wave cutoff (PWEnergyCutoff <= 0), the cutoff of
!>  the mesh for exchange and correlation (MeshCutoff <= 0) and the
!>  default smearing of the cutoff from the suggestions in the
!>  pseudopotential files.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         27 November 2026, 4 December 2026.
!>  \copyright    GNU Public License v2

subroutine cpw_reset_cutoffs(io6, flgold, author,                        &
    ntype, nameat, iecut, nqnl, delqnl,                                  &
    emax, esmear, ecutxcmesh, lxcmesh,                                   &
    mxdtyp)

! Written 27 November 2026. claude+JLM
! MeshCutoff <= 0: 6*emax instead of 4*emax if the functional is not LDA. 4 December 2026. JLM+claude
! EOSEPI only uses the energy, ecb instead of ecp. 4 December 2026. JLM+claude

! The pseudopotential files (generator atom 6.2.0 and later) suggest
! ecb (bands) and ecp (pressure) for the plane-wave cutoff, and
! ect for the partial core kinetic energy density, that is the largest
! G^2/2 needed in the expansion of the core tau, i.e. a MeshCutoff.
!
! PWEnergyCutoff <= 0: largest ecp of all species for runs where the
! stress is used (VCS*, EPI*), largest ecb for the others (ONE, MICRO,
! LANG, LBFSYM, EOSVOL, EOSEPI).  A restart uses the type of the restarted
! run (flgold), flgcal is still RSTRT here, it is changed later in
! move_restart_in.  Stops if a file has no suggestion.
!
! MeshCutoff <= 0: 4*emax (the mesh without the dual approximation) for
! LDA, 6*emax for the other functionals, that need a finer mesh if there is
! a partial core charge, and for meta-GGA with core kinetic energy density,
! the largest ect if larger.  It is limited by the extent of the tables in the files.
! Stops if a file has no suggestion and it is needed (meta-GGA).
!
! MeshCutoff absent (lxcmesh false): nothing is done, the xc mesh is the
! mesh of H|psi> chosen by DualApproximation.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms

  integer, intent(in)                ::  io6                             !<  default output tape
  character(len=6), intent(in)       ::  flgold                          !<  type of calculation (of the restarted run if RSTRT)
  character(len=4), intent(in)       ::  author                          !<  type of exchange and correlation

  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  character(len=2), intent(in)       ::  nameat(mxdtyp)                  !<  chemical symbol for the type i
  integer, intent(in)                ::  iecut(3,mxdtyp)                 !<  suggested cutoffs (Hartree) for atom k: bands, pressure (plane-waves), partial core tau (mesh), -1 if absent
  integer, intent(in)                ::  nqnl(mxdtyp)                    !<  number of points for pseudo interpolation for atom k
  real(REAL64), intent(in)           ::  delqnl(mxdtyp)                  !<  step used in the interpolation for atom k

  logical, intent(in)                ::  lxcmesh                         !<  MeshCutoff is present in the input

! input and output

  real(REAL64), intent(inout)        ::  emax                            !<  kinetic energy cutoff of plane wave expansion (Hartree), <= 0 on input: from the files
  real(REAL64), intent(inout)        ::  esmear                          !<  smearing of the kinetic energy cutoff (Hartree), < 0 on input: default
  real(REAL64), intent(inout)        ::  ecutxcmesh                      !<  largest G^2/2 (Hartree) on the xc mesh, <= 0 on input: from the files

! local variables

  logical       ::  lxclda, lxcgga, lxcmgga, lxcmggavxc                  !  family of the functional
  logical       ::  lstress                                              !  the stress is used in the run
  integer       ::  nfac                                                 !  minimum mesh cutoff / emax
  integer       ::  jc                                                   !  1 ecb, 2 ecp
  real(REAL64)  ::  elim                                                 !  largest q^2/2 in the tables of all files

! parameters

  real(REAL64), parameter  :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  character(len=4), parameter  :: ECNAME(3) = (/'ecb=', 'ecp=', 'ect='/)

! counters

  integer    ::  nt


  call xc_author_family(author, lxclda, lxcgga, lxcmgga, lxcmggavxc)

  lstress = flgold(1:3) == 'VCS' .or. flgold(1:3) == 'EPI'

! plane-wave cutoff

  if(emax <= ZERO) then

    jc = 1
    if(lstress) jc = 2

    emax = ZERO
    do nt = 1,ntype
      if(iecut(jc,nt) < 0) then
        write(io6,*)
        write(io6,'("   STOPPED in cpw_reset_cutoffs:  PWEnergyCutoff <= 0",  &
           &      " but the pseudopotential file of ",a2," has no ",a4)')     &
                  nameat(nt), ECNAME(jc)
        write(io6,*)

        stop

      endif
      emax = max(emax, iecut(jc,nt)*UM)
    enddo

    if(emax <= ZERO) then
      write(io6,*)
      write(io6,'("   STOPPED in cpw_reset_cutoffs:  the suggested ",    &
         &        "plane-wave cutoffs are all zero")')
      write(io6,*)

      stop

    endif

    write(io6,*)
    write(io6,'("   Plane-wave cutoff from the pseudopotentials (",a4,   &
       &        ") ",f10.2," hartree")') ECNAME(jc), emax
    write(io6,*)

  endif

! default smearing of the cutoff, see read_esdf

  if(esmear < ZERO) then
    esmear = min(UM/2, emax/20)
    write(io6,*)
    write(io6,'("   The kinetic energy cutoff is smeared by ",f10.4,         &
       &        " hartree")') esmear
    write(io6,*)
  endif

  if(esmear >= emax) then
    write(io6,*)
    write(io6,'("   STOPPED in cpw_reset_cutoffs:  MD.PWCutoffSmearing = ",  &
       &      f12.4," should be smaller than the cutoff ",f12.4)') esmear, emax
    write(io6,*)

    stop

  endif

! cutoff of the mesh for exchange and correlation

  if(lxcmesh) then

    elim = (nqnl(1)*delqnl(1))**2 / 2
    do nt = 2,ntype
      elim = min(elim, (nqnl(nt)*delqnl(nt))**2 / 2)
    enddo

    if(ecutxcmesh <= ZERO) then

      nfac = 6
      if(lxclda) nfac = 4

      ecutxcmesh = nfac*emax

      if(lxcmgga) then
        do nt = 1,ntype
          if(iecut(3,nt) < 0) then
            write(io6,*)
            write(io6,'("   STOPPED in cpw_reset_cutoffs:  MeshCutoff <= 0",  &
               &      " but the pseudopotential file of ",a2," has no ",a4)') &
                      nameat(nt), ECNAME(3)
            write(io6,*)

            stop

          endif
          ecutxcmesh = max(ecutxcmesh, iecut(3,nt)*UM)
        enddo

        if(ecutxcmesh > elim .and. ecutxcmesh > nfac*emax) then
          write(io6,*)
          write(io6,'("   WARNING in cpw_reset_cutoffs:  the suggested ",   &
             &        "MeshCutoff ",f10.2," is reduced to the extent of ",  &
             &        "the tables ",f10.2," hartree")') ecutxcmesh, elim
          write(io6,*)
          ecutxcmesh = max(elim, nfac*emax)
        endif
      endif

      write(io6,*)
      write(io6,'("   Cutoff of the mesh for exchange and correlation ", &
         &        f10.2," hartree")') ecutxcmesh
      write(io6,*)

    else

      if(ecutxcmesh > elim) then
        write(io6,*)
        write(io6,'("   WARNING in cpw_reset_cutoffs:  MeshCutoff ",f10.2,  &
           &        " is beyond the extent of the tables ",f10.2,           &
           &        " hartree")') ecutxcmesh, elim
        write(io6,*)
      endif

    endif

  endif

  return

end subroutine cpw_reset_cutoffs
