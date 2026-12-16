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
!>  \date         27 November 2026, 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine cpw_reset_cutoffs(io6, flgold, author,                        &
    ntype, nameat, iecut, nqnl, delqnl, tauc_q,                          &
    emax, esmear, ecutxcmesh,                                            &
    mxdtyp, mxdlqp)

! Written 27 November 2026. claude+JLM
! MeshCutoff <= 0: 6*emax instead of 4*emax if the functional is not LDA. 4 December 2026. JLM+claude
! EOSEPI only uses the energy, ecb instead of ecp. 4 December 2026. JLM+claude
! No ect=: nfac*emax, no stop, warning only if the file has core tau (tauc_q). 7 December 2026. JLM+claude WARNING NEW API
! lxcmesh removed, origin of MeshCutoff printed for each file, warning if
!   MeshCutoff of cpw.in is smaller than an ect=. 8 December 2026. JLM+claude WARNING NEW API
! Output gives the origin of the xc mesh cutoff (nfac x PWEnergyCutoff, ect= of a file or
!   extent of the tables), not always "from the pseudopotentials". 11 December 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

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
! A file without ect= adds nothing to 4*emax or 6*emax.  If it has no core
! kinetic energy density (formats before 2026) that is enough: diamond with the
! C files with the core tau set to zero, 6*emax is within 0.04 GPa of the
! converged mesh for r2SCAN, TASK and LAK without core charge and for r2SCAN
! with core charge (WORK/meshcutoff_default/notau, 7 December 2026).  If it has
! a core kinetic energy density a warning is written, the mesh may be too small.
! It only stops if something is really wrong (no plane-wave cutoff, or a
! smearing of the cutoff larger than the cutoff).
!
! MeshCutoff absent: the default of read_esdf_options is -1, the same as
! MeshCutoff <= 0 (8 December 2026, before the xc mesh was the mesh of
! H|psi> chosen by DualApproximation).  The output lists where the value
! comes from: nfac x PWEnergyCutoff and the ect= of each file (meta-GGA).
!
! MeshCutoff > 0 in cpw.in: that value is used, with a warning if it is
! smaller than the ect= of a file (meta-GGA).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdlqp                          !<  array dimension for local potential

  integer, intent(in)                ::  io6                             !<  default output tape
  character(len=6), intent(in)       ::  flgold                          !<  type of calculation (of the restarted run if RSTRT)
  character(len=4), intent(in)       ::  author                          !<  type of exchange and correlation

  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  character(len=2), intent(in)       ::  nameat(mxdtyp)                  !<  chemical symbol for the type i
  integer, intent(in)                ::  iecut(3,mxdtyp)                 !<  suggested cutoffs (Hartree) for atom k: bands, pressure (plane-waves), partial core tau (mesh), -1 if absent
  integer, intent(in)                ::  nqnl(mxdtyp)                    !<  number of points for pseudo interpolation for atom k
  real(REAL64), intent(in)           ::  delqnl(mxdtyp)                  !<  step used in the interpolation for atom k
  real(REAL64), intent(in)           ::  tauc_q(-1:mxdlqp,mxdtyp)        !<  partial core kinetic energy density  (hartree/bohr^3)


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
  logical       ::  ltauc                                                !  the file has a partial core kinetic energy density
  character(len=30)  ::  orig                                            !  origin of the cutoff of the xc mesh, for the output

! parameters

  real(REAL64), parameter  :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  character(len=4), parameter  :: ECNAME(3) = (/'ecb=', 'ecp=', 'ect='/)

! counters

  integer    ::  nt, j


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

        stop 24

      endif
      emax = max(emax, iecut(jc,nt)*UM)
    enddo

    if(emax <= ZERO) then
      write(io6,*)
      write(io6,'("   STOPPED in cpw_reset_cutoffs:  the suggested ",    &
         &        "plane-wave cutoffs are all zero")')
      write(io6,*)

      stop 25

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

    stop 26

  endif

! cutoff of the mesh for exchange and correlation

  elim = (nqnl(1)*delqnl(1))**2 / 2
  do nt = 2,ntype
    elim = min(elim, (nqnl(nt)*delqnl(nt))**2 / 2)
  enddo

  if(ecutxcmesh <= ZERO) then

!   from the pseudopotential files, the contribution of each file is listed

    nfac = 6
    if(lxclda) nfac = 4

    ecutxcmesh = nfac*emax
    write(orig,'(i2," x PWEnergyCutoff")') nfac

    write(io6,*)
    write(io6,'("   MeshCutoff <= 0 or absent, the largest of:")')
    write(io6,'(8x,i2," x PWEnergyCutoff",14x,f10.2," hartree")') nfac, nfac*emax

    if(lxcmgga) then
      do nt = 1,ntype
        if(iecut(3,nt) >= 0) then

          write(io6,'(8x,a2,2x,a4,25x,f10.2," hartree")') nameat(nt),      &
                    ECNAME(3), iecut(3,nt)*UM
          if(iecut(3,nt)*UM > ecutxcmesh) then
            ecutxcmesh = iecut(3,nt)*UM
            orig = ECNAME(3)//' of '//nameat(nt)
          endif

        else

          ltauc = .FALSE.
          do j = 0,nqnl(nt)
            if(tauc_q(j,nt) /= ZERO) ltauc = .TRUE.
          enddo

          if(ltauc) then
            write(io6,'(8x,a2,"  no ",a4," but with core tau")')             &
                      nameat(nt), ECNAME(3)
            write(io6,*)
            write(io6,'("   WARNING in cpw_reset_cutoffs:  the pseudopotential",  &
               &      " file of ",a2," has a partial core kinetic energy",        &
               &      " density but no ",a4)') nameat(nt), ECNAME(3)
            write(io6,'("   the mesh for exchange and correlation may be too",   &
               &      " small, check with larger values of MeshCutoff")')
            write(io6,*)
          else
            write(io6,'(8x,a2,"  no ",a4," (no core tau, not needed for",    &
               &      " the mesh)")') nameat(nt), ECNAME(3)
          endif

        endif
      enddo

      if(ecutxcmesh > elim .and. ecutxcmesh > nfac*emax) then
        write(io6,*)
        write(io6,'("   WARNING in cpw_reset_cutoffs:  the suggested ",       &
           &        "MeshCutoff ",f10.2," is reduced to the extent of ",      &
           &        "the tables ",f10.2," hartree")') ecutxcmesh, elim
        write(io6,*)
        if(elim > nfac*emax) then
          ecutxcmesh = elim
          orig = 'extent of the tables'
        else
          ecutxcmesh = nfac*emax
          write(orig,'(i2," x PWEnergyCutoff")') nfac
        endif
      endif
    endif

    write(io6,*)
    write(io6,'("   Cutoff of the mesh for exchange and correlation ",       &
       &        f10.2," hartree (",a,")")') ecutxcmesh, trim(adjustl(orig))
    write(io6,*)

  else

!   value of cpw.in, compared with the suggestions

    write(io6,*)
    write(io6,'("   Cutoff of the mesh for exchange and correlation ",       &
       &        f10.2," hartree (MeshCutoff in cpw.in)")') ecutxcmesh

    if(lxcmgga) then
      do nt = 1,ntype
        if(iecut(3,nt)*UM > ecutxcmesh) then
          write(io6,*)
          write(io6,'("   WARNING in cpw_reset_cutoffs:  MeshCutoff of ",    &
             &        "cpw.in is smaller than the suggestion ",a4,f10.2,      &
             &        " hartree of ",a2)') ECNAME(3), iecut(3,nt)*UM,         &
                      nameat(nt)
        endif
      enddo
    endif

    if(ecutxcmesh > elim) then
      write(io6,*)
      write(io6,'("   WARNING in cpw_reset_cutoffs:  MeshCutoff ",f10.2,      &
         &        " is beyond the extent of the tables ",f10.2,               &
         &        " hartree")') ecutxcmesh, elim
    endif
    write(io6,*)

  endif

  return

end subroutine cpw_reset_cutoffs
