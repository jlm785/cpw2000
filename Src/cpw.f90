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


!>  Total Energy Plane Wave Calculation
!>
!>  \author       Jose Luis Martins and many others
!>  \version      5.13
!>  \date         Late 1980s,  15 December 2026.
!>  \copyright    GNU Public License v2

program cpw2000

! spaceg_ passed to cpw_scf for tau_by_fft_stress. 29 September 2026. JLM+claude
! kmscr passed to cpw_scf_prepare (xc on the mesh of the potential). 29 September 2026. JLM+claude
! psding_ (pseudopotential quantities in G-space for the crystal). 14 October 2026. JLM+claude
! pwexp_ in cpw_force (smearing of the kinetic energy cutoff). 15 October 2026. JLM+claude
! filename_%file_restart and filename_%iotape_restart defined here. 16 October 2026. JLM+claude
! new_atorb_ removed, atorb_ has several basis sets. 16 October 2026. JLM+claude
! atorb_ in cpw_read_data (choice of atomic basis set). 18 October 2026. JLM+claude
! Old PW.DAT format no longer accepted. 18 October 2026. JLM+claude
! cpw_reset_cutoffs (cutoffs from the pseudopotentials), kmeshxc, mesh for
!   exchange and correlation (MeshCutoff). 27 November 2026. JLM+claude
! cpw_fix_mesh, G-vectors and meshes kept near the minimum, and one last
!   calculation with new ones. 4 December 2026. JLM+claude
! lbfgs is restarted when the meshes are fixed or released. 4 December 2026. JLM+claude
! cpw_reset_nbandin with pseudo_%ztot. 7 December 2026. JLM+claude
! cpw_reset_cutoffs with pseudo_%tauc_q, without pwexp_%lxcmesh. 8 December 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

  use cpw_variables

  implicit none


  type(dims_t)                       ::  dims_                           !<  array dimensions

  type(flags_t)                      ::  flags_                          !<  computational flags

! SHOULD BE CHECKED INSIDE CHOICE_OF_PARAMS

  type(acc_t)                        ::  acc_                            !<  accuracy parameters

  type(crys_t)                       ::  crys_                           !<  crystal structure

  type(pwexp_t)                      ::  pwexp_                          !<  plane-wave expansion choices

  type(moldyn_t)                     ::  moldyn_                         !<  molecular dynamics variables

  type(vcsdyn_t)                     ::  vcsdyn_                         !<  variational cell shape molecular dynamics variables

  type(spaceg_t)                     ::  spaceg_                         !<  space group information

  type(recip_t)                      ::  recip_                          !<  reciprocal space information

  type(strfac_t)                     ::  strfac_                         !<  structure factors

  type(chdens_t)                     ::  chdens_                         !<  charge densities

  type(vcomp_t)                      ::  vcomp_                          !<  Componemts of local potential

  type(pseudo_t)                     ::  pseudo_                         !<  pseudo-potential (Kleinman-Bylander)
  type(psding_t)                     ::  psding_                         !<  pseudopotential quantities in G-space for the crystal

  type(atorb_t)                      ::  atorb_                          !<  atomic orbitals in G-space

  type(enfrst_t)                     ::  total_                          !<  Total energy force stress

  type(enfrst_t)                     ::  ewald_                          !<  Ewald energy force stress

  type(kpoint_t)                     ::  kpoint_                         !<  k-point data

  type(xc_t)                         ::  xc_                             !<  exchange and correlation choice

  type(hamallk_t)                    ::  hamallk_                        !<  hamiltonian size and indexation for all k-points

  type(psiallk_t)                    ::  psiallk_                        !<  psi for all k-points

  type(filename_t)                   ::  filename_                       !<  Information about used files

  character(len=4)                   ::  vdriv                           !<  version of this program
  character(len=250)                 ::  meta_cpw2000                    !<  metadata from cpw.in
  character(len=250)                 ::  meta_pwdat                      !<  metadata (same as meta_cpw2000)
  integer                            ::  iprglob                         !<  level of detail of printout

  real(REAL64)                       ::  ealpha                          !<  G=0 contribution to the total energy (Hartree)

  logical                            ::  lsafescf                        !<  is true if self-consistency was reached.

  real(REAL64)                       ::  exc                             !<  Exchange and correlation energy (Hartree)
  real(REAL64)                       ::  rhovxc                          !<  Integral of rho times vxc (Hartree)
  real(REAL64)                       ::  strxc(3,3)                      !<  d exc / d adot,  exchange and correlatio contribution to stress tensor (contravariant components)

! potential in the FFT mesh

  integer                            ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential FFT mesh of H|psi> (DUAL APPROXIMATION TYPE)
  integer                            ::  kmeshxc(7)                      !<  max value of kgv(i,n) used for the FFT mesh of exchange and correlation (MeshCutoff), kmeshxc = kmscr without MeshCutoff

! dimensions, eigenvalues, eigenvectors, occupations for all k-points

  real(REAL64)                       ::  efermi                          !<  eigenvalue of highest occupied state (T=0) or fermi energy (T/=0), Hartree
  real(REAL64)                       ::  elects                          !<  TS, electronic temperature*entropy (Hartree)


! saving density

  complex(REAL64), allocatable        ::  chdsave(:,:,:)                 !<   saved density for charge extrapolation
  integer                             ::  nsave(3)                       !<   array dimensionsfor charge extrapolation

  integer              ::  iguess
  real(REAL64)         ::  t0,tin,tout,tinit,tfinal
  real(REAL64)         ::  telin,telout,tel0,telfin
  real(REAL64)         ::  symtol
  logical              ::  symkip
  logical                             ::  newcalc                        !  indicates that it is a new calculation (equivalent iter = ist0+1)
  logical                             ::  newcel                         !  indicates that adot has changed on output
  integer              ::  ist0,istep,iconv

  logical              ::  lkpg                                          !  If true use the previous G-vectors (same mtxd and isort)
  logical              ::  lfixmesh                                      !  If true keep the G-vectors of the density and the FFT meshes
  logical              ::  lfixold                                       !  previous value of lfixmesh
  logical              ::  llast                                         !  last calculation, in the optimized cell with new meshes
  integer              ::  nsmall                                        !  number of consecutive small changes of the cell
  logical              ::  lrestart                                      !  restarts lbfgs, the meshes were fixed or released
  real(REAL64)         ::  adotold(3,3)                                  !  metric of the present step
  real(REAL64)         ::  adotmesh(3,3)                                 !  metric of the cell where the meshes were built
  real(REAL64)         ::  enfix, presfix                                !  energy and pressure with the fixed meshes
  real(REAL64)         ::  vcell, bdot(3,3), presnew

  logical              ::  lnewnrk

  real(REAL64)          ::  deltentpy                                    !<  enthalpy difference from last iteration
  real(REAL64)          ::  errfrc                                       !<  maximum error in force (cartesian coordiantes) Hartree/Bohr
  real(REAL64)          ::  errstr                                       !<  maximum error in stress

! hard coded parameter

  integer, parameter                  ::  MXDLBF = 30                    !<  array dimension for l-bfgs optimization

  real(REAL64), parameter             ::  AUTOGPA = 29421.0158_REAL64



! Driver program version

  vdriv = '5.13'

! timing

  call zesec(tinit)
  call zeelap(telin)

! prints top of output file

  call tpage(vdriv)



! restart file

  filename_%file_restart = 'RESTART.DAT'
  filename_%iotape_restart = 7

! reads the input file and does the respective allocations

  call cpw_read_data('cpw.in', vdriv,                                    &
     iprglob, meta_cpw2000, meta_pwdat, symkip, symtol,                  &
     flags_, crys_, pwexp_, kpoint_, xc_, acc_, moldyn_, vcsdyn_,        &
     total_, ewald_, atorb_, filename_, dims_)


! reads the pseudopotential data

  call cpw_read_pseudo(iprglob, xc_%author,                              &
       crys_, pseudo_, atorb_, filename_, dims_)

  call cpw_reset_nbandin(6, pseudo_%ztot, pwexp_%nbandin)

! cutoffs from the pseudopotential files if requested (<= 0 in cpw.in)

  call cpw_reset_cutoffs(6, flags_%flgold, xc_%author,                   &
     crys_%ntype, crys_%nameat, pseudo_%iecut,                           &
     pseudo_%nqnl, pseudo_%delqnl, pseudo_%tauc_q,                       &
     pwexp_%emax, pwexp_%esmear, pwexp_%ecutxcmesh,                      &
     dims_%mxdtyp, dims_%mxdlqp)



! starts or restarts the molecular dynamics, prints crystal structure
! and molecular dynamics parameters and finds symmetry operations

  ist0 = 0

  call cpw_init_mov_print_sym(ist0, iprglob, symkip, symtol,             &
       crys_, flags_, dims_, spaceg_, pwexp_, acc_, xc_,                 &
       moldyn_, vcsdyn_, filename_)



! constructs reciprocal space and allocates recip_,strfac_,psding_,chdens_,vcomp_


  call cpw_gspace(iprglob, kmscr, kmeshxc,                               &
     dims_, crys_, spaceg_, pwexp_, recip_, strfac_, psding_,            &
     chdens_, vcomp_, flags_)


! allow some extra space for degeneracy

  dims_%mxdbnd = pwexp_%nbandin + 5

! calculates integration k-points

  call cpw_bzint(iprglob, lnewnrk,                                       &
     dims_, kpoint_, crys_, spaceg_, pwexp_)

!
! hamiltonian matrix dimensions

  call cpw_size_alloc_hampsi(lnewnrk,                                    &
     dims_, crys_, kpoint_, pwexp_, recip_, atorb_,                      &
     hamallk_, psiallk_, filename_)


! array for saving charge density (unsymmetrized)

  nsave(1) = recip_%kmax(1)
  nsave(2) = recip_%kmax(2)
  nsave(3) = recip_%kmax(3)
  allocate(chdsave(-nsave(1):nsave(1),-nsave(2):nsave(2),                &
                         -nsave(3):nsave(3)))



! Molecular Dynamics / Minimization loop

  newcel = .FALSE.
  newcalc = .TRUE.

  lkpg = .FALSE.
  lfixmesh = .FALSE.
  llast = .FALSE.
  lrestart = .FALSE.
  nsmall = 0
  adotmesh(:,:) = crys_%adot(:,:)

! one extra step for the last calculation with new meshes

  do istep =  ist0+1,moldyn_%nstep+1

    if(istep > moldyn_%nstep .and. .not. llast) exit

    call zesec(t0)
    call zeelap(tel0)


!-----------------------clr----------------------------------------

    if(xc_%author == "TBL") then
      if((flags_%flgcal ==  'ONE   ') .or. (flags_%flgcal == 'ONEVRD')) then
        write(6,*)
        write(6,*) 'Using TBL exchange and correlation'
        write(6,*)
      else
        write(6,*)
        write(6,'("do not use TBL to move atoms")')

        stop 12

      endif
    endif

!-----------------------clr----------------------------------------


!   recalculates, deallocates and reallocates for new cell

    if(newcel) then

      lfixold = lfixmesh

      call cpw_newcell(lfixmesh, lkpg, symkip, iprglob, symtol,          &
      kmscr, kmeshxc, lnewnrk,                                           &
      dims_, recip_, crys_, spaceg_, pwexp_, strfac_, psding_,           &
      chdens_, vcomp_, flags_, kpoint_, atorb_,                          &
      hamallk_, psiallk_, filename_)

      if(.not. lfixmesh) adotmesh(:,:) = crys_%adot(:,:)
      if(lfixold .and. .not. lfixmesh) then
        nsmall = 0
        lrestart = .TRUE.
      endif

    endif

!   End of newcel

    call cpw_scf_prepare(ealpha, iprglob, newcalc,                       &
       nsave, chdsave, kmeshxc,                                          &
       exc, strxc, rhovxc,                                               &
       dims_, crys_, recip_, strfac_, pseudo_, psding_, chdens_, vcomp_, &
       flags_, ewald_, xc_)

    deallocate(chdsave)

    call zesec(tin)
    write(6,*)
    write(6,'("  Computing time for starting (s):  ",3x,f10.2)')         &
               tin - t0


!   Self-Consistency

    if(newcalc .or. newcel) then
      iguess = 0
    else
      iguess = 1
    endif

    if(flags_%flgscf == 'AO    ' .or.                                    &
       flags_%flgscf == 'AOJC  ' .or.                                    &
       flags_%flgscf == 'AOJCPW') then

      if(atorb_%latorb) then

        call cpw_scf('AO', iprglob, iguess, kmscr, kmeshxc,              &
            efermi, elects, exc, strxc, ealpha, lkpg, lsafescf,          &
            dims_, crys_, flags_, pwexp_, recip_, acc_, xc_, strfac_,    &
            vcomp_, pseudo_, atorb_, kpoint_, hamallk_, psiallk_,        &
            total_, ewald_, chdens_, psding_, filename_, spaceg_)

        iguess = 1

      else

        write(6,*)
        write(6,*) '    STOPPED in cpw2000'
        write(6,*) '    Requested a calculation with atomic orbitals,'
        write(6,*) '    but pseudopotential files did not contain'
        write(6,*) '    the necessary data'

        stop 13

      endif

    endif

    if(flags_%flgscf == '    PW' .or. flags_%flgscf == 'AOJCPW') then

      call cpw_scf('PW', iprglob, iguess, kmscr, kmeshxc,                &
      efermi, elects, exc, strxc, ealpha, lkpg, lsafescf,                &
      dims_, crys_, flags_, pwexp_, recip_, acc_, xc_, strfac_,          &
      vcomp_, pseudo_, atorb_, kpoint_, hamallk_, psiallk_,              &
      total_, ewald_, chdens_, psding_, filename_, spaceg_)


    endif



!   Forces and Stresses


    call cpw_force(iprglob,strxc, ealpha, deltentpy, errfrc,             &
    errstr,                                                              &
    dims_, crys_, total_, ewald_, flags_, spaceg_, recip_, pseudo_,      &
    psding_, vcomp_, chdens_, hamallk_, psiallk_, kpoint_, vcsdyn_,      &
    pwexp_, filename_)


    if(flags_%flgcal /= 'ONE   ') then

      nsave(1) = recip_%kmax(1)
      nsave(2) = recip_%kmax(2)
      nsave(3) = recip_%kmax(3)
      allocate(chdsave(-nsave(1):nsave(1),-nsave(2):nsave(2),            &
                         -nsave(3):nsave(3)))

    endif

    if(flags_%flgcal == 'ONE   ') then
      iconv = 1
    elseif(llast) then

!     compares with the result for the fixed meshes in the same cell

      iconv = 1

      call adot_to_bdot(crys_%adot, vcell, bdot)
      presnew = sum(crys_%adot*transpose(total_%stress)) / (3*vcell)

      write(6,*)
      write(6,'("   Optimized cell, with the fixed meshes and with the ",  &
         &      "meshes of this cell:")')
      write(6,'("   energy   ",2f18.8,"   difference ",f14.8,              &
         &      " hartree")') enfix, total_%energy, total_%energy - enfix
      write(6,'("   pressure ",2f18.6,"   difference ",f14.6," GPa")')     &
              presfix*AUTOGPA, presnew*AUTOGPA, (presnew - presfix)*AUTOGPA
      write(6,'("   A large difference means that MeshCutoff is too ",     &
         &      "small.  A small difference is not a proof")')
      write(6,'("   of convergence, the meshes may have not changed.")')
      write(6,*)

    else

      adotold(:,:) = crys_%adot(:,:)

      call cpw_move(newcel, newcalc, iconv, istep ,MXDLBF,               &
      nsave, chdsave, elects, lrestart,                                  &
      dims_, crys_, flags_, vcsdyn_, total_, moldyn_, spaceg_,           &
      chdens_, recip_, filename_)

      newcalc = .FALSE.

    endif

    if(flags_%flgcal /= 'ONE   ') then

      if(flags_%flgcal == 'EPILBF' .or. flags_%flgcal == 'VCSLBF') then
        write(6,*)
        write(6,'(5x,2f14.6,5x,"errfrc,errstr")') errfrc,errstr
        write(6,*)
      endif

      if(flags_%flgcal == 'LBFSYM') then
        write(6,*)
        write(6,'(5x,f14.6,5x,"errfrc")') errfrc
        write(6,*)
      endif

!     keeps the meshes near the minimum, and when the optimization has
!     converged with them does one last calculation with new meshes

      if((flags_%flgcal == 'EPILBF' .or. flags_%flgcal == 'VCSLBF')      &
            .and. pwexp_%lkplusg .and. .not. llast) then

        if(iconv == 1) then

          if(lfixmesh) then
            call adot_to_bdot(adotold, vcell, bdot)
            enfix = total_%energy
            presfix = sum(adotold*transpose(total_%stress)) / (3*vcell)
            llast = .TRUE.
            lfixmesh = .FALSE.
            newcel = .TRUE.
            iconv = 0
          endif

        else

          lfixold = lfixmesh

          call cpw_fix_mesh(lfixmesh, nsmall,                            &
              errfrc, errstr, pwexp_%epskplusg,                          &
              adotold, crys_%adot, adotmesh)

!         energies with different meshes should not be compared by lbfgs (exclusive or)

          lrestart = (lfixmesh .neqv. lfixold)

        endif

      endif



    endif

    call cpw_print_crystal_energy(iprglob, iconv, istep,                 &
     elects,                                                             &
     dims_, crys_, flags_, total_, moldyn_, vcsdyn_)



    if(flags_%flgcal /= 'ONE   ') then

      call zesec(tfinal)
      call zeelap(telfin)


      write(6,*)
      write(6,'("  Computing time for md step (s):",f10.2,               &
        &    "    elapsed time (s):",3x,f10.2)') tfinal-t0,telfin-tel0
      write(6,*)

    endif

    if(iconv == 1) exit

    call move_restart_out(filename_%iotape_restart, 'tmp_rst.dat',       &
    flags_%flgcal,                                                       &
    crys_%ntype, crys_%natom, crys_%nameat, crys_%atmass,                &
    crys_%rat, moldyn_%vat, crys_%adot, vcsdyn_%vadot,                   &
    istep, moldyn_%tstep, moldyn_%beta, moldyn_%tempk,                   &
    moldyn_%iseed, vcsdyn_%strext, vcsdyn_%press, vcsdyn_%celmas,        &
    moldyn_%rat1, moldyn_%frc1, vcsdyn_%adot1, vcsdyn_%frcel1,           &
    dims_%mxdatm, dims_%mxdtyp)

    if(istep == 1) then
      call execute_command_line('cp tmp_rst.dat tmp_restart.dat')
    else
      call execute_command_line('cat tmp_rst.dat >> tmp_restart.dat')
    endif

  enddo


! End of molecular dynamics loop

  if(lsafescf) then

    call cpw_finish('PW_RHO_V.DAT', 21, meta_pwdat, meta_cpw2000,        &
      efermi,                                                            &
      dims_, crys_, spaceg_, xc_, flags_, pwexp_, kpoint_, recip_,       &
      vcomp_, chdens_, filename_)

  endif

  call cpw_clean(crys_, moldyn_, recip_, strfac_, chdens_, psding_,      &
      vcomp_, pseudo_, atorb_, total_, ewald_, kpoint_,                  &
      hamallk_, psiallk_)


  call zesec(tout)
  call zeelap(telout)

  write(6,*)
  write(6,'("  Total computing time (s):   ",f10.2,                      &
     &    "    Elapsed time (s):",3x,f10.2)') tout-tinit,telout-telin
  write(6,*)


  stop

end program cpw2000
