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

!>  Writes the cpw.out file with final geometry to be used as
!>  basis for next cpw.in input file with new geometry
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         June 2017, 14 December 2026.
!>  \copyright    GNU Public License v2

subroutine write_cpwout(io, filename, meta_pwdat, flgcal, callcode,      &
    adot, ntype, natom, nameat, rat, atmass, alatt,                      &
    emax, nbandin, mpgrid, mpshift,                                      &
    lkeat, ltbl,                                                         &
    mxdtyp, mxdatm)

! Adapted June 2017. JLM
! Bug squashed (metadata not from rede) September 2017.
! Write ideal volume if superlattice information is available. 21 June 2021. JLM
! Modified, option to write wave-functions to disk, filename of pseudopotentials. 12 October 2025. JLM
! Adds more options for xc functionals. 22 November 2025. JLM
! New date format. 2 december 2025. JLM
! Documentation, one argument per declaration. 28 September 2026. JLM+claude
! MD.PWCutoffSmearing in the inactive options. 15 October 2026. JLM+claude
! MD.PWCutoffSmearing comment, RSTRT uses the type of the restarted run. 16 October 2026. JLM+claude
! ChoiceOfDefaultAtomicBasisSet in the inactive options. 11 November 2026. JLM+claude
! Full kgrid_Monkhorst_Pack block (mpgrid, mpshift). 19 November 2026. JLM+claude WARNING NEW API
! Rede.Date and Rede.Time not written if blank. 21 November 2026. JLM+claude
! MeshCutoff in the options (commented). 27 November 2026. JLM+claude
! MD.CG.UseFixedkplusG commented if not VCSLBF or EPILBF (default depends on the type of run). 4 December 2026. JLM+claude
! MeshCutoff comment, absent is the same as <= 0. 7 December 2026. JLM+claude
! MD.CG.StressTol in the inactive options, defaults of ScfTolerance, MaxSCFIterations,
!   MD.CG.StepMax and MD.CG.Tolerance. 14 December 2026. JLM+claude


  implicit none

  integer, parameter  :: REAL64 = selected_real_kind(12)

! input:

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of types of atoms

  integer, intent(in)                ::  io                              !<  tape number
  character(len=20), intent(in)      ::  filename                        !<  name of output file

  character(len=250), intent(in)     ::  meta_pwdat                      !<  metadata from cpw_in or PW.DAT

  character(len=6), intent(in)       ::  flgcal                          !<  type of md calculation
  character(len=13), intent(in)      ::  callcode                        !<  identification of the calling code

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  character(len=2), intent(in)       ::  nameat(mxdtyp)                  !<  chemical symbol for the type i
  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  k-th component (in lattice coordinates) of the position of the n-th atom of type i
  real(REAL64), intent(in)           ::  atmass(mxdtyp)                  !<  atomic mass (in a.u.) of atom of type i

  real(REAL64), intent(in)           ::  alatt                           !<  lattice constant

  real(REAL64), intent(in)           ::  emax                            !<  kinetic energy cutoff of plane wave expansion (Hartree).
  integer, intent(in)                ::  nbandin                         !<  target for number of bands

  integer, intent(in)                ::  mpgrid(3,3)                     !<  supercell of the Monkhorst-Pack mesh,  A_i = sum_j mpgrid(i,j) a_j  (line i of kgrid_Monkhorst_Pack)
  real(REAL64), intent(in)           ::  mpshift(3)                      !<  shift of the mesh in units of the reciprocal vectors of the supercell (usually 0.5)

  logical, intent(in)                ::  lkeat                           !<  sets the keating option
  logical, intent(in)                ::  ltbl                            !<  toggles XC between TBL and CA

! local:

  real(REAL64)       ::  avec(3,3),bvec(3,3)
  real(REAL64)       ::  bdot(3,3),vcell
  real(REAL64)       ::  volideal

  integer            ::  nlatpl                                          ! number of lattice planes
  character(len=3)   ::  vers                                            ! program version
  character(len=50)  ::  title                                           ! title of the calculation
  character(len=140) ::  metadata                                        ! metadata of the calculation

  character(len=9)   ::  dmydate                                         ! date in the day-month-year format
  character(len=10)  ::  ymddate                                         ! date in the year.month.day format

  integer  ::  isl1(3),isl2(3),isl3(3)
  integer  ::  nat
  integer  ::  istart, iend, ioerr
  integer  ::  idet

! counters

  integer       ::  nt, n, i, j


! open file

  open(unit = io, file = adjustl(trim(filename)), status='UNKNOWN',      &
            form='FORMATTED')

  write(io,'(72a1)') ("#",j=1,72)
  write(io,'("#",70x,"#")')
  write(io,'("#",6x,"cpw.in input file generated by ",a13, 20x,"#")')    &
                callcode
  write(io,'("#",70x,"#")')
  write(io,'(72a1)') ("#",j=1,72)

  read(meta_pwdat,'(3(3i4,2x),8x,i3,3x,a3,1x,a50,a140)', iostat=ioerr)   &
             (isl1(i),i=1,3), (isl2(i),i=1,3), (isl3(i),i=1,3),          &
             nlatpl, vers, title, metadata

  if(ioerr == 0) then

    write(io,*)
    write(io,'("#------------------------------------------------")')
    write(io,'("# Rede metadata")')
    write(io,'("#------------------------------------------------")')
    write(io,*)

    write(io,'("%block Rede.Superlattice")')
    write(io,'(12x,3i6)') (isl1(i),i=1,3)
    write(io,'(12x,3i6)') (isl2(i),i=1,3)
    write(io,'(12x,3i6)') (isl3(i),i=1,3)
    write(io,'("%endblock Rede.Superlattice")')
    write(io,*)

    write(io,'("Rede.NumberOfLatticePlanes",3x,i6)') nlatpl
    write(io,*)

    write(io,'("Rede.Version",18x,a3)') vers
    write(io,*)

    write(io,'("Rede.Title",10x,a50)') title
    write(io,*)

    istart = 1
    do i=1,135
      if(metadata(i:i+4) == '#NAME') then
        istart = i+6

        exit

      endif
    enddo

    iend = 140
    do i=1,125
      if(metadata(i:i+4) == '#DATE') then
        iend = i-1
        dmydate = metadata(i+6:i+14)
        if(len_trim(dmydate) > 0) then
          call zedate_convert(dmydate, ymddate, .FALSE.)
          write(io,'("Rede.Date",21x,a10,"    #  ",a9)') ymddate, dmydate
          write(io,*)
        endif

        exit

      endif
    enddo

    do i=1,126
      if(metadata(i:i+4) == '#TIME') then
        if(len_trim(metadata(i+6:i+13)) > 0) then
          write(io,'("Rede.Time",21x,a8)') metadata(i+6:i+13)
          write(io,*)
        endif

        exit

      endif
    enddo

    write(io,'("Rede.Name",21x,140a1)') (metadata(i:i),i=istart,iend)
    write(io,*)

    write(io,'("SystemLabel",19x,140a1)') (metadata(i:i),i=istart,iend)
    write(io,*)

!   writes to default output the "ideal" volume

    idet = isl1(1)*isl2(2)*isl3(3) + isl1(2)*isl2(3)*isl3(1) +           &
           isl1(3)*isl2(1)*isl3(2) - isl1(3)*isl2(2)*isl3(1) -           &
           isl1(1)*isl2(3)*isl3(2) - isl1(2)*isl2(1)*isl3(3)

    if(idet /= 0) then

      call adot_to_bdot(adot,vcell,bdot)
      volideal = idet*(alatt*alatt*alatt/4)

      write(6,*)
      write(6,'(3x,f15.3,3x,f10.4,5x,"idealredevolume,ratio")')          &
            volideal, vcell/volideal
      write(6,*)

    endif

  else

    write(io,*)
    write(io,'("SystemLabel",19x,20a1)') (meta_pwdat(i:i),i=1,20)
    write(io,*)
  endif

  write(io,*)
  write(io,'("#------------------------------------------------")')
  write(io,'("# Crystal structure")')
  write(io,'("#------------------------------------------------")')
  write(io,*)
  write(io,'("LatticeConstant",10x,f16.8,5x,"bohr")') alatt
  write(io,*)

  call adot_to_avec_sym(adot,avec,bvec)

  write(io,'("%block LatticeVectors")')
  write(io,'(3(3x,f16.8))') avec(1,1)/alatt,avec(2,1)/alatt,avec(3,1)/alatt
  write(io,'(3(3x,f16.8))') avec(1,2)/alatt,avec(2,2)/alatt,avec(3,2)/alatt
  write(io,'(3(3x,f16.8))') avec(1,3)/alatt,avec(2,3)/alatt,avec(3,3)/alatt
  write(io,'("%endblock LatticeVectors")')
  write(io,*)

! Finds total number of atoms

  nat = 0
  do i=1,ntype
    nat = nat + natom(i)
  enddo

  write(io,'("NumberOfSpecies",9x,i8)') ntype
  write(io,*)

  write(io,'("NumberOfAtoms",9x,i8)') nat
  write(io,*)

  write(io,'("%block Chemical_Species_Label")')
  do i = 1,ntype
    call p_tbl_charge(nameat(i),n)
    write(io,'(i6,3x,i5,3x,a2)') i,n,nameat(i)
  enddo
  write(io,'("%endblock Chemical_Species_Label")')
  write(io,*)

  write(io,'("AtomicCoordinatesFormat",5x,"Fractional")')
  write(io,*)


  write(io,'("%block AtomicCoordinatesAndAtomicSpecies")')

  do nt = 1,ntype
  do i = 1,natom(nt)
     write(io,'(3x,3f16.8,4x,i5,5x,"#  ",a2,3x,i5)')                     &
           (rat(j,i,nt),j=1,3),nt,nameat(nt),i
  enddo
  enddo
  write(io,'("%endblock AtomicCoordinatesAndAtomicSpecies")')
  write(io,*)

  write(io,'("StructureSource",15x,a13)') callcode
  write(io,*)

  write(io,'("#------------------------------------------------")')
  write(io,'("# Energy cutoff, bands,  and Brillouin mesh")')
  write(io,'("#------------------------------------------------")')
  write(io,*)

  write(io,'("PWEnergyCutoff",13x,f12.4,6x,"hartree")')  emax
  write(io,*)

  write(io,'("NumberOfEigenStates",12x,i8)') nbandin
  write(io,*)

  write(io,'("%block kgrid_Monkhorst_Pack")')
  do i = 1,3
    write(io,'(8x,3(2x,i6),3x,f12.6)')  (mpgrid(i,j),j=1,3), mpshift(i)
  enddo
  write(io,'("%endblock kgrid_Monkhorst_Pack")')
  write(io,*)


  write(io,*)
  write(io,'("#------------------------------------------------")')
  write(io,'("# Active options")')
  write(io,'("#------------------------------------------------")')
  write(io,*)

  write(io,'("MD.TypeOfRun",18x,a6,8x,"# ONE,EPILBF,MICRO,LANG,",        &
     &    "LBFSYM,VCSLNG,VCSLBF,RSTRT,EPILNG,EOSVOL,EOSEPI")') flgcal
  write(io,*)

  if(callcode == 'pre_relax_vff') then
    write(io,'("MD.PotentialModel             KEATNG        ",           &
       &        "# KEATNG (do not use LENJON,LJCLST) ")')
    write(io,*)
  endif

  write(io,'("UseSymmetry                   .true.        # .true. , .false. ")')
  write(io,*)

  if(lkeat) then
    write(io,'("MD.UseKeatingCorrections      .true.        # .true. , .false. ")')
  else
    write(io,'("MD.UseKeatingCorrections      .false.       # .true. , .false. ")')
  endif
  write(io,*)

  if(flgcal == "EPILBF" .or. flgcal == "VCSLBF") then
    write(io,'("MD.CG.UseFixedkplusG          .true.        # .true. , .false. ")')
    write(io,*)
  elseif(callcode == 'pre_relax_vff') then
    write(io,'("MD.CG.UseFixedkplusG          .false.       # .true. , .false. ")')
    write(io,*)
  else
    write(io,'("#MD.CG.UseFixedkplusG         .true.        #",          &
     &    " default .true. VCSLBF, EPILBF, .false. others")')
    write(io,*)
  endif


  write(io,'("TypeOfScfDiag                 AOJCPW        # PW,AO,AOJC,AOJCPW")')
  write(io,*)

  write(io,'("DualApproximation             .true.        #  .true. , .false.")')
  write(io,'("#MeshCutoff                   0.0 hartree     #",            &
     &    " xc mesh, <= 0 or absent from pseudopotentials")')
  write(io,*)

  if(ltbl) then
    write(io,'("XC.Authors                    TBL           # CA, PBE, TBL, VWN, LAK, BR, TASK, R2SC")')
  else
    write(io,'("XC.Authors                    CA            # CA, PBE, TBL, VWN, LAK, BR, TASK, R2SC")')
  endif
  write(io,*)

  write(io,'("Xc.TBL.C                      1.04          #",            &
      & " sets Tran-Blaha constant (if negative use calculated)")')
  write(io,*)

  idet = 2
  if(callcode == 'pre_relax_vff') idet = 1
  write(io,'("PrintingLevel",15x,i3,13x,"# 1, 2, 3")') idet
  write(io,*)

  if(callcode == 'pre_relax_vff') then
    write(io,'("MaxSCFIterations            1000              #")')
    write(io,*)
    write(io,'("MaxDiagIterations            200              #")')
    write(io,*)
    write(io,'("ElectronicTemperature        300 K          #")')
    write(io,*)
  endif


  write(io,*)
  write(io,'("#------------------------------------------------")')
  write(io,'("# MD Inactive options")')
  write(io,'("#------------------------------------------------")')
  write(io,*)

  write(io,'("#MD.InitialTemperature        300 K           #")')
  write(io,'("#MD.TargetTemperature         300 K           #")')
  write(io,'("#MD.TargetPressure            0 GPa           #")')
  write(io,*)
  write(io,'("#MD.NumberOfSteps             10              #")')
  write(io,'("#MD.LengthTimeStep            2.4 fs          #")')
  write(io,'("#MD.FrictionFracInvTimeStep   20.0            #")')
  write(io,*)
  write(io,'("#MD.CG.Tolerance        0.00001 ''har/bohr''    #")')
  write(io,'("#MD.CG.StressTol              0.005 GPa       #")')
  write(io,'("#MD.CG.StepMax                0.1 bohr        #")')
  write(io,'("#MD.CG.FixedkplusGTol    0.05 ''har/bohr''      #")')
  write(io,*)
  write(io,'("#%block MD.TargetStress                       #")')
  write(io,'("   0.0 0.0 0.0                                #")')
  write(io,'("   0.0 0.0 0.0                                #")')
  write(io,'("   0.0 0.0 0.0                                #")')
  write(io,'("#%endblock   MD.TargetStress                  #")')
  write(io,*)
  write(io,'("#MD.CellMass                  10.0            #")')
  write(io,'("#MD.Seed                      76978           #")')
  write(io,'("#MD.PWCutoffSmearing          0.5 hartree     #",          &
     &    " default min(0.5, 5% cutoff) VCS*, EPI*, EOS*, 0 others")')

  write(io,*)
  write(io,'("#------------------------------------------------")')
  write(io,'("# Electronic Structure Inactive options")')
  write(io,'("#------------------------------------------------")')
  write(io,*)

  if(callcode /= 'pre_relax_vff') then
    write(io,'("#MaxSCFIterations             60              #")')
    write(io,'("#MaxDiagIterations             20             #")')
    write(io,*)
    write(io,'("#ElectronicTemperature        1000 K          #")')
    write(io,*)
  endif
  write(io,'("#TypeOfPotentialMixing        BFGS            # BFGS, BROYD1")')
  write(io,*)
  write(io,'("#TypeOfPseudopotential        PSEUKB          # PSEUKB")')
  write(io,'("#PathToPseudos                tmp             #")')
  write(io,'("#PseudoSuffix                 _POTKB_F.DAT    # _POTKB_F.DAT")')
  write(io,'("#TapeToReadPseudo             40              #")')
  write(io,*)
  write(io,'("#%block ChoiceOfDefaultAtomicBasisSet         #",          &
     &    " species index, basis set (default 1)")')
  do nt = 1,ntype
    write(io,'(i6,i6,34x,"#  ",a2)') nt, 1, nameat(nt)
  enddo
  write(io,'("#%endblock ChoiceOfDefaultAtomicBasisSet      #")')
  write(io,*)
  write(io,'("#TapeToSavePsi                10              #")')
  write(io,'("#PathToSavePsi                tmp             #")')
  write(io,*)
  write(io,'("#ScfTolerance                 0.00001         #",          &
     &    " default 0.000001 LBFSYM, VCSLBF, EPILBF, 0.00001 others")')
  write(io,'("#DiagTolerance                0.0001          #")')
  write(io,'("#SymmTolerance                1.0E-5          #")')

  close(unit = io)

  return

end subroutine write_cpwout

