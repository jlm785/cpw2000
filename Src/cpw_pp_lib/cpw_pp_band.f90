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

!>  Driver for the calculation of the band structure
!>
!>  \author       Carlos Loia Reis, Jose Luis Martins
!>  \version      5.13
!>  \date         20 January 2022. 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine cpw_pp_band(ioreplay,                                         &
           dims_, flags_, crys_, recip_, pseudo_, atorb_, pwexp_,        &
           strfac_,  vcomp_, lgks,                                       &
           efermi, meta_cpw2000, title, subtitle,                        &
           epspsi, icmax)

! Breakup of cpw_pp_band_dos_opt. 20 January 2022. JLM
! Remove iguess. 11 November 2023. JLM
! Documentation, one argument per declaration. 28 September 2026. JLM+claude
! Constants updated to CODATA 2022 (HARTREE). 3 October 2026. JLM+claude
! Generalized Kohn-Sham meta-GGA, lgks and vtau passed. 7 October 2026. JLM+claude
! pseudo_%nq, pseudo_%delq, pseudo_%vkb renamed nqnl, delqnl, vkbraw. 14 October 2026. JLM+claude
! atorb_%n_bsets, atorb_%jbset, dims_%mxdset (several atomic basis sets). 16 October 2026. JLM+claude
! Option 8, band structure in the atomic orbital basis (out_band with diag_type). 20 October 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer


  use cpw_variables

  implicit none

!  integer, parameter          :: REAL64 = selected_real_kind(12)

  integer, intent(in)                     ::  ioreplay                   !<  tape number for reproducing calculations

  type(dims_t)                            ::  dims_                      !<  array dimensions
  type(flags_t)                           ::  flags_                     !<  computational flags
  type(crys_t)                            ::  crys_                      !<  crystal structure
  type(recip_t)                           ::  recip_                     !<  reciprocal space information
  type(pseudo_t)                          ::  pseudo_                    !<  pseudo-potential (Kleinman-Bylander)
  type(atorb_t)                           ::  atorb_                     !<  atomic orbitals in G-space
  type(pwexp_t)                           ::  pwexp_                     !<  plane-wave expansion choices
  type(strfac_t)                          ::  strfac_                    !<  structure factors
  type(vcomp_t)                           ::  vcomp_                     !<  local potential contributions
  logical, intent(in)                ::  lgks                            !<  generalized Kohn-Sham meta-GGA (vtau term)

  real(REAL64), intent(in)                ::  efermi                     !<  eigenvalue of highest occupied state (T=0) or fermi energy (T/=0), Hartree

! information about the calculation

  character(len=50), intent(in)           ::  title                      !<  title for plots
  character(len=140), intent(in)          ::  subtitle                   !<  subtitle for plots
  character(len=250), intent(in)          ::  meta_cpw2000               !<  metadata from cpw2000

! other variables

  integer                 ::  ios
  integer                 ::  imeth, idiag


  real(real64)            :: epspsi                                      !<  accuracy of eigenvalues
  integer                 :: icmax                                       !<  maximum number of iterations for diagonalization

  character(len=1)        ::  yesno

  character(len=4)        ::  diag_type                                  !  selects diagonalization, 'pw  ','ao  ','aojc'
  logical                 ::  lworkers                                   !  use workers in calculation

  integer                 ::  ninterp, nignore
  real(real64)            ::  xsvd, csvd

  character(len=14)       ::  file_band_lines                            !  SHOULD BE INPUT AND PROPAGATED

! constants

  real(REAL64), parameter  :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  real(REAL64), parameter  :: HARTREE = 27.211386246_REAL64

  file_band_lines = 'BAND_LINES.DAT'

  write(6,*)
  write(6,*)  '  The circuit will be read from file  ', file_band_lines
  write(6,*)
  write(6,*)  '  Which method you want to use?'
  write(6,*)  '  1:  full plane wave basis diagonalization'
  write(6,*)  '  2:  diagonalization in a Luttinger-Kohn basis'
  write(6,*)  '  3:  k.p method'
  write(6,*)  '  4:  2-k-point Luttinger-Kohn interpolation'
  write(6,*)  '  5:  band-unfolding with full diagonalization'
  write(6,*)  '  6:  prepare file for later ploting with',      &
              '      information about atomic orbitals with unfolding'
  write(6,*)  '  7:  band-unfolding with 2-k-point Luttinger-Kohn interpolation'
  write(6,*)  '  8:  diagonalization in the atomic orbital basis'

  read(5,*,iostat=ios) imeth
  write(ioreplay,*) imeth,'   method'

  if(ios /= 0) then
    imeth = 0
    write(6,*)
    write(6,*) '  error processing default input '
    write(6,*)

    return

  endif

  if(imeth == 1) then

    write(6,*)
    write(6,*)  '  Diagonalizing in full plane wave basis'
    write(6,*)  '  Output will be in files band*'
    write(6,*)

    call out_band('pw  ', title, subtitle,                               &
        pwexp_%emax, flags_%flgdal, flags_%flgpsd,                       &
        epspsi, icmax, pseudo_%ztot, efermi,                             &
        crys_%adot, crys_%ntype, crys_%natom, crys_%rat,                 &
        recip_%ng, recip_%kgv, recip_%phase, recip_%conj,                &
        recip_%ns, recip_%inds, recip_%kmax,                             &
        recip_%indv, recip_%ek,                                          &
        strfac_%sfact, strfac_%icmplx,                                   &
        vcomp_%veff, lgks, vcomp_%vtau,                                  &
        pseudo_%nqnl, pseudo_%delqnl, pseudo_%vkbraw, pseudo_%nkb,       &
        atorb_%latorb, atorb_%n_bsets, atorb_%jbset,                     &
        atorb_%norbat, atorb_%nqwf, atorb_%delqwf,                       &
        atorb_%wvfao, atorb_%lorb,                                       &
        dims_%mxdtyp, dims_%mxdatm, dims_%mxdgve, dims_%mxdnst,          &
        dims_%mxdlqp, dims_%mxdcub, dims_%mxdlao, dims_%mxdset)



  elseif(imeth == 2) then

    write(6,*)
    write(6,*)  '  Diagonalizing in a Luttinger-Kohn basis'
    write(6,*)  '  Output will be in files band*'
    write(6,*)


    call out_band_kdotp_var(title, subtitle,                             &
        pwexp_%emax, flags_%flgdal, flags_%flgpsd,                       &
        epspsi, icmax, pseudo_%ztot, efermi,                             &
        crys_%adot, crys_%ntype, crys_%natom, crys_%rat,                 &
        recip_%ng, recip_%kgv, recip_%phase, recip_%conj,                &
        recip_%ns, recip_%inds, recip_%kmax,                             &
        recip_%indv, recip_%ek,                                          &
        strfac_%sfact, strfac_%icmplx,                                   &
        vcomp_%veff, lgks, vcomp_%vtau,                                  &
        pseudo_%nqnl, pseudo_%delqnl, pseudo_%vkbraw, pseudo_%nkb,       &
        atorb_%latorb, atorb_%n_bsets, atorb_%jbset,                     &
        atorb_%norbat, atorb_%nqwf, atorb_%delqwf,                       &
        atorb_%wvfao, atorb_%lorb,                                       &
        dims_%mxdtyp, dims_%mxdatm, dims_%mxdgve, dims_%mxdnst,          &
        dims_%mxdlqp, dims_%mxdcub, dims_%mxdlao, dims_%mxdset)


  elseif(imeth == 3) then

    write(6,*)
    write(6,*)  '  Using k.p method'
    write(6,*)  '  Output will be in files band*'
    write(6,*)  '  Files matrix_kdotp* for use in the ',                 &
                '  off-line (Silvaco) software will be created'
    write(6,*)


    call out_band_kdotp_2nd(title, subtitle,                             &
        pwexp_%emax, flags_%flgdal, flags_%flgpsd,                       &
        epspsi, icmax, pseudo_%ztot, efermi,                             &
        crys_%adot, crys_%ntype, crys_%natom, crys_%rat,                 &
        recip_%ng, recip_%kgv, recip_%phase, recip_%conj,                &
        recip_%ns, recip_%inds, recip_%kmax,                             &
        recip_%indv, recip_%ek,                                          &
        strfac_%sfact, strfac_%icmplx,                                   &
        vcomp_%veff, lgks, vcomp_%vtau,                                  &
        pseudo_%nqnl, pseudo_%delqnl, pseudo_%vkbraw, pseudo_%nkb,       &
        atorb_%latorb, atorb_%n_bsets, atorb_%jbset,                     &
        atorb_%norbat, atorb_%nqwf, atorb_%delqwf,                       &
        atorb_%wvfao, atorb_%lorb,                                       &
        dims_%mxdtyp, dims_%mxdatm, dims_%mxdgve, dims_%mxdnst,          &
        dims_%mxdlqp, dims_%mxdcub, dims_%mxdlao, dims_%mxdset)


  elseif(imeth == 4) then

    write(6,*)
    write(6,*)  '  Using 2-k-point GLK interpolation method'
    write(6,*)  '  Output will be in files band*'
    write(6,*)

    write(6,*)
    write(6,*) '  How many interpolation points you want between'
    write(6,*) '  pairs of calculated k-points?'
    write(6,*)

    read(5,*,iostat=ios) ninterp
    write(ioreplay,*) ninterp,'   number of LK interp. points'

    if(ios /= 0) then
      ninterp = 10
      write(6,*)
      write(6,*) '  error processing default input '
      write(6,*) '  using ninterp = 10 '
      write(6,*)
    endif

    if(ninterp < 1) then

      write(6,*) '  exiting program '
      write(6,*) '  non positive number of points'
      write(6,*)

      stop 68

    elseif(ninterp > 100) then

      write(6,*) '  number of points = ', ninterp
      write(6,*) '  seems too large... '
      write(6,*)

    endif

    write(6,*)
    write(6,*) '  Do you want to use the default GLK values'
    write(6,*)

    read(5,*) yesno
    write(ioreplay,*) yesno,'   default GLK values'

    if(yesno == 'N' .or. yesno == 'n') then

      write(6,*)
      write(6,*) '  How many lower bands you want to ignore?'
      write(6,*)

      read(5,*,iostat=ios) nignore
      write(ioreplay,*) nignore,'   number of ignored bands'
      if(ios /= 0 .or. nignore < 0) then
        nignore = 0
        write(6,*)
        write(6,*) '  nignore = 0 '
        write(6,*)
      endif

      write(6,*)
      write(6,*) '  Maximum number of bands to keep after SVD?'
      write(6,*) '  Multiple of nband, answer between 1 and 2.'
      write(6,*)

      read(5,*,iostat=ios) csvd
      write(ioreplay,*) csvd,'   csvd in GLK'
      if(ios /= 0 .or. csvd < UM) then
        csvd = UM
        write(6,*)
        write(6,'("  csvd = ",f14.6)') csvd
        write(6,*)
      endif
      if(csvd > 2*UM) then
        csvd = 2*UM
        write(6,*)
        write(6,'("  csvd = ",f14.6)') csvd
        write(6,*)
      endif

      write(6,*)
      write(6,*) '  Singular value threshold to keep bands after SVD?'
      write(6,*) '  Answer between 0 and 0.5.'
      write(6,*)

      read(5,*,iostat=ios) xsvd
      write(ioreplay,*) xsvd,'   xsvd in GLK'
      if(ios /= 0 .or. xsvd < 0.00001) then
        xsvd = 0.00001
        write(6,*)
        write(6,'("  xsvd = ",f14.6)') xsvd
        write(6,*)
      endif
      if(xsvd > 0.5) then
        xsvd = 0.5
        write(6,*)
        write(6,'("  xsvd = ",f14.6)') xsvd
        write(6,*)
      endif

    else

      nignore = 0
      csvd = 1.0
      xsvd = 0.00001

    endif


    call out_band_glk(title, subtitle,                                   &
        ninterp, nignore, xsvd, csvd,                                    &
        pwexp_%emax, flags_%flgdal, flags_%flgpsd,                       &
        epspsi, icmax, pseudo_%ztot, efermi,                             &
        crys_%adot, crys_%ntype, crys_%natom, crys_%rat,                 &
        recip_%ng, recip_%kgv, recip_%phase, recip_%conj,                &
        recip_%ns, recip_%inds, recip_%kmax,                             &
        recip_%indv, recip_%ek,                                          &
        strfac_%sfact, strfac_%icmplx,                                   &
        vcomp_%veff, lgks, vcomp_%vtau,                                  &
        pseudo_%nqnl, pseudo_%delqnl, pseudo_%vkbraw, pseudo_%nkb,       &
        atorb_%latorb, atorb_%n_bsets, atorb_%jbset,                     &
        atorb_%norbat, atorb_%nqwf, atorb_%delqwf,                       &
        atorb_%wvfao, atorb_%lorb,                                       &
        dims_%mxdtyp, dims_%mxdatm, dims_%mxdgve, dims_%mxdnst,          &
        dims_%mxdlqp, dims_%mxdcub, dims_%mxdlao, dims_%mxdset)


  elseif(imeth == 5) then

    write(6,*)
    write(6,*)  '  Using Full diagonalization with unfolding'
    write(6,*)

    write(6,*)
    write(6,*)  '  Are you a human (y/n)? '
    write(6,*)  '  You need to be very careful if you answer no!'

    read(5,*) yesno
    write(ioreplay,*) yesno,'   Blade Runner test'
    if(yesno == 'N' .or. yesno == 'n') then
      lworkers = .TRUE.
    else
      lworkers = .FALSE.
    endif

    diag_type = 'pw  '

    if(atorb_%latorb) then
      write(6,*)
      write(6,*)  '  which diagonalization do you want to use'
      write(6,*)  '  1)  full pw diagonalization'
      write(6,*)  '  2)  diagonalization in atomic orbitals followed by a single iteration Jacobi correction'
      write(6,*)  '  3)  diagonalization in atomic orbitals'

      read(5,*,iostat=ios) idiag
      write(ioreplay,*) idiag,'   diagonal. method in LK DOS'

      if(idiag == 2) then
        diag_type = 'aojc'
        write(6,*) '  using aojc diagonalization'
      elseif(idiag == 3) then
        diag_type = 'ao  '
        write(6,*) '  using ao diagonalization'
      else
        write(6,*) '  using pw diagonalization'
      endif
    endif



    call out_band_fold(diag_type, lworkers,                              &
        meta_cpw2000, title, subtitle,                                   &
        pwexp_%emax, flags_%flgdal, flags_%flgpsd,                       &
        epspsi, icmax, pseudo_%ztot,                                     &
        crys_%adot, crys_%ntype, crys_%natom, crys_%rat,                 &
        recip_%ng, recip_%kgv, recip_%phase, recip_%conj,                &
        recip_%ns, recip_%inds, recip_%kmax,                             &
        recip_%indv, recip_%ek,                                          &
        strfac_%sfact, strfac_%icmplx,                                   &
        vcomp_%veff, lgks, vcomp_%vtau,                                  &
        pseudo_%nqnl, pseudo_%delqnl, pseudo_%vkbraw, pseudo_%nkb,       &
        atorb_%latorb, atorb_%n_bsets, atorb_%jbset,                     &
        atorb_%norbat, atorb_%nqwf, atorb_%delqwf,                       &
        atorb_%wvfao, atorb_%lorb,                                       &
        dims_%mxdtyp, dims_%mxdatm, dims_%mxdgve, dims_%mxdnst,          &
        dims_%mxdlqp, dims_%mxdcub, dims_%mxdlao, dims_%mxdset)

  elseif(imeth == 6) then

    write(6,*)
    write(6,*)  '  prepare file for later ploting'
    write(6,*)  '  including atomic orbital info'
    write(6,*)

    write(6,*)
    write(6,*)  '  Are you a human (y/n)? '
    write(6,*)  '  You need to be very careful if you answer no!'

    read(5,*) yesno
    write(ioreplay,*) yesno,'   Blade Runner test'
    if(yesno == 'N' .or. yesno == 'n') then
      lworkers = .TRUE.
    else
      lworkers = .FALSE.
    endif

    diag_type = 'pw  '

    if(atorb_%latorb) then
      write(6,*)
      write(6,*)  '  which diagonalization do you want to use'
      write(6,*)  '  1)  full pw diagonalization'
      write(6,*)  '  2)  diagonalization in atomic orbitals followed by a single iteration Jacobi correction'
      write(6,*)  '  3)  diagonalization in atomic orbitals'

      read(5,*,iostat=ios) idiag
      write(ioreplay,*) idiag,'   diagonal. method in LK DOS'

      if(idiag == 2) then
        diag_type = 'aojc'
        write(6,*) '  using aojc diagonalization'
      elseif(idiag == 3) then
        diag_type = 'ao  '
        write(6,*) '  using ao diagonalization'
      else
        write(6,*) '  using pw diagonalization'
      endif
    endif



    call out_band_atom_info_fold(diag_type, lworkers,                    &
        meta_cpw2000, title, subtitle,                                   &
        pwexp_%emax, flags_%flgdal, flags_%flgpsd,                       &
        epspsi, icmax, pseudo_%ztot, efermi,                             &
        crys_%adot, crys_%ntype, crys_%natom,                            &
        crys_%nameat, crys_%rat,                                         &
        recip_%ng, recip_%kgv, recip_%phase, recip_%conj,                &
        recip_%ns, recip_%inds, recip_%kmax,                             &
        recip_%indv, recip_%ek,                                          &
        strfac_%sfact, strfac_%icmplx,                                   &
        vcomp_%veff, lgks, vcomp_%vtau,                                  &
        pseudo_%nqnl, pseudo_%delqnl, pseudo_%vkbraw, pseudo_%nkb,       &
        atorb_%latorb, atorb_%n_bsets, atorb_%jbset,                     &
        atorb_%norbat, atorb_%nqwf, atorb_%delqwf,                       &
        atorb_%wvfao, atorb_%lorb,                                       &
        dims_%mxdtyp, dims_%mxdatm, dims_%mxdgve, dims_%mxdnst,          &
        dims_%mxdlqp, dims_%mxdcub, dims_%mxdlao, dims_%mxdset)

  elseif(imeth == 7) then

    write(6,*)
    write(6,*)  '  Using 2-k-point LK interpolation method with unfolding'
    write(6,*)  '  Output will be in files band*'
    write(6,*)


    write(6,*)
    write(6,*)  '  Are you a human (y/n)? '
    write(6,*)  '  You need to be very careful if you answer no!'

    read(5,*) yesno
    write(ioreplay,*) yesno,'   Blade Runner test'
    if(yesno == 'N' .or. yesno == 'n') then
      lworkers = .TRUE.
    else
      lworkers = .FALSE.
    endif


    write(6,*)
    write(6,*) '  Do you want to use the default GLK values'
    write(6,*)

    read(5,*) yesno
    write(ioreplay,*) yesno,'   default GLK values'

    if(yesno == 'N' .or. yesno == 'n') then

      diag_type = 'pw  '

      if(atorb_%latorb) then
        write(6,*)
        write(6,*)  '  which diagonalization do you want to use'
        write(6,*)  '  1)  full pw diagonalization'
        write(6,*)  '  2)  diagonalization in atomic orbitals followed by a single iteration Jacobi correction'
        write(6,*)  '  3)  diagonalization in atomic orbitals'

        read(5,*,iostat=ios) idiag
        write(ioreplay,*) idiag,'   diagonal. method in LK DOS'

        if(idiag == 2) then
          diag_type = 'aojc'
          write(6,*) '  using aojc diagonalization'
        elseif(idiag == 3) then
          diag_type = 'ao  '
          write(6,*) '  using ao diagonalization'
        else
          write(6,*) '  using pw diagonalization'
        endif
      endif


      write(6,*)
      write(6,*) '  Maximum number of bands to keep after SVD?'
      write(6,*) '  Multiple of nband, answer between 1 and 4.'
      write(6,*)

      read(5,*,iostat=ios) csvd
      write(ioreplay,*) csvd,'   csvd in GLK'
      if(ios /= 0 .or. csvd < UM) then
        csvd = UM
        write(6,*)
        write(6,'("  csvd = ",f14.6)') csvd
        write(6,*)
      endif
      if(csvd > 4*UM) then
        csvd = 4*UM
        write(6,*)
        write(6,'("  csvd = ",f14.6)') csvd
        write(6,*)
      endif

      write(6,*)
      write(6,*) '  Singular value threshold to keep bands after SVD?'
      write(6,*) '  Answer between 0 and 0.5.'
      write(6,*)

      read(5,*,iostat=ios) xsvd
      write(ioreplay,*) xsvd,'   xsvd in GLK'
      if(ios /= 0 .or. xsvd < 0.00001) then
        xsvd = 0.00001
        write(6,*)
        write(6,'("  xsvd = ",f14.6)') xsvd
        write(6,*)
      endif
      if(xsvd > 0.5) then
        xsvd = 0.5
        write(6,*)
        write(6,'("  xsvd = ",f14.6)') xsvd
        write(6,*)
      endif

    else

      csvd = 1.5
      xsvd = 0.00001

      diag_type = 'pw  '

    endif

    call out_band_fold_glk(diag_type, lworkers, xsvd, csvd,              &
        meta_cpw2000, title, subtitle,                                   &
        pwexp_%emax, flags_%flgdal, flags_%flgpsd,                       &
        epspsi, icmax, pseudo_%ztot,                                     &
        crys_%adot, crys_%ntype, crys_%natom, crys_%rat,                 &
        recip_%ng, recip_%kgv, recip_%phase, recip_%conj,                &
        recip_%ns, recip_%inds, recip_%kmax,                             &
        recip_%indv, recip_%ek,                                          &
        strfac_%sfact, strfac_%icmplx,                                   &
        vcomp_%veff, lgks, vcomp_%vtau,                                  &
        pseudo_%nqnl, pseudo_%delqnl, pseudo_%vkbraw, pseudo_%nkb,       &
        atorb_%latorb, atorb_%n_bsets, atorb_%jbset,                     &
        atorb_%norbat, atorb_%nqwf, atorb_%delqwf,                       &
        atorb_%wvfao, atorb_%lorb,                                       &
        dims_%mxdtyp, dims_%mxdatm, dims_%mxdgve, dims_%mxdnst,          &
        dims_%mxdlqp, dims_%mxdcub, dims_%mxdlao, dims_%mxdset)


  elseif(imeth == 8) then

    if(atorb_%latorb) then

      write(6,*)
      write(6,*)  '  which diagonalization do you want to use'
      write(6,*)  '  1)  diagonalization in atomic orbitals'
      write(6,*)  '  2)  diagonalization in atomic orbitals followed by a single iteration Jacobi correction'
      read(5,*,iostat=ios) idiag
      write(ioreplay,*) idiag,'   diagonal. method in atomic orbitals'

      diag_type = 'ao  '
      if(ios == 0 .and. idiag == 2) diag_type = 'aojc'

      write(6,*)
      write(6,*)  '  Diagonalizing in the atomic orbital basis'
      if(diag_type == 'aojc') then
        write(6,*)  '  Output will be in files band_aojc*'
      else
        write(6,*)  '  Output will be in files band_ao*'
      endif
      write(6,*)

      call out_band(diag_type, title, subtitle,                          &
          pwexp_%emax, flags_%flgdal, flags_%flgpsd,                     &
          epspsi, icmax, pseudo_%ztot, efermi,                           &
          crys_%adot, crys_%ntype, crys_%natom, crys_%rat,               &
          recip_%ng, recip_%kgv, recip_%phase, recip_%conj,              &
          recip_%ns, recip_%inds, recip_%kmax,                           &
          recip_%indv, recip_%ek,                                        &
          strfac_%sfact, strfac_%icmplx,                                 &
          vcomp_%veff, lgks, vcomp_%vtau,                                &
          pseudo_%nqnl, pseudo_%delqnl, pseudo_%vkbraw, pseudo_%nkb,     &
          atorb_%latorb, atorb_%n_bsets, atorb_%jbset,                   &
          atorb_%norbat, atorb_%nqwf, atorb_%delqwf,                     &
          atorb_%wvfao, atorb_%lorb,                                     &
          dims_%mxdtyp, dims_%mxdatm, dims_%mxdgve, dims_%mxdnst,        &
          dims_%mxdlqp, dims_%mxdcub, dims_%mxdlao, dims_%mxdset)

    else

      write(6,*)
      write(6,*)  '  The pseudopotential files do not have atomic orbitals'
      write(6,*)

    endif

  endif

  return

end subroutine cpw_pp_band

