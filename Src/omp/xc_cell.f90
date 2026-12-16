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

!>  Computes the exchange correlation potential and energy (Hartree)
!>  for the Tran-Blaha meta-GGA
!>  from the charge density (in electrons per unit cell), density laplacian
!>  and "kinetic energy" density.
!>  Adapted from older LDA code.
!>
!>  \author       Carlos Loia Reis, José Luís Martins
!>  \version      5.13
!>  \date         23 February 1999, 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine xc_cell(author, adot, tblaha, lkincalc, id1,id2, n1,n2,n3,    &
        rhomsh, taumsh, dtau_dadot, rholapmsh,                           &
        exc, vxc, vtau, rhovxc, strxc)

! Written 23 February 1999. jlm
! Modified for MMGA Tran-Blaha. CLR
! Modified for f90. 18 December 2016.  JLM
! Modified, documentation, December 2019. JLM
! sigma, twotau, 29 September 2022. JLM
! indentation, avois noise with Tran-Blaha and slabs, 6 October 2025. JLM
! Changed name of old xc_mgga to xc_mgga_vxc in preparaation for new functionals. 21 November 2025. JLM
! Kinetic energy density not twice (twotau -> tau). 25 November 2025. JLM
! Thomas-Fermi-von Weizsaker for tau. 12 May 2026. JLM
! replace dble, 18 August 2026. JLM
! d_taumsh_dgij(3,3,mesh) as in tau_by_fft_stress. 29 September 2026. JLM+claude
! stress contribution of the tau correction taumsh and d_taumsh_dgij. 29 September 2026. JLM+claude
! renamed d_taumsh_dgij to dtau_dbdot. 1 October 2026. JLM+claude
! Documentation, one argument per declaration. 3 October 2026. JLM+claude
! Generalized Kohn-Sham: vtau output, tau from the wave-functions without
!   the Thomas-Fermi-von Weizsacker correction, or deorbitalized tau
!   (source of tau from xc_author_tau). 6 October 2026. JLM+claude
! dtau_dadot (d tau / d adot at fixed volume) instead of dtau_dbdot. 13 October 2026. JLM+claude   WARNING NEW API
! mxdnn = 8 (was 3), 17 points for the gradient of the density, real weights
!   (the integers overflow for mxdnn > 6). 4 December 2026. JLM+claude
! 'PZ' (not 'pz') for xc_lda and xc_mgga_vxc, tausrc tests in the mesh loop as logicals. 8 December 2026. JLM+claude
! BR: xc_mgga_vxc called with author (was always 'TB09', with an undefined constant for BR). 8 December 2026. JLM+claude
! moved to Src/omp (compiled with openmp); xc_cell_deriv thread safe with scalars drhodm1, drhodm2, drhodm3
! instead of an array allocated at each point. 8 December 2026. JLM+claude
! OpenMP, loops over the i3 planes; the i3 part of the gradient term in vxc3, added by xc_cell_gather;
!   exc, rhovxc, strgga, tb09_integral summed by planes (independent of the number of threads). 9 December 2026. JLM+claude
! stop for an unknown correlation before the if(lxclda)... construct, avoids a wrong jump after the parallel
!   loops with flang-new 18. 14 December 2026. JLM+claude
! tb09_integral: |grad rho|/rho limited to GRMAX at low density (rho <= RHOEPS*rhomax), as in the
!   TBL potential, GRMAX for rho <= 0 (noise in vacuum gave negative integrals or NaN). 15 December 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

! WARNING choice of correlation for Tran-Blaha is hard coded as Perdew-Zunger
! WARNING correction for slab for Tran-Blaha are hard coded.

! The error of the gradient with 7 points was the largest error of the mesh
! for GGA with a partial core charge.  As the charge is "filtered"
! by the Fourier transforms, high order Lagrange interpolation is stable.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  character(len = *), intent(in)     ::  author                          !<  type of xc wanted (ca=pz , pw92 , vwn, wi, pbe)
  real(REAL64), intent(in)           ::  tblaha                          !<  Tran-Blaha constant, if negative calculates it...
  logical, intent(in)                ::  lkincalc                        !<  Indicates that the kinetic energy density has been calculated.

  integer, intent(in)                ::  id1                             !<  first dimension of the fft array
  integer, intent(in)                ::  id2                             !<  second dimension of the fft array
  integer, intent(in)                ::  n1                              !<  fft dimension in direction 1
  integer, intent(in)                ::  n2                              !<  fft dimension in direction 2
  integer, intent(in)                ::  n3                              !<  fft dimension in direction 3
  real(REAL64), intent(in)           ::  rhomsh(id1,id2,n3)              !<  charge density (1/bohr^3)
  real(REAL64), intent(in)           ::  taumsh(id1,id2,n3)              !<  kinetic energy density (Hartree/bohr^3) from the wave-functions (and core)
  real(REAL64), intent(in)           ::  dtau_dadot(3,3,id1,id2,n3)      !<  d taumsh / d adot at fixed volume on the mesh (Hartree/bohr^3) (meta-GGA with tau from the wave-functions)
  real(REAL64), intent(in)           ::  rholapmsh(id1,id2,n3)           !<  Laplacian of charge density (1/bohr^5)
  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space (covariant components)

! output

  real(REAL64), intent(out)          ::  exc                             !<  the total exchange correlation energy given by the integral of the density times epsilon xc (Hartree).
  real(REAL64), intent(out)          ::  vxc(id1,id2,n3)                 !<  exchange-correlation potential vxc (Hartree).
  real(REAL64), intent(out)          ::  vtau(id1,id2,n3)                !<  d (rho eps_xc) / d tau, generalized Kohn-Sham meta-GGA (zero otherwise)
  real(REAL64), intent(out)          ::  rhovxc                          !<  integral of the density times vxc (Hartree)
  real(REAL64), intent(out)          ::  strxc(3,3)                      !<  contribution of xc to the stress tensor (contravariant,a.u.)

! local variables

  real(REAL64)        ::  bdot(3,3), vcell                               !  metric in reciprocal space, cell volume
  real(REAL64)        ::  adotm1(3,3)                                    !  inverse of adot, bdot / (2 pi)^2
  real(REAL64)        ::  rho, epsx, epsc, vx, vc
  real(REAL64)        ::  strgga(3,3)                                    !  contribution to stress
  real(REAL64)        ::  grho,dexdr,decdr,dexdgr,decdgr
  real(REAL64)        ::  dexdtau, decdtau

  integer, parameter  ::  mxdnn = 8                                      !  Lagrange interpolation uses 2*mxdnn+1 points
  real(REAL64)        ::  dgdm(-mxdnn:mxdnn), drhocon(3)

  real(REAL64)        ::  coef

  real(REAL64)        ::  tau, rholap
  real(REAL64)        ::  tb09_integral, tb09_const_c

  real(REAL64)        ::  rhomax                                         !  maximum value of density
  real(REAL64)        ::  epsx_lda, epsc_lda, vx_lda, vc_lda             !  LDA XC
  real(REAL64)        ::  cprop                                          !  mix of TBL and LDA

  logical             ::  lxclda, lxcgga, lxcmgga, lxcmggavxc            !  family of xc functionals
  logical             ::  lxcgrad, lxclap, lxctau, lxctb09, lxccalc      !  properties of xc functionals

  real(REAL64)        ::  tauunif                         !  Thomas-Fermi kinetic energy density (hartree/bohr^3)
  real(REAL64)        ::  tausingle                       !  von Weizsaker correction to tauunif (hartree/bohr^3)

  real(REAL64)        ::  d_tauunif_dr                    !  d tauunif / d rho
  real(REAL64)        ::  d_tausingle_dr                  !  d tausingle / d rho
  real(REAL64)        ::  d_tausingle_dgr                 !  d tausingle / d grho
  real(REAL64)        ::  tautfvw                         !  tauunif + tausingle
  real(REAL64)        ::  d_exc_dgr                       !  d E_xc / d grad_rho
  real(REAL64)        ::  d_exc_dtau                      !  d E_xc / d tau

  real(REAL64)        ::  d_tau_dgr                       !  d tau / d grad_rho
  real(REAL64)        ::  d_tau_dr                        !  d tau / d rho

  character(len=4)    ::  xcbase                          !  meta-GGA functional used in xc_mgga
  character(len=4)    ::  tausrc                          !  source of tau: 'PSI ', 'TF  ', 'TFVW' or 'NONE'
  logical             ::  ltaupsi                         !  tausrc == 'PSI '
  logical             ::  ltautf                          !  tausrc == 'TF  '

  real(REAL64), allocatable  ::  vxc3(:,:,:)              !  i3 part of the gradient term, added to vxc after the parallel loop
  real(REAL64), allocatable  ::  excpl(:)                 !  exc of each i3 plane
  real(REAL64), allocatable  ::  rhovxcpl(:)              !  rhovxc of each i3 plane
  real(REAL64), allocatable  ::  strpl(:,:,:)             !  strgga of each i3 plane
  real(REAL64), allocatable  ::  tb09pl(:)                !  tb09_integral of each i3 plane
  integer, allocatable       ::  ntbpl(:)                 !  number of points of each i3 plane where tb09_integral uses GRMAX
  integer                    ::  ntbp                     !  the same in one plane (thread private)
  integer                    ::  ntb09                    !  number of points where tb09_integral uses GRMAX
  real(REAL64)               ::  excp, rhovxcp, tbp       !  sums in one plane (thread private)
  real(REAL64)               ::  strp(3,3)                !  sum in one plane (thread private)

! parameters

  real(REAL64), parameter  :: PI = 3.14159265358979323846_REAL64
  real(REAL64), parameter  :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  real(REAL64), parameter  :: EPS = 1.0E-18_REAL64
  real(REAL64), parameter  :: RHOEPS = 1.E-3_REAL64
  real(REAL64), parameter  :: GRMAX = 2.5_REAL64                         !  largest |grad rho|/rho at low density (bohr^-1)

! TB parameters

  real(REAL64), parameter  :: TB09_ALPHA = -0.012_REAL64
  real(REAL64), parameter  :: TB09_BETA = 1.023_REAL64

! counters

  integer       ::  i1, i2, i3
  integer       ::  i, j
  real(REAL64)  ::  w1, w2                                               !  products in the weights of the Lagrange formula
  integer       ::  in,jn,ip,nn


! initial stuff

  exc = ZERO
  rhovxc = ZERO
  do i3 = 1,n3
  do i2 = 1,n2
  do i1 = 1,n1
      vxc(i1,i2,i3) = ZERO
      vtau(i1,i2,i3) = ZERO
  enddo
  enddo
  enddo
  do i = 1,3
  do j = 1,3
    strxc(i,j) = ZERO
  enddo
  enddo


  if(n1 <= 0 .or. n2 <= 0 .or. n3 <= 0) return


  call xc_author_family(author, lxclda, lxcgga, lxcmgga, lxcmggavxc)

  if(.not. (lxclda .or. lxcgga .or. lxcmgga .or. lxcmggavxc)) then

    write(6,'("    STOPPED in xc_cell:   unknown correlation")')
    write(6,*) '     ',author

    stop 72

  endif

  call xc_author_info(author, lxcgrad, lxclap, lxctau, lxctb09, lxccalc)

  call xc_author_tau(author, xcbase, tausrc)
  ltaupsi = (tausrc == 'PSI ')
  ltautf = (tausrc == 'TF  ')

  rhomax = rhomsh(1,1,1)
  do i3 = 1,n3
  do i2 = 1,n2
  do i1 = 1,n1
    if(rhomsh(i1,i2,i3) > rhomax) rhomax = rhomsh(i1,i2,i3)
  enddo
  enddo
  enddo

  if(n1 > id1 .or. n2 > id2) then
    write(6,'("   STOPPED in xc_cell:   wrong dimensions ",5i5)')  n1,n2,n3, id1,id2

    stop 73

  endif

  allocate(excpl(n3), rhovxcpl(n3), strpl(3,3,n3))
  excpl(:) = ZERO
  rhovxcpl(:) = ZERO
  strpl(:,:,:) = ZERO

  call adot_to_bdot(adot,vcell,bdot)

  do j = 1,3
  do i = 1,3
    adotm1(i,j) = bdot(i,j) / (4*PI*PI)
  enddo
  enddo

  do i = 1,3
  do j = 1,3
    strgga(i,j) = ZERO
  enddo
  enddo

  if(lxcgrad) then

    if(n1 < 3 .or. n2 < 3 .or. n3 < 3) then
      write(6,'("   STOPPED in xc_cell:   dimensions too small ",3i5)') n1,n2,n3

      stop 74

    endif

!   Weights for lagrange interpolation formula

    nn = (min(n1,n2,n3) - 1) / 2
    nn = min(nn,mxdnn)
    do in = -nn,nn
      w1 = UM
      w2 = UM
      do jn = -nn,nn
        if (jn /= in .and. jn /= 0) w1 = w1 * (0  - jn)
        if (jn /= in)               w2 = w2 * (in - jn)
      enddo
      dgdm(in) = w1 / w2
    enddo
    dgdm(0) = ZERO

  endif

! calculates the Tran-Blaha constant (not used by BR)

  tb09_const_c = ZERO
  if(lxctb09) then

    if(tblaha > ZERO) then

      tb09_const_c = tblaha

    else

      allocate(tb09pl(n3))
      allocate(ntbpl(n3))

!     At low density |grad rho|/rho is limited to GRMAX, as in the potential below.
!     The density noise in vacuum (rho <= 0) gave negative integrals or NaN.

!$omp parallel do default(none) schedule(dynamic)                        &
!$omp&  shared(rhomsh, id1, id2, n1, n2, n3, nn, dgdm, adotm1, tb09pl,   &
!$omp&         ntbpl, rhomax)                                            &
!$omp&  private(i1, i2, rho, grho, drhocon, tbp, ntbp)
      do i3=1,n3
        tbp = ZERO
        ntbp = 0
        do i2=1,n2
        do i1=1,n1

          call xc_cell_deriv(rhomsh, i1,i2,i3, id1,id2, n1,n2,n3,        &
              nn, dgdm, adotm1, rho, grho, drhocon,                      &
              mxdnn)

          if(rho > RHOEPS*rhomax) then
            tbp = tbp + (grho/rho)
          elseif(grho < GRMAX*rho) then
            tbp = tbp + (grho/rho)
          else
            tbp = tbp + GRMAX
            ntbp = ntbp + 1
          endif

        enddo
        enddo
        tb09pl(i3) = tbp
        ntbpl(i3) = ntbp
      enddo
!$omp end parallel do

      tb09_integral = ZERO
      ntb09 = 0
      do i3 = 1,n3
        tb09_integral = tb09_integral + tb09pl(i3)
        ntb09 = ntb09 + ntbpl(i3)
      enddo

      deallocate(tb09pl)
      deallocate(ntbpl)

      tb09_integral = tb09_integral / (n1*n2*n3)
      tb09_const_c = TB09_ALPHA + TB09_BETA*sqrt(tb09_integral)

      write(6,*)
      write(6,*) '   tb09_integral is: ',  tb09_integral
      write(6,*) '   tb09_const_c is:  ',  tb09_const_c
      if(ntb09 > 0) then
        write(6,'("    |grad rho|/rho limited to ",f5.2," in ",i10,     &
           &      " of ",i10," points (low density)")') GRMAX, ntb09, n1*n2*n3
        write(6,*) '   The constant of TB09 is not well defined with vacuum,'
        write(6,*) '   use a fixed constant (Xc.TBL.C > 0).'
      endif
      write(6,*)

    endif

  endif

! LDA exchange and correlation

  if(lxclda) then

!$omp parallel do default(none) schedule(dynamic)                       &
!$omp&  shared(author, rhomsh, vxc, n1, n2, n3, excpl, rhovxcpl)        &
!$omp&  private(i1, i2, rho, epsx, epsc, vx, vc, excp, rhovxcp)
    do i3 = 1,n3
      excp = ZERO
      rhovxcp = ZERO
      do i2 = 1,n2
      do i1 = 1,n1
        rho = rhomsh(i1,i2,i3)

        call xc_lda( author, rho, epsx, epsc, vx, vc )

        excp = excp + rho * (epsx + epsc)
        vxc(i1,i2,i3) = vx + vc
        rhovxcp = rhovxcp + rho*(vx + vc)

      enddo
      enddo
      excpl(i3) = excp
      rhovxcpl(i3) = rhovxcp
    enddo
!$omp end parallel do

  elseif(lxcgga) then

!   gga exchange and correlation

!   the i3 part of the gradient term goes to the planes i3-nn,...,i3+nn of vxc,
!   which belong to other threads, so it is stored in vxc3 and added after the loop

    allocate(vxc3(n1,n2,n3))

!$omp parallel do default(none) schedule(dynamic)                        &
!$omp&  shared(author, rhomsh, vxc, vxc3, id1, id2, n1, n2, n3, nn,      &
!$omp&         dgdm, adotm1, excpl, strpl)                               &
!$omp&  private(i1, i2, i, j, in, ip, rho, grho, drhocon, epsx, epsc,    &
!$omp&          dexdr, decdr, dexdgr, decdgr, coef, excp, strp)
    do i3 = 1,n3
      excp = ZERO
      do i = 1,3
      do j = 1,3
        strp(j,i) = ZERO
      enddo
      enddo
      do i2 = 1,n2
      do i1 = 1,n1

        call xc_cell_deriv(rhomsh, i1,i2,i3, id1,id2, n1,n2,n3,          &
            nn, dgdm, adotm1, rho, grho, drhocon,                        &
            mxdnn)

        call xc_gga( author, rho, grho,                                  &
                     epsx, epsc, dexdr, decdr, dexdgr, decdgr )

        excp = excp + rho * (epsx + epsc)
        vxc(i1,i2,i3) = vxc(i1,i2,i3) + dexdr + decdr
        coef = (dexdgr + decdgr) * grho

        do i=1,3
        do j=1,3
          strp(j,i) = strp(j,i) + coef*drhocon(i)*drhocon(j)
        enddo
        enddo

        do in = -nn,nn
          ip = i1 + in
          ip = mod(ip+n1-1,n1) + 1
          vxc(ip,i2,i3) = vxc(ip,i2,i3) + n1*(dexdgr + decdgr)*drhocon(1)*dgdm(in)
        enddo
        do in = -nn,nn
          ip = i2 + in
          ip = mod(ip+n2-1,n2) + 1
          vxc(i1,ip,i3) = vxc(i1,ip,i3) + n2*(dexdgr + decdgr)*drhocon(2)*dgdm(in)
        enddo
        vxc3(i1,i2,i3) = n3*(dexdgr + decdgr)*drhocon(3)
      enddo
      enddo
      excpl(i3) = excp
      do i = 1,3
      do j = 1,3
        strpl(j,i,i3) = strp(j,i)
      enddo
      enddo
    enddo
!$omp end parallel do

    call xc_cell_gather(vxc3, rhomsh, id1,id2, n1,n2,n3,                 &
        nn, dgdm, vxc, rhovxcpl,                                         &
        mxdnn)

    deallocate(vxc3)

  elseif(lxcmgga) then

    if(lkincalc .or. tausrc /= 'PSI ') then

!     meta-gga exchange and correlation with both potential and energy
!     the i3 part of the gradient term is added after the loop, as for gga

      allocate(vxc3(n1,n2,n3))

!$omp parallel do default(none) schedule(dynamic)                        &
!$omp&  shared(xcbase, rhomsh, taumsh, dtau_dadot, vxc, vtau, vxc3,      &
!$omp&         id1, id2, n1, n2, n3, nn, dgdm, adotm1, ltaupsi, ltautf,  &
!$omp&         excpl, strpl)                                             &
!$omp&  private(i1, i2, i, j, in, ip, rho, grho, drhocon, tau, rholap,   &
!$omp&          d_tau_dr, d_tau_dgr, tauunif, tausingle, d_tauunif_dr,   &
!$omp&          d_tausingle_dr, d_tausingle_dgr, tautfvw,                &
!$omp&          epsx, epsc, dexdr, decdr, dexdgr, decdgr,                &
!$omp&          dexdtau, decdtau, d_exc_dtau, d_exc_dgr, excp, strp)
      do i3 = 1,n3
        excp = ZERO
        do i = 1,3
        do j = 1,3
          strp(j,i) = ZERO
        enddo
        enddo
        do i2 = 1,n2
        do i1 = 1,n1

          call xc_cell_deriv(rhomsh, i1,i2,i3, id1,id2, n1,n2,n3,        &
              nn, dgdm, adotm1, rho, grho, drhocon,                      &
              mxdnn)

!         tau from the wave-functions (generalized Kohn-Sham) or from
!         an approximate expression in terms of the density (deorbitalized)

          if(ltaupsi) then
            tau = taumsh(i1,i2,i3)
            d_tau_dr = ZERO
            d_tau_dgr = ZERO
          else
            call xc_tau(rho, grho, tauunif, tausingle,                   &
                      d_tauunif_dr, d_tausingle_dr, d_tausingle_dgr)
            if(ltautf) then
              tau = tauunif
              d_tau_dr = d_tauunif_dr
              d_tau_dgr = ZERO
            else
              tautfvw = tauunif + tausingle
              tau = tautfvw
              d_tau_dr = d_tauunif_dr + d_tausingle_dr
              d_tau_dgr = d_tausingle_dgr
            endif
          endif
          rholap = ZERO

          call xc_mgga( xcbase, rho, grho, tau,                          &
                       epsx, epsc, dexdr, decdr, dexdgr, decdgr,         &
                       dexdtau, decdtau  )

          excp = excp + rho * (epsx + epsc)

          d_exc_dtau = dexdtau + decdtau

          if(ltaupsi) vtau(i1,i2,i3) = d_exc_dtau

          d_exc_dgr = dexdgr + decdgr

          vxc(i1,i2,i3) = vxc(i1,i2,i3) + dexdr + decdr + d_exc_dtau*d_tau_dr

          do i=1,3
          do j=1,3
            strp(j,i) = strp(j,i) + drhocon(j)*drhocon(i) * d_exc_dgr * grho
            strp(j,i) = strp(j,i) + drhocon(j)*drhocon(i) * d_exc_dtau * d_tau_dgr * grho

!           contribution of tau from the wave-functions.  It scales as 1/volume
!           and at fixed volume depends on the metric through dtau_dadot,
!           so that -2 d E / d adot has  d_exc_dtau * ( taumsh adotm1 - 2 dtau_dadot ).
!           taumsh includes the core tau, the volume term of the core is here,
!           the shape term is in for_str_local_stress.

            if(ltaupsi) then
              strp(j,i) = strp(j,i) + d_exc_dtau * (                     &
                       taumsh(i1,i2,i3) * adotm1(j,i) -                  &
                       2*dtau_dadot(j,i,i1,i2,i3) )
            endif
          enddo
          enddo


          d_exc_dgr = d_exc_dgr + d_exc_dtau*d_tau_dgr

          do in = -nn,nn
            ip = i1 + in
            ip = mod(ip+n1-1,n1) + 1
            vxc(ip,i2,i3) = vxc(ip,i2,i3) + n1*d_exc_dgr*drhocon(1)*dgdm(in)
          enddo
          do in = -nn,nn
            ip = i2 + in
            ip = mod(ip+n2-1,n2) + 1
            vxc(i1,ip,i3) = vxc(i1,ip,i3) + n2*d_exc_dgr*drhocon(2)*dgdm(in)
          enddo
          vxc3(i1,i2,i3) = n3*d_exc_dgr*drhocon(3)

        enddo
        enddo
        excpl(i3) = excp
        do i = 1,3
        do j = 1,3
          strpl(j,i,i3) = strp(j,i)
        enddo
        enddo
      enddo
!$omp end parallel do

      call xc_cell_gather(vxc3, rhomsh, id1,id2, n1,n2,n3,               &
          nn, dgdm, vxc, rhovxcpl,                                       &
          mxdnn)

      deallocate(vxc3)

    else

!     kinetic energy has not been calculated, default to LDA

!$omp parallel do default(none) schedule(dynamic)                       &
!$omp&  shared(rhomsh, vxc, n1, n2, n3, excpl, rhovxcpl)                &
!$omp&  private(i1, i2, rho, epsx, epsc, vx, vc, excp, rhovxcp)
      do i3 = 1,n3
        excp = ZERO
        rhovxcp = ZERO
        do i2 = 1,n2
        do i1 = 1,n1
          rho = rhomsh(i1,i2,i3)

          call xc_lda( 'PW92', rho, epsx, epsc, vx, vc )

          excp = excp + rho * (epsx + epsc)
          vxc(i1,i2,i3) = vx + vc
          rhovxcp = rhovxcp + rho*(vx + vc)

        enddo
        enddo
        excpl(i3) = excp
        rhovxcpl(i3) = rhovxcp
      enddo
!$omp end parallel do

    endif


  elseif(lxcmggavxc) then

!   meta-gga exchange and correlation with only potential

    if(lkincalc) then

!$omp parallel do default(none) schedule(dynamic)                        &
!$omp&  shared(author, rhomsh, taumsh, rholapmsh, vxc, id1, id2,         &
!$omp&         n1, n2, n3, nn, dgdm, adotm1, rhomax, tb09_const_c)       &
!$omp&  private(i1, i2, rho, grho, drhocon, tau, rholap, epsx, epsc,     &
!$omp&          vx, vc, epsx_lda, epsc_lda, vx_lda, vc_lda, cprop)
      do i3=1,n3
      do i2=1,n2
      do i1=1,n1

        call xc_cell_deriv(rhomsh, i1,i2,i3, id1,id2, n1,n2,n3,          &
            nn, dgdm, adotm1, rho, grho, drhocon,                        &
            mxdnn)

        tau = taumsh(i1,i2,i3)
        rholap = rholapmsh(i1,i2,i3)

!       avoids unphysical values due to noise at low densities
!       useful for slabs

        if(rho > RHOEPS*rhomax) then

          call xc_mgga_vxc(author,'PZ', rho, grho, rholap, tau,          &
                             epsx, epsc, vx, vc, tb09_const_c )

          vxc(i1,i2,i3) = vx + vc

        else

!         low density unstable region

          if(tau/rho > 1.0) tau = rho
          if(grho/rho > 2.5) grho = 2.5*rho

          call xc_mgga_vxc(author,'PZ', rho, grho, rholap, tau,          &
                             epsx, epsc, vx, vc, tb09_const_c )

          call xc_lda('PZ', rho, epsx_lda, epsc_lda, vx_lda, vc_lda )

          cprop = (UM + COS(PI*rho/(RHOEPS*rhomax)))/2
          vxc(i1,i2,i3) = (UM-cprop)*(vx + vc) + cprop*(vx_lda+vc_lda)

          if(vxc(i1,i2,i3) >  20.0) vxc(i1,i2,i3) = 20.0
          if(vxc(i1,i2,i3) < -20.0) vxc(i1,i2,i3) =-20.0

        endif

      enddo
      enddo
      enddo
!$omp end parallel do

    else

!     kinetic energy has not been calculated, default to LDA

!$omp parallel do default(none) schedule(dynamic)                       &
!$omp&  shared(rhomsh, vxc, n1, n2, n3, excpl, rhovxcpl)                &
!$omp&  private(i1, i2, rho, epsx, epsc, vx, vc, excp, rhovxcp)
      do i3 = 1,n3
        excp = ZERO
        rhovxcp = ZERO
        do i2 = 1,n2
        do i1 = 1,n1
          rho = rhomsh(i1,i2,i3)

          call xc_lda( 'CA', rho, epsx, epsc, vx, vc )

          excp = excp + rho * (epsx + epsc)
          vxc(i1,i2,i3) = vx + vc
          rhovxcp = rhovxcp + rho*(vx + vc)

        enddo
        enddo
        excpl(i3) = excp
        rhovxcpl(i3) = rhovxcp
      enddo
!$omp end parallel do

    endif

  endif

! sums of the planes, in order (the result does not depend on the number of threads)

  do i3 = 1,n3
    exc = exc + excpl(i3)
    rhovxc = rhovxc + rhovxcpl(i3)
    do i = 1,3
    do j = 1,3
      strgga(j,i) = strgga(j,i) + strpl(j,i,i3)
    enddo
    enddo
  enddo

  deallocate(excpl, rhovxcpl, strpl)

! scales by volume factor

  coef = UM / (n1*n2*n3)
  exc  = coef* exc  * vcell
  rhovxc  = coef* rhovxc * vcell
  do i=1,3
  do j=1,3
    strgga(i,j) = coef * strgga(i,j) * vcell
  enddo
  enddo

! calculates stress

  do i=1,3
  do j=1,3
    strxc(i,j) = (rhovxc - exc) * adotm1(j,i) + strgga(i,j)
  enddo
  enddo

  return

end subroutine xc_cell

subroutine xc_cell_deriv(rhomsh, i1,i2,i3, id1,id2, n1,n2,n3,            &
       nn, dgdm, adotm1, rho, grho, drhocon,                             &
       mxdnn)


  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdnn                           !<  Lagrange interpolation uses at most 2*mxdnn+1 points

  integer, intent(in)                ::  id1                             !<  first dimension of the fft array
  integer, intent(in)                ::  id2                             !<  second dimension of the fft array
  integer, intent(in)                ::  n1                              !<  fft dimension in direction 1
  integer, intent(in)                ::  n2                              !<  fft dimension in direction 2
  integer, intent(in)                ::  n3                              !<  fft dimension in direction 3

  integer, intent(in)                ::  i1                              !<  index in direction 1 of the target point in the array
  integer, intent(in)                ::  i2                              !<  index in direction 2 of the target point in the array
  integer, intent(in)                ::  i3                              !<  index in direction 3 of the target point in the array
  real(REAL64), intent(in)           ::  rhomsh(id1,id2,n3)              !<  charge density (1/bohr^3)
  real(REAL64), intent(in)           ::  adotm1(3,3)                     !<  inverse of the metric adot, bdot / (2 pi)^2

  integer, intent(in)                ::  nn                              !<  Lagrange interpolation used 2*mxdnn+1 points
  real(REAL64), intent(in)           ::  dgdm(-mxdnn:mxdnn)              !<  Lagrange interpolation coefficients

! output

  real(REAL64), intent(out)          ::  rho                             !<  charge density
  real(REAL64), intent(out)          ::  grho                            !<  absolute value of gradient of rho
  real(REAL64), intent(out)          ::  drhocon(3)                      !<  components of gradient of rho (contravariant)

! local variables

  real(REAL64)      ::  drhodm1, drhodm2, drhodm3                        !  gradient of rho (covariant), scalars to be thread safe
  integer           ::  ip

! counters

  integer           ::  in

! parameters

  real(REAL64), parameter  :: PI = 3.14159265358979323846_REAL64
  real(REAL64), parameter  :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  real(REAL64), parameter  :: EPS = 1.0E-18_REAL64


  rho = rhomsh(i1,i2,i3)

! calculates gradient of rho

  drhodm1 = ZERO
  do in = -nn,nn
    ip = i1 + in
    ip = mod(ip+n1-1,n1) + 1
    drhodm1 = drhodm1 + dgdm(in)*rhomsh(ip,i2,i3)
  enddo
  drhodm1 = n1*drhodm1

  drhodm2 = ZERO
  do in = -nn,nn
    ip = i2 + in
    ip = mod(ip+n2-1,n2) + 1
    drhodm2 = drhodm2 + dgdm(in)*rhomsh(i1,ip,i3)
  enddo
  drhodm2 = n2*drhodm2

  drhodm3 = ZERO
  do in = -nn,nn
    ip = i3 + in
    ip = mod(ip+n3-1,n3) + 1
    drhodm3 = drhodm3 + dgdm(in)*rhomsh(i1,i2,ip)
  enddo
  drhodm3 = n3*drhodm3

  drhocon(1) = adotm1(1,1)*drhodm1 + adotm1(1,2)*drhodm2 + adotm1(1,3)*drhodm3
  drhocon(2) = adotm1(2,1)*drhodm1 + adotm1(2,2)*drhodm2 + adotm1(2,3)*drhodm3
  drhocon(3) = adotm1(3,1)*drhodm1 + adotm1(3,2)*drhodm2 + adotm1(3,3)*drhodm3
  grho = drhodm1*drhocon(1) + drhodm2*drhocon(2) + drhodm3*drhocon(3)

  if(grho < EPS) then
    grho = ZERO
    drhocon(1) = ZERO
    drhocon(2) = ZERO
    drhocon(3) = ZERO
  else
    grho = sqrt(grho)
    drhocon(1) = drhocon(1) / grho
    drhocon(2) = drhocon(2) / grho
    drhocon(3) = drhocon(3) / grho
  endif

  return

end subroutine xc_cell_deriv



!>  Adds to vxc the i3 part of the gradient term of xc_cell, which a point
!>  of plane i3 gives to the planes i3-nn,...,i3+nn, and computes rho*vxc
!>  of each plane.  Parallel over the target planes.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         9 December 2026.
!>  \copyright    GNU Public License v2

subroutine xc_cell_gather(vxc3, rhomsh, id1,id2, n1,n2,n3,               &
       nn, dgdm, vxc, rhovxcpl,                                          &
       mxdnn)

! Written 9 December 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdnn                           !<  Lagrange interpolation uses at most 2*mxdnn+1 points

  integer, intent(in)                ::  id1                             !<  first dimension of the fft array
  integer, intent(in)                ::  id2                             !<  second dimension of the fft array
  integer, intent(in)                ::  n1                              !<  fft dimension in direction 1
  integer, intent(in)                ::  n2                              !<  fft dimension in direction 2
  integer, intent(in)                ::  n3                              !<  fft dimension in direction 3

  real(REAL64), intent(in)           ::  vxc3(n1,n2,n3)                  !<  i3 part of the gradient term, to be multiplied by dgdm
  real(REAL64), intent(in)           ::  rhomsh(id1,id2,n3)              !<  charge density (1/bohr^3)

  integer, intent(in)                ::  nn                              !<  Lagrange interpolation uses 2*nn+1 points
  real(REAL64), intent(in)           ::  dgdm(-mxdnn:mxdnn)              !<  Lagrange interpolation coefficients

! input and output

  real(REAL64), intent(inout)        ::  vxc(id1,id2,n3)                 !<  exchange-correlation potential vxc (Hartree)

! output

  real(REAL64), intent(out)          ::  rhovxcpl(n3)                    !<  sum of rho*vxc in each i3 plane

! local variables

  real(REAL64)      ::  rhovxcp
  integer           ::  ip

! counters

  integer           ::  i1, i2, i3, in

! parameters

  real(REAL64), parameter  :: ZERO = 0.0_REAL64

!$omp parallel do default(none) schedule(static)                        &
!$omp&  shared(vxc3, rhomsh, n1, n2, n3, nn, dgdm, vxc, rhovxcpl)        &
!$omp&  private(i1, i2, in, ip, rhovxcp)
  do i3 = 1,n3

!   the point of plane ip = i3 - in contributes vxc3*dgdm(in) to plane i3

    do in = -nn,nn
      ip = i3 - in
      ip = mod(ip+n3-1,n3) + 1
      do i2 = 1,n2
      do i1 = 1,n1
        vxc(i1,i2,i3) = vxc(i1,i2,i3) + vxc3(i1,i2,ip)*dgdm(in)
      enddo
      enddo
    enddo

    rhovxcp = ZERO
    do i2 = 1,n2
    do i1 = 1,n1
      rhovxcp = rhovxcp + rhomsh(i1,i2,i3)*vxc(i1,i2,i3)
    enddo
    enddo
    rhovxcpl(i3) = rhovxcp

  enddo
!$omp end parallel do

  return

end subroutine xc_cell_gather
