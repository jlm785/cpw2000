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

!>  Step subroutine to calculate the equation of state.
!>  Can be use for cubic crystals, or for the epitaxial situation.
!>  For non-cubic systems it is not accurate.
!>
!>  Writes the file to be read by eqst.f90 in Tools, and prints
!>  the results of the fit to the Birch equation of state
!>  (equilibrium volume, bulk modulus,...).
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         31 March 2026, 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine  move_eos(energy, adot, lepi, lfinisheos)

! Written 18 March 2026. JLM
! Final debugging 31 March 2026. JLM
! Minor stuff, 27 July 2026. Claude with Lukas
! Stability test with the curvature instead of an absolute threshold,
! convergence when the prediction no longer moves, prediction kept
! inside the bracket. 3 October 2026. JLM+claude
! Fits the Birch equation of state with eqst_fit and prints the results. 5 October 2026. JLM+claude
! The prediction is a trial point, the bracket is updated after comparing
! its energy with the best point a3, the scan is centred on the prediction. 11 November 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

  implicit none

  integer, parameter :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  energy                          !<  energy in hartree
  logical, intent(in)                ::  lepi                            !<  if true, only adot(3,3) is scaled

! input and output

  real(REAL64), intent(inout)        ::  adot(3,3)                       !<  metric in real space

! output

  logical, intent(out)               ::  lfinisheos                      !<  if true, the EOS has been determined

! local saved variables

  integer, save                      ::  nstatus = 1                     !  1 first call, 2 second call
  real(REAL64), save                 ::  adot_init(3,3)                  !  initial adot

  real(REAL64), save                 ::  e1, e2, e3                      !  energies for different steps
  real(REAL64), save                 ::  a1, a2, a3                      !  lattice constant "c" for different steps
  real(REAL64), save                 ::  apred, epred                    !  predicted lattice constant and energy

  real(REAL64), save                 ::  as(9), es(9)                    !  scan of lattice constant and energy
  real(REAL64), save                 ::  vs(9)                           !  scan of volume
  integer, save                      ::  ns = 0

  real(REAL64), save                 ::  volfac                          !  ratio between cell volume and lattice constant cubed
  real(REAL64), save                 ::  alatfac                         !  ratio between conventional cubic lattice constant and lentgh of third lattice vector
  real(REAL64), save                 ::  barea                           !  area

  logical, save                      ::  lcub                            !  indicates that it is a cubic structure

! local variables

  real(REAL64)          ::  atmp, etmp
  real(REAL64)          ::  curv                                         !  curvature of the parabola through the three points
  real(REAL64)          ::  fac
  real(REAL64)          ::  vcell, bdot(3,3)

  real(REAL64)          ::  es2(9)                                       !  energies in Rydberg for eqst_fit
  real(REAL64)          ::  vfac                                         !  volume factor for eqst_fit
  real(REAL64)          ::  ezero, vzero, bzero, bprim                   !  results of the fit (Rydberg units)

  integer               ::  bravais, mtotal(3,3)
  real(REAL64)          ::  adotnig(3,3), adotsym(3,3)
  real(REAL64)          ::  avec(3,3), aconv(3,3), avecnig(3,3)

! parameters

  real(REAL64), parameter   :: EPS = 0.00001_REAL64
  real(REAL64), parameter   :: DELTA = 0.1_REAL64
  real(REAL64), parameter   :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  real(REAL64), parameter   :: PI = 3.14159265358979323846_REAL64

! counters

  integer     ::  i, j


  lfinisheos = .FALSE.

  if(nstatus == 1) then

!   gets initial information about the structure

    call metric_ident(adot, adotnig, adotsym, bravais, mtotal,           &
                      avec, aconv, avecnig, EPS, 0)

    call adot_to_bdot(adot,vcell,bdot)

    lcub = .FALSE.
    if(bravais == 1 .or. bravais == 2 .or. bravais == 3) lcub = .TRUE.

    if(lepi) then
      barea = vcell*sqrt(bdot(3,3)) / (2*PI)
    else
      if(lcub) then
        fac = sqrt(adot(3,3))
        alatfac = aconv(3,3) / fac
        volfac = vcell / (alatfac*alatfac*alatfac*fac*fac*fac)
      else
        write(6,*)
        write(6,*)
        write(6,*)
        write(6,*) '  WARNING   WARNING   WARNING   WARNING   WARNING'
        write(6,*) '  The cell is not cubic, this calculation may'
        write(6,*) '  not be valid for non-cubic crystals'
        write(6,*)
        write(6,*)
        write(6,*)
        alatfac = UM
        fac = sqrt(adot(3,3))
        volfac = vcell / (fac*fac*fac)
      endif
    endif

!   initial point

    e1 = energy
    a1 = sqrt(adot(3,3))
    do j = 1,3
    do i = 1,3
      adot_init(i,j) = adot(i,j)
    enddo
    enddo

    if(lepi) then
      adot(3,3) = 1.1*adot(3,3)
    else
      do j = 1,3
      do i = 1,3
        adot(i,j) = 1.1*adot(i,j)
      enddo
      enddo
    endif

    nstatus = 2

  elseif(nstatus == 2) then

!   second point

    e2 = energy
    a2 = sqrt(adot(3,3))

    if(e1 > e2) then
      if(lepi) then
        adot(3,3) = 1.1*adot(3,3)
      else
        do j = 1,3
        do i = 1,3
          adot(i,j) = 1.1*adot(i,j)
        enddo
        enddo
      endif
    else
      if(lepi) then
        adot(3,3) = 0.9*adot_init(3,3)
      else
        do j = 1,3
        do i = 1,3
          adot(i,j) = 0.9*adot_init(i,j)
        enddo
        enddo
      endif
    endif

    nstatus = 3

  elseif(nstatus == 3) then

!    brackets minimum

    e3 = energy
    a3 = sqrt(adot(3,3))

    if(e1 > e2 .and. e2 > e3) then

      e1 = e2
      a1 = a2
      e2 = e3
      a2 = a3

      if(lepi) then
        adot(3,3) = 1.1*adot(3,3)
      else
        do j = 1,3
        do i = 1,3
          adot(i,j) = 1.1*adot(i,j)
        enddo
        enddo
      endif

    elseif(e3 < e1 .and. e1 < e2) then

      e2 = e1
      a2 = a1
      e1 = e3
      a1 = a3
      if(lepi) then
        adot(3,3) = 0.9*adot(3,3)
      else
        do j = 1,3
        do i = 1,3
          adot(i,j) = 0.9*adot(i,j)
        enddo
        enddo
      endif

    else

      nstatus = 4

      if(abs(a1 - a2) < EPS .or. abs(a2 - a3) < EPS .or. abs(a3 - a1) < EPS) then
        write(6,*)
        write(6,*) '    STOPPED in move_eos, unstable prediction '
        write(6,*) '    of energy (nstatus = 3)'
        write(6,*)

        stop 67

      endif

!     curvature of the parabola, must be positive for a minimum

      curv = -(a3*(e2 - e1) + a1*(e3 - e2) + a2*(e1 - e3)) /                &
              ((a1 - a2)*(a2 - a3)*(a3 - a1))

      if(curv <= ZERO) then
        write(6,*)
        write(6,*) '    STOPPED in move_eos, unstable prediction '
        write(6,'("     of lattice constant (nstatus = 3), curvature = ",e12.4)') curv
        write(6,*)

        stop 68

      endif

      apred = -(a3*a3*(e1 - e2) + a1*a1*(e2 - e3) + a2*a2*(e3 - e1)) /    &
                   (2*(a3*(e2 - e1) + a1*(e3 - e2) + a2*(e1 - e3)))
      epred =  e1*(apred - a2)*(apred - a3) / ((a1 - a2)*(a1 - a3)) +     &
               e2*(apred - a3)*(apred - a1) / ((a2 - a3)*(a2 - a1)) +     &
               e3*(apred - a1)*(apred - a2) / ((a3 - a1)*(a3 - a2))

!     reorders

      if(e1 < e2) then
        atmp = a1
        etmp = e1
        a1 = a3
        e1 = e3
        a3 = atmp
        e3 = etmp
      else
        atmp = a2
        etmp = e2
        a2 = a3
        e2 = e3
        a3 = atmp
        e3 = etmp
      endif

!     now   a1 < a3 < a2 and e3 < e1 and e3 < e2

      if(apred < a1-EPS .or. apred > a2+EPS) then

        write(6,*)
        write(6,*) '   STOPPED in move_eos:  prediction outside interval'
        write(6,'("  a1, a2 , a3, apred = ",4f14.5 )') a1, a2 , a3, apred
        write(6,*)

        stop 69

      endif

!     the prediction is only a trial point, the bracket
!     is updated when its energy is known

      fac = apred*apred / adot(3,3)
      if(lepi) then
        adot(3,3) = apred*apred
      else
        do j = 1,3
        do i = 1,3
          adot(i,j) = fac*adot(i,j)
        enddo
        enddo
      endif

    endif

  elseif(nstatus == 4) then

!   improves minimum.  a1 < a3 < a2 with e3 < e1 and e3 < e2,
!   (a3, e3) is the lowest point found so far.

    etmp = energy
    atmp = sqrt(adot(3,3))

    if(etmp < e3) then

!     new lowest point, the old one becomes the end of the bracket on its side

      if(atmp < a3) then
        a2 = a3
        e2 = e3
      else
        a1 = a3
        e1 = e3
      endif
      a3 = atmp
      e3 = etmp

    else

!     the trial point becomes the end of the bracket on its side

      if(atmp < a3) then
        a1 = atmp
        e1 = etmp
      else
        a2 = atmp
        e2 = etmp
      endif

    endif

    if(abs(a1 - a2) < EPS .or. abs(a2 - a3) < EPS .or. abs(a3 - a1) < EPS) then
      write(6,*)
      write(6,*) '    STOPPED in move_eos, unstable prediction '
      write(6,*) '    of energy (nstatus = 4)'
      write(6,*)

      stop 70

    endif

!   curvature of the parabola, must be positive for a minimum.
!   (the denominator of apred goes to zero when two points are close,
!   which happens when the prediction converges, so it is not tested)

    curv = -(a3*(e2 - e1) + a1*(e3 - e2) + a2*(e1 - e3)) /                  &
            ((a1 - a2)*(a2 - a3)*(a3 - a1))

    if(curv <= ZERO) then
      write(6,*)
      write(6,*) '    STOPPED in move_eos, unstable prediction '
      write(6,'("     of lattice constant (nstatus = 4), curvature = ",e12.4)') curv
      write(6,*)

      stop 71

    endif

    apred = -(a3*a3*(e1 - e2) + a1*a1*(e2 - e3) + a2*a2*(e3 - e1)) /    &
                 (2*(a3*(e2 - e1) + a1*(e3 - e2) + a2*(e1 - e3)))
    epred =  e1*(apred - a2)*(apred - a3) / ((a1 - a2)*(a1 - a3)) +     &
             e2*(apred - a3)*(apred - a1) / ((a2 - a3)*(a2 - a1)) +     &
             e3*(apred - a1)*(apred - a2) / ((a3 - a1)*(a3 - a2))

!   keeps the prediction inside the bracket (it may fall outside with noisy energies)

    if(apred <= a1 .or. apred >= a2) then
      if(a3 - a1 > a2 - a3) then
        apred = (a1 + a3) / 2
      else
        apred = (a3 + a2) / 2
      endif
    endif

!   next trial point

    fac = apred*apred / adot(3,3)
    if(lepi) then
      adot(3,3) = apred*apred
    else
      do j = 1,3
      do i = 1,3
        adot(i,j) = fac*adot(i,j)
      enddo
      enddo
    endif

    if((a2 - a1) < DELTA/10 .or. abs(apred - a3) < DELTA/10) then

!     good enough estimate of the lattice constant.  The bracket may not
!     shrink (the same end point is kept), so it also stops when the
!     prediction is close to the lowest point.  The scan around the
!     prediction has steps of DELTA.

      write(6,*)
      write(6,'(5x,f14.3,"   move_eos lattice constant estimate")') apred
      write(6,*)
      nstatus = 5
      do i = 1,9
        as(i) = apred + (i-5)*DELTA
      enddo
      a3 = as(1)
      fac = a3*a3 / adot(3,3)
      if(lepi) then
        adot(3,3) = a3*a3
      else
        do j = 1,3
        do i = 1,3
          adot(i,j) = fac*adot(i,j)
        enddo
        enddo
      endif
      call adot_to_bdot(adot,vcell,bdot)
      vs(1) = vcell

    endif

  else

!   writes eqst.dat

    ns = ns+1
    es(ns) = energy

    if(ns < 9) then

      fac = as(ns+1)*as(ns+1) / adot(3,3)
      if(lepi) then
        adot(3,3) = as(ns+1)*as(ns+1)
      else
        do j = 1,3
        do i = 1,3
          adot(i,j) = fac*adot(i,j)
        enddo
        enddo
      endif
      call adot_to_bdot(adot,vcell,bdot)
      vs(ns+1) = vcell

    else

      open(unit = 12, file = 'eqst.dat', form = 'formatted')

      write(12,'("   BIRCH")')
      write(12,'(i5)') 1
      write(12,'(i5)') 9
      if(lepi) then
        write(12,'(f14.8,"     move\_eos")') -barea
        do i = 1,9
          write(12,'(f18.8,f14.8)') vs(i), es(i)
        enddo
      else
        if(lcub) then
          write(12,'(f14.8,"     move\_eos")') volfac
          do i = 1,9
            write(12,'(2f14.8)') as(i)*alatfac, es(i)
          enddo
        else
          write(12,'(f14.8,"     move\_eos")') ZERO
          do i = 1,9
            write(12,'(2f14.8)') vs(i), es(i)
          enddo
        endif
      endif
      write(12,'(f8.3,i5)') 4.0, 101

      close(unit = 12)

!     fit of the Birch equation of state (energies in Rydberg)

      do i = 1,9
        es2(i) = 2*es(i)
      enddo
      if(lepi) then
        vfac = -barea
      elseif(lcub) then
        vfac = volfac
      else
        vfac = ZERO
      endif

      write(6,*)
      write(6,'("  Birch equation of state from move_eos:")')

      call eqst_fit('BIRCH', 9, vfac, vs, es2, 0,                        &
          ezero, vzero, bzero, bprim,                                    &
          9)

      fac = as(5)*as(5) / adot(3,3)
      if(lepi) then
         adot(3,3) = as(5)*as(5)
      else
        do j = 1,3
        do i = 1,3
          adot(i,j) = fac*adot(i,j)
        enddo
        enddo
      endif

      lfinisheos = .TRUE.

    endif

  endif

  return

end subroutine  move_eos
