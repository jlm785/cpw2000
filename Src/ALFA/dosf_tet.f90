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

!>  calculates the contribution to the density of states  times a function
!>  from one tetrahedron
!>  implements tetra_QE.pdf (from quantum espresso)
!>
!>  \author       Carlos Loia Reis, Jose Luis Martins
!>  \version      5.13
!>  \date         July 2020, 8 December 2026.
!>  \copyright    GNU Public License v2

subroutine dosf_tet(vol, e1,e2,e3,e4, fk1,fk2,fk3,fk4, nhist, ehist, dhist, lunif)

! Adapted from dos_cub July 2020. CLR
! Modified, documentation, 19 September 2020. JLM
! gI1 = g*I1, etc. (I1 of the notes multiplied by g), avoids 0/0 when ei = e1 = e2. 10 November 2026. JLM+claude
! arguments e1,...,e4, fk1,...,fk4 sorted in place (no sort, no allocate), thread safe. 8 December 2026. JLM+claude

  implicit none

  integer, parameter  :: REAL64 = selected_real_kind(12)

! input:

  real(REAL64), intent(in)        ::  vol                           !<  weighted volume of tetrahedron in k-space
  integer, intent(in)             ::  nhist                         !<  number of points in histograms
  real(REAL64), intent(in)        ::  ehist(nhist)                  !<  energy levels in histograms
  logical, intent(in)             ::  lunif                         !<  true if grid is uniform

! input and output

  real(REAL64), intent(inout)     ::  e1                            !<  energy level at a corner of the tetrahedron, sorted on output (e1 <= e2 <= e3 <= e4)
  real(REAL64), intent(inout)     ::  e2                            !<  energy level at a corner of the tetrahedron, sorted on output
  real(REAL64), intent(inout)     ::  e3                            !<  energy level at a corner of the tetrahedron, sorted on output
  real(REAL64), intent(inout)     ::  e4                            !<  energy level at a corner of the tetrahedron, sorted on output
  real(REAL64), intent(inout)     ::  fk1                           !<  value of the function at the corner of e1 (sorted with the energies)
  real(REAL64), intent(inout)     ::  fk2                           !<  value of the function at the corner of e2
  real(REAL64), intent(inout)     ::  fk3                           !<  value of the function at the corner of e3
  real(REAL64), intent(inout)     ::  fk4                           !<  value of the function at the corner of e4

  real(REAL64), intent(inout)     ::  dhist(nhist)                  !<  accumulated density of states

! local variables

  real(REAL64)    ::  t                                             !  for the swaps
  real(REAL64)    ::  d21, d31, d41, d32, d42, d43
  real(REAL64)    ::  dn1, dn2, dn3, dn4
  real(REAL64)    ::  ei
  integer         ::  nlow, nhigh
  real(REAL64)    ::  dener

  real(REAL64)    ::  d12, d13, d14, d23, d24, d34

  REAL(REAL64)    ::  f12, f13, f14
  REAL(REAL64)    ::  f21, f23, f24
  REAL(REAL64)    ::  f31, f32, f34
  REAL(REAL64)    ::  f41, f42, f43

  REAL(REAL64)    ::  g
  REAL(REAL64)    ::  gI1, gI2, gI3, gI4                            !  g*I1, etc. of the notes

! counters

  integer    ::      i

! constants

  real(REAL64), parameter :: DELTA = 1.0E-9
  real(REAL64), parameter :: ZERO = 0.0_REAL64
  real(REAL64), parameter :: UM = 1.0_REAL64

! sort energylevels at corners in increasing order, with the function values

  if(e1 > e2) then
    t = e1
    e1 = e2
    e2 = t
    t = fk1
    fk1 = fk2
    fk2 = t
  endif

  if(e3 > e4) then
    t = e3
    e3 = e4
    e4 = t
    t = fk3
    fk3 = fk4
    fk4 = t
  endif

  if(e1 > e3) then
    t = e1
    e1 = e3
    e3 = t
    t = fk1
    fk1 = fk3
    fk3 = t
  endif

  if(e2 > e4) then
    t = e2
    e2 = e4
    e4 = t
    t = fk2
    fk2 = fk4
    fk4 = t
  endif

  if(e2 > e3) then
    t = e2
    e2 = e3
    e3 = t
    t = fk2
    fk2 = fk3
    fk3 = t
  endif

! if energies slightly different set them equal

  if (abs(e2-e1) <= DELTA) e2 = e1
  if (abs(e3-e2) <= DELTA) e3 = e2
  if (abs(e4-e3) <= DELTA) e4 = e3

! finds range of relevant histogram points

  if(lunif) then
    if(nhist == 1) then
      nlow = 1
      nhigh = nhist
    else
      dener = (ehist(nhist) - ehist(1) ) / (nhist-1)
      nlow = floor( (e1 - ehist(1)) / dener )
      if(nlow < 1) nlow = 1
      if(nlow > nhist) nlow = nhist
      nhigh  = floor( (e4 - ehist(1) ) / dener ) + 2
      if(nhigh > nhist) nhigh = nhist
      if(nhigh < 1) nhigh = 1
    endif
  else
    nlow = 1
    nhigh = nhist
  endif

! find energy differences

  d21 = e2 - e1
  d31 = e3 - e1
  d41 = e4 - e1
  d32 = e3 - e2
  d42 = e4 - e2
  d43 = e4 - e3

! compute denominators

  dn1 = (d41*d42*d43) / vol
  dn2 = (d41*d42*d32) / vol
  dn3 = (d41*d32*d31) / vol
  dn4 = (d41*d31*d21) / vol

  d12 = d21
  d13 = d31
  d14 = d41
  d23 = d32
  d24 = d42
  d34 = d43

! loop over energylevels in histogram

  do i = nlow,nhigh

    ei = ehist(i)

       if(abs(d14) < delta ) then
         f14 = UM
       else
         f14 = (ei - e4)/(e1-e4)
         f41 = (ei - e1)/(e4-e1)
       endif

       if(abs(d13) < delta ) then
         f13 = UM
       else
         f13 = (ei - e3)/(e1-e3)
         f31 = (ei - e1)/(e3-e1)
       endif

       if(abs(d23) < delta ) then
         f23 = UM
       else
         f23 = (ei - e3)/(e2-e3)
         f32 = (ei - e2)/(e3-e2)
       endif

       if(abs(d24) < delta ) then
         f24 = UM
       else
         f24 = (ei - e4)/(e2-e4)
         f42 = (ei - e2)/(e4-e2)
       endif

       if(abs(d12) < delta ) then
         f12 = UM
       else
         f12 = (ei - e2)/(e1-e2)
         f21 = (ei - e1)/(e2-e1)
       endif

       if(abs(d34) < delta ) then
         f34 = UM
       else
         f34 = (ei - e4)/(e3-e4)
         f43 = (ei - e3)/(e4-e3)
       endif


    if (ei < e4 .and. ei >= e3) then

         g = 3*f14*f24*f34/(e4-ei)

         gI1 = g*f14/(3*UM)
         gI2 = g*f24/(3*UM)
         gI3 = g*f34/(3*UM)
         gI4 = g*(f41+f42+f43)/(3*UM)

         dhist(i) = dhist(i) + vol*(fk1*gI1 + fk2*gI2 + fk3*gI3 + fk4*gI4)

!!
!         de = (e4-ei)*(e4-ei) / dn1
!         dhist(i) = dhist(i) + 3*de
!!

    elseif (ei < e3 .and. ei >= e2) then


         g = 3*(f23*f31+f32*f24)/(e4-e1)

         gI1 = g*f14/(3*UM)
         gI1 = gI1 + f13*f31*f23/(e4-e1)

         gI2 = g*f23/(3*UM)
         gI2 = gI2 + f24*f24*f32/(e4-e1)

         gI3 = g*f32/(3*UM)
         gI3 = gI3 + f31*f31*f23/(e4-e1)

         gI4 = g*f41/(3*UM)
         gI4 = gI4 + f42*f24*f32/(e4-e1)


         dhist(i) = dhist(i) + vol*(fk1*gI1 + fk2*gI2 + fk3*gI3 + fk4*gI4)

!!
!           de = (e4-ei)*(ei-e2)/dn2 + (e3-ei)*(ei-e1)/dn3
!           dhist(i) = dhist(i) + 3*de
!!

    elseif (ei < e2 .and. ei > e1) then


        g= 3*f21*f31*f41/(ei-e1)

        gI1 = g*(f12 + f13+ f14)/(3*UM)
        gI2 = g*f21/(3*UM)
        gI3 = g*f31/(3*UM)
        gI4 = g*f41/(3*UM)


        dhist(i) = dhist(i) + vol*(fk1*gI1 + fk2*gI2 + fk3*gI3 + fk4*gI4)

!!
!        de = (ei-e1)*(ei-e1) / dn4
!        dhist(i) = dhist(i) + 3 * de
!!


    endif

  enddo                                                             !  loop over histogram points


  return

end subroutine dosf_tet
