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

!>  calculates the number of Kleinman-Bylander projectors
!>
!>  \author       Jose Luis Martins
!>  \version      5.14
!>  \date         December 20, 2013. 30 November 2023, 20 December 2026.
!>  \copyright    GNU Public License v2

subroutine size_proj_nl_kb(ntype, natom, nkb, nanl, nanlso, nanlsp,      &
              mxdtyp)

! written December 20, 2013. jlm
! adapted from proj_nl_kb.
! modified February 10, 2014. jlm
! Modified, documentation, January 2020. JLM
! Added nanlspin, 30 November 2023.   NEW API   NEW API
! Channels 0:2*LMAX+1 (second projector of l in channel l+LMAX+1). 20 December 2026. claude

  implicit none

!  integer, parameter          :: REAL64 = selected_real_kind(12)
 integer, parameter          ::  LMAX = 3

! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms

  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i

  integer, intent(in)                ::  nkb(0:2*LMAX+1,-1:1,mxdtyp)     !<  KB pseudo.  normalization for atom k, ang. mom. l

! output

  integer, intent(out)               ::  nanl                            !<  number of Kleinman-Bylander projectors without spin-orbit.
  integer, intent(out)               ::  nanlso                          !<  number of Kleinman-Bylander projectors with spin-orbit.
  integer, intent(out)               ::  nanlsp                          !<  number of Kleinman-Bylander projectors with or without spin-orbit depending on pseudopotential

! counters

  integer    ::  k, l, ic, ich

  nanl = 0
  do k = 1,ntype
    do ich = 0,2*LMAX+1
      l = mod(ich,LMAX+1)
      if(nkb(ich,0,k) /= 0) nanl = nanl + (2*l+1)*natom(k)
    enddo
  enddo

  nanlso = 0
  do k=1,ntype
    do ich = 0,2*LMAX+1
      l = mod(ich,LMAX+1)
      if(l == 0) then
        if(nkb(ich, 1,k) /= 0) nanlso = nanlso + 2*natom(k)
      else
        if(nkb(ich,-1,k) /= 0) nanlso = nanlso + (2*l)*natom(k)
        if(nkb(ich, 1,k) /= 0) nanlso = nanlso + (2*l+2)*natom(k)
      endif
    enddo
  enddo

  nanlsp = 0
  do k = 1,ntype

    ic = 0
    do ich = 0,2*LMAX+1
      l = mod(ich,LMAX+1)
      if(l == 0) then
        if(nkb(ich, 1,k) /= 0) ic = ic+1
      else
        if(nkb(ich,-1,k) /= 0) ic = ic+1
        if(nkb(ich, 1,k) /= 0) ic = ic+1
      endif
    enddo

    if(ic == 0) then
      do ich = 0,2*LMAX+1
        l = mod(ich,LMAX+1)
        if(nkb(ich,0,k) /= 0) nanlsp = nanlsp + 2*(2*l+1)*natom(k)
      enddo
    else
      do ich = 0,2*LMAX+1
        l = mod(ich,LMAX+1)
        if(l == 0) then
          if(nkb(ich, 1,k) /= 0) nanlsp = nanlsp + 2*natom(k)
        else
          if(nkb(ich,-1,k) /= 0) nanlsp = nanlsp + (2*l)*natom(k)
          if(nkb(ich, 1,k) /= 0) nanlsp = nanlsp + (2*l+2)*natom(k)
        endif
      enddo
    endif
  enddo

  return

end subroutine size_proj_nl_kb
