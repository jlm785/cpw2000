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

!>  Finds the planes (fixed third index) of the fft mesh that contain
!>  wave-function coefficients, and orders the coefficients by plane.
!>  Used by the hk_psi with Goedecker's trick.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         6 December 2026. 7 December 2026.
!>  \copyright    GNU Public License v2

subroutine hk_psi_wf_planes(mtxd, ipoint, iplane, n3, kd3,              &
    kplane, iperm, istart)

! Written 6 December 2026. claude
! Plane stride iplane instead of id, n2 (padded planes). 7 December 2026. JLM+claude

! The planes are k3 = 0, 1, ..., kd3 and k3 = n3-kd3, ..., n3-1
! (kplane(kk), kk = 1, 2*kd3+1, in that order).  The coefficients in
! plane kk are iperm(m), m = istart(kk), istart(kk+1)-1.

  implicit none

! input

  integer, intent(in)                ::  mtxd                            !<  wavefunction dimension (basis size)
  integer, intent(in)                ::  ipoint(mtxd)                    !<  position of coefficient i in the fft array
  integer, intent(in)                ::  iplane                          !<  stride between planes (fixed third index) of the fft array
  integer, intent(in)                ::  n3                              !<  fft mesh size in direction 3
  integer, intent(in)                ::  kd3                             !<  max |k3| of the wave-function coefficients, kd3 <= (n3-1)/2

! output

  integer, intent(out)               ::  kplane(2*kd3+1)                 !<  third index (0 to n3-1) of plane kk
  integer, intent(out)               ::  iperm(mtxd)                     !<  coefficients ordered by plane
  integer, intent(out)               ::  istart(2*kd3+2)                 !<  coefficients of plane kk start at iperm(istart(kk))

! local allocatable arrays

  integer, allocatable               ::  kkofi(:)                        !  plane of coefficient i
  integer, allocatable               ::  ifill(:)                        !  next free position in iperm for plane kk

! local variables

  integer       ::  nk3, k3

! counters

  integer       ::  i, kk


  if(kd3 < 0 .or. 2*kd3+1 > n3) then
    write(6,*)
    write(6,'("   STOPPED in hk_psi_wf_planes:  kd3 = ",i6,              &
         &    " incompatible with n3 = ",i6)') kd3, n3

    stop

  endif

  nk3 = 2*kd3 + 1

  do kk = 1,kd3+1
    kplane(kk) = kk-1
  enddo
  do kk = kd3+2,nk3
    kplane(kk) = n3 - nk3 + kk - 1
  enddo

  allocate(kkofi(mtxd))
  allocate(ifill(nk3))

  do kk = 1,nk3+1
    istart(kk) = 0
  enddo

  do i = 1,mtxd
    k3 = (ipoint(i)-1) / iplane
    if(k3 <= kd3) then
      kk = k3 + 1
    elseif(k3 >= n3-kd3 .and. k3 < n3) then
      kk = k3 - n3 + nk3 + 1
    else
      write(6,*)
      write(6,'("   STOPPED in hk_psi_wf_planes:  coefficient ",i8,     &
           &    " in plane ",i6," outside the box, kd3 = ",i6)') i, k3, kd3

      stop

    endif
    kkofi(i) = kk
    istart(kk+1) = istart(kk+1) + 1
  enddo

  istart(1) = 1
  do kk = 1,nk3
    istart(kk+1) = istart(kk+1) + istart(kk)
  enddo

  do kk = 1,nk3
    ifill(kk) = istart(kk)
  enddo

  do i = 1,mtxd
    kk = kkofi(i)
    iperm(ifill(kk)) = i
    ifill(kk) = ifill(kk) + 1
  enddo

  deallocate(kkofi)
  deallocate(ifill)

  return

end subroutine hk_psi_wf_planes
