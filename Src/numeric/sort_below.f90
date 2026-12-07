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

!>  Indexes the elements of a real array that are not larger than amax,
!>  in increasing order, by the heapsort method of sort.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         7 December 2026.
!>  \copyright    GNU Public License v2

subroutine sort_below(n, a, amax, nb, indx)

! Written 7 December 2026. claude

! Used for the k+G vectors with |k+G|^2/2 <= emax, a small fraction
! of the G-vectors (about 1/8 of the sphere of the density), instead
! of sorting all of them.  The order of equal values may differ from
! the one given by sort on the whole array (heapsort is not stable).

  implicit none
  integer, parameter  :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)        ::  n                                       !<  length of array
  real(REAL64), intent(in)   ::  a(n)                                    !<  array to be indexed
  real(REAL64), intent(in)   ::  amax                                    !<  only the elements with a(i) <= amax are indexed

! output

  integer, intent(out)       ::  nb                                      !<  number of elements with a(i) <= amax
  integer, intent(out)       ::  indx(n)                                 !<  a(indx(1)) <= a(indx(2)) <= ... <= a(indx(nb)) <= amax, indx(nb+1:n) undefined

! local variables

  real(REAL64), allocatable  ::  ab(:)                                   !  selected elements
  integer, allocatable       ::  isel(:)                                 !  their index in a

! counters

  integer    ::  i, j


  nb = 0
  do i = 1,n
    if(a(i) <= amax) then
      nb = nb + 1
      indx(nb) = i
    endif
  enddo

  if(nb < 1) return

  allocate(ab(nb))
  allocate(isel(nb))

  do j = 1,nb
    isel(j) = indx(j)
    ab(j) = a(isel(j))
  enddo

  call sort(nb, ab, indx)

  do j = 1,nb
    indx(j) = isel(indx(j))
  enddo

  deallocate(ab)
  deallocate(isel)

  return

end subroutine sort_below
