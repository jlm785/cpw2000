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

!>  Checks if the requested number of bands holds the valence
!>  electrons, and increases it if not.
!>
!>  \author       Jose Luis Martins
!>  \version      5.11
!>  \date         25 June 2024. 7 December 2026.
!>  \copyright    GNU Public License v2

subroutine cpw_reset_nbandin(io6, ztot, nbandin)

! Written 25 June 2024. JLM
! ztot (sum of natom*zv) instead of the sum of zv over the types, which
!   missed the number of atoms. 7 December 2026. JLM+claude   WARNING NEW API

  implicit none

  integer, parameter        ::  REAL64 = selected_real_kind(12)

! input variables

  integer, intent(in)                ::  io6                             !<  default output tape
  real(REAL64), intent(in)           ::  ztot                            !<  total charge density (electrons/cell)

! input and output

  integer, intent(inout)             ::  nbandin                         !<  target for number of bands


  if(2*nbandin < nint(ztot))  then
    write(io6,*)
    write(io6,*)
    write(io6,*)
    write(io6,*)   "  WARNING       WARNING       WARNING       WARNING"
    write(io6,*)
    write(io6,*)   "  The value of nbandin, ", nbandin, " is too small"
    write(io6,*)
    nbandin = nint(1.1_REAL64*ztot/2) + 5
    write(io6,*)   "  nbandin increased to ", nbandin
    write(io6,*)
    write(io6,*)
    write(io6,*)
  endif

  return

end subroutine cpw_reset_nbandin
