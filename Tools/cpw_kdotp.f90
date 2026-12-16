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

!>  Program that runs kdotp_sub, which tests the kdotp output file
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         18 March 2014.
!>  \copyright    GNU Public License v2

  program cpw_kdotp

  ! Written 18 March 2014. JLM
  ! Exit code in stop, message before stop. 15 December 2026. claude+JLM+Lukas Bauer


  implicit none

  integer              :: ioreplay = 35                                  !<  hard coded tape unit for replay
  character(len = 15)  :: fname = 'replay_post.dat'                      !<  hard coded filename for replay


  open(unit = ioreplay, file = fname,  status = 'UNKNOWN', form = 'FORMATTED')

  if(ioreplay < 7) then
    write(6,*) '   STOPPED in cpw_kdotp:  ioreplay < 7'
    stop 111
  endif

  write(6,*)
  write(6,*) '  Welcome to cpw_analysis'
  write(6,*)

! loop over tasks

  call kdotp_sub(ioreplay)

  close(unit = ioreplay)

  stop

end program cpw_kdotp
