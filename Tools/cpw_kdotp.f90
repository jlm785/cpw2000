       program cpw_kdotp

       ! Exit code in stop, message before stop. 15 December 2026. claude+JLM+Lukas Bauer


       implicit none

       integer              :: ioreplay = 35                             !<  hard coded tape unit for replay
       character(len = 15)  :: fname = 'replay_post.dat'                 !<  hard coded filename for replay


       open(unit = ioreplay, file = fname,  status = 'UNKNOWN',          &
     &                   form = 'FORMATTED')

       if(ioreplay < 7) then
         write(6,*) '   STOPPED in cpw_kdotp:  ioreplay < 7'
         stop 111
       endif

       write(6,*)
       write(6,*) '  Welcome to cpw_analysis'
       write(6,*)

!      loop over tasks


           call kdotp_sub(ioreplay)

       close(unit = ioreplay)

       stop
       end program cpw_kdotp
