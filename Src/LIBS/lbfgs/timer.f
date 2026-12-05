c  REAL*8 replaced by real(REAL64), constants of kind REAL64, character(len=n).
c  5 December 2026. JLM+claude
c
      subroutine timer(ttime)
      integer, parameter :: REAL64 = selected_real_kind(12)
      real(REAL64) ttime
c     *********
c
c     Subroutine timer, wrapper to zesec
c
      call zesec(ttime)

      return

      end

