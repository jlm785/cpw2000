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

!>  Driver for the limited memory BFGS minimization of a function
!>  that is evaluated by the calling program (reverse communication).
!>
!>  \author       José Luís Martins
!>  \version      5.13
!>  \date         3 October 2006, 14 December 2026.
!>  \copyright    GNU Public License v2

subroutine move_lbfgs_driver(n, mkeep, x, frc, energy, dxmax, gtol,      &
      icntrl, wa, iwa)

! Written 3 October 2006 as lbfgs.f, similar to the conjgr subroutine of SIESTA
! (dimensions and variables are not the same). JLM
! A stop of setulb with a large gradient is not convergence. 19 November 2026. JLM+claude
! FACTR 1.0D5. 4 December 2026. JLM+claude
! Constants of kind REAL64. 5 December 2026. JLM+claude
! Small first step near the minimum, dxmax limits all the steps, returns the
! converged x unchanged. 14 December 2026. JLM+claude
! Converted to f90 and renamed from lbfgs.f, cntrol is now the integer icntrl.
! 14 December 2026. JLM+claude   WARNING NEW API

! The minimization subroutine setulb (LIBS/lbfgs) is from
! R. H. Byrd, P. Lu, J. Nocedal and C. Zhu, "A limited memory algorithm for
! bound constrained optimization", SIAM J. Scientific Computing 16 (1995),
! no. 5, pp. 1190-1208.

! Set icntrl = 0 before the first call.  If icntrl = 1 on output, calculate the
! energy and forces for the new x and call again.  Only energy and frc can
! be changed between calls (and gtol, dxmax should be kept).


  implicit none

  integer, parameter          ::  REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  n                               !<  number of variables
  integer, intent(in)                ::  mkeep                           !<  number of iterations remembered by lbfgs

  real(REAL64), intent(in)           ::  frc(n)                          !<  forces, minus the gradient of the energy at x
  real(REAL64), intent(in)           ::  dxmax(n)                        !<  largest change of each variable in a step
  real(REAL64), intent(in)           ::  gtol(n)                         !<  converged if |frc(i)| <= gtol(i) for all i

! input and output

  real(REAL64), intent(inout)        ::  x(n)                            !<  on input position of energy and frc, on output next position, unchanged if converged
  real(REAL64), intent(inout)        ::  energy                          !<  energy (or enthalpy) at x.  If the line search fails it is the energy of the previous position
  integer, intent(inout)             ::  icntrl                          !<  input: 0 first call.  Output: 0 converged, 1 continue, -1 error, -2 stopped with forces larger than gtol

! work space, must not be changed between calls

  real(REAL64), intent(inout)        ::  wa(2*mkeep*n + 4*n + 11*mkeep*mkeep + 8*mkeep)     !<  work array of setulb
  integer, intent(inout)             ::  iwa(3*n)                        !<  work array of setulb

! local variables kept between calls

  character(len=60), save     ::  task, csave
  logical, save               ::  lsave(4)
  integer, save               ::  isave(44)
  real(REAL64), save          ::  dsave(29)

  real(REAL64), save          ::  scal                                   !  scale of the variables, gives the length of the first step

! local variables

  real(REAL64)       ::  grad(n)                                         !  gradient in scaled variables
  real(REAL64)       ::  xlow(n), xup(n)                                 !  bounds of x, not used (nbd = 0)
  integer            ::  nbd(n)                                          !  type of bounds, 0 is unbounded

  real(REAL64)       ::  fnorm                                           !  norm of frc
  real(REAL64)       ::  dxm                                             !  maximum of dxmax
  real(REAL64)       ::  pgtol                                           !  tolerance for the scaled gradient
  real(REAL64)       ::  stplim                                          !  dxmax in scaled variables

! constants

  real(REAL64), parameter     ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64

  real(REAL64), parameter     ::  STEP1 = 0.01_REAL64                    !  maximum length of the first step (bohr)
  real(REAL64), parameter     ::  STEPR = 1.0_REAL64                     !  inverse of a typical second derivative (bohr**2/hartree)
  real(REAL64), parameter     ::  FACTR = 1.0E5_REAL64                   !  setulb stops if the relative change of energy is less than factr*epsilon
  integer, parameter          ::  IPRINT = -1                            !  setulb does not print
  integer, parameter          ::  MXCALL = 20                            !  maximum number of consecutive calls of setulb

! counters

  integer     ::  i


! converged, keeps x

  if( all(abs(frc) <= gtol) ) then

    icntrl = 0

    return

  endif

! first call.  The first step of setulb has length one in the scaled variables

  if(icntrl == 0) then

    task = 'START'

    fnorm = ZERO
    dxm = ZERO
    do i = 1,n
      fnorm = fnorm + frc(i)*frc(i)
      dxm = max(dxm, dxmax(i))
    enddo
    fnorm = sqrt(fnorm)

    scal = min(dxm, STEP1, STEPR*fnorm) / dxm

  endif

! scales the variables.  The first step is limited by scal, the others by stplim

  stplim = UM / scal

  pgtol = gtol(1)*dxmax(1)*scal
  do i = 1,n
    x(i) = x(i) / (dxmax(i)*scal)
    grad(i) = -frc(i)*dxmax(i)*scal
    pgtol = min(pgtol, gtol(i)*dxmax(i)*scal)
    xlow(i) = ZERO
    xup(i) = ZERO
    nbd(i) = 0
  enddo

! setulb needs the energy at a new x when it returns FG_LNSRCH.  It returns
! FG_START (after START) or NEW_X (end of the line search) with the same x

  do i = 1,MXCALL

    call setulb(n, mkeep, x, xlow, xup, nbd, energy, grad,               &
        FACTR, pgtol, stplim, wa, iwa, task, IPRINT,                     &
        csave, lsave, isave, dsave)

    if(task(1:8) /= 'FG_START' .and. task(1:5) /= 'NEW_X') exit

  enddo

  do i = 1,n
    x(i) = x(i)*dxmax(i)*scal
  enddo

! setulb also stops when the energy no longer decreases (FACTR)

  if(task(1:2) == 'FG' .or. task(1:5) == 'NEW_X') then
    icntrl = 1
  elseif(task(1:4) == 'CONV') then
    icntrl = -2
  else
    icntrl = -1
  endif

  return

end subroutine move_lbfgs_driver
