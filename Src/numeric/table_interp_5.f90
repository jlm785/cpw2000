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

!>  Interpolation (5 point Lagrange) of a function tabulated on an
!>  uniform grid, centred on the nearest point of the table, and its
!>  first and second derivatives.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         8 December 2026.
!>  \copyright    GNU Public License v2

subroutine table_interp_5(f, x, fx, dfx, d2fx)

! Written 8 December 2026. claude

! f(-2:2) are the values at the nearest point of the table and at the two
! points on each side, x the distance to the nearest point in units of the
! step (|x| <= 1/2).  The polynomial is written with the differences
! to the central value,
!
!   P(x) = f(0) + c1 x + c2 x^2 + c3 x^3 + c4 x^4,
!   c1 = (8 a1 - a2)/12,  c2 = (16 s1 - s2)/24,
!   c3 = (a2 - 2 a1)/12,  c4 = (s2 - 4 s1)/24,
!   a_k = f(k) - f(-k),   s_k = (f(k) - f(0)) + (f(-k) - f(0)),
!
! so that the rounding errors are those of the differences of the table,
! not of its values (for the derivative about 1E-15 of the maximum of the
! derivative, against 1E-13 for the sum of the Lagrange weights times
! the values, WORK/table_interp/grid_interp_test).
!
! Halfway between two points of the table the formula changes and the
! value jumps by 3 h^5 f^(5) / 128 (h the step), while the first
! derivative is continuous.  The 3 point formula it replaces jumped by
! h^3 f''' / 8 (14 nHa in the energy of graphite).
!
! The derivatives are with respect to x, divide by h and h^2 for the
! derivatives with respect to the argument of the table.  Near the
! origin the caller gives the values of the even function, f(-k) = f(k).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  f(-2:2)                         !<  values of the table at the nearest point and its neighbours
  real(REAL64), intent(in)           ::  x                               !<  distance to the nearest point in units of the step

! output

  real(REAL64), intent(out)          ::  fx                              !<  interpolated value
  real(REAL64), intent(out)          ::  dfx                             !<  derivative with respect to x
  real(REAL64), intent(out)          ::  d2fx                            !<  second derivative with respect to x

! local variables

  real(REAL64)        ::  a1, a2, s1, s2
  real(REAL64)        ::  c1, c2, c3, c4

  a1 = f(1) - f(-1)
  a2 = f(2) - f(-2)
  s1 = (f(1) - f(0)) + (f(-1) - f(0))
  s2 = (f(2) - f(0)) + (f(-2) - f(0))

  c1 = (8*a1 - a2) / 12
  c2 = (16*s1 - s2) / 24
  c3 = (a2 - 2*a1) / 12
  c4 = (s2 - 4*s1) / 24

  fx = f(0) + x*(c1 + x*(c2 + x*(c3 + x*c4)))
  dfx = c1 + x*(2*c2 + x*(3*c3 + x*(4*c4)))
  d2fx = 2*c2 + x*(6*c3 + x*(12*c4))

  return

end subroutine table_interp_5
