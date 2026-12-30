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

!>  Given |psi> and H|psi> estimates the largest error of the
!>  eigenvalues, <r| P |r> with r = H |psi> - e |psi>,
!>  e = <psi|H|psi> and the Jacobi preconditioner P of
!>  diag_rq_jac_c16.
!>
!>  NOT USED at present (non-spin version of diag_jacobi_error_spin_c16,
!>  kept for later use).
!>
!>  \author       claude
!>  \version      5.14
!>  \date         30 December 2026.
!>  \copyright    GNU Public License v2

subroutine diag_jacobi_error_c16(xmax, neig, mtxd, psi, hpsi,            &
    hdiag, mxddim, mxdbnd)

! Written 30 December 2026 from the spin version. claude

! The error of the Rayleigh quotient is of second order in the error of
! the eigenvector, about <r| (H - e)^-1 |r> restricted to the other states.
! With P = 1 / max(1, hdiag - e) (the preconditioner of the Jacobi step,
! that approximates (H - e)^-1) the estimate follows the actual error of
! the lower states within a factor of about four (tested with the spin
! version), while |r|^2 / gap overestimates it by orders of magnitude for
! the large kinetic energy components.  It underestimates the error of the
! highest states tested, whose neighbours above are not converged, as
! P = 1 replaces 1 / gap for the small kinetic energy components.


  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxddim                          !<  array dimension of plane-waves
  integer, intent(in)                ::  mxdbnd                          !<  array dimension for number of bands

  integer, intent(in)                ::  neig                            !<  number of eigenvectors
  integer, intent(in)                ::  mtxd                            !<  dimension of the hamiltonian

  complex(REAL64), intent(in)        ::  psi(mxddim,mxdbnd)              !<  |psi>
  complex(REAL64), intent(in)        ::  hpsi(mxddim,mxdbnd)             !<  H |psi>
  real(REAL64), intent(in)           ::  hdiag(mxddim)                   !<  hamiltonian diagonal

! output

  real(REAL64), intent(out)          ::  xmax                            !<  largest estimated error of the eigenvalues (hartree)

! local allocatable array

  complex(REAL64), allocatable       ::  xerror(:)                       !  r = H |psi> - e |psi>

! local variables

  real(REAL64)  ::  xm
  real(REAL64)  ::  egn
  real(REAL64)  ::  x

! counters

  integer       ::  n, j

! parameters

  real(REAL64), parameter :: ZERO = 0.0_REAL64, UM = 1.0_REAL64

! external functions

  complex(REAL64),external   :: zdotc


  allocate(xerror(mtxd))

  xmax = ZERO
  do n = 1,neig
    egn = real(zdotc(mtxd, psi(:,n), 1, hpsi(:,n), 1), REAL64)
    call zcopy(mtxd, hpsi(:,n), 1, xerror, 1)
    call zaxpy(mtxd, cmplx(-egn,ZERO,REAL64), psi(:,n), 1, xerror, 1)
    xm = ZERO
    do j = 1,mtxd
      x = hdiag(j) - egn
      if(x < UM) x = UM
      xm = xm + real(xerror(j)*conjg(xerror(j)), REAL64) / x
    enddo
    if(xmax < xm) xmax = xm
  enddo

  deallocate(xerror)

  return

end subroutine diag_jacobi_error_c16
