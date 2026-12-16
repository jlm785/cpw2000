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

!>  Smallest eigenvalue in the fft mesh of vtau with spin components,
!>  vtau_0 + vtau_z sigma_z + vtau_x sigma_x + vtau_y sigma_y.
!>  The kinetic operator -1/2 nabla.(1 + vtau) nabla of the generalized
!>  Kohn-Sham meta-GGA is positive definite if 1 + vtsmin > 0.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         15 December 2026.
!>  \copyright    GNU Public License v2

subroutine xc_vtau_spin_min(vtau_sp, nsp, kmscr, vtsmin,                 &
    mxdscr, mxdnsp)

! Written 15 December 2026. claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

! At each point the eigenvalues of the 2x2 matrix are
! vtau_0 +- sqrt(vtau_z**2 + vtau_x**2 + vtau_y**2).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdscr                          !<  array dimension of vtau_sp
  integer, intent(in)                ::  mxdnsp                          !<  array dimension of the spin components of vtau_sp

  real(REAL64), intent(in)           ::  vtau_sp(mxdscr,mxdnsp)          !<  d (rho eps_xc) / d tau in the fft real space mesh (1, sigma_z, sigma_x, sigma_y)
  integer, intent(in)                ::  nsp                             !<  number of spin components of vtau_sp (1,2,4)
  integer, intent(in)                ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential fft mesh and fft mesh size (from size_kmscr)

! output

  real(REAL64), intent(out)          ::  vtsmin                          !<  minimum of the smallest eigenvalue of vtau in the mesh

! local variables

  integer          ::  id, n1, n2, n3
  real(REAL64)     ::  vmag                                              !  length of the spin vector of vtau

! constants

  real(REAL64), parameter  :: ZERO = 0.0_REAL64

! counters

  integer     ::  i, j, k, ijk


  if(nsp /= 1 .and. nsp /= 2 .and. nsp /= 4) then
    write(6,*)
    write(6,'("   STOPPED in xc_vtau_spin_min:  nsp = ",i5,              &
       &      " (must be 1, 2 or 4)")') nsp
    write(6,*)

    stop 84

  endif

  if(nsp > mxdnsp) then
    write(6,*)
    write(6,'("   STOPPED in xc_vtau_spin_min:  nsp = ",i5,              &
       &      " larger than mxdnsp = ",i5)') nsp, mxdnsp
    write(6,*)

    stop 85

  endif

! fft mesh as in pot_local

  n1 = kmscr(4)
  n2 = kmscr(5)
  n3 = kmscr(6)
  id = kmscr(7)

  vtsmin = huge(ZERO)

  do k = 1,n3
  do j = 1,n2
  do i = 1,n1
    ijk = ((k-1)*n2 + j-1)*id + i

    vmag = ZERO
    if(nsp == 2) then
      vmag = abs(vtau_sp(ijk,2))
    elseif(nsp == 4) then
      vmag = sqrt(vtau_sp(ijk,2)*vtau_sp(ijk,2) +                        &
                  vtau_sp(ijk,3)*vtau_sp(ijk,3) +                        &
                  vtau_sp(ijk,4)*vtau_sp(ijk,4))
    endif

    if(vtau_sp(ijk,1) - vmag < vtsmin) vtsmin = vtau_sp(ijk,1) - vmag

  enddo
  enddo
  enddo

  return

end subroutine xc_vtau_spin_min
