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

!>  Size of the mesh for exchange and correlation from MeshCutoff
!>  (largest G^2/2 on the mesh, as in SIESTA).
!>
!>  \author       claude
!>  \version      5.13
!>  \date         27 November 2026.
!>  \copyright    GNU Public License v2

subroutine size_kmeshxc(ecutxcmesh, adot, kmax_wf, mrgdual, kmeshxc)

! Written 27 November 2026. claude+JLM

! The mesh contains the sphere |G| <= sqrt(2 ecutxcmesh), with the same
! bounds as in g_space.  It is never smaller than the mesh of the dual
! approximation (kmax_wf/2 + mrgdual), so that the wave-functions fit
! in it (d tau / d adot is computed on that mesh, tau_by_fft_stress).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  ecutxcmesh                      !<  largest G^2/2 (Hartree) on the mesh (MeshCutoff)
  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  kmax_wf(3)                      !<  max value of |kgv(i,n)| in the sphere of the density of the wave-functions
  integer, intent(in)                ::  mrgdual                         !<  margin added to kmax_wf/2 for the smallest mesh (2 is the default)

! output

  integer, intent(out)               ::  kmeshxc(7)                        !<  max value of kgv(i,n) used for the xc fft mesh and fft mesh size

! local variables

  real(REAL64)    ::  gmesh                                              !  radius of the sphere in the mesh
  real(REAL64)    ::  aminv(3)                                           !  distance between planes of reciprocal lattice points
  integer         ::  kmin                                               !  smallest value (dual approximation)
  logical         ::  lfloor                                             !  the smallest value was used
  integer         ::  mxdfft, mxdwrk
  integer         ::  nsfft(3)

! parameters

  real(REAL64), parameter ::  PI = 3.14159265358979323846_REAL64

! counters

  integer         ::  i


  gmesh = sqrt(2*ecutxcmesh)

  lfloor = .FALSE.
  do i = 1,3
    aminv(i) = 2*PI / sqrt(adot(i,i))
    kmeshxc(i) = int(gmesh/aminv(i)) + 1
    kmin = kmax_wf(i)/2 + mrgdual
    if(kmeshxc(i) < kmin) then
      kmeshxc(i) = kmin
      lfloor = .TRUE.
    endif
  enddo

  if(lfloor) then
    write(6,*)
    write(6,'("   WARNING in size_kmeshxc:  MeshCutoff = ",f12.4,          &
       &      " too small, the mesh of the dual approximation is used")') ecutxcmesh
    write(6,*)
  endif

  call size_fft(kmeshxc, nsfft, mxdfft, mxdwrk)

  kmeshxc(4) = nsfft(1)
  kmeshxc(5) = nsfft(2)
  kmeshxc(6) = nsfft(3)
  kmeshxc(7) = nsfft(1)

  return

end subroutine size_kmeshxc
