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

!>  Finds the stars and G-vectors (first ns_wf stars, first ng_wf
!>  G-vectors) inside the sphere G^2/2 <= 4*emax of the density of the
!>  wave-functions, when g_space was called with a larger sphere.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         27 November 2026, 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine g_space_wf(emax,                                              &
    ng, kgv, ns, inds, ek, mstar,                                        &
    ng_wf, ns_wf, kmax_wf,                                               &
    mxdgve, mxdnst)

! Written 27 November 2026. claude+JLM
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

! The products of two wave-functions (charge density, kinetic energy
! density) and the matrix elements of the local potential between
! plane-waves with |k+G|^2/2 <= emax only involve |G| <= 2 sqrt(2 emax).
!
! g_space orders the stars by length, but stars whose |G|^2 differ by
! less than DELTA (1e-4, same value as in g_space) may be reordered.
! A star with |G|^2 > gmax2 + DELTA can only follow all the stars with
! |G|^2 <= gmax2, so the stars before it contain the whole sphere
! (possibly with a few stars just outside, which is harmless).
! The G-vectors of each star are contiguous in kgv (g_space), which is
! checked.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
  integer, intent(in)                ::  mxdnst                          !<  array dimension for g-space stars

  real(REAL64), intent(in)           ::  emax                            !<  kinetic energy cutoff of plane wave expansion (Hartree)

  integer, intent(in)                ::  ng                              !<  total number of g-vectors with length less than gmax
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  i-th component (reciprocal lattice coordinates) of the n-th g-vector ordered by stars of increasing length
  integer, intent(in)                ::  ns                              !<  number os stars with length less than gmax
  integer, intent(in)                ::  inds(mxdgve)                    !<  star to which g-vector n belongs
  real(REAL64), intent(in)           ::  ek(mxdnst)                      !<  kinetic energy (hartree) of g-vectors in star j
  integer, intent(in)                ::  mstar(mxdnst)                   !<  number of g-vectors in the j-th star

! output

  integer, intent(out)               ::  ng_wf                           !<  number of G-vectors in the sphere of the density of the wave-functions
  integer, intent(out)               ::  ns_wf                           !<  number of stars in that sphere
  integer, intent(out)               ::  kmax_wf(3)                      !<  max value of |kgv(i,n)| for n <= ng_wf

! local variables

  real(REAL64)    ::  gmax2                                              !  square of the radius of the sphere

! parameters

  real(REAL64), parameter ::  DELTA = 0.0001_REAL64

! counters

  integer         ::  i, j, n


  gmax2 = 8*emax

  ns_wf = ns
  do j = 1,ns
    if(2*ek(j) > gmax2 + DELTA) then
      ns_wf = j-1

      exit

    endif
  enddo

  ng_wf = 0
  do j = 1,ns_wf
    ng_wf = ng_wf + mstar(j)
  enddo

! checks that the G-vectors of the first ns_wf stars come first

  do n = 1,ng
    if((n <= ng_wf .and. inds(n) > ns_wf) .or.                           &
       (n > ng_wf .and. inds(n) <= ns_wf)) then
      write(6,*)
      write(6,'("   STOPPED in g_space_wf:  the G-vectors are not ",     &
         &      "ordered by stars, n = ",i10," star ",i10)') n, inds(n)
      write(6,*)

      stop 37

    endif
  enddo

  do i = 1,3
    kmax_wf(i) = 0
    do n = 1,ng_wf
      kmax_wf(i) = max(kmax_wf(i), abs(kgv(i,n)))
    enddo
  enddo

  return

end subroutine g_space_wf
