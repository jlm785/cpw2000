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

!>  Decides if the G-vectors and FFT meshes are kept for the next cell
!>  of an optimization, to avoid the steps of the energy when they change.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         4 December 2026.
!>  \copyright    GNU Public License v2

subroutine cpw_fix_mesh(lfixmesh, nsmall, errfrc, errstr, epskplusg,     &
    adotold, adotnew, adotmesh)

! Written 4 December 2026. claude+JLM

! The meshes are fixed if BOTH
!   the last NSMALLMIN changes of the cell were small (a single small one
!   may just be a short step chosen by the optimizer), and
!   the forces and stress are smaller than epskplusg.
! Neither is enough.  For layered materials the stress is small from the
! beginning while the soft axis still changes a lot.  The steps can be
! small far from the minimum.  The tolerance for the stress should not
! be strict, it does not become small if the optimization is stuck in a
! step of the energy, the case where the fixed meshes are needed
! (0.02-0.03 hartree for diamond with a coarse mesh).
! The steps may grow again (flat directions, as the c axis of graphite),
! so the meshes are released if the cell moved too far from the one where
! they were built, and the small changes are counted again from zero.
! With NSMALLMIN = 3 the meshes were often fixed in the first steps of
! graphite, that are small and grow.
! The parameters were only tuned for diamond and graphite.
!
! The size of a strain is sqrt(tr(e e)), e = (g1**(-1) g2 - 1) / 2,
! that does not depend on the choice of the lattice vectors.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  real(REAL64), intent(in)           ::  errfrc                          !<  maximum error in force (cartesian coordinates) Hartree/Bohr
  real(REAL64), intent(in)           ::  errstr                          !<  maximum error in stress (times the cell volume) Hartree
  real(REAL64), intent(in)           ::  epskplusg                       !<  largest errfrc and errstr to fix the meshes (MD.CG.FixedkplusGTol)

  real(REAL64), intent(in)           ::  adotold(3,3)                    !<  metric of the cell that was just calculated
  real(REAL64), intent(in)           ::  adotnew(3,3)                    !<  metric of the next cell
  real(REAL64), intent(in)           ::  adotmesh(3,3)                   !<  metric of the cell where the meshes were built

! input and output

  logical, intent(inout)             ::  lfixmesh                        !<  the G-vectors and meshes are kept
  integer, intent(inout)             ::  nsmall                          !<  number of consecutive small changes of the cell

! local variables

  real(REAL64)    ::  sstep                                              !  strain of this step
  real(REAL64)    ::  stot                                               !  strain since the meshes were built

! Hard coded parameters

  real(REAL64), parameter  ::  STRSMALL = 0.002_REAL64                   !  largest strain of a small step
  integer, parameter       ::  NSMALLMIN = 4                             !  number of consecutive small steps
  real(REAL64), parameter  ::  STRMAX = 0.02_REAL64                      !  largest strain with fixed meshes


  call strain_size(adotold, adotnew, sstep)
  call strain_size(adotmesh, adotnew, stot)

  if(sstep < STRSMALL) then
    nsmall = nsmall + 1
  else
    nsmall = 0
  endif

  if(lfixmesh) then

    if(stot > STRMAX) then
      lfixmesh = .FALSE.
      nsmall = 0
      write(6,*)
      write(6,'("   Switched off the fixed mesh mode, strain since ",    &
         &      "the meshes were built ",f10.5)') stot
      write(6,*)
    endif

  else

    if(nsmall >= NSMALLMIN .and. errfrc < epskplusg .and.                &
        errstr < epskplusg) then
      lfixmesh = .TRUE.
      write(6,*)
      write(6,'("   Switched on the fixed mesh mode after ",i3,          &
         &      " small steps, last strain ",f10.5,"  stress ",f10.5)')  &
              nsmall, sstep, errstr
      write(6,*)
    endif

  endif

  return

contains

  subroutine strain_size(g1, g2, s)

    real(REAL64), intent(in)           ::  g1(3,3)                       !<  reference metric
    real(REAL64), intent(in)           ::  g2(3,3)                       !<  deformed metric
    real(REAL64), intent(out)          ::  s                             !<  size of the strain

    real(REAL64)    ::  vcell, bdot(3,3), e(3,3)
    integer         ::  i, j

    real(REAL64), parameter  ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64
    real(REAL64), parameter  ::  PI = 3.14159265358979323846_REAL64

    call adot_to_bdot(g1, vcell, bdot)

    e = matmul(bdot, g2) / (4*PI*PI)
    do i = 1,3
      e(i,i) = e(i,i) - UM
    enddo
    e = e / 2

    s = ZERO
    do i = 1,3
    do j = 1,3
      s = s + e(i,j)*e(j,i)
    enddo
    enddo
    s = sqrt(max(s,ZERO))

    return

  end subroutine strain_size

end subroutine cpw_fix_mesh
