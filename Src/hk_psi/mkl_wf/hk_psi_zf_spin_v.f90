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

!>  Product of a potential (2x2 matrix in spin space) and the spin
!>  components of a wave-function in a plane of the real space mesh,
!>  for the z-first spin versions of the mkl_wf hk_psi.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         9 December 2026.
!>  \copyright    GNU Public License v2

subroutine hk_psi_zf_spin_v(nsp, is, npt, pf, kv, v,                     &
    mxdscr, mxdnsp)

! Written 9 December 2026. claude

! With vj = v(kv+i,j), j = 1, 2, 3, 4 the components (1, sigma_z,
! sigma_x, sigma_y) of the potential at point i of the plane,
!   nsp = 1:  pf(i,1) = v1 pf(i,1)
!   nsp = 2:  pf(i,1) = (v1 + v2) pf(i,1) for is = 1 (spin up),
!             pf(i,1) = (v1 - v2) pf(i,1) for is = 2 (spin down)
!   nsp = 4:  pf(i,1) up and pf(i,2) down components,
!             up   = (v1 + v2) up + (v3 - i v4) down
!             down = (v1 - v2) down + (v3 + i v4) up

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdscr                          !<  array dimension of v
  integer, intent(in)                ::  mxdnsp                          !<  array dimension for number of spin components (1,2,4)

  integer, intent(in)                ::  nsp                             !<  number of spin components of the potential (1,2,4)
  integer, intent(in)                ::  is                              !<  spin component for nsp = 2 (1 up, 2 down)
  integer, intent(in)                ::  npt                             !<  number of points of the plane
  integer, intent(in)                ::  kv                              !<  offset of the plane in v
  real(REAL64), intent(in)           ::  v(mxdscr,mxdnsp)                !<  potential in the fft real space mesh (1, sigma_z, sigma_x, sigma_y)

! input and output

  complex(REAL64), intent(inout)     ::  pf(npt,*)                       !<  wave-function in the plane, spin components pf(:,1), pf(:,2) for nsp = 4

! local variables

  complex(REAL64)        ::  tmp_m, tmp_p

! constants

  real(REAL64), parameter :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  complex(REAL64), parameter :: C_I = cmplx(ZERO,UM,REAL64)

! counters

  integer   ::   i


  if(nsp == 1) then

    do i = 1,npt
      pf(i,1) = v(kv+i,1)*pf(i,1)
    enddo

  elseif(nsp == 2) then

    if(is == 1) then
      do i = 1,npt
        pf(i,1) = (v(kv+i,1) + v(kv+i,2))*pf(i,1)
      enddo
    else
      do i = 1,npt
        pf(i,1) = (v(kv+i,1) - v(kv+i,2))*pf(i,1)
      enddo
    endif

  else

    do i = 1,npt
      tmp_p = ( v(kv+i,1) + v(kv+i,2) )*pf(i,1) +                        &
              ( v(kv+i,3) - C_I*v(kv+i,4) )*pf(i,2)
      tmp_m = ( v(kv+i,1) - v(kv+i,2) )*pf(i,2) +                        &
              ( v(kv+i,3) + C_I*v(kv+i,4) )*pf(i,1)
      pf(i,1) = tmp_p
      pf(i,2) = tmp_m
    enddo

  endif

  return

end subroutine hk_psi_zf_spin_v
