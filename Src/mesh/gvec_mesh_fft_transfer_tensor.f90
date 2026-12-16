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

!>  Fourier interpolation of a real 3x3 tensor field from mesh a
!>  to mesh b, keeping the Fourier components of mesh a that fit
!>  in mesh b.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         27 November 2026, 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine gvec_mesh_fft_transfer_tensor(fa, kmsa, fb, kmsb, mxdsa, mxdsb)

! Written 27 November 2026. claude+JLM
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

! Used for d tau / d adot of the wave-functions, which only has Fourier
! components inside the box of the density of the wave-functions.
! Calculated on that mesh (a) and transferred to the finer mesh for
! exchange and correlation (b) it is exact, and cheaper than computing
! it for every band on mesh b.  If mesh b is smaller, the components
! that do not fit are lost (not aliased).
! The mesh conventions (packing ((k-1)*n2 + j-1)*id + i, frequencies
! |k| <= (n-1)/2) are those of gvec_mesh_set and gvec_mesh_fold.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdsa                           !<  array dimension of mesh a
  integer, intent(in)                ::  mxdsb                           !<  array dimension of mesh b

  integer, intent(in)                ::  kmsa(7)                         !<  max value of kgv(i,n) and fft mesh size (4:6) and leading dimension (7) of mesh a
  integer, intent(in)                ::  kmsb(7)                         !<  same for mesh b
  real(REAL64), intent(in)           ::  fa(3,3,mxdsa)                   !<  tensor field on mesh a

! output

  real(REAL64), intent(out)          ::  fb(3,3,mxdsb)                   !<  tensor field on mesh b

! allocatable arrays

  complex(REAL64), allocatable       ::  chda(:), chdb(:)
  real(REAL64), allocatable          ::  wrka(:), wrkb(:)

! local variables

  integer         ::  n1a, n2a, n3a, ida, n1b, n2b, n3b, idb
  integer         ::  nn1, nn2, nn3                                      !  largest frequency kept
  integer         ::  mxdffa, mxdwra, mxdffb, mxdwrb
  integer         ::  nsfft(3)
  integer         ::  ka1, ka2, ka3, kb1, kb2, kb3

! parameters

  real(REAL64), parameter     ::  ZERO = 0.0_REAL64
  complex(REAL64), parameter  ::  C_ZERO = cmplx(ZERO,ZERO,REAL64)

! counters

  integer         ::  i, j, k, n, m, k1, k2, k3


  n1a = kmsa(4)
  n2a = kmsa(5)
  n3a = kmsa(6)
  ida = kmsa(7)
  n1b = kmsb(4)
  n2b = kmsb(5)
  n3b = kmsb(6)
  idb = kmsb(7)

  if(ida*n2a*n3a > mxdsa .or. idb*n2b*n3b > mxdsb) then
    write(6,*)
    write(6,'("   STOPPED in gvec_mesh_fft_transfer_tensor:  meshes ",   &
       &      2i10," larger than dimensions ",2i10)')                    &
              ida*n2a*n3a, idb*n2b*n3b, mxdsa, mxdsb
    write(6,*)

    stop 84

  endif

  call size_fft(kmsa, nsfft, mxdffa, mxdwra)
  call size_fft(kmsb, nsfft, mxdffb, mxdwrb)
  mxdffa = max(mxdffa, ida*n2a*n3a)
  mxdffb = max(mxdffb, idb*n2b*n3b)

  allocate(chda(mxdffa), wrka(mxdwra))
  allocate(chdb(mxdffb), wrkb(mxdwrb))

  nn1 = min((n1a-1)/2, (n1b-1)/2)
  nn2 = min((n2a-1)/2, (n2b-1)/2)
  nn3 = min((n3a-1)/2, (n3b-1)/2)

  do m = 1,3
  do n = 1,3

    chda(:) = C_ZERO
    do k = 1,n3a
    do j = 1,n2a
    do i = 1,n1a
      chda(((k-1)*n2a + j-1)*ida + i) =                                  &
                cmplx(fa(n,m,((k-1)*n2a + j-1)*ida + i),ZERO,REAL64)
    enddo
    enddo
    enddo

    call cfft_c16(chda, ida, n1a,n2a,n3a, 1, wrka, mxdwra)

    chdb(:) = C_ZERO
    do k3 = -nn3,nn3
      ka3 = k3
      if(ka3 < 0) ka3 = n3a + ka3
      kb3 = k3
      if(kb3 < 0) kb3 = n3b + kb3
      do k2 = -nn2,nn2
        ka2 = k2
        if(ka2 < 0) ka2 = n2a + ka2
        kb2 = k2
        if(kb2 < 0) kb2 = n2b + kb2
        do k1 = -nn1,nn1
          ka1 = k1
          if(ka1 < 0) ka1 = n1a + ka1
          kb1 = k1
          if(kb1 < 0) kb1 = n1b + kb1
          chdb((kb3*n2b + kb2)*idb + kb1 + 1) =                          &
                           chda((ka3*n2a + ka2)*ida + ka1 + 1)
        enddo
      enddo
    enddo

    call cfft_c16(chdb, idb, n1b,n2b,n3b, -1, wrkb, mxdwrb)

    do k = 1,n3b
    do j = 1,n2b
    do i = 1,n1b
      fb(n,m,((k-1)*n2b + j-1)*idb + i) =                                &
                real(chdb(((k-1)*n2b + j-1)*idb + i),REAL64)
    enddo
    enddo
    enddo

  enddo
  enddo

  deallocate(chda, wrka)
  deallocate(chdb, wrkb)

  return

end subroutine gvec_mesh_fft_transfer_tensor
