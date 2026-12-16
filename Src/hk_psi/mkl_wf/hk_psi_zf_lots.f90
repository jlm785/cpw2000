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

!>  Finds the columns (fixed k1, k2) of the box of wave-function
!>  coefficients that contain coefficients, and groups them in lots
!>  of consecutive k1 of the same k2, for the z-first FFT of the
!>  mkl_wf hk_psi.
!>
!>  \author       claude
!>  \version      5.13
!>  \date         9 December 2026. 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine hk_psi_zf_lots(mtxd, isort, kgv, n3, kd1, kd2, nthr, lot,     &
    nlot, j1lo, j1hi, lotj1, lotj2, lotnl, lstart, lperm, lpos,          &
    mxddim, mxdgve, mxdlot)

! Written 9 December 2026. claude
! Passes over the coefficients in parallel (counting sort by thread). 10 December 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer

! The box is j1 = k1 + kd1 + 1 = 1, ..., 2*kd1+1 and j2 = k2 + kd2 + 1 =
! 1, ..., 2*kd2+1.  The chord of row j2 is the range j1lo(j2), j1hi(j2)
! of j1 with coefficients (empty if j1hi < j1lo).  Each chord is cut in
! lots of at most lot columns: lot il starts at j1 = lotj1(il) of row
! j2 = lotj2(il) and has lotnl(il) columns.  The coefficients of lot il
! are lperm(m), m = lstart(il), ..., lstart(il+1)-1, and coefficient
! lperm(m) goes to position lpos(m) = j1 - lotj1(il) + 1 + lot*mod(k3,n3)
! of the work array zw(lot,n3) of the z transforms.
! On input lot is the largest number of columns of a lot.  It is reduced
! when there are not enough columns for 4 lots per thread.
! The passes over the coefficients are done in parallel.  Each thread
! takes a contiguous part of 1, ..., mtxd and counts the coefficients of
! each lot in it, so the positions in lperm keep the serial order.

  implicit none

! input

  integer, intent(in)                ::  mxddim                          !<  array dimension of plane-waves
  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
  integer, intent(in)                ::  mxdlot                          !<  array dimension of lots, (2*kd1+1)*(2*kd2+1) is enough

  integer, intent(in)                ::  mtxd                            !<  wavefunction dimension (basis size)
  integer, intent(in)                ::  isort(mxddim)                   !<  g-vector associated with row/column i of hamiltonian
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  i-th component (reciprocal lattice coordinates) of the n-th g-vector ordered by stars of increasing length
  integer, intent(in)                ::  n3                              !<  fft mesh size in direction 3
  integer, intent(in)                ::  kd1, kd2                        !<  max |k1|, |k2| of the wave-function coefficients
  integer, intent(in)                ::  nthr                            !<  number of threads

! input and output

  integer, intent(inout)             ::  lot                             !<  columns of a lot, in: largest value, out: value used

! output

  integer, intent(out)               ::  nlot                            !<  number of lots
  integer, intent(out)               ::  j1lo(2*kd2+1)                   !<  first j1 of the chord of row j2
  integer, intent(out)               ::  j1hi(2*kd2+1)                   !<  last j1 of the chord of row j2
  integer, intent(out)               ::  lotj1(mxdlot)                   !<  first j1 of lot il
  integer, intent(out)               ::  lotj2(mxdlot)                   !<  row j2 of lot il
  integer, intent(out)               ::  lotnl(mxdlot)                   !<  number of columns of lot il
  integer, intent(out)               ::  lstart(mxdlot+1)                !<  coefficients of lot il start at lperm(lstart(il))
  integer, intent(out)               ::  lperm(mtxd)                     !<  coefficients ordered by lot
  integer, intent(out)               ::  lpos(mtxd)                      !<  position of coefficient lperm(m) in zw(lot,n3)

! local allocatable arrays

  integer, allocatable               ::  lotof(:,:)                      !  lot of column (j1,j2)
  integer, allocatable               ::  ifill(:,:)                      !  coefficients of lot il in the part of thread it, then next free position in lperm

! local variables

  integer       ::  m1, m2                                               !  box sizes
  integer       ::  ncol                                                 !  number of columns with coefficients
  integer       ::  it, k3
  integer       ::  nt, ith                                              !  number of threads, thread (1, ..., nt)
  integer       ::  ilo, ihi                                             !  part of thread ith
  integer       ::  m, nc

! counters

  integer       ::  i, il, j, j1, j2, jt

!$ integer, external   ::  omp_get_num_threads, omp_get_thread_num


  m1 = 2*kd1 + 1
  m2 = 2*kd2 + 1

  do j2 = 1,m2
    j1lo(j2) = m1 + 1
    j1hi(j2) = 0
  enddo

  allocate(lotof(m1,m2))

! one thread below about 500 coefficients per thread (starting the
! threads and the barriers cost a few microseconds)

!$omp parallel if(mtxd > 500*nthr) default(shared)                       &
!$omp& private(i, il, j, j1, j2, jt, it, k3, ith, ilo, ihi, m, nc)

!$omp single
  nt = 1
!$ nt = omp_get_num_threads()
!$omp end single

  ith = 1
!$ ith = omp_get_thread_num() + 1
  ilo = ((ith-1)*mtxd) / nt + 1
  ihi = (ith*mtxd) / nt

! chords

!$omp do schedule(static) reduction(min:j1lo) reduction(max:j1hi)
  do i = 1,mtxd
    it = isort(i)
    j1 = kgv(1,it) + kd1 + 1
    j2 = kgv(2,it) + kd2 + 1
    if(j1 < j1lo(j2)) j1lo(j2) = j1
    if(j1 > j1hi(j2)) j1hi(j2) = j1
  enddo
!$omp end do

!$omp single

  ncol = 0
  do j2 = 1,m2
    if(j1hi(j2) >= j1lo(j2)) ncol = ncol + j1hi(j2) - j1lo(j2) + 1
  enddo

! at least 4 lots per thread if possible

  if(lot < 1) lot = 1
  if(ncol < 4*nthr*lot) lot = max(1, ncol/(4*nthr))

! lots

  nlot = 0
  do j2 = 1,m2
    do j = j1lo(j2),j1hi(j2),lot
      nlot = nlot + 1
      if(nlot > mxdlot) then
        write(6,*)
        write(6,'("   STOPPED in hk_psi_zf_lots:  more than mxdlot = ",  &
           &  i8," lots")') mxdlot

        stop 67

      endif
      lotj1(nlot) = j
      lotj2(nlot) = j2
      lotnl(nlot) = min(lot, j1hi(j2) - j + 1)
      do j1 = j,j+lotnl(nlot)-1
        lotof(j1,j2) = nlot
      enddo
    enddo
  enddo

! columns 16 integers apart, no cache line shared by two threads

  allocate(ifill(nlot+16,nt))

!$omp end single

! coefficients of each lot in the part of thread ith

  do il = 1,nlot
    ifill(il,ith) = 0
  enddo
  do i = ilo,ihi
    it = isort(i)
    il = lotof(kgv(1,it)+kd1+1, kgv(2,it)+kd2+1)
    ifill(il,ith) = ifill(il,ith) + 1
  enddo

!$omp barrier

! first position of each lot, and of each part in it

!$omp single
  m = 1
  do il = 1,nlot
    lstart(il) = m
    do jt = 1,nt
      nc = ifill(il,jt)
      ifill(il,jt) = m
      m = m + nc
    enddo
  enddo
  lstart(nlot+1) = m
!$omp end single

! coefficients ordered by lot

  do i = ilo,ihi
    it = isort(i)
    j1 = kgv(1,it) + kd1 + 1
    il = lotof(j1, kgv(2,it)+kd2+1)
    k3 = kgv(3,it)
    if(k3 < 0) k3 = k3 + n3
    lperm(ifill(il,ith)) = i
    lpos(ifill(il,ith)) = j1 - lotj1(il) + 1 + lot*k3
    ifill(il,ith) = ifill(il,ith) + 1
  enddo

!$omp end parallel

  deallocate(lotof)
  deallocate(ifill)

  return

end subroutine hk_psi_zf_lots
