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

!>  Calculates the product of the generalized Kohn-Sham hamiltonian
!>  of a meta-GGA times neig wavevectors.
!>
!>    H = -1/2 nabla^2 + V_NL + vscr(r) - 1/2 nabla . vtau(r) nabla
!>
!>  where vtau = d (rho eps_xc) / d tau.  The local potential and the
!>  vtau term are dealt with fast Fourier transforms.  For the vtau term
!>
!>    < k+G | -1/2 nabla . vtau nabla | k+G' > = 1/2 (k+G).(k+G') vtau(G-G')
!>
!>  is calculated with the reciprocal lattice components q_j of k+G
!>  as 1/2 sum_ij q_i FFT[ vtau sum_j bdot_ij FFT^-1[ q_j psi ] ].
!>
!>  This is the mkl version with Goedecker's trick (1D transforms
!>  only where the wave-function is not zero or is needed).
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         7 October 2026. 6 December 2026. 7 December 2026.
!>  \copyright    GNU Public License v2

subroutine hk_psi_mgga_c16(mtxd, neig, psi, hpsi, lnewanl,               &
    ng, kgv, rkpt, adot,                                                 &
    ekpg, isort, vscr, vtau, kmscr,                                      &
    anlga, xnlkb, nanl,                                                  &
    mxddim, mxdbnd, mxdanl, mxdgve, mxdscr)

! Written 7 October 2026 from the generic hk_psi_mgga_c16 and the mkl hk_psi_c16. JLM+claude
! Goedecker's trick with MKL 1D transforms, z transforms and potentials together. 6 December 2026. JLM+claude
! Padded planes in phi (stride id*n2 + NPAD). 7 December 2026. JLM+claude

! The wave-function coefficients are in the box |k1| <= kd1, |k2| <= kd2,
! |k3| <= kd3 of the n1 x n2 x n3 mesh (same logic as fft/_cfft/cfft_wf_c16).
! Reciprocal to real space: x transforms only on the 2*kd2+1 lines of
! the 2*kd3+1 planes with coefficients, y transforms on those planes,
! z transforms on all lines.  Real to reciprocal space is the reverse,
! only the box is kept.  The 4 transforms (psi and q_j psi) are done
! together: the x and y transforms of a plane by the same thread, and
! the z transforms of a row (fixed k2), the products with vscr and vtau
! and the z transforms back also by the same thread, so the data stays
! in cache.  One parallel region for all bands, MKL is called inside it
! (one descriptor shared by the threads, DFTI_THREAD_LIMIT = 1).
! The planes of phi are padded (stride ipl = id*n2 + NPAD) to avoid cache
! conflicts in the z transforms when id*n2 is a multiple of a large power
! of 2 (32x32 mesh: 16 KB stride, 384 planes of an 18 atom graphite cell
! thrash the cache).  vscr and vtau keep the layout of the calling program.

  use mkl_dfti

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxddim                          !<  array dimension of plane-waves
  integer, intent(in)                ::  mxdbnd                          !<  array dimension for number of bands
  integer, intent(in)                ::  mxdanl                          !<  array dimension of number of projectors
  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
  integer, intent(in)                ::  mxdscr                          !<  array dimension of vscr

  integer, intent(in)                ::  mtxd                            !<  wavefunction dimension (basis size)
  integer, intent(in)                ::  neig                            !<  number of wavefunctions
  real(REAL64), intent(in)           ::  ekpg(mxddim)                    !<  kinetic energy (hartree) of k+g-vector of row/column i
  integer, intent(in)                ::  isort(mxddim)                   !<  g-vector associated with row/column i of hamiltonian

  real(REAL64), intent(in)           ::  rkpt(3)                         !<  component in lattice coordinates of the k-point
  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space

  real(REAL64), intent(in)           ::  vscr(mxdscr)                    !<  screened potential in the fft real space mesh
  real(REAL64), intent(in)           ::  vtau(mxdscr)                    !<  d (rho eps_xc) / d tau in the fft real space mesh
  integer, intent(in)                ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential fft mesh and fft mesh size

  integer, intent(in)                ::  ng                              !<  total number of g-vectors with length less than gmax
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  i-th component (reciprocal lattice coordinates) of the n-th g-vector ordered by stars of increasing length

  integer, intent(in)                ::  nanl                            !<  number of projectors
  complex(REAL64), intent(in)        ::  anlga(mxddim,mxdanl)            !<  Kleinman-Bylander projectors
  real(REAL64), intent(in)           ::  xnlkb(mxdanl)                   !<  Kleinman-Bylander normalization
  complex(REAL64), intent(in)        ::  psi(mxddim,mxdbnd)              !<  wavevector

! input and output

  logical, intent(inout)             ::  lnewanl                         !<  indicates that anlga has been recalculated (not used in default implementation)

! output

  complex(REAL64), intent(out)       ::  hpsi(mxddim,mxdbnd)             !<  |hpsi> =  H |psi>

! local allocatable arrays

  integer,allocatable          ::  ipoint(:)
  real(REAL64),allocatable     ::  qkpg(:,:)                             !  reciprocal lattice components of k+G
  complex(REAL64),allocatable  ::  phi(:,:)                              !  FFT^-1 of psi (0) and of q_j psi (j = 1,2,3)

  integer,allocatable          ::  kplane(:)                             !  third index of the planes with coefficients
  integer,allocatable          ::  iperm(:)                              !  coefficients ordered by plane
  integer,allocatable          ::  istart(:)                             !  coefficients of plane kk start at iperm(istart(kk))

! local variables

  integer                ::  mxdfft                                      !  array dimension for fft transform
  integer                ::  mxdwrk                                      !  array dimension for fft transform workspace

  integer         ::  kd1, kd2, kd3
  integer         ::  n1, n2, n3, id
  integer         ::  ntot,it
  integer         ::  nsfft(3)
  integer         ::  nk3                                                !  number of planes with coefficients
  integer         ::  ip, jp                                             !  offsets in phi
  integer         ::  kv                                                 !  offset in vscr, vtau
  integer         ::  ipl                                                !  stride between planes of phi (id*n2 + NPAD)

  integer         ::  status, istat
  integer         ::  strides_in(2)
  real(REAL64)    ::  fac

  real(REAL64)    ::  vcell, bdot(3,3)
  complex(REAL64) ::  ph1, ph2, ph3

  type(dfti_descriptor), pointer :: planx1                               !  x transforms of the lines k2 = 0, kd2 of a plane
  type(dfti_descriptor), pointer :: planx2                               !  x transforms of the lines k2 = n2-kd2, n2-1 of a plane
  type(dfti_descriptor), pointer :: plany                                !  y transforms of a plane
  type(dfti_descriptor), pointer :: planz                                !  z transforms of a row (fixed k2)

! constants

  real(REAL64), parameter :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  complex(REAL64), parameter :: C_ZERO = cmplx(ZERO,ZERO,REAL64)
  integer, parameter      ::  ITHLIM = 27                                !  DFTI_THREAD_LIMIT of oneMKL, missing in the mkl_dfti.f90 copy

! Hard coded value, may depend on hardware!!!!

  integer, parameter      ::  NPAD = 8                                   !  padding of the planes of phi

! counters

  integer   ::   i, j, k, m, n, kk, jr, k1, k2, k3


! find n for fast fourier transform
! ni is the number of points used in direction i.

  if(ng > mxdgve) stop

  call size_fft(kmscr, nsfft, mxdfft, mxdwrk)

  if(mxdwrk > mxdscr) then
    write(6,*)
    write(6,'("   STOPPED in hk_psi_mgga_c16.  mxdwrk = ",i8,            &
           &  " is greater than mxdscr = ",2i8)') mxdwrk, mxdscr, ng

    stop

  endif

  n1 = kmscr(4)
  n2 = kmscr(5)
  n3 = kmscr(6)
  id = kmscr(7)
  ntot = id * n2 * n3

  if(ntot > mxdfft) then
    mxdfft = ntot
    write(6,*)
    write(6,*)  '   WARNING   in hk_psi_mgga_c16:   mxdwrk may be',      &
      '  incorrectly calculated ', lnewanl
    write(6,*)
  endif

  ipl = id*n2 + NPAD

  allocate(phi(ipl*n3,0:3))

  call adot_to_bdot(adot, vcell, bdot)

! fills array ipoint and the components of k+G

  allocate(ipoint(mtxd))
  allocate(qkpg(3,mtxd))

  kd1 = 0
  kd2 = 0
  kd3 = 0
  do i=1,mtxd
    it = isort(i)
    do j = 1,3
      qkpg(j,i) = rkpt(j) + kgv(j,it)
    enddo
    k1 = kgv(1,it)
    if (iabs(k1) > kd1) kd1 = iabs(k1)
    if (k1 < 0) k1 = n1 + k1
    k2 = kgv(2,it)
    if (iabs(k2) > kd2) kd2 = iabs(k2)
    if (k2 < 0) k2 = n2 + k2
    k3 = kgv(3,it)
    if (iabs(k3) > kd3) kd3 = iabs(k3)
    if (k3 < 0) k3 = n3 + k3
    ipoint(i) = k3*ipl + k2*id + k1 + 1
  enddo

! no wraparound for eigenvectors

  if(kd1 > (n1-1)/2 .or. kd2 > (n2-1)/2 .or. kd3 > (n3-1)/2) then

    write(6,'("   STOPPED in hk_psi_mgga_c16:   dimension of k ",        &
         &  "index= ",3i5," exceeds ",3i5)') kd1,kd2,kd3,                &
                     (n1-1)/2,(n2-1)/2,(n3-1)/2
    write(6,*) ' You are probably using the dual approximation'
    write(6,*) ' with a k-point far away from the Brillouin zone'

    stop

  endif

! planes with coefficients

  nk3 = 2*kd3 + 1

  allocate(kplane(nk3))
  allocate(istart(nk3+1))
  allocate(iperm(mtxd))

  call hk_psi_wf_planes(mtxd, ipoint, ipl, n3, kd3,                      &
      kplane, iperm, istart)

! prepare FFT

  fac = UM / (n1*n2*n3)

  istat = 0

  strides_in(1) = 0
  strides_in(2) = 1

  Status = DftiCreateDescriptor(planx1, DFTI_DOUBLE, DFTI_COMPLEX, 1, n1)
  Status = DftiSetValue(planx1, DFTI_NUMBER_OF_TRANSFORMS, kd2+1)
  Status = DftiSetValue(planx1, DFTI_INPUT_STRIDES, strides_in)
  Status = DftiSetValue(planx1, DFTI_INPUT_DISTANCE, id)
  Status = DftiSetValue(planx1, ITHLIM, 1)
  Status = DftiCommitDescriptor(planx1)
  istat = istat + abs(Status)

  if(kd2 > 0) then
    Status = DftiCreateDescriptor(planx2, DFTI_DOUBLE, DFTI_COMPLEX, 1, n1)
    Status = DftiSetValue(planx2, DFTI_NUMBER_OF_TRANSFORMS, kd2)
    Status = DftiSetValue(planx2, DFTI_INPUT_STRIDES, strides_in)
    Status = DftiSetValue(planx2, DFTI_INPUT_DISTANCE, id)
    Status = DftiSetValue(planx2, ITHLIM, 1)
    Status = DftiCommitDescriptor(planx2)
    istat = istat + abs(Status)
  endif

  strides_in(2) = id

  Status = DftiCreateDescriptor(plany, DFTI_DOUBLE, DFTI_COMPLEX, 1, n2)
  Status = DftiSetValue(plany, DFTI_NUMBER_OF_TRANSFORMS, n1)
  Status = DftiSetValue(plany, DFTI_INPUT_STRIDES, strides_in)
  Status = DftiSetValue(plany, DFTI_INPUT_DISTANCE, 1)
  Status = DftiSetValue(plany, ITHLIM, 1)
  Status = DftiCommitDescriptor(plany)
  istat = istat + abs(Status)

  strides_in(2) = ipl

  Status = DftiCreateDescriptor(planz, DFTI_DOUBLE, DFTI_COMPLEX, 1, n3)
  Status = DftiSetValue(planz, DFTI_NUMBER_OF_TRANSFORMS, n1)
  Status = DftiSetValue(planz, DFTI_INPUT_STRIDES, strides_in)
  Status = DftiSetValue(planz, DFTI_INPUT_DISTANCE, 1)
  Status = DftiSetValue(planz, DFTI_FORWARD_SCALE, fac)
  Status = DftiSetValue(planz, ITHLIM, 1)
  Status = DftiCommitDescriptor(planz)
  istat = istat + abs(Status)

  if(istat /= 0) then
    write(6,*)
    write(6,'("   STOPPED in hk_psi_mgga_c16:   error in the MKL FFT ", &
           &  "descriptors ",i8)') istat

    stop

  endif

! local potential, vtau term and kinetic energy

!$omp parallel default(shared)                                           &
!$omp& private(n, kk, ip, jp, kv, i, j, k, m, jr, status, ph1, ph2, ph3)

  do n=1,neig

!   zeroes the planes with coefficients, fills them with psi and
!   q_j psi, x and y transforms to real space

!$omp do schedule(static)
    do kk = 1,nk3
      ip = kplane(kk)*ipl
      do j = 0,3
        do i = ip+1,ip+id*n2
          phi(i,j) = C_ZERO
        enddo
      enddo
      do m = istart(kk),istart(kk+1)-1
        i = iperm(m)
        phi(ipoint(i),0) = psi(i,n)
        phi(ipoint(i),1) = qkpg(1,i)*psi(i,n)
        phi(ipoint(i),2) = qkpg(2,i)*psi(i,n)
        phi(ipoint(i),3) = qkpg(3,i)*psi(i,n)
      enddo
      do j = 0,3
        status = dfti_compute_backward_z(planx1, phi(ip+1,j))
        if(kd2 > 0) status = dfti_compute_backward_z(planx2, phi(ip+(n2-kd2)*id+1,j))
        status = dfti_compute_backward_z(plany, phi(ip+1,j))
      enddo
    enddo
!$omp end do

!   for each row zeroes the empty planes, z transforms to real space,
!   vscr phi_0 and chi_i = vtau sum_j bdot_ij phi_j, z transforms to
!   reciprocal space

!$omp do schedule(static)
    do jr = 1,n2
      jp = (jr-1)*id
      do j = 0,3
        do k = kd3+2,n3-kd3
          ip = jp + (k-1)*ipl
          do i = ip+1,ip+n1
            phi(i,j) = C_ZERO
          enddo
        enddo
        status = dfti_compute_backward_z(planz, phi(jp+1,j))
      enddo
      do k = 1,n3
        ip = jp + (k-1)*ipl
        kv = jp + (k-1)*id*n2
        do i = 1,n1
          phi(ip+i,0) = vscr(kv+i)*phi(ip+i,0)
          ph1 = phi(ip+i,1)
          ph2 = phi(ip+i,2)
          ph3 = phi(ip+i,3)
          phi(ip+i,1) = vtau(kv+i)*(bdot(1,1)*ph1 + bdot(1,2)*ph2 + bdot(1,3)*ph3)
          phi(ip+i,2) = vtau(kv+i)*(bdot(2,1)*ph1 + bdot(2,2)*ph2 + bdot(2,3)*ph3)
          phi(ip+i,3) = vtau(kv+i)*(bdot(3,1)*ph1 + bdot(3,2)*ph2 + bdot(3,3)*ph3)
        enddo
      enddo
      do j = 0,3
        status = dfti_compute_forward_z(planz, phi(jp+1,j))
      enddo
    enddo
!$omp end do

!   y and x transforms to reciprocal space, fills hpsi, kinetic energy

!$omp do schedule(static)
    do kk = 1,nk3
      ip = kplane(kk)*ipl
      do j = 0,3
        status = dfti_compute_forward_z(plany, phi(ip+1,j))
        status = dfti_compute_forward_z(planx1, phi(ip+1,j))
        if(kd2 > 0) status = dfti_compute_forward_z(planx2, phi(ip+(n2-kd2)*id+1,j))
      enddo
      do m = istart(kk),istart(kk+1)-1
        i = iperm(m)
        ip = ipoint(i)
        hpsi(i,n) = phi(ip,0) + ekpg(i)*psi(i,n) + (UM/2)*(               &
              qkpg(1,i)*phi(ip,1) + qkpg(2,i)*phi(ip,2) + qkpg(3,i)*phi(ip,3) )
      enddo
    enddo
!$omp end do

!   end of loop over eigenvectors

  enddo

!$omp end parallel

  Status = DftiFreeDescriptor(planx1)
  if(kd2 > 0) Status = DftiFreeDescriptor(planx2)
  Status = DftiFreeDescriptor(plany)
  Status = DftiFreeDescriptor(planz)

! non local potential

  call hk_psi_nl_c16(mtxd, neig, psi, hpsi, anlga, xnlkb, nanl, .TRUE.,  &
      mxddim,mxdbnd,mxdanl)


  deallocate(phi)
  deallocate(ipoint)
  deallocate(qkpg)
  deallocate(kplane)
  deallocate(istart)
  deallocate(iperm)

  return

end subroutine hk_psi_mgga_c16
