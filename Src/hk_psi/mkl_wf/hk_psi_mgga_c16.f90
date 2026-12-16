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
!>  is calculated as 1/2 sum_c qc_c FFT[ vtau FFT^-1[ qc_c psi ] ],
!>  with qc = L^T q, q the reciprocal lattice components of k+G and
!>  bdot = L L^T the Cholesky factorization of the reciprocal metric.
!>
!>  This is the mkl version with Goedecker's trick (1D transforms
!>  only where the wave-function is not zero or is needed), z first.
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         7 October 2026. 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine hk_psi_mgga_c16(mtxd, neig, psi, hpsi, lnewanl,               &
    ng, kgv, rkpt, adot,                                                 &
    ekpg, isort, vscr, vtau, kmscr,                                      &
    anlga, xnlkb, nanl,                                                  &
    mxddim, mxdbnd, mxdanl, mxdgve, mxdscr)

! Written 7 October 2026 from the generic hk_psi_mgga_c16 and the mkl hk_psi_c16. JLM+claude
! Goedecker's trick with MKL 1D transforms, z transforms and potentials together. 6 December 2026. JLM+claude
! Padded planes in phi (stride id*n2 + NPAD). 7 December 2026. JLM+claude
! z-first order (Goedecker's applypot, abinit fftrisc), the four transforms
!   separately with the Cholesky components of k+G. 9 December 2026. JLM+claude
! Chord copies in two contiguous pieces (ifx AVX2 vectorization bug). 10 December 2026. JLM+claude
! The four components together in each step, 3 barriers per band. 10 December 2026. JLM+claude
! Exit code in stop, message before stop. 15 December 2026. claude+JLM+Lukas Bauer

! The wave-function coefficients are in the box |k1| <= kd1, |k2| <= kd2,
! |k3| <= kd3 of the n1 x n2 x n3 mesh.  As bdot is constant, the vscr
! term and the three vtau terms (c = 1,2,3) are four independent
! components, jc = 0, 1, 2, 3.  They go together through each step of
! the z-first order of Goedecker's applypot (as abinit fftrisc), so
! there are three barriers per band:
!   a) the columns (fixed k1, k2) with coefficients, in lots of at most
!      lot consecutive k1 of the same k2 (hk_psi_zf_lots): for each lot
!      and component, coefficients into the private work array zw(lot,n3),
!      z transforms, stored in the compact array w(j1,j2,k3,jc) (box
!      2*kd1+1 x 2*kd2+1 x n3 for each component, only the chords with
!      coefficients are used);
!   b) for each plane k3 and component jc, the chords of w into the
!      private plane pf (id x n2), x transforms of the 2*kd2+1 lines of
!      the box, y transforms, product with the potential, y and x
!      transforms back, chords back into w;
!   c) for each lot, the four components of w into zw, z transforms back,
!      into hpsi.
! The full mesh is never stored: w is about a quarter of it for each
! component and pf (one plane) stays in cache.  One parallel region for
! all bands, MKL is called inside it (one descriptor shared by the
! threads, DFTI_THREAD_LIMIT = 1).  vscr and vtau keep the layout of the
! calling program.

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

  real(REAL64),allocatable     ::  qc(:,:)                               !  Cholesky components of k+G, qc = L^T q
  complex(REAL64),allocatable  ::  w(:)                                  !  compact array (j1,j2,k3,jc), z transforms of the columns
  complex(REAL64),allocatable  ::  zw(:)                                 !  work array (lot,n3) of the z transforms of a lot, private
  complex(REAL64),allocatable  ::  pf(:)                                 !  work plane (id,n2), private

  integer,allocatable          ::  j1lo(:), j1hi(:)                      !  chord (range of j1 with coefficients) of row j2 of the box
  integer,allocatable          ::  lotj1(:), lotj2(:)                    !  first j1 and row j2 of lot il
  integer,allocatable          ::  lotnl(:)                              !  number of columns of lot il
  integer,allocatable          ::  lstart(:)                             !  coefficients of lot il start at lperm(lstart(il))
  integer,allocatable          ::  lperm(:)                              !  coefficients ordered by lot
  integer,allocatable          ::  lpos(:)                               !  position of coefficient lperm(m) in zw

! local variables

  integer                ::  mxdfft                                      !  array dimension for fft transform
  integer                ::  mxdwrk                                      !  array dimension for fft transform workspace

  integer         ::  kd1, kd2, kd3
  integer         ::  n1, n2, n3, id
  integer         ::  ntot, it
  integer         ::  nsfft(3)
  integer         ::  m1, m2, mpl                                        !  box sizes, plane of w
  integer         ::  lot                                                !  columns of a lot
  integer         ::  nlot, mxdlot                                       !  number of lots, dimension
  integer         ::  nthr                                               !  number of threads
  integer         ::  nl                                                 !  columns of the current lot
  integer         ::  jw                                                 !  offset of a lot in w
  integer         ::  kw                                                 !  offset of a plane in w
  integer         ::  kv                                                 !  offset of a plane in the potentials
  integer         ::  ncw                                                !  size of one component of w

  integer         ::  status, istat
  integer         ::  strides_in(2)
  real(REAL64)    ::  fac

  real(REAL64)    ::  vcell, bdot(3,3)
  real(REAL64)    ::  cl11, cl21, cl31, cl22, cl32, cl33                 !  Cholesky factor of bdot, bdot = L L^T
  real(REAL64)    ::  q1, q2, q3                                         !  reciprocal lattice components of k+G

  type(dfti_descriptor), pointer :: planx1                               !  x transforms of the lines k2 = 0, kd2 of a plane
  type(dfti_descriptor), pointer :: planx2                               !  x transforms of the lines k2 = n2-kd2, n2-1 of a plane
  type(dfti_descriptor), pointer :: plany                                !  y transforms of a plane
  type(dfti_descriptor), pointer :: planz                                !  z transforms of a lot (lot lines, stride lot)

! constants

  real(REAL64), parameter :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  complex(REAL64), parameter :: C_ZERO = cmplx(ZERO,ZERO,REAL64)

! Hard coded value, may depend on hardware!!!!

  integer, parameter      ::  LOTMX = 8                                  !  largest number of columns of a lot

! counters

  integer   ::   i, k, l, m, n, il, jc, j1, j2, i1, i2, k1, k2, k3, kk

! external

!$ integer, external   ::  omp_get_max_threads


! find n for fast fourier transform
! ni is the number of points used in direction i.

  if(ng > mxdgve) then
    write(6,*) '   STOPPED in hk_psi_mgga_c16:  ng > mxdgve'
    stop 51
  endif

  call size_fft(kmscr, nsfft, mxdfft, mxdwrk)

  if(mxdwrk > mxdscr) then
    write(6,*)
    write(6,'("   STOPPED in hk_psi_mgga_c16.  mxdwrk = ",i8,            &
           &  " is greater than mxdscr = ",2i8)') mxdwrk, mxdscr, ng

    stop 52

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

  call adot_to_bdot(adot, vcell, bdot)

! Cholesky factor of bdot

  cl11 = sqrt(bdot(1,1))
  cl21 = bdot(2,1) / cl11
  cl31 = bdot(3,1) / cl11
  cl22 = sqrt(bdot(2,2) - cl21*cl21)
  cl32 = (bdot(3,2) - cl31*cl21) / cl22
  cl33 = sqrt(bdot(3,3) - cl31*cl31 - cl32*cl32)

! Cholesky components of k+G and size of the box of coefficients

  allocate(qc(3,mtxd))

  kd1 = 0
  kd2 = 0
  kd3 = 0
  do i = 1,mtxd
    it = isort(i)
    q1 = rkpt(1) + kgv(1,it)
    q2 = rkpt(2) + kgv(2,it)
    q3 = rkpt(3) + kgv(3,it)
    qc(1,i) = cl11*q1 + cl21*q2 + cl31*q3
    qc(2,i) =           cl22*q2 + cl32*q3
    qc(3,i) =                     cl33*q3
    k1 = kgv(1,it)
    if (iabs(k1) > kd1) kd1 = iabs(k1)
    k2 = kgv(2,it)
    if (iabs(k2) > kd2) kd2 = iabs(k2)
    k3 = kgv(3,it)
    if (iabs(k3) > kd3) kd3 = iabs(k3)
  enddo

! no wraparound for eigenvectors

  if(kd1 > (n1-1)/2 .or. kd2 > (n2-1)/2 .or. kd3 > (n3-1)/2) then

    write(6,'("   STOPPED in hk_psi_mgga_c16:   dimension of k ",        &
         &  "index= ",3i5," exceeds ",3i5)') kd1,kd2,kd3,                &
                     (n1-1)/2,(n2-1)/2,(n3-1)/2
    write(6,*) ' You are probably using the dual approximation'
    write(6,*) ' with a k-point far away from the Brillouin zone'

    stop 53

  endif

! lots of columns

  nthr = 1
!$ nthr = omp_get_max_threads()

  m1 = 2*kd1 + 1
  m2 = 2*kd2 + 1
  mpl = m1*m2
  mxdlot = mpl

  allocate(j1lo(m2), j1hi(m2))
  allocate(lotj1(mxdlot), lotj2(mxdlot), lotnl(mxdlot))
  allocate(lstart(mxdlot+1))
  allocate(lperm(mtxd), lpos(mtxd))

  lot = LOTMX
  call hk_psi_zf_lots(mtxd, isort, kgv, n3, kd1, kd2, nthr, lot,         &
      nlot, j1lo, j1hi, lotj1, lotj2, lotnl, lstart, lperm, lpos,        &
      mxddim, mxdgve, mxdlot)

  ncw = mpl*n3
  allocate(w(4*ncw))

! prepare FFT

  fac = UM / (n1*n2*n3)

  istat = 0

  strides_in(1) = 0
  strides_in(2) = 1

  Status = DftiCreateDescriptor(planx1, DFTI_DOUBLE, DFTI_COMPLEX, 1, n1)
  Status = DftiSetValue(planx1, DFTI_NUMBER_OF_TRANSFORMS, kd2+1)
  Status = DftiSetValue(planx1, DFTI_INPUT_STRIDES, strides_in)
  Status = DftiSetValue(planx1, DFTI_INPUT_DISTANCE, id)
  Status = DftiSetValue(planx1, DFTI_THREAD_LIMIT, 1)
  Status = DftiCommitDescriptor(planx1)
  istat = istat + abs(Status)

  if(kd2 > 0) then
    Status = DftiCreateDescriptor(planx2, DFTI_DOUBLE, DFTI_COMPLEX, 1, n1)
    Status = DftiSetValue(planx2, DFTI_NUMBER_OF_TRANSFORMS, kd2)
    Status = DftiSetValue(planx2, DFTI_INPUT_STRIDES, strides_in)
    Status = DftiSetValue(planx2, DFTI_INPUT_DISTANCE, id)
    Status = DftiSetValue(planx2, DFTI_THREAD_LIMIT, 1)
    Status = DftiCommitDescriptor(planx2)
    istat = istat + abs(Status)
  endif

  strides_in(2) = id

  Status = DftiCreateDescriptor(plany, DFTI_DOUBLE, DFTI_COMPLEX, 1, n2)
  Status = DftiSetValue(plany, DFTI_NUMBER_OF_TRANSFORMS, n1)
  Status = DftiSetValue(plany, DFTI_INPUT_STRIDES, strides_in)
  Status = DftiSetValue(plany, DFTI_INPUT_DISTANCE, 1)
  Status = DftiSetValue(plany, DFTI_THREAD_LIMIT, 1)
  Status = DftiCommitDescriptor(plany)
  istat = istat + abs(Status)

  strides_in(2) = lot

  Status = DftiCreateDescriptor(planz, DFTI_DOUBLE, DFTI_COMPLEX, 1, n3)
  Status = DftiSetValue(planz, DFTI_NUMBER_OF_TRANSFORMS, lot)
  Status = DftiSetValue(planz, DFTI_INPUT_STRIDES, strides_in)
  Status = DftiSetValue(planz, DFTI_INPUT_DISTANCE, 1)
  Status = DftiSetValue(planz, DFTI_FORWARD_SCALE, fac)
  Status = DftiSetValue(planz, DFTI_THREAD_LIMIT, 1)
  Status = DftiCommitDescriptor(planz)
  istat = istat + abs(Status)

  if(istat /= 0) then
    write(6,*)
    write(6,'("   STOPPED in hk_psi_mgga_c16:   error in the MKL FFT ",          &
           &  "descriptors ",i8)') istat

    stop 54

  endif

! local potential, vtau term and kinetic energy

!$omp parallel default(shared)                                           &
!$omp& private(n, jc, il, nl, jw, kw, kv, i, k, l, m, j1, j2, i1, i2,     &
!$omp&         kk, status, zw, pf)

  allocate(zw(lot*n3))
  allocate(pf(id*n2))

  do n = 1,neig

!   jc = 0: vscr psi,  jc = 1,2,3: 1/2 qc_jc FFT[ vtau FFT^-1[ qc_jc psi ] ]

!   a) z transforms of the columns, lot by lot, into w

!$omp do schedule(dynamic)
    do il = 1,nlot
      nl = lotnl(il)
      do jc = 0,3
        jw = jc*ncw + lotj1(il) - 1 + (lotj2(il)-1)*m1
        do i = 1,lot*n3
          zw(i) = C_ZERO
        enddo
        if(jc == 0) then
          do m = lstart(il),lstart(il+1)-1
            zw(lpos(m)) = psi(lperm(m),n)
          enddo
        else
          do m = lstart(il),lstart(il+1)-1
            i = lperm(m)
            zw(lpos(m)) = qc(jc,i)*psi(i,n)
          enddo
        endif
        status = dfti_compute_backward_z(planz, zw)
        do k = 1,n3
          kw = jw + (k-1)*mpl
          do l = 1,nl
            w(kw+l) = zw(l + (k-1)*lot)
          enddo
        enddo
      enddo
    enddo
!$omp end do

!   b) for each plane and component, x and y transforms to real space,
!   product with the potential, y and x transforms to reciprocal space

!$omp do schedule(static)
    do kk = 1,4*n3
      k = (kk-1)/4 + 1
      jc = kk - 4*k + 3
      kw = jc*ncw + (k-1)*mpl
      do i = 1,id*n2
        pf(i) = C_ZERO
      enddo
      do j2 = 1,m2
        i2 = j2 - kd2 - 1
        if(i2 < 0) i2 = i2 + n2
!       chord in two contiguous pieces, k1 < 0 at the end of the line of pf
        i1 = i2*id + n1 - kd1
        do j1 = j1lo(j2),min(j1hi(j2),kd1)
          pf(i1 + j1) = w(kw + (j2-1)*m1 + j1)
        enddo
        i1 = i2*id - kd1
        do j1 = max(j1lo(j2),kd1+1),j1hi(j2)
          pf(i1 + j1) = w(kw + (j2-1)*m1 + j1)
        enddo
      enddo
      status = dfti_compute_backward_z(planx1, pf(1))
      if(kd2 > 0) status = dfti_compute_backward_z(planx2, pf((n2-kd2)*id+1))
      status = dfti_compute_backward_z(plany, pf(1))
      kv = (k-1)*id*n2


      if(jc == 0) then
        do i = 1,id*n2
          pf(i) = vscr(kv+i)*pf(i)
        enddo
      else
        do i = 1,id*n2
          pf(i) = vtau(kv+i)*pf(i)
        enddo
      endif


      status = dfti_compute_forward_z(plany, pf(1))
      status = dfti_compute_forward_z(planx1, pf(1))
      if(kd2 > 0) status = dfti_compute_forward_z(planx2, pf((n2-kd2)*id+1))
      do j2 = 1,m2
        i2 = j2 - kd2 - 1
        if(i2 < 0) i2 = i2 + n2
        i1 = i2*id + n1 - kd1
        do j1 = j1lo(j2),min(j1hi(j2),kd1)
          w(kw + (j2-1)*m1 + j1) = pf(i1 + j1)
        enddo
        i1 = i2*id - kd1
        do j1 = max(j1lo(j2),kd1+1),j1hi(j2)
          w(kw + (j2-1)*m1 + j1) = pf(i1 + j1)
        enddo
      enddo
    enddo
!$omp end do

!   c) z transforms back, lot by lot, into hpsi

!$omp do schedule(dynamic)
    do il = 1,nlot
      nl = lotnl(il)
      do jc = 0,3
        jw = jc*ncw + lotj1(il) - 1 + (lotj2(il)-1)*m1
        if(nl < lot) then
          do i = 1,lot*n3
            zw(i) = C_ZERO
          enddo
        endif
        do k = 1,n3
          kw = jw + (k-1)*mpl
          do l = 1,nl
            zw(l + (k-1)*lot) = w(kw+l)
          enddo
        enddo
        status = dfti_compute_forward_z(planz, zw)
        if(jc == 0) then
          do m = lstart(il),lstart(il+1)-1
            i = lperm(m)
            hpsi(i,n) = zw(lpos(m)) + ekpg(i)*psi(i,n)
          enddo
        else
          do m = lstart(il),lstart(il+1)-1
            i = lperm(m)
            hpsi(i,n) = hpsi(i,n) + (UM/2)*qc(jc,i)*zw(lpos(m))
          enddo
        endif
      enddo
    enddo
!$omp end do

!   end of loop over eigenvectors

  enddo

  deallocate(zw)
  deallocate(pf)

!$omp end parallel

  Status = DftiFreeDescriptor(planx1)
  if(kd2 > 0) Status = DftiFreeDescriptor(planx2)
  Status = DftiFreeDescriptor(plany)
  Status = DftiFreeDescriptor(planz)

! non local potential

  call hk_psi_nl_c16(mtxd, neig, psi, hpsi, anlga, xnlkb, nanl, .TRUE.,  &
      mxddim, mxdbnd, mxdanl)


  deallocate(w)
  deallocate(qc)
  deallocate(j1lo, j1hi)
  deallocate(lotj1, lotj2, lotnl)
  deallocate(lstart)
  deallocate(lperm, lpos)

  return

end subroutine hk_psi_mgga_c16
