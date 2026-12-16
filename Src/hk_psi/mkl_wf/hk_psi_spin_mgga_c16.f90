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
!>  of a meta-GGA times neig spin-wavevectors.
!>
!>    H = -1/2 nabla^2 + V_NL + V(r) - 1/2 nabla . T(r) nabla
!>
!>  where V and T are 2x2 matrices in spin space with components
!>  (1, sigma_z, sigma_x, sigma_y) given by vscr_sp and vtau_sp,
!>  vtau = d (rho eps_xc) / d tau.  For nsp = 2, vtau_sp(:,1) =
!>  (vtau_up + vtau_dn)/2 and vtau_sp(:,2) = (vtau_up - vtau_dn)/2.
!>  The vtau term is calculated as 1/2 sum_c qc_c FFT[ T FFT^-1[ qc_c psi ] ],
!>  with qc = L^T q, q the reciprocal lattice components of k+G and
!>  bdot = L L^T the Cholesky factorization of the reciprocal metric.
!>
!>  This is the mkl spin version with Goedecker's trick (1D transforms
!>  only where the wave-function is not zero or is needed), z first.
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         7 October 2026. 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine hk_psi_spin_mgga_c16(mtxd, neig, psi_sp, hpsi_sp, lnewanl,    &
    ng, kgv, rkpt, adot,                                                 &
    ekpg, isort, vscr_sp, vtau_sp, kmscr, nsp,                           &
    anlsp, xnlkbsp, nanlsp,                                              &
    mxddim, mxdbnd, mxdasp, mxdgve, mxdscr, mxdnsp)

! Written 7 October 2026 from the generic hk_psi_spin_mgga_c16 and the mkl hk_psi_spin_c16. JLM+claude
! Goedecker's trick with MKL 1D transforms, z transforms and potentials together. 6 December 2026. JLM+claude
! Padded planes in phi_p, phi_m (stride id*n2 + NPAD). 7 December 2026. JLM+claude
! z-first order, the four transforms separately with the Cholesky components
!   of k+G, spin components separately for nsp = 1, 2. 9 December 2026. JLM+claude
! Chord copies in two contiguous pieces (ifx AVX2 vectorization bug). 10 December 2026. JLM+claude
! The four components and both spins together in each step, 3 barriers
!   per band. 10 December 2026. JLM+claude
! Exit code in stop, message before stop. 15 December 2026. claude+JLM+Lukas Bauer

! The wave-function coefficients are in the box |k1| <= kd1, |k2| <= kd2,
! |k3| <= kd3 of the n1 x n2 x n3 mesh.  As bdot is constant, the V term
! and the three T terms (jc = 0, 1, 2, 3) are independent.  Each of them
! and each spin component has its compact array w (eight in all), and
! they go together through each step of the z-first order of Goedecker's
! applypot (as abinit fftrisc, as in hk_psi_c16), so there are three
! barriers per band:
!   a) the columns (fixed k1, k2) with coefficients, in lots of at most
!      lot consecutive k1 of the same k2 (hk_psi_zf_lots): for each lot,
!      term and spin, coefficients into the private work array
!      zw(lot,n3), z transforms, stored in the compact array w(j1,j2,k3)
!      of the term and spin (box 2*kd1+1 x 2*kd2+1 x n3, only the chords
!      with coefficients are used);
!   b) for each plane k3, term and pass, the chords of w into the private
!      plane pf (id x n2), x transforms of the 2*kd2+1 lines of the box,
!      y transforms, product with the potential (hk_psi_zf_spin_v), y and
!      x transforms back, chords back into w;
!   c) for each lot, the eight w into zw, z transforms back, into hpsi_sp.
! For nsp = 1, 2 the potential is diagonal in spin, and the two spin
! components are separate passes in b) (one pf).  For nsp = 4 the 2x2
! potential mixes them at each point, and both are in the same pass (two
! pf).  One parallel region for all bands, MKL is called inside it (one
! descriptor shared by the threads, DFTI_THREAD_LIMIT = 1).

  use mkl_dfti

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxddim                          !<  array dimension of plane-waves
  integer, intent(in)                ::  mxdbnd                          !<  array dimension for number of bands
  integer, intent(in)                ::  mxdasp                          !<  array dimension of number of projectors
  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
  integer, intent(in)                ::  mxdscr                          !<  array dimension of vscr_sp
  integer, intent(in)                ::  mxdnsp                          !<  array dimension for number of spin components (1,2,4)

  integer, intent(in)                ::  mtxd                            !<  wavefunction dimension (basis size, does not include spin)
  integer, intent(in)                ::  neig                            !<  number of wavefunctions
  real(REAL64), intent(in)           ::  ekpg(mxddim)                    !<  kinetic energy (hartree) of k+g-vector of row/column i
  integer, intent(in)                ::  isort(mxddim)                   !<  g-vector associated with row/column i of hamiltonian

  real(REAL64), intent(in)           ::  rkpt(3)                         !<  component in lattice coordinates of the k-point
  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space

  real(REAL64), intent(in)           ::  vscr_sp(mxdscr,mxdnsp)          !<  screened potential in the fft real space mesh (1, sigma_z, sigma_x, sigma_y)
  real(REAL64), intent(in)           ::  vtau_sp(mxdscr,mxdnsp)          !<  d (rho eps_xc) / d tau in the fft real space mesh (1, sigma_z, sigma_x, sigma_y)
  integer, intent(in)                ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential fft mesh and fft mesh size
  integer, intent(in)                ::  nsp                             !<  number of spin components of the potentials (1,2,4)

  integer, intent(in)                ::  ng                              !<  total number of g-vectors with length less than gmax
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  i-th component (reciprocal lattice coordinates) of the n-th g-vector ordered by stars of increasing length

  integer, intent(in)                ::  nanlsp                          !<  number of projectors
  complex(REAL64), intent(in)        ::  anlsp(2*mxddim,mxdasp)          !<  Kleinman-Bylander projectors
  real(REAL64), intent(in)           ::  xnlkbsp(mxdasp)                 !<  Kleinman-Bylander normalization
  complex(REAL64), intent(in)        ::  psi_sp(2*mxddim,mxdbnd)         !<  wavevector

! input and output

  logical, intent(inout)             ::  lnewanl                         !<  indicates that anlsp has been recalculated (not used in default implementation)

! output

  complex(REAL64), intent(out)       ::  hpsi_sp(2*mxddim,mxdbnd)        !<  |hpsi_sp> =  H |psi_sp>

! local allocatable arrays

  real(REAL64),allocatable     ::  qc(:,:)                               !  Cholesky components of k+G, qc = L^T q
  complex(REAL64),allocatable  ::  w(:)                                  !  compact arrays (j1,j2,k3) of the 4 terms and 2 spins, z transforms of the columns
  complex(REAL64),allocatable  ::  zw(:)                                 !  work array (lot,n3) of the z transforms of a lot, private
  complex(REAL64),allocatable  ::  pf(:)                                 !  work planes (id*n2,nw), private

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
  integer         ::  nw                                                 !  spin components in a pass (2 for nsp = 4, 1 otherwise)
  integer         ::  is                                                 !  first spin component of the pass
  integer         ::  isp                                                !  spin component (1 up, 2 down)
  integer         ::  ncw                                                !  size of one compact array
  integer         ::  npass                                              !  passes of a plane in b), 4*(3-nw)
  integer         ::  kp                                                 !  offset of a spin component in pf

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

  integer   ::   i, k, l, m, n, il, ic, jc, j1, j2, i1, i2, k1, k2, k3, kk

! external

!$ integer, external   ::  omp_get_max_threads


! paranoid checks

  if(ng > mxdgve) then
    write(6,*) '   STOPPED in hk_psi_spin_mgga_c16:  ng > mxdgve'
    stop 61
  endif

  if(nsp > mxdnsp) then
    write(6,*)
    write(6,'("   STOPPED in hk_psi_spin_mgga_c16.  nsp = ",i8,          &
           &  " is greater than mxdnsp = ",i8)') nsp, mxdnsp

    stop 62

  endif

  if(nsp /=1 .and. nsp /=2 .and. nsp /= 4) then
    write(6,*)
    write(6,'("   STOPPED in hk_psi_spin_mgga_c16.  nsp = ",i8,          &
           &  " is an incorrect value, should be 1,2,4")') nsp

    stop 63

  endif

! find n for fast fourier transform
! ni is the number of points used in direction i.

  call size_fft(kmscr, nsfft, mxdfft, mxdwrk)

  if(mxdwrk > mxdscr) then
    write(6,*)
    write(6,'("   STOPPED in hk_psi_spin_mgga_c16.  mxdwrk = ",i8,       &
           &  " is greater than mxdscr = ",2i8)') mxdwrk, mxdscr, ng

    stop 64

  endif

  n1 = kmscr(4)
  n2 = kmscr(5)
  n3 = kmscr(6)
  id = kmscr(7)
  ntot = id * n2 * n3

  if(ntot > mxdfft) then
    mxdfft = ntot
    write(6,*)
    write(6,*)  '   WARNING   in hk_psi_spin_mgga_c16:   mxdwrk may be', &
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

  allocate(qc(3,mtxd))

! Cholesky components of k+G and size of the box of coefficients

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

    write(6,'("   STOPPED in hk_psi_spin_mgga_c16:   dimension of k ",   &
         &  "index= ",3i5," exceeds ",3i5)') kd1,kd2,kd3,                &
                     (n1-1)/2,(n2-1)/2,(n3-1)/2
    write(6,*) ' You are probably using the dual approximation'
    write(6,*) ' with a k-point far away from the Brillouin zone'

    stop 65

  endif

! spin components in a pass

  nw = 1
  if(nsp == 4) nw = 2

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
  npass = 4*(3-nw)
  allocate(w(8*ncw))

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
    write(6,'("   STOPPED in hk_psi_spin_mgga_c16:   error in the MKL FFT ", &
           &  "descriptors ",i8)') istat

    stop 66

  endif

! local potential, vtau term and kinetic energy

!$omp parallel default(shared)                                           &
!$omp& private(n, jc, is, ic, isp, il, nl, jw, kw, kv, kp, kk,           &
!$omp&         i, k, l, m, j1, j2, i1, i2, status, zw, pf)

  allocate(zw(lot*n3))
  allocate(pf(id*n2*nw))

  do n = 1,neig

!   jc = 0: V psi,  jc = 1,2,3: 1/2 qc_jc FFT[ T FFT^-1[ qc_jc psi ] ]
!   term jc and spin isp in the compact array at offset (2*jc+isp-1)*ncw of w

!   a) z transforms of the columns, lot by lot, into w

!$omp do schedule(dynamic)
    do il = 1,nlot
      nl = lotnl(il)
      do jc = 0,3
        do isp = 1,2
          jw = (2*jc+isp-1)*ncw + lotj1(il) - 1 + (lotj2(il)-1)*m1
          do i = 1,lot*n3
            zw(i) = C_ZERO
          enddo
          if(jc == 0) then
            do m = lstart(il),lstart(il+1)-1
              zw(lpos(m)) = psi_sp(2*lperm(m)-2+isp,n)
            enddo
          else
            do m = lstart(il),lstart(il+1)-1
              i = lperm(m)
              zw(lpos(m)) = qc(jc,i)*psi_sp(2*i-2+isp,n)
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
    enddo
!$omp end do

!   b) for each plane, term and pass (nsp = 1, 2: the two spin components
!   separately, is = 1, 2; nsp = 4: both together, is = 1), x and y
!   transforms to real space, product with the potential, y and x
!   transforms to reciprocal space

!$omp do schedule(static)
    do kk = 1,npass*n3
      k = (kk-1)/npass + 1
      jc = (kk - 1 - (k-1)*npass) / (3-nw)
      is = kk - (k-1)*npass - jc*(3-nw)
      do ic = 1,nw
        kw = (2*jc+is+ic-2)*ncw + (k-1)*mpl
        kp = (ic-1)*id*n2
        do i = kp+1,kp+id*n2
          pf(i) = C_ZERO
        enddo
        do j2 = 1,m2
          i2 = j2 - kd2 - 1
          if(i2 < 0) i2 = i2 + n2
!         chord in two contiguous pieces, k1 < 0 at the end of the line of pf
          i1 = kp + i2*id + n1 - kd1
          do j1 = j1lo(j2),min(j1hi(j2),kd1)
            pf(i1 + j1) = w(kw + (j2-1)*m1 + j1)
          enddo
          i1 = kp + i2*id - kd1
          do j1 = max(j1lo(j2),kd1+1),j1hi(j2)
            pf(i1 + j1) = w(kw + (j2-1)*m1 + j1)
          enddo
        enddo

        status = dfti_compute_backward_z(planx1, pf(kp+1))
        if(kd2 > 0) status = dfti_compute_backward_z(planx2, pf(kp+(n2-kd2)*id+1))
        status = dfti_compute_backward_z(plany, pf(kp+1))

      enddo


      kv = (k-1)*id*n2
      if(jc == 0) then
        call hk_psi_zf_spin_v(nsp, is, id*n2, pf, kv, vscr_sp,           &
            mxdscr, mxdnsp)
      else
        call hk_psi_zf_spin_v(nsp, is, id*n2, pf, kv, vtau_sp,           &
            mxdscr, mxdnsp)
      endif


      do ic = 1,nw
        kw = (2*jc+is+ic-2)*ncw + (k-1)*mpl
        kp = (ic-1)*id*n2

        status = dfti_compute_forward_z(plany, pf(kp+1))
        status = dfti_compute_forward_z(planx1, pf(kp+1))
        if(kd2 > 0) status = dfti_compute_forward_z(planx2, pf(kp+(n2-kd2)*id+1))

        do j2 = 1,m2
          i2 = j2 - kd2 - 1
          if(i2 < 0) i2 = i2 + n2
          i1 = kp + i2*id + n1 - kd1
          do j1 = j1lo(j2),min(j1hi(j2),kd1)
            w(kw + (j2-1)*m1 + j1) = pf(i1 + j1)
          enddo
          i1 = kp + i2*id - kd1
          do j1 = max(j1lo(j2),kd1+1),j1hi(j2)
            w(kw + (j2-1)*m1 + j1) = pf(i1 + j1)
          enddo
        enddo
      enddo
    enddo
!$omp end do

!   c) z transforms back, lot by lot, into hpsi_sp

!$omp do schedule(dynamic)
    do il = 1,nlot
      nl = lotnl(il)
      do jc = 0,3
        do isp = 1,2
          jw = (2*jc+isp-1)*ncw + lotj1(il) - 1 + (lotj2(il)-1)*m1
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
              hpsi_sp(2*i-2+isp,n) = zw(lpos(m)) + ekpg(i)*psi_sp(2*i-2+isp,n)
            enddo
          else
            do m = lstart(il),lstart(il+1)-1
              i = lperm(m)
              hpsi_sp(2*i-2+isp,n) = hpsi_sp(2*i-2+isp,n) + (UM/2)*qc(jc,i)*zw(lpos(m))
            enddo
          endif
        enddo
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

  call hk_psi_nl_c16(2*mtxd, neig, psi_sp, hpsi_sp, anlsp, xnlkbsp, nanlsp, .TRUE.,  &
      2*mxddim, mxdbnd, mxdasp)


  deallocate(w)
  deallocate(qc)
  deallocate(j1lo, j1hi)
  deallocate(lotj1, lotj2, lotnl)
  deallocate(lstart)
  deallocate(lperm, lpos)

  return

end subroutine hk_psi_spin_mgga_c16
