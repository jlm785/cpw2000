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

!>  Sets up the special representation of the
!>  non local part of the hamiltonian for a given k-point
!>  Kleinman and Bylander pseudo-potential
!>  and its first and second derivatives with respect to k-point coordinates.
!>
!>  \author       Jose Luis Martins
!>  \version      5.1.3
!>  \date         19 June 2012, 20 December 2026.
!>  \copyright    GNU Public License v2

subroutine proj_nl_kb_der_c16(rkpt, mtxd, isort, nanl, nder,             &
    ng, kgv,                                                             &
    nqnl, delqnl, vkb, nkb,                                              &
    ntype, natom, rat, adot,                                             &
    anlga, xnlkb, danlgadrk, d2anlgadrk2,                                &
    mxdtyp, mxdatm, mxdlqp, mxddim, mxdanl, mxdgve)

! written f90/complex  19 June 2012
! Modified 7 January 2014, style. JLM
! modified, dimensions vkb, real rylm, March 31, 2014. jlm
! Adapted Summer 2015. vkb normalization. JLM
! Modified documentation, January 2020. JLM
! openmp version 19 January 2020. JLM
! LMAX,lmx, 7 December 2021. JLM
! 5 point interpolation of the tables (table_interp_5). 8 December 2026. JLM+claude
! parallel and do in separate directives, with "parallel do default(private)" flang-new 18
!   only makes the loop indices private. 14 December 2026. JLM+claude
! Exit code in stop, message before stop. 15 December 2026. claude+JLM+Lukas Bauer
! Projector channels 0:2*LMAX+1, channel l+LMAX+1 is the second projector of l. 20 December 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)
  integer, parameter          :: LMAX = 3                                !   hard coded max ang. mom.

! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of number of atoms of a given type
  integer, intent(in)                ::  mxddim                          !<  array dimension of plane-waves
  integer, intent(in)                ::  mxdlqp                          !<  array dimension for local potential
  integer, intent(in)                ::  mxdanl                          !<  array dimension of number of projectors
  integer, intent(in)                ::  mxdgve                          !<  array dimension of G-space vectors

  real(REAL64), intent(in)           ::  rkpt(3)                         !<  k-point reciprocal lattice coordinates
  integer, intent(in)                ::  mtxd                            !<  wavefunction dimension
  integer, intent(in)                ::  isort(mxddim)                   !<  G-vector corresponding to coefficient i of wavefunction

  integer, intent(in)                ::  nder                            !<  Indicates order of derivatives to be calculated, nder = 0,1,2

  integer, intent(in)                ::  ng                              !<  size of g-space
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  G-vectors in reciprocal lattice coordinates
  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  lattice coordinates of atom j of type i
  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in real space
  integer, intent(in)                ::  nqnl(mxdtyp)                    !<  number of points for pseudo interpolation for atom k
  real(REAL64), intent(in)           ::  delqnl(mxdtyp)                  !<  step used in the pseudo interpolation for atom k
  real(REAL64), intent(in)           ::  vkb(-2:mxdlqp,0:2*LMAX+1,-1:1,mxdtyp)  !<  (1/q**l) * KB nonlocal pseudo. for atom k, ang. mom. l. NOT normalized to vcell, hartree
  integer, intent(in)                ::  nkb(0:2*LMAX+1,-1:1,mxdtyp)     !<  KB pseudo.  normalization for atom k, ang. mom. l

! output

  integer, intent(out)               ::  nanl                            !<  half of number of projectors without spin
  complex(REAL64), intent(out)       ::  anlga(mxddim,mxdanl)            !<  KB projectors without spin-orbit
  real(REAL64), intent(out)          ::  xnlkb(mxdanl)                   !<  KB normalization without spin-orbit
  complex(REAL64), intent(out)       ::  danlgadrk(mxddim,mxdanl,3)      !<  d anlga / d rkpt
  complex(REAL64), intent(out)       ::  d2anlgadrk2(mxddim,mxdanl,3,3)  !<  d^2 anlga / d rkpt^2

! allocatable local variables

  complex(REAL64), allocatable       ::  st(:,:)
  complex(REAL64), allocatable       ::  vqil(:,:)
  complex(REAL64), allocatable       ::  dvqildq(:,:)
  complex(REAL64), allocatable       ::  d2vqildq2(:,:)

  integer, allocatable               ::  k_ind(:)
  integer, allocatable               ::  kk_ind(:)
  integer, allocatable               ::  l_ind(:)
  integer, allocatable               ::  ich_ind(:)
  integer, allocatable               ::  m_ind(:)

! local variables

  real(REAL64)    ::  avec(3,3), bvec(3,3)
  real(REAL64)    ::  vcell, bdot(3,3),fac
  real(REAL64)    ::  qi,qk(3), qcar(3), fi, xni, xi, vq0
  real(REAL64)    ::  f5(-2:2)                                           !  values of the table around the nearest point
  real(REAL64)    ::  dfdx5, d2fdx5                                      !  derivatives of the interpolation with respect to xi

  real(REAL64)    ::  rylm(0:LMAX,-LMAX:LMAX)                            !   r**l sqrt(4 pi / 2l+1) "Y_lm(l,m)+-Y_lm(l,-m)"
  real(REAL64)    ::  drylmdqc(3,0:LMAX,-LMAX:LMAX)                      !   d rylm / d r
  real(REAL64)    ::  d2rylmdqc2(3,3,0:LMAX,-LMAX:LMAX)                  !   d^2 rylm / d rc^2

  complex(REAL64) ::  zylm(0:LMAX,-LMAX:LMAX)                            !   unused
  complex(REAL64) ::  dzylmdqc(3,0:LMAX,-LMAX:LMAX)                      !   unused
  complex(REAL64) ::  d2zylmdqc2(3,3,0:LMAX,-LMAX:LMAX)                  !   unused

  real(REAL64)    ::  dqidrk(3)
  real(REAL64)    ::  d2qidrk2(3,3)
  real(REAL64)    ::  drylmdrk(3,0:LMAX,-LMAX:LMAX)
  real(REAL64)    ::  d2rylmdrk2(3,3,0:LMAX,-LMAX:LMAX)
  real(REAL64)    ::  dvq0dqi, d2vq0dqi2

  integer         ::  lmx, ifail
  logical         ::  lqi

  integer         ::  ich

! constants

  real(REAL64), parameter    :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  complex(REAL64), parameter :: C_I = cmplx(ZERO,UM,REAL64)
  complex(REAL64), parameter :: C_ZERO = cmplx(ZERO,ZERO,REAL64)
  real(REAL64), parameter    :: PI = 3.14159265358979323846_REAL64
  real(REAL64), parameter    :: EPS = 1.0E-8_REAL64

! counters

  integer         ::  ind
  integer         ::  j, k, kk, ik, l, n, m
  integer         ::  i, ni, j5


! paranoid check, stops complaint about unused ng...

  if(ng > mxdgve) then
    write(6,*) '   STOPPED in proj_nl_kb_der_c16:  ng > mxdgve'
    stop 47
  endif

  if(nder < 0 .OR. nder > 2) then
    write(6,'("  proj_nl_kb_der_c16:    cannot calculate",               &
           &  " derivatives up to ",i4)')  nder

    stop 48

  endif


  allocate(st(mxdatm,mxdtyp))
  allocate(vqil(0:2*LMAX+1,mxdtyp))
  allocate(dvqildq(0:2*LMAX+1,mxdtyp))
  allocate(d2vqildq2(0:2*LMAX+1,mxdtyp))

  allocate(k_ind(nanl), kk_ind(nanl), l_ind(nanl), m_ind(nanl))
  allocate(ich_ind(nanl))

! cell stuff

  call adot_to_avec(adot, avec, bvec)
  call adot_to_bdot(adot, vcell, bdot)
  fac = UM / sqrt(vcell)

! checks dimensions and maximum angular momentum

  ind = 0
  lmx = 0
  do k=1,ntype
    do ich = 0,2*LMAX+1
      l = mod(ich,LMAX+1)
      if(nkb(ich,0,k) /= 0) then
        ind = ind + (2*l+1)*natom(k)
        lmx = max(lmx,l)
      endif
    enddo
  enddo

  nanl = ind
  if(nanl > mxdanl) then
    write(6,'("  proj_nl_kb:    increase mxdanl from ",i8,               &
           &  " to ",2i8)')  mxdanl, nanl, ng

    stop 49

  endif

  if(lmx > LMAX) then
    write(6,'("  proj_nl_kb:    lmx = ",i8,                             &
           &  " > ",i3," (max allowed in code)")')  lmx, LMAX

    stop 50

  endif

! fills indexation array

  ind = 0
  do k = 1,ntype
    do ich = 0,2*LMAX+1
      l = mod(ich,LMAX+1)
      if(nkb(ich,0,k) /= 0) then

        do m = -l,l
          do kk = 1,natom(k)
            ind = ind + 1
            k_ind(ind) = k
            kk_ind(ind) = kk
            l_ind(ind) = l
            m_ind(ind) = m
            ich_ind(ind) = ich
          enddo
        enddo

      endif
    enddo    !  ich=0,2*LMAX+1
  enddo      !  k=1,ntype


!      starts loop over g-vectors

!$omp  parallel default(private)                                         &
!$omp& shared(kgv, bvec, bdot, ntype, natom, mtxd, rkpt, isort, rat)     &
!$omp& shared(nder, lmx, delqnl, nqnl, vkb, nkb, fac)                    &
!$omp& shared(nanl, anlga, danlgadrk, d2anlgadrk2)                       &
!$omp& shared(k_ind, kk_ind, l_ind, m_ind, ich_ind)
!$omp  do
  do i = 1,mtxd

    qk(1) = rkpt(1) + UM*(kgv(1,isort(i)))
    qk(2) = rkpt(2) + UM*(kgv(2,isort(i)))
    qk(3) = rkpt(3) + UM*(kgv(3,isort(i)))
    qcar(1) = bvec(1,1)*qk(1)+bvec(1,2)*qk(2)+bvec(1,3)*qk(3)
    qcar(2) = bvec(2,1)*qk(1)+bvec(2,2)*qk(2)+bvec(2,3)*qk(3)
    qcar(3) = bvec(3,1)*qk(1)+bvec(3,2)*qk(2)+bvec(3,3)*qk(3)
    qi = qcar(1)*qcar(1) + qcar(2)*qcar(2) + qcar(3)*qcar(3)
    qi = sqrt(qi)

    if(nder > 0) then
      if(qi > EPS) then

        lqi = .TRUE.

        do n=1,3
          dqidrk(n) = ( bdot(n,1)*qk(1) + bdot(n,2)*qk(2) +              &
                        bdot(n,3)*qk(3) ) / qi
        enddo

        do n=1,3
        do m=1,3
          d2qidrk2(n,m) = bdot(n,m) / qi - dqidrk(n)*dqidrk(m) / qi
        enddo
        enddo

      else

        lqi = .FALSE.

!       these quantities are ill defined for q -> 0

        dqidrk(1) = ZERO
        dqidrk(2) = ZERO
        dqidrk(3) = ZERO
        do n=1,3
        do m=1,3
          d2qidrk2(n,m) = ZERO
        enddo
        enddo

      endif
    endif

!   angular functions

    call ylm_rc(qcar, rylm, drylmdqc, d2rylmdqc2, .FALSE.,               &
        zylm, dzylmdqc, d2zylmdqc2, lmx, nder, ifail)

!   convert to lattice coordinates

    if(nder > 0) then
      do l = 0,lmx
      do m =-l,l
        do n = 1,3
          drylmdrk(n,l,m) = ZERO
          do k = 1,3
            drylmdrk(n,l,m) = drylmdrk(n,l,m) + drylmdqc(k,l,m) * bvec(k,n)
          enddo
        enddo
      enddo
      enddo
    endif

    if(nder > 1) then
      do l = 0,lmx
      do m =-l,l
        do n = 1,3
        do j = 1,3
          d2rylmdrk2(j,n,l,m) = ZERO
          do k=1,3
          do ik=1,3
            d2rylmdrk2(j,n,l,m) = d2rylmdrk2(j,n,l,m) +                   &
                  bvec(ik,j)*d2rylmdqc2(ik,k,l,m) * bvec(k,n)
          enddo
          enddo
        enddo
        enddo
      enddo
      enddo
    endif

!   structure phase factor

    do k = 1,ntype
      do kk = 1,natom(k)
        fi = kgv(1,isort(i))*rat(1,kk,k) +                               &
             kgv(2,isort(i))*rat(2,kk,k) +                               &
             kgv(3,isort(i))*rat(3,kk,k)
        fi = -2*PI*fi
        st(kk,k) = cmplx(cos(fi),sin(fi),REAL64)
      enddo
    enddo

!   i**l * v(q)

    do k = 1,ntype
      do ich = 0,2*LMAX+1
        l = mod(ich,LMAX+1)
        vqil(ich,k) = C_ZERO
        dvqildq(ich,k) = C_ZERO
        d2vqildq2(ich,k) = C_ZERO
        if(nkb(ich,0,k) == 0) cycle

        xni = qi/delqnl(k)
        ni  = nint(xni)
        if(ni < 0) ni = 0

        vq0 = ZERO
        dvq0dqi = ZERO
        d2vq0dqi2 = ZERO

        if(ni < nqnl(k)-2) then

          xi  = xni - UM*ni
          do j5 = -2,2
            f5(j5) = vkb(abs(ni+j5),ich,0,k)
          enddo
          call table_interp_5(f5, xi, vq0, dfdx5, d2fdx5)
          vq0 = fac * vq0

          if(nder > 0) then
            dvq0dqi = dfdx5 / delqnl(k)
            dvq0dqi = fac * dvq0dqi
          endif

          if(nder > 1) then
            d2vq0dqi2 = d2fdx5 / (delqnl(k)*delqnl(k))
            d2vq0dqi2 = fac * d2vq0dqi2
          endif

        endif

        vqil(ich,k) = vq0*C_I**l
        dvqildq(ich,k) = dvq0dqi*C_I**l
        d2vqildq2(ich,k) = d2vq0dqi2*C_I**l

      enddo

    enddo

!   starts loop over second index

    do ind = 1,nanl

      kk = kk_ind(ind)
      k = k_ind(ind)
      l = l_ind(ind)
      m = m_ind(ind)
      ich = ich_ind(ind)

      anlga(i,ind) = st(kk,k)*rylm(l,m)*vqil(ich,k)

      if(nder > 0) then
        do n = 1,3
          danlgadrk(i,ind,n) = st(kk,k)*                                 &
             ( drylmdrk(n,l,m)*vqil(ich,k)                               &
               + rylm(l,m)*dvqildq(ich,k)*dqidrk(n) )
        enddo
      endif

      if(nder > 1) then

!       second derivative of the projector. d2qidrk2 -> 1/q,
!       for small q, d2qidrk2 -> 1/q, dqidrk undefined, rylm -> q**l

        if(lqi) then                                                     !      if(qi > EPS). avoids float imprecision
          do n=1,3
          do j=1,3
            d2anlgadrk2(i,ind,j,n) = st(kk,k)*                           &
              (  d2rylmdrk2(j,n,l,m)*vqil(ich,k)                         &
               + drylmdrk(n,l,m)*dvqildq(ich,k)*dqidrk(j)                &
               + drylmdrk(j,l,m)*dvqildq(ich,k)*dqidrk(n)                &
               + rylm(l,m)*d2vqildq2(ich,k)*dqidrk(n)*dqidrk(j)          &
               + rylm(l,m)*dvqildq(ich,k)*d2qidrk2(j,n)   )
          enddo
          enddo
        else
          do n=1,3
          do j=1,3
            d2anlgadrk2(i,ind,j,n) = st(kk,k)*                           &
                ( d2rylmdrk2(j,n,l,m)*vqil(ich,k) +                      &
                  rylm(l,m)*d2vqildq2(ich,k)*bdot(j,n) )
          enddo
          enddo
        endif

      endif
    enddo

  enddo
!$omp end do
!$omp end parallel

! sign of projector normalization

  do ind = 1,nanl
    xnlkb(ind) = UM*nkb(ich_ind(ind),0,k_ind(ind))
  enddo

  deallocate(st)
  deallocate(vqil, dvqildq, d2vqildq2)

  deallocate(k_ind, kk_ind, l_ind, ich_ind, m_ind)

  return
end subroutine proj_nl_kb_der_c16
