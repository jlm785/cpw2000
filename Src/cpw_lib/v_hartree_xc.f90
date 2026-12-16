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

!>  Computes v hartree and adds v exchange-correlation.
!>  Lengths in Bohr, energies in Hartrees.
!>
!>
!>  \author       Carlos Loia Reis, José Luís Martins
!>  \version      5.13
!>  \date         8 June 1987. 13 October 2026. 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine v_hartree_xc(ipr, author, tblaha, lkincalc, adot, kmscr,      &
    exc, strxc, rhovxc,                                                  &
    vhar, vxc, vtau, den, denc, rholap, tau, dtau_dadot,                 &
    ng, kgv, phase, conj, ns, inds, kmax, mstar, ek,                     &
    mxdgve, mxdnst, mxdscr)

! Adapted from Sverre Froyen plane wave program
! written june 8 1987. jlm
! modified february 18 1990. jlm
! modified 4.0 16 october 1993. jlm
! modified (conj) 20-22 march 1999. jlm
! modified (chd) 24 july 2002. jlm
! meta-GGA added. CLR
! modified, f90, meta-GGA, etc. 30 September 2015.  JLM
! modified, rholap, tau, 7 October 2015. JLM
! Modified documentation, January 2020. JLM
! Modified ipr, icheck, 13 February 2021. JLM
! Minor stuff, 29 September 2022. JLM
! Other mgga besides Tran-Blaha. only one xc_cell. 23 November 2025. JLM
! Kinetic energy density not the double. 25 November 2025. JLM
! name of mesh_fold, mesh_set, star_of_g. 10 March 2026. JLM
! Pass packing of rho/tau/.. to gvec_mesh_set. 11 March 2026. JLM
! xc on the real space mesh of the potential (kmscr). dtau_dbdot. 1 October 2026. JLM+claude
! vtau for the generalized Kohn-Sham meta-GGA. 6 October 2026. JLM+claude
! dtau_dadot (d tau / d adot at fixed volume) instead of dtau_dbdot. 13 October 2026. JLM+claude   WARNING NEW API
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer


  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
  integer, intent(in)                ::  mxdnst                          !<  array dimension for g-space stars
  integer, intent(in)                ::  mxdscr                          !<  array dimension of dtau_dadot, mesh of the potential (vscr)

  integer, intent(in)                ::  ipr                             !<  print switch
  character(len=*), intent(in)       ::  author                          !<  type of xc wanted (ca=pz , pbe, tbl)
  real(REAL64), intent(in)           ::  tblaha                          !<  Tran-Blaha constant
  logical, intent(in)                ::  lkincalc                        !<  Indicates that the kinetic energy density has been calculated.

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space

  complex(REAL64), intent(in)        ::  den(mxdnst)                     !<  density for the prototype G-vector
  complex(REAL64), intent(in)        ::  denc(mxdnst)                    !<  core density for the prototype G-vector
  complex(REAL64), intent(in)        ::  rholap(mxdnst)                  !<  Laplacian of charge density
  complex(REAL64), intent(in)        ::  tau(mxdnst)                     !<  "kinetic energy density"
  integer, intent(in)                ::  kmscr(7)                        !<  max value of kgv(i,n) used for the potential fft mesh and fft mesh size
  real(REAL64),  intent(in)          ::  dtau_dadot(3,3,mxdscr)          !<  d tau / d adot at fixed volume on the mesh of the potential (kmscr) [only correction for lxcmgga]

  integer, intent(in)                ::  ng                              !<  total number of g-vectors with length less than gmax
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  i-th component (reciprocal lattice coordinates) of the n-th g-vector ordered by stars of increasing length
  complex(REAL64), intent(in)        ::  phase(mxdgve)                   !<  phase factor of G-vector n
  real(REAL64), intent(in)           ::  conj(mxdgve)                    !<  is -1 if one must take the complex conjugate of x*phase
  integer, intent(in)                ::  ns                              !<  number os stars with length less than gmax
  integer, intent(in)                ::  inds(mxdgve)                    !<  star to which g-vector n belongs
  integer, intent(in)                ::  kmax(3)                         !<  max value of |kgv(i,n)|
  integer, intent(in)                ::  mstar(mxdnst)                   !<  number of g-vectors in the j-th star
  real(REAL64), intent(in)           ::  ek(mxdnst)                      !<  kinetic energy (hartree) of g-vectors in star j


! output

  real(REAL64), intent(out)          ::  exc                             !<  total XC energy (int rho * e_XC in Hartree).
  real(REAL64), intent(out)          ::  rhovxc                          !<  correction for XC energy (int rho * v_XC in Hartree).
  real(REAL64), intent(out)          ::  strxc(3,3)                      !<  contribution of xc to the stress tensor (contravariant,Hartree)
  complex(REAL64), intent(out)       ::  vhar(mxdnst)                    !<  Hartree potential (in Hartree) for the prototype G-vector
  complex(REAL64), intent(out)       ::  vxc(mxdnst)                     !<  XC potential (in Hartree) for the prototype G-vector
  complex(REAL64), intent(out)       ::  vtau(mxdnst)                    !<  d (rho eps_xc) / d tau (generalized Kohn-Sham meta-GGA) for the prototype G-vector

! local allocatable arrays

  real(REAL64), allocatable          ::  vxcmsh(:)
  real(REAL64), allocatable          ::  vtaumsh(:)
  real(REAL64), allocatable          ::  rhomsh(:)
  real(REAL64), allocatable          ::  rholapmsh(:)
  real(REAL64), allocatable          ::  taumsh(:)
!  real(REAL64), allocatable          ::  dtau_dadot(:,:,:)
  real(REAL64), allocatable          ::  wrkfft(:)
  complex(REAL64), allocatable       ::  chd(:)
  complex(REAL64), allocatable       ::  dentot(:)
  complex(REAL64), allocatable       ::  vxcg(:)

! local variables

  real(REAL64)    ::  vcell, bdot(3,3)
  integer         ::  mxdwrk, mxdfft
  integer         ::  nsfft(3), n1,n2,n3, id, ntot
  real(REAL64)    ::  fac

  logical         ::  lxcgrad, lxclap, lxctau, lxctb09, lxccalc          !  properties of xc functionals

! counters

  integer       ::  i

! parameters

  real(REAL64), parameter     ::  PI = 3.14159265358979323846_REAL64
  real(REAL64), parameter     ::  ZERO = 0.0_REAL64
  complex(REAL64), parameter  ::  C_ZERO = cmplx(ZERO,ZERO,REAL64)


! properties of xc functionals

  call xc_author_info(author, lxcgrad, lxclap, lxctau,                   &
       lxctb09, lxccalc)

  call adot_to_bdot(adot, vcell, bdot)

! printout charge density

  if (ipr > 1) then
    write(6,*)
    write(6,*) 'charge density'
    write(6,*)
    do i = 1,min(ns,20)
      write(6,'(i8,4f14.6)') i,den(i),denc(i)
    enddo
  endif

! the xc is calculated on the real space mesh of the potential (kmscr),
! the same mesh as dtau_dadot.  With the dual approximation it is
! smaller than the mesh of size_fft(kmax).  gvec_mesh_set then wraps
! around the high G components, so the values at the mesh points are exact.

  call size_fft(kmscr, nsfft, mxdfft, mxdwrk)

  n1 = kmscr(4)
  n2 = kmscr(5)
  n3 = kmscr(6)
  id = kmscr(7)

  ntot = id * n2 * n3

  if(nsfft(1) /= n1 .or. nsfft(2) /= n2 .or. nsfft(3) /= n3 .or.         &
     ntot > mxdfft .or. ntot > mxdscr) then
    write(6,*)
    write(6,'("   STOPPED in v_hartree_xc:  inconsistent mesh ",4i6,      &
       &      "  size_fft ",3i6,"  mxdfft, mxdscr ",2i10)')              &
         n1, n2, n3, id, nsfft(1), nsfft(2), nsfft(3), mxdfft, mxdscr

    stop 66

  endif

  allocate(dentot(mxdnst))
  allocate(rhomsh(mxdfft))
  allocate(vxcmsh(mxdfft))
  allocate(vtaumsh(mxdfft))
  allocate(chd(mxdfft))
  allocate(wrkfft(mxdwrk))

  do i = 1,ns
    dentot(i) = den(i) + denc(i)
  enddo

  call gvec_mesh_set(ipr, 'v_hartree_xc', adot, dentot,                  &
      rhomsh, id,n1,n2,n3, .TRUE.,                                       &
      ng, kgv, phase, conj, inds, kmax,                                  &
      mxdgve, mxdnst, mxdfft)

!-----------------------clr----------------------------------------

! compute exchange and correlation

  if(lxclap) then

    allocate(rholapmsh(mxdfft))

    call gvec_mesh_set(ipr, "rholap", adot, rholap,                      &
        rholapmsh, id,n1,n2,n3, .TRUE.,                                  &
        ng, kgv, phase, conj, inds, kmax,                                &
        mxdgve, mxdnst, mxdfft)

  else

    allocate(rholapmsh(1))

  endif

  if(lxctau) then

    allocate(taumsh(mxdfft))

    call gvec_mesh_set(ipr, "tau", adot, tau,                            &
        taumsh, id,n1,n2,n3, .TRUE.,                                     &
        ng, kgv, phase, conj, inds, kmax,                                &
        mxdgve, mxdnst, mxdfft)


  else

    allocate(taumsh(1))

  endif


  call xc_cell(author, adot, tblaha, lkincalc, id,n2, n1,n2,n3,          &
        rhomsh, taumsh, dtau_dadot, rholapmsh,                           &
        exc, vxcmsh, vtaumsh, rhovxc, strxc )


  deallocate(rholapmsh)
  deallocate(taumsh)

!-----------------------clr----------------------------------------

! fills chd

  do i = 1,ntot
    chd(i) = cmplx(vxcmsh(i),ZERO,REAL64)
  enddo


! fourier transform exchange and correlation

  call cfft_c16(chd, id,n1,n2,n3, 1, wrkfft, mxdwrk)

! compute v hartree


  vhar(1) = C_ZERO
  fac = 2*PI/vcell
  do i=2,ns
    vhar(i) = fac*den(i)/ek(i)
  enddo

! add the exchange correlation, with symmetrization
! if the fft mesh is reduced noise will appear

  allocate(vxcg(mxdgve))

  call gvec_mesh_fold(vxcg, chd, id,n1,n2,n3,                            &
      ng, kgv,                                                           &
      mxdgve, mxdfft)

  call gvec_star_of_g_fold(vxc, vxcg, .FALSE.,                           &
      ng, phase, conj, ns, inds, mstar,                                  &
      mxdgve, mxdnst)

! the same for vtau

  do i = 1,ntot
    chd(i) = cmplx(vtaumsh(i),ZERO,REAL64)
  enddo

  call cfft_c16(chd, id,n1,n2,n3, 1, wrkfft, mxdwrk)

  call gvec_mesh_fold(vxcg, chd, id,n1,n2,n3,                            &
      ng, kgv,                                                           &
      mxdgve, mxdfft)

  call gvec_star_of_g_fold(vtau, vxcg, .FALSE.,                          &
      ng, phase, conj, ns, inds, mstar,                                  &
      mxdgve, mxdnst)

  deallocate(dentot)
  deallocate(rhomsh)
  deallocate(vxcmsh)
  deallocate(vtaumsh)
  deallocate(chd)
  deallocate(wrkfft)
  deallocate(vxcg)

  return

end subroutine v_hartree_xc
