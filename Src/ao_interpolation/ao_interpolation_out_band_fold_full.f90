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

!>  Calculates the band structure along a path
!>  using atomic orbital interpolation
!>
!>  \author       Carlos Loia Reis
!>  \version      5.14
!>  \date         May 2020. 30 December 2026.
!>  \copyright    GNU Public License v2

subroutine ao_interpolation_out_band_fold_full(ioreplay,                 &
      pwline, title, subtitle, noiData,                                  &
      emax, ztot,                                                        &
      adot, ntype, natom, nameat, rat,                                   &
      ng, kgv,                                                           &
      n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,                 &
      mxdtyp, mxdatm, mxdgve, mxdlqp, mxdlao, mxdset)

! Written by Carlos Loia Reis, May 2020, based on previous code,
! ao_interpolation_out_band_fold.
! Modified, documentation, May 2020. JLM
! Modified, projection on atomic orbitals, July 2021. CLR
! Modified, ztot in out_band_circuit_size. 26 July 2024. JLM
! Modified, ao_int, indentation improved. 8 october 2024. JLM
! Modified, dimension labels, 24 September 2025. JLM
! Progress of the k-points with progress_line. 4 October 2026. JLM+claude
! Several atomic basis sets, n_bsets, jbset, mxdset. 16 October 2026. JLM+claude WARNING NEW API
! Fallback to the old PW.DAT for the superlattice information removed. 18 October 2026. JLM+claude
! Singular superlattice matrix (zero determinant) means no unfolding. 18 October 2026. JLM+claude
! icmplx removed (atomic_orbital_c16 without inversion symmetric combinations). 23 October 2026. JLM+claude WARNING NEW API
! Spinor order of the atomic orbitals as in the bands (column 2*i-1 spin up, 2*i spin down). 30 December 2026. JLM+claude



  use NonOrthoInterp

  implicit none

  integer, parameter                 :: REAL64 = selected_real_kind(12)

! input
  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of number of atoms of a given type
  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
  integer, intent(in)                ::  mxdlqp                          !<  array dimension for local potential
  integer, intent(in)                ::  mxdlao                          !<  array dimension of orbital per atom type
  integer, intent(in)                ::  mxdset                          !<  array dimension for number of atomic basis sets

  integer, intent(in)                :: ioreplay                         !<  tape number for reproducing calculations

  character(len=50), intent(in)      ::  title                           !<  title for plots
  character(len=140), intent(in)     ::  subtitle                        !<  subtitle for plots
  character(len=60), intent(in)      ::  pwline                          !<  line with unfolding data

  type(noiData_t)                    ::  noiData                         !<  see NonOrthoInterp

  real(REAL64), intent(in)           ::  emax                            !<  largest kinetic energy included in hamiltonian diagonal. (hartree).
  real(REAL64), intent(in)           ::  ztot                            !<  total charge density (electrons/cell)

  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  character(len=2)                   ::  nameat(mxdtyp)                  !<  chemical symbol for the type i
  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  k-th component (in lattice coordinates) of the position of the n-th atom of type i

  integer, intent(in)                ::  ng                              !<  total number of g-vectors with length less than gmax
  integer, intent(in)                ::  kgv(3,mxdgve)                   !<  i-th component (reciprocal lattice coordinates) of the n-th g-vector ordered by stars of increasing length

  integer, intent(in)                ::  n_bsets(mxdtyp)                 !<  number of basis sets for atom k
  integer, intent(in)                ::  jbset(mxdtyp)                   !<  basis set chosen for atom k
  integer, intent(in)                ::  norbat(mxdset,mxdtyp)           !<  number of atomic orbitals for basis set nb and atom k
  integer, intent(in)                ::  nqwf(mxdtyp)                    !<  number of points for wavefunction interpolation for atom k
  real(REAL64), intent(in)           ::  delqwf(mxdtyp)                  !<  step used in the wavefunction interpolation for atom k
  integer, intent(in)                ::  lorb(mxdlao,mxdset,mxdtyp)      !<  angular momentum of orbital n of basis nb of atom k
  real(REAL64), intent(in)           ::  wvfao(-2:mxdlqp,mxdlao,mxdset,mxdtyp)  !<  (1/q**l) * wavefunction for atom k, basis nb, ang. mom. l (unnormalized to vcell)

! allocatable arrays

  complex(REAL64), allocatable       ::  psi_ao(:,:)
  complex(REAL64), allocatable       ::  ao_basis(:,:)
  complex(REAL64), allocatable       ::  ao_basis_so(:,:)

  real(REAL64), allocatable          ::  hdiag(:)                        !  hamiltonian diagonal
  integer, allocatable               ::  isort(:)                        !  g-vector associated with row/column i of hamiltonian
  real(REAL64), allocatable          ::  qmod(:)                         !  length of k+g-vector of row/column i
  real(REAL64), allocatable          ::  ekpg(:)                         !  kinetic energy (hartree) of k+g-vector of row/column i

  integer, allocatable               ::  infolcao(:,:)                   !  information about the original atomic orbital.  (type of atom, atom of that type, n,l,m)
  integer, allocatable               ::  infolcao_so(:,:)                !  information about the original atomic orbital.  (type of atom, atom of that type, n,l,m)


! allocatable arrays for Brillouin zone path

  integer                            ::  nlines                          !  number of lines in reciprocal space
  integer, allocatable               ::  nkstep(:)                       !  number of steps in line
  logical, allocatable               ::  ljump(:)                        !  indicates if the new line contains a jump from the preceeding
  integer                            ::  nvert                           !  number of vertical lines in plot
  real(REAL64), allocatable          ::  xcvert(:)                       !  x coordinate of vertical line
  real(REAL64), allocatable          ::  xk(:)                           !  x coordinate of k-point in plot
  real(REAL64), allocatable          ::  rk(:,:)                         !  x coordinate of k-point in plot
  real(REAL64), allocatable          ::  rk_fld(:,:)                     !  x coordinate of k-point in plot
  real(REAL64), allocatable          ::  e_of_k(:,:)                     !  band energies of k-point in plot
  real(REAL64), allocatable          ::  e_of_k_so(:,:)                  !  spin-orbit band energies of k-point in plot
  character(len=10), allocatable     ::  label(:)                        !  label of symmetry k-points
  real(REAL64), allocatable          ::  xklab(:)                        !  x coordinate of label

  real(REAL64),allocatable           ::  pkn(:,:)                        !  weight of unfolded band
  real(REAL64),allocatable           ::  pkn_so(:,:)                     !  weight of unfolded band (spin-orbit)

! local variables

  integer                            ::  mxddim                          !  array dimension for the hamiltonian
  real(REAL64)                       ::  bdot(3,3),vcell
  integer                            ::  mtxd                            !  dimension of the hamiltonian
  integer                            ::  nd, mxdorb, lmax, k
  integer                            ::  ib                              !  basis set used, consistent with atomic_orbital_c16
  logical                            ::  lnewanl

  logical                            ::  true_pkn

  integer           ::  neig                                             !  number of eigenvectors required (maybe modified on output)
  real(REAL64)      ::  rkpt(3)                                          !  j-th component in lattice coordinates of the k-point

  real(REAL64)      ::  eref                                             !  reference energy for plot
  integer           ::  nocc                                             !  number of occupied states (different color)
  integer           ::  nstyle                                           !  choice of plot style

  integer           ::  irk
  integer           ::  iotape
  integer           ::  nrk2

  integer           ::  iMinv(3,3)
  integer           ::  idet
  real(REAL64)      ::  avec(3,3),bvec(3,3), adot_pc(3,3)

  integer            ::  idum(3,3)
  character(len=6)   ::  fdum
  integer            ::  idetsl                                          !  determinant of the superlattice matrix
  integer            ::  ioerr
  character(len=60)  ::  pwlinloc                                        !  local version of pwline

  real(REAL64), allocatable :: ev_interp(:)

  real(REAL64), allocatable    ::  basxpsi_of_k(:,:,:)
  complex(REAL64), allocatable :: wrk(:,:)

  logical       ::  lkplusg                                              !  If true use the previous G-vectors (same mtxd and isort)

  integer neig_try
  character(len=1)            ::  yesno

  character(len=4)            ::  vers                                   !  hardcoded library version
  logical                     ::  ldevel                                 !  unused

! counters

  integer    ::   i, j, n, iorb

! constants

  real(REAL64), parameter     ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64
  complex(REAL64), parameter  ::  C_ZERO = cmplx(ZERO,ZERO,REAL64)
  complex(REAL64), parameter  ::  C_UM = cmplx(UM,ZERO,REAL64)

!-----------------------------------------------------------------------

! begin

! get unfolding data.

! pwline from old PW_RHO_V.DAT does not work due to a bug in out_rho_v
! this is a workaround.

  true_pkn = .false.

  do j = 1,3
  do i = 1,3
    idum(i,j) = 0
  enddo
  enddo

  fdum = '      '
  read(pwline,'(3(3i4,2x),2x,a6)',IOSTAT=ioerr)                          &
             ((idum(i,j),i=1,3),j=1,3),fdum

  idetsl = idum(1,1)*(idum(2,2)*idum(3,3) - idum(3,2)*idum(2,3))         &
         + idum(2,1)*(idum(3,2)*idum(1,3) - idum(1,2)*idum(3,3))         &
         + idum(3,1)*(idum(1,2)*idum(2,3) - idum(2,2)*idum(1,3))

  if(ioerr == 0 .and. adjustl(trim(fdum)) == 'fcc SL' .and.              &
     idetsl /= 0) then
    pwlinloc = pwline
  else
    write(6,*)
    write(6,*)  '  Not using unfolding'
    if(ioerr == 0 .and. adjustl(trim(fdum)) == 'fcc SL') then
      write(6,*)  '  The superlattice matrix in the metadata is singular'
    endif
    write(6,*)
    do i = 1,60
      pwlinloc(i:i) = ' '
    enddo
    write(pwlinloc,'(3(3i4,2x),2x,a6)') 1,0,0,  0,1,0,  0,0,1,  'fcc SL'
  endif

! PrepFold needs avec

  call adot_to_avec_sym(adot,avec,bvec)

! ploting routines need metric of primitive cell !

  call Fold_Get_adot_pc(pwlinloc, avec, adot_pc)

!-----------------------------------------------------------------------

! band circuit section
  iotape = 13

  call out_band_circuit_size('BAND_LINES.DAT', iotape, 1, adot_pc, ztot,   & ! note call with adot_pc
      neig, nrk2, nlines, nvert)

  allocate(xk(nrk2))
  allocate(rk(3,nrk2))
  allocate(rk_fld(3,nrk2))
  allocate(xcvert(nvert))
  allocate(ljump(nlines))
  allocate(nkstep(nlines))
  allocate(label(nvert+nlines))
  allocate(xklab(nvert+nlines))

  call out_band_get_circuit('BAND_LINES.DAT', iotape, 1, adot_pc,        & ! note call with adot_pc
      xk, rk, xcvert, ljump, nkstep, label, xklab,                       &
      neig, nrk2, nlines, nvert)

  neig_try = nint(1.5*(ztot/2))
  if(neig_try < nint(ztot/2) + 8) then
    neig_try = nint(ztot/2) + 8
  endif

  call version(vers, ldevel)

  write(6,*)
  write(6,*) ' Interpolated  band structure with unfolding '
  write(6,*) ' version ', vers
  write(6,*)
  write(6,*) ' I recomend the following value '
  write(6,*) ' for the number of bands:', neig_try
  write(6,*) ' do you want to accept? (y/n)'
  write(6,*)

  read(5,*) yesno
  write(ioreplay,*) yesno,'   accept suggested number of bands'

  if(yesno == 'y' .or. yesno == 'Y') then
    neig=neig_try
  else
    write(6,*) '  Using ',neig,' bands'
  endif

!---

  write(6,*)
  write(6,*) 'do you want to compute the spectral weights? (y/n)'
  write(6,*) 'this requires additional computing resources'
  write(6,*)

  read(5,*) yesno
  write(ioreplay,*) yesno,'   true_pkn'

  if(yesno == 'y' .or. yesno == 'Y') then
    true_pkn = .true.
  endif

  allocate(e_of_k(neig,nrk2))
  allocate(e_of_k_so(2*neig,nrk2))

  call Fold_Prep(pwlinloc, avec,rk, iMinv,idet, rk_fld, nrk2)

  allocate(pkn(nrk2,neig))
  allocate(pkn_so(nrk2,2*neig))
  allocate(ev_interp(noiData%nband))

  pkn(:,:)    = UM
  pkn_so(:,:) = UM

!--------------- atomic orbital preparation section---------------------

  if (true_pkn) then

    call adot_to_bdot(adot,vcell,bdot)

! finds mxdddim

    mxddim = 1
    do irk=1,nrk2
      do j=1,3
        rkpt(j) = rk_fld(j,irk)                                            ! computed in folded k-point
      enddo
      call size_mtxd(emax,rkpt,adot,ng,kgv,nd)
      if(nd > mxddim) mxddim = nd
    enddo

! finds mxdorb, lmax

    mxdorb = 0
    lmax = 0
    do k=1,ntype
      ib = max(1,min(jbset(k),n_bsets(k)))
      do j=1,norbat(ib,k)
        mxdorb = mxdorb + (2*lorb(j,ib,k)+1)*natom(k)
        lmax = max(lorb(j,ib,k),lmax)
      enddo
    enddo

    allocate(hdiag(mxddim))
    allocate(isort(mxddim))
    allocate(qmod(mxddim))
    allocate(ekpg(mxddim))

! allocate wavefunctions needded for pkn calculation

    allocate(ao_basis(mxddim,mxdorb))
    allocate(infolcao(5,mxdorb))
    allocate(wrk(noiData%nband,noiData%nband))

    if(noiData%lso==1) then
      allocate(psi_ao(2*mxddim,2*mxdorb))
      allocate(ao_basis_so(2*mxddim,2*mxdorb))
      allocate(infolcao_so(5,2*mxdorb))
      allocate(basxpsi_of_k(2*mxdorb,2*neig,nrk2))
      else
      allocate(psi_ao(mxddim,mxdorb))
      allocate(basxpsi_of_k(mxdorb,neig,nrk2))
    endif

  endif

!  loop over k-points

  do irk=1,nrk2

    do j=1,3
      rkpt(j) = rk_fld(j,irk)                                            ! computed in folded k-point
    enddo

    call progress_line(irk, nrk2, 'k-points:', 6)

!   WE NEED TO FIND ANOTHER WAY TO DO THIS ... 2 DIAGS HERE

    call NonOrthoInterpRun(noiData, rkpt, ev_interp)

    if(noiData%lso==1) then
      do j=1,2*neig
        e_of_k_so(j,irk) = ev_interp(j)
      enddo
    else
      do j=1,neig
        e_of_k(j,irk) = ev_interp(j)
      enddo
    endif

    ! compute spectral weights

    if (true_pkn) then

      call fi_hamiltonian_get_hk(noiData%fiData, rkpt, noiData%Hao_tr, noiData%nband)
      call fi_hamiltonian_get_sk(noiData%fiData, rkpt, noiData%Uao, noiData%nband)

      call ao_int_DiagByLowdin(noiData%nband, noiData%Hao_tr, noiData%Uao, ev_interp, wrk)

      if(noiData%lso==1) then
      do j=1,2*neig
        e_of_k_so(j,irk) = ev_interp(j)
        do iorb = 1, noiData%nband
          basxpsi_of_k(iorb,j,irk) = real(wrk(iorb,j)*conjg(wrk(iorb,j)),REAL64)
        enddo
      enddo
      else
      do j=1,neig
        e_of_k(j,irk) = ev_interp(j)
        do iorb = 1, noiData%nband
          basxpsi_of_k(iorb,j,irk) = real(wrk(iorb,j)*conjg(wrk(iorb,j)),REAL64)
        enddo
      enddo
      endif

      lkplusg = .FALSE.

      call hamilt_struct(emax, rkpt, mtxd, isort, qmod, ekpg, lkplusg,   &
          ng, kgv, adot, mxdgve, mxddim)

      lnewanl = .TRUE.

      call atomic_orbital_c16(rkpt, mtxd, isort,                         &
          mxdorb, ao_basis, infolcao,                                    &
          ng, kgv,                                                       &
          n_bsets, jbset, norbat, nqwf, delqwf, wvfao, lorb,             &
          ntype, natom, rat, adot,                                       &
          mxdtyp, mxdatm, mxdlqp, mxddim, mxdorb, mxdgve, mxdlao,        &
          mxdset)

      if(noiData%lso==1) then
!       orbital i with spin up in column 2*i-1 and spin down in column 2*i, as in the bands
        do i=1,mxdorb
        do j=1,mtxd
          ao_basis_so(2*j-1,2*i-1) = ao_basis(j,i)
          ao_basis_so(2*j  ,2*i-1) = C_ZERO
          ao_basis_so(2*j-1,2*i  ) = C_ZERO
          ao_basis_so(2*j  ,2*i  ) = ao_basis(j,i)
        enddo
        enddo

        do i=1,mxdorb
          infolcao_so(:,2*i  ) = infolcao(:,i)
          infolcao_so(:,2*i-1) = infolcao(:,i)
        enddo

       ! noiData%wrk has the eigenvectors corresponding to ev_interp

        call zgemm('N', 'N', 2*mtxd, 2*mxdorb, 2*mxdorb, C_UM, ao_basis_so,    &
            2*mxddim, noiData%wrk, 2*mxdorb, C_ZERO, psi_ao, 2*mxddim)

        call Fold_GetPknSO(pkn_so, iMinv, idet, irk,kgv, isort, psi_ao, nrk2,  &
            2*neig, mtxd, ng, mxdgve, 2*mxddim, 2*mxdorb)

      else

        call zgemm('N', 'N', mtxd, mxdorb, mxdorb, C_UM, ao_basis, mxddim,     &
            noiData%wrk, mxdorb, C_ZERO, psi_ao, mxddim)

        call Fold_GetPkn(pkn, iMinv, idet, irk, kgv, isort, psi_ao, nrk2,      &
            neig, mtxd, ng, mxdgve,mxddim, mxdorb)

      endif

    endif

  enddo ! end loop over k-points

  ! writes the output files for xmgrace

  iotape = 15
  nstyle = 2

  if(noiData%lso==1) then

    n = min(nint(ztot + 0.01),2*neig)
    eref = e_of_k_so(n,1)
    do irk = 1,nrk2
    do j=1,n
      if(e_of_k_so(j,irk) > eref) eref = e_of_k_so(j,irk)
    enddo
    enddo

    noiData%eref  =eref

    nocc = n

    call out_band_fold_xmgrace('mtb_band_so.agr', iotape,                &
        title, subtitle, nstyle,                                         &
        pkn_so, 2*neig, nrk2, xk, e_of_k_so, eref, nocc,                 &
        nvert, xcvert, nlines, ljump, nkstep, label, xklab)

    if (true_pkn) then
      call out_band_info_write('BAND_SO.DAT', iotape,                    &
          title, subtitle, nstyle,                                       &
          2*neig, nrk2, rk, rk_fld, xk, e_of_k_so, eref, nocc,           &
          noiData%nband, infolcao_so, basxpsi_of_k, pkn_so,              &
          nvert, xcvert, nlines, ljump, nkstep, label, xklab, ntype, nameat)
    endif

  else

    n = min(nint(0.5*ztot + 0.01),neig)
    eref = e_of_k(n,1)
    do irk = 1,nrk2
    do j=1,n
      if(e_of_k(j,irk) > eref) eref = e_of_k(j,irk)
    enddo
    enddo

    noiData%eref  =eref

    nocc = n

    call out_band_fold_xmgrace('mtb_band.agr', iotape,                   &
        title, subtitle, nstyle,                                         &
        pkn, neig, nrk2, xk, e_of_k, eref, nocc,                         &
        nvert, xcvert, nlines, ljump, nkstep, label, xklab)

    if (true_pkn) then
      call out_band_info_write('BAND.DAT', iotape,                       &
          title, subtitle, nstyle,                                       &
          neig, nrk2, rk, rk_fld, xk, e_of_k, eref, nocc,                &
          noiData%nband, infolcao, basxpsi_of_k, pkn,                    &
          nvert, xcvert, nlines, ljump, nkstep, label, xklab, ntype, nameat)
    endif

  endif

  deallocate(rk_fld)
  deallocate(pkn)
  deallocate(pkn_so)

  deallocate(nkstep)
  deallocate(ljump)
  deallocate(xcvert)
  deallocate(label)
  deallocate(xklab)

  deallocate(xk)
  deallocate(rk)

  deallocate(e_of_k)
  deallocate(e_of_k_so)

  deallocate(ev_interp)

  if (true_pkn) then
    deallocate(wrk)
    deallocate(basxpsi_of_k)
    deallocate(hdiag)
    deallocate(isort)
    deallocate(qmod)
    deallocate(ekpg)

    deallocate(ao_basis)
    deallocate(infolcao)

    if(noiData%lso==1) then
      deallocate(psi_ao)
      deallocate(ao_basis_so)
      deallocate(infolcao_so)
    else
      deallocate(psi_ao)
    endif
  endif

  write(6,*)
  write(6,*) 'Band Structure Calculation Done.'
  write(6,*)

  return

end subroutine ao_interpolation_out_band_fold_full
