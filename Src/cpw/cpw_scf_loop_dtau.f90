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

!>  Loop over the k-points to calculate d tau / d adot at fixed volume,
!>  the derivative of the "kinetic energy density" of the wave-functions
!>  used in the meta-GGA stress.
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         6 December 2026. 7 December 2026.
!>  \copyright    GNU Public License v2


subroutine cpw_scf_loop_dtau(kmeshxc, dtau_dadot, mxdsxc,                &
      dims_, crys_, spaceg_, recip_, kpoint_, hamallk_, psiallk_,        &
      filename_)

! extracted from cpw_scf_loop_rho (d tau / d adot only once, after the
!   self-consistent loop). 6 December 2026. JLM+claude
! nrk no longer passed to dtau_dadot_by_fft. 7 December 2026. JLM+claude

! The sum over the full Brillouin zone mesh is done in dtau_dadot_by_fft.
! If the mesh of exchange and correlation is finer than the mesh of the
! density of the wave-functions (MeshCutoff), dtau_dadot is accumulated on
! the latter and Fourier interpolated at the end (exact, its components
! are inside that box), instead of FFTs of every band on the finer mesh.


  use cpw_variables

  implicit none

  type(dims_t)                       ::  dims_                           !<  array dimensions

  type(crys_t)                       ::  crys_                           !<  crystal structure

  type(spaceg_t)                     ::  spaceg_                         !<  space group information

  type(recip_t)                      ::  recip_                          !<  reciprocal space information

  type(kpoint_t)                     ::  kpoint_                         !<  k-point data

  type(hamallk_t)                    ::  hamallk_                        !<  hamiltonian size and indexation for all k-points

  type(psiallk_t)                    ::  psiallk_                        !<  psi for all k-points

  type(filename_t)                   ::  filename_                       !<  filenames

! input

  integer, intent(in)                ::  mxdsxc                          !<  array dimension of dtau_dadot (mesh of exchange and correlation)
  integer, intent(in)                ::  kmeshxc(7)                      !<  max value of kgv(i,n) used for the fft mesh of exchange and correlation and fft mesh size

! output

  real(REAL64), intent(out)          ::  dtau_dadot(3,3,mxdsxc)          !<  d tau / d adot at fixed volume on the real space mesh of exchange and correlation (hartree/bohr^3)

! allocatable arrays

  real(REAL64), allocatable          ::  occ_x_wgk(:)                    !  occupation*k-weight*spin deg. of eigenvector j
  real(REAL64), allocatable          ::  dtau_k_dadot(:,:,:)             !  contribution of k-point to dtau_dadot
  real(REAL64), allocatable          ::  dtau_wf(:,:,:)                  !  dtau_dadot on the mesh of the density of the wave-functions

! local variables

  integer                ::  neig, mtxd
  real(REAL64)           ::  rkpt(3)
  integer                ::  irkpsi                                      !  used for saving to disk
  integer                ::  km2wf(7)                                    !  mesh of the density of the wave-functions
  integer                ::  kmuse(7)                                    !  mesh where dtau_dadot is calculated
  integer                ::  mxds2, mxduse                               !  array dimensions for those meshes
  integer                ::  nsfft(3), mxdwrk
  logical                ::  ltransf                                     !  dtau_dadot is transferred from km2wf to kmeshxc

! parameters

  real(REAL64), parameter     ::  ZERO = 0.0_REAL64

! counters

  integer       ::  irk, iel, j


  allocate(occ_x_wgk(dims_%mxdbnd))

  kmuse(:) = kmeshxc(:)
  mxduse = mxdsxc
  ltransf = .FALSE.

  call size_kmscr(recip_%kmax_wf, '    ', 2, 0, km2wf)

  if(km2wf(4) /= kmeshxc(4) .or. km2wf(5) /= kmeshxc(5) .or.             &
     km2wf(6) /= kmeshxc(6)) then
    if((kmeshxc(4)-1)/2 >= recip_%kmax_wf(1) .and.                       &
       (kmeshxc(5)-1)/2 >= recip_%kmax_wf(2) .and.                       &
       (kmeshxc(6)-1)/2 >= recip_%kmax_wf(3)) then
      ltransf = .TRUE.
      call size_fft(km2wf, nsfft, mxds2, mxdwrk)
      mxds2 = max(mxds2, km2wf(7)*km2wf(5)*km2wf(6))
      kmuse(:) = km2wf(:)
      mxduse = mxds2
      allocate(dtau_wf(3,3,mxds2))
      dtau_wf(:,:,:) = ZERO
    endif
  endif

  allocate(dtau_k_dadot(3,3,mxduse))

  dtau_dadot(:,:,:) = ZERO

  iel = 0
  do irk = 1,kpoint_%nrk

!   reads psi if saved to disk

    if(filename_%itape_save_psi > 9) then
      read(filename_%itape_save_psi,rec = irk) psiallk_%psi_allk
      irkpsi = 1
    else
      irkpsi = irk
    endif

    rkpt(1) = kpoint_%rk(1,irk)
    rkpt(2) = kpoint_%rk(2,irk)
    rkpt(3) = kpoint_%rk(3,irk)

    neig = kpoint_%nband(irk)
    mtxd = hamallk_%mtxd_allk(irk)

    do j = 1,neig
      iel = iel + 1
      occ_x_wgk(j) = 2*kpoint_%wgk(irk)*psiallk_%occ_allk(iel)
    enddo

    call dtau_dadot_by_fft(dtau_k_dadot, kmuse,                          &
        kpoint_%nx, kpoint_%ny, kpoint_%nz,                              &
        kpoint_%sx, kpoint_%sy, kpoint_%sz, kpoint_%kmat,                &
        mtxd, neig, occ_x_wgk,                                           &
        hamallk_%isort_allk(:,irk), psiallk_%psi_allk(:,:,irkpsi),       &
        rkpt, irk, crys_%adot,                                           &
        spaceg_%ntrans, spaceg_%mtrx, spaceg_%tnp,                       &
        kpoint_%rk, kpoint_%wgk, kpoint_%kmap,                           &
        recip_%ng_wf, recip_%kgv, recip_%kmax_wf,                        &
        dims_%mxddim, dims_%mxdbnd, dims_%mxdnrk,                        &
        dims_%mxdgve, mxduse)

    if(ltransf) then
      dtau_wf(:,:,:) = dtau_wf(:,:,:) + dtau_k_dadot(:,:,:)
    else
      dtau_dadot(:,:,:) = dtau_dadot(:,:,:) + dtau_k_dadot(:,:,:)
    endif

  enddo

  deallocate(occ_x_wgk)
  deallocate(dtau_k_dadot)

  if(ltransf) then
    call gvec_mesh_fft_transfer_tensor(dtau_wf, km2wf, dtau_dadot,       &
        kmeshxc,                                                         &
        mxds2, mxdsxc)
    deallocate(dtau_wf)
  endif

  return

end subroutine cpw_scf_loop_dtau
