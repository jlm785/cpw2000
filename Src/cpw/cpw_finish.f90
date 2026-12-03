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
!>  Writes a cpw.out (to be used as cpw.in) file for further
!>  SCF calculations and a file (default PW_RHO_V.DAT) for
!>  post processing
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         201x, 27 November 2026.
!>  \copyright    GNU Public License v2

subroutine cpw_finish(fname, iotape, meta_pwdat, meta_cpw2000,           &
      efermi,                                                            &
      dims_, crys_, spaceg_, xc_, flags_, pwexp_, kpoint_,               &
      recip_, vcomp_, chdens_, filename_)

! added efermi 29 November 2021. JLM
! added filename for pseudo and psi to disk. 10 October 2025. JLM
! vtau passed to pw_rho_v_out. 7 October 2026. JLM+claude
! kpoint_%mpgrid, kpoint_%mpshift to write_cpwout. 19 November 2026. JLM+claude
! kpoint_%mpgrid, kpoint_%mpshift to pw_rho_v_out. 20 November 2026. JLM+claude
! PW_RHO_V.DAT (version 2026.3) with the sphere of the density of the
!   wave-functions, MeshCutoff and atomic masses. 27 November 2026. JLM+claude


  use cpw_variables

  implicit none

  type(dims_t)                       ::  dims_                           !<  array dimensions
  type(crys_t)                       ::  crys_                           !<  crystal structure
  type(spaceg_t)                     ::  spaceg_                         !<  space group information
  type(xc_t)                         ::  xc_                             !<  exchange and correlation choice
  type(flags_t)                      ::  flags_                          !<  computational flags
  type(pwexp_t)                      ::  pwexp_                          !<  plane-wave expansion choices
  type(kpoint_t)                     ::  kpoint_                         !<  k-point data
  type(recip_t)                      ::  recip_                          !<  reciprocal space information
  type(vcomp_t)                      ::  vcomp_                          !<  Componemts of local potential
  type(chdens_t)                     ::  chdens_                         !<  charge densities
  type(filename_t)                   ::  filename_                       !<  Information about used files


  character(len=*),intent(in)        ::  fname                           !<  file name, default PW_RHO_V.DAT
  integer, intent(in)                ::  iotape                          !<  tape number:-)
  character(len=250), intent(in)     ::  meta_pwdat                      !<  metadata from PW.DAT
  character(len=250), intent(in)     ::  meta_cpw2000                    !<  metadata from cpw2000

  real(REAL64), intent(in)           ::  efermi                          !<  eigenvalue of highest occupied state (T=0) or fermi energy (T/=0), Hartree

! local variables

  integer                ::  io
  character(len=20)      ::  filename
  character(len=6)       ::  flgcal
  character(len=13)      ::  callcode
  real(REAL64)           ::  ecutxcmesh                                  !  MeshCutoff, 0 if not used

! parameter

  real(REAL64), parameter ::  ZERO = 0.0_REAL64

! the potential is only needed for H|psi>, so only the first ns_wf stars
! are written (all stars without MeshCutoff)

  ecutxcmesh = ZERO
  if(pwexp_%lxcmesh) ecutxcmesh = pwexp_%ecutxcmesh

  call pw_rho_v_out(fname, iotape, xc_%author, xc_%tblaha,               &
     flags_%flgscf, flags_%flgdal,                                       &
     meta_pwdat, meta_cpw2000,                                           &
     pwexp_%emax, ecutxcmesh, pwexp_%teleck, kpoint_%nx, kpoint_%ny,     &
     kpoint_%nz, kpoint_%sx, kpoint_%sy, kpoint_%sz,                     &
     kpoint_%mpgrid, kpoint_%mpshift,                                    &
     pwexp_%nbandin, crys_%alatt, efermi,                                &
     crys_%adot, crys_%ntype, crys_%natom, crys_%nameat, crys_%rat,      &
     crys_%atmass,                                                       &
     spaceg_%ntrans, spaceg_%mtrx, spaceg_%tnp,                          &
     recip_%ng_wf, recip_%kmax_wf, recip_%kgv, recip_%phase,             &
     recip_%conj, recip_%ns_wf, recip_%mstar,                            &
     vcomp_%veff, vcomp_%vtau, chdens_%den, chdens_%dens,                &
     filename_%pseudo_path, filename_%pseudo_suffix,                     &
     filename_%itape_pseudo,                                             &
     dims_%mxdtyp, dims_%mxdatm, dims_%mxdgve, dims_%mxdnst)

  io = 10
  filename = 'cpw.out'
  flgcal = 'ONE'
  callcode = 'cpw2000'

  call write_cpwout(io, filename, meta_pwdat, flgcal, callcode,          &
     crys_%adot, crys_%ntype, crys_%natom, crys_%nameat,                 &
     crys_%rat, crys_%atmass, crys_%alatt,                               &
     pwexp_%emax, pwexp_%nbandin, kpoint_%mpgrid, kpoint_%mpshift,       &
     .FALSE., .TRUE.,                                                    &
     dims_%mxdtyp, dims_%mxdatm)

  if(filename_%itape_save_psi > 9) then

    close(unit = filename_%itape_save_psi)
    call execute_command_line('rm  '//adjustl(trim(filename_%save_psi_path))//'tmp_psi.dat')

  endif

  return

end subroutine cpw_finish
