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

!>  Interface subroutine for read_pseudo
!>
!>  \author       Jose Luis Martins
!>  \version      5.14
!>  \date         19 November 2019. 20 December 2026.
!>  \copyright    GNU Public License v2

subroutine cpw_read_pseudo(iprglob, author,                              &
       crys_, pseudo_, atorb_, filename_, dims_)

! Written 19 November 2019. JLM
! Modified, indentation, author, 13 January 2024. JLM
! Modified, filenames for pseudos.  10 October 2025. JLM
! Modified, prepare for more than one type of atomic basis. 18 February 2026. JLM
! core kinetic energy density, 3 March 2026. JLM
! pseudo_%nq, pseudo_%delq, pseudo_%vkb renamed nqnl, delqnl, vkbraw. 14 October 2026. JLM+claude
! new_atorb_ removed, atorb_ has several basis sets, jbset. 16 October 2026. JLM+claude
! atorb_%jbset allocated and read in cpw_read_data. 18 October 2026. JLM+claude
! pseudo_%iecut, suggested cutoffs. 27 November 2026. JLM+claude
! nkb, vkbraw with 2*(LMAX+1) projector channels (0:2*LMAX+1, second projector of l in l+LMAX+1). 20 December 2026. claude


  use cpw_variables

  implicit none

  integer, parameter          :: LMAX = 3                                !  hard coded max ang. mom.

  type(dims_t)                       ::  dims_                           !<  array dimensions
  type(crys_t)                       ::  crys_                           !<  crystal structure
  type(pseudo_t)                     ::  pseudo_                         !<  pseudo-potential (Kleinman-Bylander)

  type(atorb_t)                      ::  atorb_                          !<  atomic orbitals in G-space

  type(filename_t)                   ::  filename_                       !<  Information about used files

  integer,intent(in)                 ::  iprglob                         !<  level of detail of printout
  character(len=*),intent(in)        ::  author                          !<  eXchange-Correlation choice

  integer              ::  ipr

! counters

  integer              ::  nt, l


  ipr = 0
  if(iprglob > 0) ipr = 1

  call size_mxdlqp_lao(crys_%ntype, crys_%nameat,                        &
       filename_%pseudo_path, filename_%pseudo_suffix,                   &
       filename_%itape_pseudo,                                           &
       dims_%mxdtyp, dims_%mxdlqp, dims_%mxdlao, dims_%mxdset)

! this is for compatibility between old and new version

  dims_%mxdlqp = dims_%mxdlqp + 10

  allocate(pseudo_%nqnl(dims_%mxdtyp))
  allocate(pseudo_%delqnl(dims_%mxdtyp))
  allocate(pseudo_%zv(dims_%mxdtyp))
  allocate(pseudo_%nkb(0:2*LMAX+1,-1:1,dims_%mxdtyp))
  allocate(pseudo_%vloc(-1:dims_%mxdlqp,dims_%mxdtyp))
  allocate(pseudo_%dcor(-1:dims_%mxdlqp,dims_%mxdtyp))
  allocate(pseudo_%dval(-1:dims_%mxdlqp,dims_%mxdtyp))
  allocate(pseudo_%tauc_q(-1:dims_%mxdlqp,dims_%mxdtyp))
  allocate(pseudo_%iecut(3,dims_%mxdtyp))

  allocate(pseudo_%vkbraw(-2:dims_%mxdlqp,0:2*LMAX+1,-1:1,dims_%mxdtyp))

  allocate(atorb_%nqwf(dims_%mxdtyp))
  allocate(atorb_%delqwf(dims_%mxdtyp))
  allocate(atorb_%n_bsets(dims_%mxdtyp))
  allocate(atorb_%norbat(dims_%mxdset,dims_%mxdtyp))
  allocate(atorb_%lorb(dims_%mxdlao,dims_%mxdset,dims_%mxdtyp))
  allocate(atorb_%wvfao(-2:dims_%mxdlqp,dims_%mxdlao,dims_%mxdset,dims_%mxdtyp))

! gets the atomic orbitals for all basis sets

  call read_pseudo(ipr, author,                                          &
       pseudo_%ealraw, pseudo_%nqnl, pseudo_%delqnl, pseudo_%vkbraw,     &
       pseudo_%nkb,pseudo_%vloc, pseudo_%dcor, pseudo_%dval,             &
       pseudo_%tauc_q, pseudo_%iecut,                                    &
       atorb_%latorb, atorb_%nqwf, atorb_%delqwf,                        &
       atorb_%n_bsets, atorb_%norbat,                                    &
       atorb_%lorb, atorb_%wvfao,                                        &
       crys_%ntype, crys_%natom, crys_%nameat,                           &
       pseudo_%zv, pseudo_%ztot,                                         &
       filename_%pseudo_path, filename_%pseudo_suffix,                   &
       filename_%itape_pseudo,                                           &
       dims_%mxdtyp, dims_%mxdlqp, dims_%mxdlao, dims_%mxdset)

  do nt = 1,crys_%ntype
  do l = 0,2*LMAX+1
    pseudo_%nkb(l,-1,nt) = 0
    pseudo_%nkb(l, 1,nt) = 0
  enddo
  enddo


  return

end subroutine cpw_read_pseudo
