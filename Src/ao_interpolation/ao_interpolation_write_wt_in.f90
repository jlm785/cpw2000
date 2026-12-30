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

!>  Writes the input file for WannierTools (wt.in)
!>
!>  \author       Carlos Loia Reis
!>  \version      5.14
!>  \date         before 2020, 30 December 2026.
!>  \copyright    GNU Public License v2



subroutine ao_interpolation_write_wt_in(mtb,                             &
    ztot, adot, ntype, natom, nameat, rat,                               &
    n_bsets, jbset, norbat, lorb,                                        &
    mxdtyp, mxdatm, mxdlao, mxdset)

! Written by Carlos Lois Reis at an unknown date.
! Documentation, indentation, 7 October 2024. JLM
! Modified, length of label. 24 September 2025. JLM
! Documentation, missing or incomplete argument description. 28 September 2026. JLM+claude
! Constants updated to CODATA 2022 (HARTREE, EV replaced by HARTREE). 3 October 2026. JLM+claude
! Several atomic basis sets, n_bsets, jbset, mxdset. 16 October 2026. JLM+claude WARNING NEW API
! Package = 'QE', delimited strings (gfortran did not read Hrfile), orbital names of the basis
!   set, E_FERMI = top of the valence bands on the MTB grid (mtb%eref was 0 without the
!   unfolded bands). 30 December 2026. JLM+claude
!
! wt.in agrees with mtb_hr.dat of ao_interpolation_write_hr: the orbitals are listed atom by
! atom (atoms in the order of ATOM_POSITIONS), inside each atom in the order of the basis set
! with m = -l,...,l of ylm_rc (p: py pz px, d: dxy dyz dz2 dxz dx2-y2).  With spin-orbit, spin
! up and spin down of each orbital are in succession: WannierTools puts them in its order (all
! spin up, then all spin down) with Package = 'QE' (readHmnR.f90, reorder_wannierbasis); the
! default Package = 'VASP' expects that order already in hr.dat.

  use NonOrthoInterp

  implicit none

  integer, parameter            :: REAL64 = selected_real_kind(12)

  type (noiData_t) :: mtb                                                !<  see NonOrthoInterp

! input


  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of number of atoms of a given type
  integer, intent(in)                ::  mxdlao                          !<  array dimension of orbital per atom type
  integer, intent(in)                ::  mxdset                          !<  array dimension for number of atomic basis sets

  real(REAL64), intent(in)           ::  ztot                            !<  total charge density (electrons/cell)


  real(REAL64), intent(in)           ::  adot(3,3)                       !<  metric in direct space
  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  character(len=2)                   ::  nameat(mxdtyp)                  !<  chemical symbol for the type i
  real(REAL64), intent(in)           ::  rat(3,mxdatm,mxdtyp)            !<  k-th component (in lattice coordinates) of the position of the n-th atom of type i

  integer, intent(in)                ::  n_bsets(mxdtyp)                 !<  number of basis sets for atom k
  integer, intent(in)                ::  jbset(mxdtyp)                   !<  basis set chosen for atom k
  integer, intent(in)                ::  norbat(mxdset,mxdtyp)           !<  number of atomic orbitals for basis set nb and atom k
  integer, intent(in)                ::  lorb(mxdlao,mxdset,mxdtyp)      !<  angular momentum of orbital n of basis nb of atom k

! local variables

  real(REAL64)         ::  avec(3,3), bvec(3,3)
  integer              ::  ntotal_atoms, nproj, numoccupied
  integer              ::  itype, iatom, k, iline
  integer              ::  l, m, i1, i2, i3
  integer              ::  ib                                            !  basis set used, consistent with atomic_orbital_c16

  character(len=40)    ::  hrfile
  character(len=10)    ::  package
  logical              ::  BulkBand_calc
  integer              ::  soc
  real(REAL64)         ::  e_fermi
  real(REAL64)         ::  evbm                                        !  top of the valence bands (Hartree)
  real(REAL64)         ::  rkpt(3)
  real(REAL64), allocatable  ::  ev(:)

  character(len=10)    ::  orb_name(-3:3,0:3)                          !  name of the real harmonic m (ylm_rc) of angular momentum l

  integer              ::  nlines,ndum
  real(REAL64)         ::  k_start(3), k_end(3)
  character(len=10)     ::  label_start, label_mid, label_end

! constants

  real(REAL64), parameter     ::  HARTREE = 27.211386246_REAL64
  real(REAL64), parameter     ::  ZERO = 0.0_REAL64, UM = 1.0_REAL64

! namelists   I do not like them...

  namelist /tb_file/ hrfile, package
  namelist /control/ BulkBand_calc
  namelist /system/ soc, e_fermi, numoccupied

! names of the real harmonics of ylm_rc (m = -l,...,l), spelled as in WannierTools

  orb_name(:,:) = " "
  orb_name( 0,0) = "s"
  orb_name(-1,1) = "py"
  orb_name( 0,1) = "pz"
  orb_name( 1,1) = "px"
  orb_name(-2,2) = "dxy"
  orb_name(-1,2) = "dyz"
  orb_name( 0,2) = "dz2"
  orb_name( 1,2) = "dxz"
  orb_name( 2,2) = "dx2-y2"
  orb_name(-3,3) = "fy(3x2-y2)"
  orb_name(-2,3) = "fxyz"
  orb_name(-1,3) = "fyz2"
  orb_name( 0,3) = "fz3"
  orb_name( 1,3) = "fxz2"
  orb_name( 2,3) = "fz(x2-y2)"
  orb_name( 3,3) = "fx(x2-3y2)"

! delimited strings in the namelists (gfortran does not read them without delimiters)

  open(unit=22, file="wt.in", form="formatted", delim="APOSTROPHE")

  hrfile  = "mtb_hr.dat"

! spin up and spin down of each orbital in succession in mtb_hr.dat

  package = "QE"
  BulkBand_calc = .TRUE.

! input needed here

  if(mtb%lso == 1) then
    soc = 1
    numoccupied = nint(ztot)
  else
    soc = 0
    numoccupied = nint(ztot)/2
  endif

! top of the valence bands on the grid of the MTB calculation

  allocate(ev(mtb%nband))

  evbm = ZERO
  if(numoccupied > 0 .and. numoccupied <= mtb%nband) then
    do i1 = 1,mtb%fiData%mp_grid(1)
    do i2 = 1,mtb%fiData%mp_grid(2)
    do i3 = 1,mtb%fiData%mp_grid(3)
      rkpt(1) = (UM*(i1-1)) / mtb%fiData%mp_grid(1)
      rkpt(2) = (UM*(i2-1)) / mtb%fiData%mp_grid(2)
      rkpt(3) = (UM*(i3-1)) / mtb%fiData%mp_grid(3)
      call NonOrthoInterpRun(mtb, rkpt, ev)
      if(i1 == 1 .and. i2 == 1 .and. i3 == 1) evbm = ev(numoccupied)
      if(ev(numoccupied) > evbm) evbm = ev(numoccupied)
    enddo
    enddo
    enddo
  else
    write(6,*)
    write(6,*) '   WARNING in ao_interpolation_write_wt_in:  E_FERMI = 0,'
    write(6,*) '   number of occupied bands ', numoccupied, ' basis size ', mtb%nband
    write(6,*)
  endif

  deallocate(ev)

  e_fermi = evbm * HARTREE

  write(6,*)
  write(6,'("   E_FERMI of wt.in (top of the valence bands on the ",3i4," grid) = ",f12.5," eV")') &
      mtb%fiData%mp_grid(:), e_fermi
  write(6,*)

  write(22,nml=tb_file)
  write(22,nml=control)
  write(22,nml=system)

  call adot_to_avec_sym(adot,avec,bvec)

  write(22,'("LATTICE")')
  write(22,'("Bohr")')

  write(22,'(3f14.8)') (avec(k,1),k=1,3)
  write(22,'(3f14.8)') (avec(k,2),k=1,3)
  write(22,'(3f14.8)') (avec(k,3),k=1,3)

  write(22,*)

  ntotal_atoms = 0
  do itype=1, ntype
  do iatom=1, natom(itype)
    ntotal_atoms = ntotal_atoms + 1
  enddo
  enddo

  write(22,'("ATOM_POSITIONS")')
  write(22,'(i5)') ntotal_atoms
  write(22,'("Direct")')
  do itype=1, ntype
  do iatom=1, natom(itype)
      write(22,'(a2, 3f14.8)') nameat(itype), rat(:,iatom,itype)
  enddo
  enddo

  write(22,*)

  write(22,'("PROJECTORS")')
!  write(22,'(50i5)') ((norbat(i), i=1, ntype),
  do itype=1, ntype
  do iatom=1, natom(itype)

    nproj = 0
    ib = max(1,min(jbset(itype),n_bsets(itype)))
    do k = 1,  norbat(ib,itype)
      nproj = nproj + (2*lorb(k,ib,itype) +1)
    enddo

    write(22,'(i5)', advance='no') nproj
  enddo
  enddo


  write(22,*)

! orbital names of each atom, in the order of mtb_hr.dat

  do itype=1, ntype
  do iatom=1, natom(itype)

    ib = max(1,min(jbset(itype),n_bsets(itype)))

    write(22,'(a2)', advance='no') nameat(itype)
    do k = 1,  norbat(ib,itype)
      l = lorb(k,ib,itype)
      do m = -l,l
        if(l <= 3) then
          write(22,'(1x,a)', advance='no') trim(orb_name(m,l))
        else
          write(22,'(1x,a)', advance='no') 'l>3'
        endif
      enddo
    enddo
    write(22,*)

  enddo
  enddo


  label_start='          '
  label_mid  ='          '
  label_end  ='          '

! band lines
  open(unit=44, file="BAND_LINES.DAT", form="formatted")
  read(44,*) nlines, ndum

  write(22,*)
  write(22,'("KPATH_BULK")')
  write(22,*) nlines

  do iline=1, nlines
    read(44,*) k_start(1),k_start(2),k_start(3), k_end(1),k_end(2),k_end(3), ndum, label_start, label_mid, label_end
    write(22,'(a10,2x,3f14.8,2x,a10,2x, 3f14.8)') label_start, k_start, label_end, k_end
  enddo

  close(unit=44)

  write(22,*)
  write(22,'("SURFACE")')
  write(22,'("1 0 0 ")')
  write(22,'("0 1 0 ")')
  write(22,*)

  close(unit=22)

  return

end subroutine ao_interpolation_write_wt_in
