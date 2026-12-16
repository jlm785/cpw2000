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

!>  Reads the parameters of the calculation and descritpion of the crystal
!>  from the "io" file (default PW_RHO_V.DAT)
!>
!>  The format of the file evolved with time.  The version of the
!>  format is identified from the records and returned in fversion:
!>
!>  2013.0   first record ntype, ng, ns, mxdl, sixth record pwline (December 2013)
!>  2013.1   sixth record pwline, title, subtitle (August 2014)
!>  2013.2   sixth record meta_pwdat, meta_cpw2000 (January 2017)
!>  2021.0   ntrans, mxdlao in the first record, symmetry operations (September 2021)
!>  2021.1   efermi in the fifth record (November 2021)
!>  2026.0   mxdset in the first record, several atomic basis sets
!>           (only used in development, not recognized)
!>  2026.1   core kinetic energy density, vtau for the generalized
!>           Kohn-Sham meta-GGA (October 2026)
!>  2026.2   mpgrid, mpshift at the end of the fifth record, general
!>           Monkhorst-Pack mesh (November 2026)
!>  2026.3   MeshCutoff at the end of the fifth record (0 if absent),
!>           the atomic masses (one per atom) at the end of the records
!>           with the atomic positions, G-space is the sphere of the
!>           density of the wave-functions (November 2026)
!>
!>  nx,ny,nz,sx,sy,sz are the box of the mesh (see kgrid_box).  For files
!>  before 2026.2 the mesh is diagonal, mpgrid = diag(nx,ny,nz) and
!>  mpshift = (sx,sy,sz).
!>  The atomic basis set is written since 2014.  Before 2021.0 the
!>  maximum number of atomic orbitals mxdlao is not in the file
!>  and is taken as 4 (hardcoded value until December 2015).
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         May 16, 2014, 15 December 2026.
!>  \copyright    GNU Public License v2

subroutine pw_rho_v_in_crystal_calc(io, fversion,                        &
         pwline, title, subtitle, meta_cpw2000,                          &
         author, flgscf, flgdal, emax, teleck,                           &
         nx,ny,nz, sx,sy,sz, mpgrid, mpshift, nband, alatt, efermi,      &
         ng, ns,                                                         &
         ntrans, mtrx, tnp,                                              &
         adot, ntype, natom, nameat, rat,                                &
         mxdtyp,mxdatm,mxdgve,mxdnst,mxdlqp)

! This subroutines reads the first part of file io,
! prints calculation flags other information
! and returns the crystal geometry.
! If allocated space is not correct stops the calculation.

! Written May 26 2014. JLM
! Splitted from code written January 12, 2014. JLM
! Modified pwline,title,subtitle, 1 August 2014. JLM
! Modified, meta_cpw2000, author,nx,etc, January 10, 2017. JLM
! Modified, documentation, spacegroup, 31 December 2020. JLM
! Modified, meta_cpw2000 has information if file is old style, 15 February 2022. JLM
! Modified, size of author, 13 January 2024.
! Modified, back compatibility with old files. adjustl. 23 february 2024. JLM
! Modified, printing of the information about the xc functional. 25 November 2025. JLM
! Documentation, one argument per declaration. 28 September 2026. JLM+claude
! fversion, version of the file format. 13 October 2026. JLM+claude WARNING NEW API
! mpgrid, mpshift, version 2026.2. 20 November 2026. JLM+claude WARNING NEW API
! version 2026.3, ecutxcmesh and atomic masses read but not returned. 27 November 2026. JLM+claude
! author without leading blanks and in capitals (old files), as the xc routines compare it with ==. 8 December 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer


  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdatm                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdgve                          !<  array dimension for g-space vectors
  integer, intent(in)                ::  mxdnst                          !<  array dimension for g-space stars
  integer, intent(in)                ::  mxdlqp                          !<  array dimension for local potential

  integer, intent(in)                ::  io                              !<  number of tape to which the pseudo is added.

! output

  character(len=6), intent(out)      ::  fversion                        !<  version of the file format (2013.0, ..., 2026.3)

  character(len=60), intent(out)     ::  pwline                          !<  identification of the calculation
  character(len=50), intent(out)     ::  title                           !<  title for plots
  character(len=140), intent(out)    ::  subtitle                        !<  title for plots
  character(len=250), intent(out)    ::  meta_cpw2000                    !<  metadata from cpw2000

  integer, intent(out)               ::  ntrans                          !<  number of symmetry operations in the factor group
  integer, intent(out)               ::  mtrx(3,3,48)                    !<  rotation matrix (in reciprocal lattice coordinates) for the k-th symmetry operation of the factor group
  real(REAL64), intent(out)          ::  tnp(3,48)                       !<  2*pi* i-th component (in lattice coordinates) of the fractional translation vector associated with the k-th symmetry operation of the factor group

  real(REAL64), intent(out)          ::  adot(3,3)                       !<  metric in direct space
  integer, intent(out)               ::  ntype                           !<  number of types of atoms
  integer, intent(out)               ::  natom(mxdtyp)                   !<  number of atoms of type i
  character(len=2), intent(out)      ::  nameat(mxdtyp)                  !<  chemical symbol for the type i
  real(REAL64), intent(out)          ::  rat(3,mxdatm,mxdtyp)            !<  k-th component (in lattice coordinates) of the position of the n-th atom of type i

  integer, intent(out)               ::  ng                              !<  total number of g-vectors with length less than gmax
  integer, intent(out)               ::  ns                              !<  number os stars with length less than gmax

! information about the calculation

  character(len=4), intent(out)      ::  author                          !<  type of xc wanted (CA=PZ , PW92 , PBE)
  character(len=6), intent(out)      ::  flgscf                          !<  type of self consistent field and diagonalization
  character(len=4), intent(out)      ::  flgdal                          !<  whether the dual approximation is used
  real(REAL64), intent(out)          ::  emax                            !<  kinetic energy cutoff of plane wave expansion (Hartree).
  real(REAL64), intent(out)          ::  teleck                          !<  electronic temperature (in Kelvin)

  integer, intent(out)               ::  nband                           !<  target for number of bands
  integer, intent(out)               ::  nx                              !<  divisions of Brillouin zone for integration (Monkhorst-Pack), direction 1
  integer, intent(out)               ::  ny                              !<  divisions of Brillouin zone for integration (Monkhorst-Pack), direction 2
  integer, intent(out)               ::  nz                              !<  divisions of Brillouin zone for integration (Monkhorst-Pack), direction 3
  real(REAL64), intent(out)          ::  sx                              !<  shift of points in division of Brillouin zone for integration (Monkhorst-Pack), direction 1
  real(REAL64), intent(out)          ::  sy                              !<  shift of points in division of Brillouin zone for integration (Monkhorst-Pack), direction 2
  real(REAL64), intent(out)          ::  sz                              !<  shift of points in division of Brillouin zone for integration (Monkhorst-Pack), direction 3
  integer, intent(out)               ::  mpgrid(3,3)                     !<  supercell of the Monkhorst-Pack mesh,  A_i = sum_j mpgrid(i,j) a_j  (line i of kgrid_Monkhorst_Pack)
  real(REAL64), intent(out)          ::  mpshift(3)                      !<  shift of the mesh in units of the reciprocal vectors of the supercell
  real(REAL64), intent(out)          ::  alatt                           !<  lattice constant
  real(REAL64), intent(out)          ::  efermi                          !<  eigenvalue of highest occupied state (T=0) or fermi energy (T/=0), Hartree

! other local variables

  character(len=9 )   ::  bdate
  character(len=8)    ::  btime
  integer             ::  mxdl
  integer             ::  mxdlao, mxdset                                 !  not used here
  character(len=140)  ::  line140
  character(len=250)  ::  line250
  integer             ::  ioerr, ioerr2
  real(REAL64)        ::  ecutxcmesh                                          !  MeshCutoff (Hartree), 0 if absent (version 2026.3)
  real(REAL64), allocatable  ::  amass(:)                                !  atomic masses (version 2026.3), not returned yet
  logical             ::  ldiag

! parameter

  real(REAL64), parameter ::  ZERO = 0.0_REAL64

! counters

  integer    ::  i, j, k


! reads the first record from the file, which identifies the main version

  read(io,iostat = ioerr) ntype, ng, ns, mxdl, ntrans, mxdlao, mxdset
  if(ioerr == 0) then
    fversion = '2026.1'
  else
    backspace(io)
    read(io,iostat = ioerr) ntype, ng, ns, mxdl, ntrans, mxdlao
    if(ioerr == 0) then
      fversion = '2021.0'
    else
      backspace(io)
      read(io) ntype, ng, ns, mxdl
      ntrans = 0
      fversion = '2013.0'
    endif
  endif

  if(fversion /= '2013.0') then
    if(ntrans > 48 .or. ntrans < 1) then
      write(6,*)
      write(6,'("  STOPPED in in_v_rho")')
      write(6,'("  ntrans = ",i8)') ntrans

      stop 42

    endif
  endif

  if(ntype > mxdtyp) then
    write(6,*)
    write(6,'("  STOPPED in in_v_rho")')
    write(6,'("  ntype = ",i8," is greater than mxdtyp =",i8)')     &
         ntype,mxdtyp

    stop 43

  endif

  if(ng > mxdgve) then
    write(6,*)
    write(6,'("  STOPPED in in_v_rho")')
    write(6,'("  ng = ",i8," is greater than mxdgve =",i8)') ng, mxdgve

    stop 44

  endif

  if(ns > mxdnst) then
    write(6,*)
    write(6,'("  STOPPED in in_v_rho")')
    write(6,'("  ns = ",i8," is greater than mxdnst =",i8)') ns, mxdnst

    stop 45

  endif

  if(mxdl > mxdlqp) then
    write(6,*)
    write(6,'("  STOPPED in in_v_rho")')
    write(6,'("  mxdl = ",i8," is greater than mxdlqp =",i8)')           &
         ns, mxdnst

    stop 46

  endif

  read(io) (natom(i),i=1,ntype)
  do i=1,ntype
    if(natom(i) > mxdatm) then
      write(6,*)
      write(6,'("  STOPPED in in_v_rho")')
      write(6,'("  for atom type ",i4," natom = ",i8," is ",             &
        &   "greater than mxdatm =",i8)') i, natom(i), mxdatm

      stop 47

    endif
  enddo

  read(io) bdate,btime
  write(6,'("  The data file was written on ",a9," at ",a8)')            &
              bdate,btime

  read(io,iostat = ioerr) author,flgscf,flgdal

  if(ioerr /= 0) then
    backspace(io)
    read(io,iostat = ioerr2) author(1:3),flgscf,flgdal
    author(4:4) = ' '
  endif

  author = adjustl(author)
  call chrcap(author,4)

! allows ease of adding new functionals

  call xc_author_print(author)

  if(flgscf(5:6) /= 'PW') then
    write(6,*)
    write(6,'("  The SCF flag is:   ",a6)') flgscf
    write(6,*)
    write(6,*) '  The calculation may have used a restricted basis'
  endif
  if(flgdal /= '    ') then
    if(flgdal == 'DUAL') then
      write(6,*)
      write(6,*) '  The full dual approximation was used'
    else
      write(6,*)
      write(6,'("  The partial dual approximation was used ",a4)') flgdal
    endif
  endif

! backcompatibilty blues

  ecutxcmesh = ZERO
  ioerr = 1
  if(fversion == '2026.1') then
    read(io,iostat = ioerr) emax, teleck, nx,ny,nz, sx,sy,sz,            &
          nband, alatt, efermi,                                          &
          ((mpgrid(i,j),j=1,3),i=1,3), (mpshift(i),i=1,3), ecutxcmesh
    if(ioerr == 0) then
      fversion = '2026.3'
    else
      ecutxcmesh = ZERO
      backspace(io)
      read(io,iostat = ioerr) emax, teleck, nx,ny,nz, sx,sy,sz,          &
            nband, alatt, efermi,                                        &
            ((mpgrid(i,j),j=1,3),i=1,3), (mpshift(i),i=1,3)
      if(ioerr == 0) then
        fversion = '2026.2'
      else
        backspace(io)
      endif
    endif
  endif

  if(fversion /= '2026.2' .and. fversion /= '2026.3') then

    read(io,iostat = ioerr) emax, teleck, nx,ny,nz, sx,sy,sz, nband, alatt, efermi

    if(ioerr == 0) then
      if(fversion == '2021.0') fversion = '2021.1'
    else
      efermi = -1000.0
      backspace(io)
      read(io,iostat = ioerr2) emax, teleck, nx,ny,nz, sx,sy,sz, nband, alatt
      if(ioerr2 /= 0) then
        nband = 0
        alatt = -1.0
        backspace(io)
        read(io) emax, teleck, nx,ny,nz, sx,sy,sz
      endif
    endif

!   older files have a diagonal mesh

    do j = 1,3
    do i = 1,3
      mpgrid(i,j) = 0
    enddo
    enddo
    mpgrid(1,1) = nx
    mpgrid(2,2) = ny
    mpgrid(3,3) = nz
    mpshift(1) = sx
    mpshift(2) = sy
    mpshift(3) = sz

  endif


  write(6,*)
  write(6,'("  The energy cutoff for wave-function kinetic ",            &
     &  "energy was ",f12.3," Hartree")') emax
  if(ecutxcmesh > ZERO) then
    write(6,'("  The cutoff of the mesh for exchange and correlation ",  &
       &  "was ",f12.3," Hartree")') ecutxcmesh
  endif
  if(teleck > 0.1) then
    write(6,*)
    write(6,'("  The electronic temperature was ",f12.3," K")') teleck
  endif
  ldiag = .TRUE.
  do j = 1,3
  do i = 1,3
    if(i /= j .and. mpgrid(i,j) /= 0) ldiag = .FALSE.
  enddo
  enddo

  write(6,*)
  if(ldiag) then
    write(6,'("  The Brillouin zone integrations were done on a ",       &
      &   "Monkhorst-Pack grid of",i5," x ",i5," x ",i5,                 &
      &   "    points")') nx,ny,nz
    write(6,'("  with a shift of",3f10.3)') sx,sy,sz
  else
    write(6,'("  The Brillouin zone integrations were done on a ",       &
      &   "general Monkhorst-Pack grid (supercell, shift)")')
    do i = 1,3
      write(6,'(8x,3i6,3x,f10.3)') (mpgrid(i,j),j=1,3), mpshift(i)
    enddo
  endif

! In current code line250 == meta_cpw2000.   However that was not true
! in earlier codes.  Back compatibility makes this awkward.
! Both are kept for lazyness of cleaning up the code...

  read(io,iostat = ioerr) line250, meta_cpw2000

  if(ioerr == 0) then
    if(fversion == '2013.0') fversion = '2013.2'
    pwline = line250(1:60)
    title = line250(61:110)
    subtitle = line250(111:250)
    write(6,*)
    write(6,'("  The metadata of the crystal structure file was:")')
    write(6,*) pwline, title, subtitle
    write(6,'("  The metadata of the cpw calculation was:")')
    write(6,*) meta_cpw2000
    write(6,*)
  else
    do i = 1,250
      meta_cpw2000(i:i) = ' '
    enddo
    do i = 1,140
      subtitle(i:i) = ' '
    enddo
    do i = 1,50
      title(i:i) = ' '
    enddo
    do i = 1,60
      pwline(i:i) = ' '
    enddo
    backspace(io)
    read(io,iostat = ioerr2) line140
    if(ioerr2 == 0) then
      fversion = '2013.1'
      pwline = line140(1:60)
      title = line140(61:110)
      subtitle = line140(111:140)
      meta_cpw2000(1:140) = line140
      write(6,*)
      write(6,'("  The metadata of the crystal structure file was:")')
      write(6,*) pwline, title, subtitle
      write(6,*)
    else
      backspace(io)
      read(io) pwline
      meta_cpw2000(1:60) = pwline
      write(6,*)
      write(6,'("  The old identifier of the input file was:")')
      write(6,*) pwline
    endif
  endif

  write(6,'("  The version of the file format is ",a6)') fversion
  write(6,*)

! old files do not have spacegroup information

  if(ntrans == 0) then

    read(io) ((adot(i,j),i=1,3),j=1,3)
  else
    read(io) ( (adot(i,j),i=1,3),j=1,3 ),                                &
             ( ((mtrx(i,j,k),j=1,3),i=1,3), k=1,ntrans ),                &
             ( (tnp(i,k),i=1,3), k=1,ntrans )

  endif

  read(io) (nameat(i),i=1,ntype)

  if(fversion == '2026.3') then
    allocate(amass(mxdatm))
    do i=1,ntype
      read(io) ((rat(j,k,i),j=1,3),k=1,natom(i)), (amass(k),k=1,natom(i))
    enddo
    deallocate(amass)
  else
    do i=1,ntype
      read(io) ((rat(j,k,i),j=1,3),k=1,natom(i))
    enddo
  endif

  return

end subroutine pw_rho_v_in_crystal_calc
