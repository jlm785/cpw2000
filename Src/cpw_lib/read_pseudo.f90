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

!>  reads the Fourier pseudo potentials and the
!>  atomic core and valence charge densities from
!>  files whose name depend on the chemical symbol.
!>  it then computes the same quantities on the prototype
!>  g-vectors.
!>  It also reads atomic basis sets and partial core kinetic energy,
!>  and the suggested cutoffs in the title of the file.
!>
!>  \author       Jose Luis Martins
!>  \version      5.14
!>  \date         1980s, 20 December 2026.
!>  \copyright    GNU Public License v2

subroutine read_pseudo(ipr, author,                                      &
      ealraw, nqnl, delqnl, vkbraw, nkb, vloc, dcor, dval, tauc_q,       &
      iecut,                                                             &
      latorb, nqwf, delqwf,                                              &
      n_bsets, norbat, lorb, wvfao,                                      &
      ntype, natom, nameat, zv, ztot,                                    &
      pseudo_path, pseudo_suffix, itape_pseudo,                          &
      mxdtyp, mxdlqp, mxdlao, mxdset)

! adapted from Sverre Froyen plane wave program
! adapted from version 4.36 of pseukb.
! Written January 30 2008. jlm
! modified for f90, 16 June 2012. jlm
! style modifications, 7 January 2014. jlm
! modified, vkb dimensions, March 31, 2014. jlm
! modified, so pseudos for non-so file. April 12 2014. JLM
! modified, delqwf in wvfao. September 13, 2015. JLM
! Modified, documentation, January 2020. JLM
! Modified, eorbwv, 29 November 2021. JLM
! Modified, polarization orbitals of f not processed. 2 December 2021. JLM
! Modified, Perdew-Wang (1992) not flagged as unsupported. 12 January 2024. JLM
! Modified, ititle -> psdtitle, useless but for consistency. 20 February 2025. JLM
! Modified, filenames for pseudos. 10 October 2025. JLM
! Reads more than one atomic basis set. 18 February 2026. JLM
! Reads the partial core kinetic energy density. 3 March 2026. JLM
! norbat(NB,nt) > mxdlao. 18 October 2026. JLM
! Stops if the unit for the pseudopotential is already in use. 11 November 2026. JLM+claude
! iecut, suggested cutoffs ecb=, ecp=, ect= in the title. 27 November 2026. JLM+claude WARNING NEW API
! Warning for meta-GGA with tau from psi and a file without core tau. 7 December 2026. JLM+claude
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer
! Two projectors per angular momentum: an l listed twice in the file goes to channel l+LMAX+1
!   of vkbraw and nkb (dimension 0:2*LMAX+1). 20 December 2026. claude
! Comments on the relativistic format. 29 December 2026. JLM+claude
!
! The third index of nkb and vkbraw is -1 for j = l-1/2, +1 for j = l+1/2 and 0 for the
! scalar-relativistic projector, from the three lists of the file header (nkb is the sign
! of the projector, 0 if there is none).  For l > 0 a relativistic file (irel = 'rel') has
! two columns, written by atom_kb_psd_out_four of the pseudopotential generator,
!     c1 = (l chi_- + (l+1) chi_+) / (2l+1),      c2 = 2 (chi_+ - chi_-) / (2l+1),
! chi_- and chi_+ the j = l-1/2 and j = l+1/2 projectors (each with its own sign), so
!     chi_- = c1 - (l+1) c2 / 2,      chi_+ = c1 + l c2 / 2.
! c1 is used as the scalar-relativistic projector.  For l = 0 there is only j = 1/2 (one
! column, the same in the three slots).  A non-relativistic file gives the same projector
! and sign in the three slots (j = l-1/2 only for l > 0).


  implicit none
  integer, parameter          :: REAL64 = selected_real_kind(12)
  integer, parameter          :: LMAX = 3                                !  hard coded max ang. mom.

! input

  integer, intent(in)                ::  mxdtyp                          !<  array dimension of types of atoms
  integer, intent(in)                ::  mxdlqp                          !<  array dimension for local potential
  integer, intent(in)                ::  mxdlao                          !<  array dimension of orbital per atom type
  integer, intent(in)                ::  mxdset                          !<  dimension for number of atomic basis sets

  integer, intent(in)                ::  ipr                             !<  should be equal to one if information is to be printed.
  character(len=*), intent(in)       ::  author                          !<  type of correlation
  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  character(len=2), intent(in)       ::  nameat(mxdtyp)                  !<  chemical symbol for the type i

  character(len=200), intent(in)     ::  pseudo_path                     !<  path to pseudopotentials
  character(len=50), intent(in)      ::  pseudo_suffix                   !<  suffix for the pseudopotentials
  integer, intent(in)                ::  itape_pseudo                    !<  tape number to read pseudo

! output

  real(REAL64), intent(out)          ::  ealraw                          !<  G=0 contrib. to the total energy. (non norm. to vcell,hartree)
  integer, intent(out)               ::  nqnl(mxdtyp)                    !<  number of points for pseudo interpolation for atom k
  real(REAL64), intent(out)          ::  delqnl(mxdtyp)                  !<  step used in the pseudo interpolation for atom k
  real(REAL64), intent(out)       ::  vkbraw(-2:mxdlqp,0:2*LMAX+1,-1:1,mxdtyp)  !<  (1/q**l) * kb nonlocal pseudo. for atom k, ang. mom. l. (non normalized to vcell, hartree)
  integer, intent(out)               ::  nkb(0:2*LMAX+1,-1:1,mxdtyp)     !<   kb pseudo.  normalization for atom k, ang. mom. l
  real(REAL64), intent(out)          ::  vloc(-1:mxdlqp,mxdtyp)          !<  local pseudopotential for atom k (hartree)
  real(REAL64), intent(out)          ::  dcor(-1:mxdlqp,mxdtyp)          !<  core charge density for atom k
  real(REAL64), intent(out)          ::  dval(-1:mxdlqp,mxdtyp)          !<  valence charge density for atom k

  real(REAL64), intent(out)          ::  tauc_q(-1:mxdlqp,mxdtyp)        !<  partial core kinetic energy density  (hartree/bohr^3)

  integer, intent(out)               ::  iecut(3,mxdtyp)                 !<  suggested cutoffs (Hartree) for atom k: bands, pressure (plane-waves), partial core tau (mesh), -1 if absent

  logical, intent(out)               ::  latorb                          !<  indicates if all atoms have information about atomic orbitals

  integer, intent(out)               ::  nqwf(mxdtyp)                    !<  number of points for wavefunction interpolation for atom k
  real(REAL64), intent(out)          ::  delqwf(mxdtyp)                  !<  step used in the wavefunction interpolation for atom k

  integer, intent(out)               ::  n_bsets(mxdtyp)                 !<  number of basis sets for each atom k
  integer, intent(out)               ::  norbat(mxdset,mxdtyp)           !<  number of atomic orbitals for basis set nb and atom k

  integer, intent(out)               ::  lorb(mxdlao,mxdset,mxdtyp)      !<  angular momentum of orbital n of basis nb of atom k
  real(REAL64), intent(out)          ::  wvfao(-2:mxdlqp,mxdlao,mxdset,mxdtyp)  !<  (1/q**l) * wavefunction for atom k, basis nb, ang. mom. l (non normalized to vcell)

  real(REAL64), intent(out)          ::  zv(mxdtyp)                      !<  valence of atom with type i
  real(REAL64), intent(out)          ::  ztot                            !<  total charge density (electrons/cell)

! vloc,dcor,dval contains the fourier transform for q=i*delq
! vkbraw contains (1/q**l) * the fourier transform for q=i*delq
! wvfao contains (1/q**l) * the fourier transform for q=i*delqwf

! local variables

  character(len=255)       :: fnam
  integer                  :: it                !  tape number
  logical                  :: lopen             !  unit it already in use
  character(len=2)         :: namel, icorr, icorrt
  character(len=3)         :: irel
  character(len=4)         :: icore
  character(len=60)        :: iray
  character(len=10)        :: psdtitle(20)

  integer                  :: izv,nql,norb(-1:1),lo(2*LMAX+2,-1:1)
  integer                  :: ich(2*LMAX+2,-1:1)                         !  channel of projector j: l (first) or l+LMAX+1 (second)
  real(REAL64)             :: ealpha,delql,vql0,fac
  real(REAL64)             :: eorb(0:2*LMAX+1,-1:1)
  real(REAL64)             :: eorbwv(0:mxdlao)

  integer                  :: nskip

  integer                  :: ioerror
  character(len=512)       :: line                                       !  avoid backspace

  logical                  :: l2026                                      !  extended pseudo format from 2026
  character(len=4)         :: author4                                    !  author with 4 characters for xc_author_tau
  character(len=4)         :: xcbase                                     !  meta-GGA functional used in xc_mgga
  character(len=4)         :: tausrc                                     !  source of tau: 'PSI ', 'TF  ', 'TFVW', or 'NONE'
  logical                  :: ltauc                                      !  the file has a partial core kinetic energy density
  integer                  :: iz                                         !  atomic number

  integer                  :: iec                                        !  suggested cutoff

! constants

  real(REAL64), parameter  :: ZERO = 0.0_REAL64, UM = 1.0_REAL64
  character(len=4), parameter  :: ECNAME(3) = (/'ecb=', 'ecp=', 'ect='/)

! counters

  integer                  :: nt, n, j, m, l, mmax, nc,nb, jj, ic

! write heading

  if (ipr == 1) write(6,'(//," potentials :",/," ------------")')

  latorb = .TRUE.

  icorr = author(1:2)

  author4 = author
  call xc_author_tau(author4, xcbase, tausrc)

! start loop over atomic types

  ztot = ZERO
  ealpha = ZERO

  do nt = 1,ntype

    it = itape_pseudo + nt

!   open file

    call read_pseudo_get_path(nameat(nt), fnam, pseudo_path, pseudo_suffix)

    inquire(unit=it, opened=lopen)
    if(lopen) then
      write(6,*)
      write(6,*) '   STOPPED in read_pseudo'
      write(6,'("    unit ",i6," for the pseudopotential of ",a2,       &
         &      " is already in use")') it, nameat(nt)
      write(6,*) '   change TapeToReadPseudo in cpw.in'

      stop 52

    endif

    open(unit=it,file=fnam,status='old',form='formatted')

!   read heading

    psdtitle(1:20) = '          '
    line(1:512) = ' '

    read(it,'(a)',iostat=ioerror) line

!   check file is not corrupted in the first calls

    if(ioerror /= 0) then
      write(6,*)
      write(6,*) ' STOPPED in read_pseudo'
      write(6,*) ' incorrect pseudopotential file'

      stop 53

    endif

    read(line,'(1x,a2,1x,a2,1x,a3,1x,a4,1x,a60,1x,20a10)',iostat=ioerror)   &
          namel, icorrt, irel, icore, iray, psdtitle

    if(ioerror /= 0) then
      write(6,*)
      write(6,*) ' STOPPED in read_pseudo'
      write(6,*) ' incorrect pseudopotential file'

      stop 54

    endif

!   suggested cutoffs (Hartree) written by the generator (atom 6.2.0) after
!   the label of the tested pseudopotential: ecb= (bands), ecp= (pressure)
!   for the plane-waves, ect= (partial core kinetic energy density) for the mesh

    do j = 1,3
      iecut(j,nt) = -1
      if(psdtitle(11+j)(2:5) == ECNAME(j)) then
        read(psdtitle(11+j)(6:10),*,iostat=ioerror) iec
        if(ioerror == 0 .and. iec >= 0) iecut(j,nt) = iec
      endif
    enddo

    read(it,*) izv, nql, delql, vql0
    zv(nt) = izv*UM
    delqnl(nt) =delql

    if (ipr == 1) write(6,'(/,1x,a2,2x,a2,2x,a3,2x,a4,/,1x,a60,/,        &
      &     1x,20a10,/," nql=",i4," delql=",f9.4)')                      &
            namel, icorrt, irel, icore, iray, psdtitle, nql, delql

    if (nql > mxdlqp) then
      write(6,'("  Stopped in read_pseudo  reading data for ",a2,        &
      &      "  increase mxdlqp (potential) to ",i7)') nameat(nt),nql

      stop 55

    endif

    if (namel /= nameat(nt)) write(6,'("  *** warning in read_",         &
      &     "pseudo   chemical symbols do not match")')

    call chrcap(icorrt,2)
    if(icorrt /= icorr) write(6,'("  *** warning in read_pseudo",        &
      &   "  correlation potential does not match")')

!   sum up vql0 for the alpha energy
!   and zv for the total valence charge

    ealpha = ealpha + vql0*natom(nt)
    ztot = ztot + zv(nt)*natom(nt)

!   read pseudopotentials

    nqnl(nt) = nql

    do m = -1,1
      norb(m) = 0
    enddo
    if(irel == 'rel') then
      read(it,*) norb(0),norb(-1),norb(1)
      if(norb(1) > norb(0) .or. norb(-1) > norb(0)) then
        write(6,'("  WARNING in read_pseudo --- normal orbitals:",       &
          &      i5,"  spin orbitals:",2i5)') norb(0),norb(-1),norb(1)
      endif
    else
      read(it,*) norb(0)
    endif

    if(norb(0) > 2*LMAX+2 .or. norb(-1) > 2*LMAX+2 .or. norb(1) > 2*LMAX+2) then
      write(6,'("  stopped in read_pseudo  reading data for ",a2,        &
      &   "  program cannot accept more than ",i3," projectors")') nameat(nt), 2*LMAX+2

      stop 56

    endif

    if(irel == 'rel') then
      read(it,*) (lo(j,0),j=1,norb(0)),(lo(j,-1),j=1,norb(-1)),          &
                 (lo(j,1),j=1,norb(1))
    else
      read(it,*) (lo(j,0),j=1,norb(0))
    endif

    if(irel /= 'rel') then
      norb(1) = norb(0)
      do j=1,norb(0)
        lo(j,1) = lo(j,0)
      enddo
      nc = 0
      do j=1,norb(0)
        if(lo(j,0) /= 0) then
          nc = nc + 1
          lo(nc, -1) = lo(j,0)
        endif
        norb(-1) = nc
      enddo
    endif

    if(irel == 'rel') then
      mmax = 1
    else
      mmax = 0
    endif
    do m = -mmax,mmax
    do j = 1,norb(m)

      if(lo(j,m) > LMAX) then
        write(6,'("  stopped in read_pseudo  reading data for ",         &
          &    a2,"  program does noes not accept l=",i4,                &
          &    " in potential")')  nameat(nt),lo(j,m)

        stop 57

      endif
      if(lo(j,m) < 0) then
        write(6,'("  stopped in read_pseudo  reading data for ",         &
          &    a2,"  program does noes not accept negative l in",        &
          &    " potential")') nameat(nt)

        stop 58

      endif
    enddo
    enddo

!   channel of each projector: l for the first projector of l, l+LMAX+1 for the second

    do m = -1,1
    do j = 1,norb(m)
      ich(j,m) = lo(j,m)
      nc = 0
      do jj = 1,j-1
        if(lo(jj,m) == lo(j,m)) nc = nc + 1
      enddo
      if(nc > 1) then
        write(6,'("  stopped in read_pseudo  reading data for ",         &
          &    a2,"  more than two projectors for l=",i4)')  nameat(nt),lo(j,m)

        stop 59

      endif
      if(nc == 1) ich(j,m) = lo(j,m) + LMAX+1
    enddo
    enddo

    do m = -1,1
    do l = 0,2*LMAX+1
      nkb(l,m,nt) = 0
    enddo
    enddo


    if(irel == 'rel') then
      read(it,*) (nkb(ich(j,0),0,nt),j=1,norb(0)),                       &
                 (nkb(ich(j,-1),-1,nt),j=1,norb(-1)),                    &
                 (nkb(ich(j,1),1,nt),j=1,norb(1))
    else
      read(it,*) (nkb(ich(j,0),0,nt),j=1,norb(0))
    endif

    if(irel /= 'rel') then
      do j=1,norb(0)
        nkb(ich(j,1),1,nt) = nkb(ich(j,0),0,nt)
      enddo
      nc = 0
      do j=1,norb(0)
        if(lo(j,0) /= 0) then
          nc = nc + 1
          nkb(ich(nc,-1),-1,nt) = nkb(ich(j,0),0,nt)
        endif
      enddo
    endif


    do m=-1,1
    do j = 0,2*LMAX+1
      eorb(j,m) = ZERO
    enddo
    enddo
    if(irel == 'rel') then
      read(it,*) (eorb(ich(j,0),0),j=1,norb(0)),                         &
                 (eorb(ich(j,-1),-1),j=1,norb(-1)),                      &
                 (eorb(ich(j,1),1),j=1,norb(1))
    else
      read(it,*) (eorb(ich(j,0),0),j=1,norb(0))
    endif

!   reads the local potential vloc(-1 or 0,nt) should not be used!

    do j = 1,nql
      read(it,*) vloc(j,nt)
    enddo
    vloc(-1,nt) = vloc(1,nt)
    vloc(0,nt) = vloc(1,nt)

!   reads the non-local pseudopotential

    do l = 0,2*LMAX+1
    do j = -2,mxdlqp
      vkbraw(j,l,-1,nt) = ZERO
      vkbraw(j,l, 0,nt) = ZERO
      vkbraw(j,l, 1,nt) = ZERO
    enddo
    enddo
    do n = 1,norb(0)
      l = lo(n,0)
      ic = ich(n,0)
      if(irel == 'rel') then
        if(l == 0) then
          do j = 0,nqnl(nt)
            read(it,*) vkbraw(j,ic,0,nt)
            vkbraw(j,ic,-1,nt) = vkbraw(j,ic,0,nt)
            vkbraw(j,ic, 1,nt) = vkbraw(j,ic,0,nt)
          enddo
        else
          do j = 0,nqnl(nt)
            read(it,*) vkbraw(j,ic,0,nt),vkbraw(j,ic,1,nt)
            vkbraw(j,ic,-1,nt) = vkbraw(j,ic,0,nt) - ((l+1)*vkbraw(j,ic,1,nt))/2
            vkbraw(j,ic, 1,nt) = vkbraw(j,ic,0,nt) + (l*vkbraw(j,ic,1,nt))/2
          enddo
        endif
      else
        do j = 0,nqnl(nt)
          read(it,*) vkbraw(j,ic,0,nt)
          vkbraw(j,ic,-1,nt) = vkbraw(j,ic,0,nt)
          vkbraw(j,ic, 1,nt) = vkbraw(j,ic,0,nt)
        enddo

      endif

!     divides by 1/q**l

      if(l > 0) then
        do j = 1,nqnl(nt)
          fac = (j*delqnl(nt))**l
          vkbraw(j,ic,-1,nt) = vkbraw(j,ic,-1,nt) / fac
          vkbraw(j,ic, 0,nt) = vkbraw(j,ic, 0,nt) / fac
          vkbraw(j,ic, 1,nt) = vkbraw(j,ic, 1,nt) / fac
        enddo

        vkbraw(0,ic,-1,nt) = (4*vkbraw(1,ic,-1,nt) - vkbraw(2,ic,-1,nt)) / 3
        vkbraw(0,ic, 0,nt) = (4*vkbraw(1,ic, 0,nt) - vkbraw(2,ic, 0,nt)) / 3
        vkbraw(0,ic, 1,nt) = (4*vkbraw(1,ic, 1,nt) - vkbraw(2,ic, 1,nt)) / 3

      endif

      vkbraw(-1,ic,-1,nt) = vkbraw(1,ic,-1,nt)
      vkbraw(-1,ic, 0,nt) = vkbraw(1,ic, 0,nt)
      vkbraw(-1,ic, 1,nt) = vkbraw(1,ic, 1,nt)
      vkbraw(-2,ic,-1,nt) = vkbraw(2,ic,-1,nt)
      vkbraw(-2,ic, 0,nt) = vkbraw(2,ic, 0,nt)
      vkbraw(-2,ic, 1,nt) = vkbraw(2,ic, 1,nt)

    enddo
!   read core charge

    do j=1,nql
      read(it,*) dcor(j,nt)
    enddo
    dcor(-1,nt) = dcor(1,nt)
    dcor(0,nt) = dcor(1,nt) - (dcor(2,nt)-dcor(1,nt))/3

!   read valence charge

    do j=1,nql
      read(it,*) dval(j,nt)
    enddo
    dval(-1,nt) = dval(1,nt)
    dval(0,nt) = zv(nt)

!   reads the fourier transforms of the wavefunctions

    do nb = 1,mxdset
    do n = 1,mxdlao
    do j = -2,mxdlqp
      wvfao(j,n,nb,nt) = ZERO
    enddo
    enddo
    enddo

    line(1:512) = ' '
    read(it,'(a)',iostat=ioerror) line

    read(line,*,iostat=ioerror) nqwf(nt),delqwf(nt),norbat(1,nt), n_bsets(nt)


    l2026 = .TRUE.
    if(ioerror /= 0) then
      read(line,*,iostat=ioerror) nqwf(nt),delqwf(nt),norbat(1,nt)
      n_bsets(nt) = 1
      l2026 = .FALSE.
    endif


    if(nqwf(nt)-1 > mxdlqp) then
      write(6,'("  stopped in read_pseudo  reading data for ",           &
        &    a2,"  increase mxdlqp (wavefunction) to ",i7)')             &
          nameat(nt), nqwf(nt)-1

      stop 59

    endif
    if(norbat(1,nt) > mxdlao) then
      write(6,'("  stopped in read_pseudo  reading data for ",           &
        &    a2,"  program does not accept ",i4,                         &
        &    " orbitals (max",i4,")")') nameat(nt),norbat(1,nt),mxdlao

      stop 60

    endif

!   this part is convoluted but it is a way to keep back-compatibility
!   of the files with only one basis set


    do nb = 1,n_bsets(nt)

      if(l2026) then

        read(it,*) lorb(1,nb,nt), eorbwv(1), norbat(nb,nt)
        if(norbat(nb,nt) > mxdlao) then
          write(6,'("  stopped in read_pseudo  reading data for ",           &
            &    a2,i4,"  program does not accept ",i4,                      &
            &    " orbitals (max",i4,")")') nameat(nt), nb, norbat(nb,nt),mxdlao

          stop 61

        endif

      endif

      nskip = 0

      do n = 1,norbat(nb,nt)

        if(l2026) then
          if(n /= 1) read(it,*) lorb(n-nskip,nb,nt), eorbwv(n-nskip)
        else
          read(it,*) lorb(n-nskip,nb,nt), eorbwv(n-nskip)
        endif

        l = lorb(n-nskip,nb,nt)

        if(l < 0) then
          write(6,'("  stopped in read_pseudo  reading data for ",         &
            &    a2,"  program does noes not accept negative l in",        &
            &    " wavefunctions")') nameat(nt)

          stop 62

        endif

        if(l > LMAX) then
          write(6,'("  WARNING in read_pseudo  reading data for ",         &
            &    a2,"  code not written for l= ",i4,                       &
            &    " in wavefunctions")') nameat(nt),l
          write(6,'("  skipping atomic orbital")')
          do j = 0,nqwf(nt)-1
            read(it,*) wvfao(j,n-nskip,nb,nt)
          enddo
          nskip = nskip+1
        else
          do j = 0,nqwf(nt)-1
            read(it,*) wvfao(j,n-nskip,nb,nt)
          enddo

!         divides by 1/q**l

          if(l > 0) then
            do j = 1,nqwf(nt)-1
              fac = (j*delqwf(nt))**l
              wvfao(j,n-nskip,nb,nt) = wvfao(j,n-nskip,nb,nt) / fac
            enddo

            wvfao(0,n-nskip,nb,nt) = (4*wvfao(1,n-nskip,nb,nt) - wvfao(2,n-nskip,nb,nt)) / 3

          endif

          wvfao(-1,n-nskip,nb,nt) = wvfao(1,n-nskip,nb,nt)
          wvfao(-2,n-nskip,nb,nt) = wvfao(2,n-nskip,nb,nt)

        endif

      enddo
      norbat(nb,nt) = norbat(nb,nt) - nskip

    enddo

    if(l2026) then
      read(it,*) tauc_q(0,nt)
      do j = 1,nql
        read(it,*) tauc_q(j,nt)
      enddo
      tauc_q(-1,nt) = tauc_q(1,nt)
    else
      tauc_q(:,nt) = ZERO
    endif

    close (unit=it)

!   A meta-GGA with the kinetic energy density calculated from the wave-functions also
!   needs the core kinetic energy density, if the atom has core electrons.
!   The deorbitalized meta-GGAs take tau from the density.
!   Pressure is very sensitive to this absence.

    if(tausrc == 'PSI ') then
      ltauc = .FALSE.
      do j = 0,nql
        if(tauc_q(j,nt) /= ZERO) ltauc = .TRUE.
      enddo
      call p_tbl_charge(nameat(nt), iz)
      if(.not. ltauc .and. iz*UM > zv(nt) + UM/2) then
        write(6,*)
        write(6,'("  *** WARNING in read_pseudo:  no core tau with ",          &
          &       "meta-GGA for ",a2)') nameat(nt)
        write(6,'("      the pseudopotential file has no partial core ",       &
          &       "kinetic energy density.  Only use for comparison tests,")')
        write(6,'("      the accuracy of the calculated properties is ",       &
          &       "extremely doubtful.")')
        write(6,*)
      endif
    endif

!   converts to hartree

    do j = -1,nql
      vloc(j,nt) = vloc(j,nt) / 2
    enddo
    do j = -1,nql
      tauc_q(j,nt) = tauc_q(j,nt) / 2
    enddo
    do n = 0,2*LMAX+1
      do j = -2,nqnl(nt)
        vkbraw(j,n,-1,nt) = vkbraw(j,n,-1,nt) / sqrt(2*UM)
        vkbraw(j,n, 0,nt) = vkbraw(j,n, 0,nt) / sqrt(2*UM)
        vkbraw(j,n, 1,nt) = vkbraw(j,n, 1,nt) / sqrt(2*UM)
      enddo
    enddo

  enddo

! end loop over atomic types

! compute the alpha energy. this is the contribution
! to the total energy coming from G=0.

  ealraw = ztot*ealpha

! converts to hartree

  ealraw = ealraw / 2

  return

end subroutine read_pseudo
