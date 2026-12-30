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

!>  Reads the fourier pseudo potentials and atomic orbitals
!>  atomic core and valence charge densities tape io.
!>  Files before version 2026.0 of the format have only one atomic
!>  basis set, and before 2026.1 no core kinetic energy density.
!>
!>  \author       Jose Luis Martins
!>  \version      5.13
!>  \date         1980s, 20 December 2026.
!>  \copyright    GNU Public License v2

subroutine pw_rho_v_in_pseudo(io, ipr, ealraw, author, fversion,         &
     irel, icore, icorr, iray, psdtitle,                                 &
     nqnl, delqnl, vkbraw, nkb, vloc, dcor, dval, tauc_q,                &
     n_bsets, norbat, nqwf, delqwf, wvfao, lorb, latorb,                 &
     ntype, natom, nameat, zv, ztot,                                     &
     mxdtyp, mxdlqp, mxdlao, mxdset)

! UNFORMATTED VERSION "PW_RHO_V.DAT"

! adapted from Sverre Froyen plane wave program
! adapted from version 4.36 of pseukb.
! modified for f90, 16 June 2012. jlm
! style modifications, 7 January 2014. jlm
! modified, vkb dimensions, March 31, 2014. jlm
! modified, so pseudos for non-so file. April 12 2014. JLM
! Written April 16 2014. jlm
! Changed name on warnings. 1 November 2015. JLM
! Modified, mxdlao, December 1, 2015.  JLM
! Modified October 15 2018 to pass generation information for pwSCF. WARNING NEW API
! Modified, documentation, February 4 2020. JLM
! Modified, polarization orbitals of f not processed. 2 December 2021. JLM
! Modified, size of author, 13 January 2024. JLM
! Modified, avoid bug in ifx compiler. 25 February 2024. JLM
! Modified, ititle -> psdtitle. 20 February 2025. JLM
! Modified, several basis sets, core tau, old format with lnew. 7 October 2026. JLM+claude
! lnew replaced by fversion, version of the file format. 13 October 2026. JLM+claude WARNING NEW API
! Exit code in stop. 15 December 2026. claude+JLM+Lukas Bauer
! Two projectors per angular momentum: an l listed twice in the file goes to channel l+LMAX+1
!   of vkbraw and nkb (dimension 0:2*LMAX+1). 20 December 2026. claude
! Comments on the relativistic format. 29 December 2026. JLM+claude
!
! The third index of nkb and vkbraw is -1 for j = l-1/2, +1 for j = l+1/2 and 0 for the
! scalar-relativistic projector, from the three lists of the file header (nkb is the sign
! of the projector, 0 if there is none).  For l > 0 a relativistic file (irel = 'rel') has
! two columns, copied by read_write_pseudo from the files of the generator,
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
  integer, intent(in)                ::  mxdset                          !<  array dimension for number of atomic basis sets

  integer, intent(in)                ::  io                              !<  number of tape to which the pseudo is added.

  integer, intent(in)                ::  ipr                             !<  should be equal to one if information is to be printed.
  integer, intent(in)                ::  ntype                           !<  number of types of atoms
  integer, intent(in)                ::  natom(mxdtyp)                   !<  number of atoms of type i
  character(len=2), intent(in)       ::  nameat(mxdtyp)                  !<  chemical symbol for the type i
  character(len=*), intent(in)       ::  author                          !<  type of xc wanted (CA=PZ , PW92 , PBE)
  character(len=6), intent(in)       ::  fversion                        !<  version of the file format (2013.0, ..., 2026.1), see pw_rho_v_in_crystal_calc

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
  integer, intent(out)               ::  n_bsets(mxdtyp)                 !<  number of basis sets for each atom k
  integer, intent(out)               ::  norbat(mxdset,mxdtyp)           !<  number of atomic orbitals for basis set nb and atom k
  integer, intent(out)               ::  nqwf(mxdtyp)                    !<  number of points for wavefunction interpolation for atom k
  real(REAL64), intent(out)          ::  delqwf(mxdtyp)                  !<  step used in the wavefunction interpolation for atom k
  integer, intent(out)               ::  lorb(mxdlao,mxdset,mxdtyp)      !<  angular momentum of orbital n of basis nb of atom k
  real(REAL64), intent(out)          ::  wvfao(-2:mxdlqp,mxdlao,mxdset,mxdtyp)  !<  (1/q**l) * wavefunction for atom k, basis nb, ang. mom. l (non normalized to vcell)
  logical, intent(out)               ::  latorb                          !<  indicates if all atoms have information about atomic orbitals
  real(REAL64), intent(out)          ::  zv(mxdtyp)                      !<  valence of atom with type i
  real(REAL64), intent(out)          ::  ztot                            !<  total charge density (electrons/cell)

  character(len=3), intent(out)      ::  irel(mxdtyp)                    !<  type of calculation relativistic/spin
  character(len=4), intent(out)      ::  icore (mxdtyp)                  !<  type of partial core correction
  character(len=2), intent(out)      ::  icorr(mxdtyp)                   !<  type of correlation
  character(len=60), intent(out)     ::  iray(mxdtyp)                    !<  information about pseudopotential
  character(len=10), intent(out)     ::  psdtitle(20,mxdtyp)             !<  further information about pseudopotential

! vloc,dcor,dval contains the fourier transform for q=i*delq
! vkbraw contains (1/q**l) * the fourier transform for q=i*delq
! wvfao contains (1/q**l) * the fourier transform for q=i*delqwf

! local variables

  character(len=2)         :: namel,icorrt
  integer                  :: izv,nql,norb(-1:1),lo(2*LMAX+2,-1:1)
  integer                  :: ich(2*LMAX+2,-1:1)                         !  channel of projector j: l (first) or l+LMAX+1 (second)
  real(REAL64)             :: ealpha,delql,vql0,fac
  real(REAL64)             :: eorb(0:2*LMAX+1,-1:1)
  real(REAL64)             :: eorbwv

  integer                  :: nskip

  integer                  :: ioerror
  character(len=10)        ::  psd20(20)
  character(len=10)        ::  psd7(7)

! constants

  real(REAL64), parameter  :: ZERO = 0.0_REAL64, UM = 1.0_REAL64

! counters

  integer                  :: nt, n, j, m, l, mmax, nc, nb, jj, ic


! write heading

  if (ipr == 1) write(6,'(//," potentials :",/," ------------")')

  latorb = .TRUE.

! start loop over atomic types

  ztot = ZERO
  ealpha = ZERO

  do nt=1,ntype

    psdtitle(1:20,nt) = '          '

    read(io,iostat=ioerror)  namel, icorrt, irel(nt), icore(nt),         &
                             iray(nt), psd20

    if(ioerror /= 0) then
      backspace(io)
      read(io) namel, icorrt, irel(nt), icore(nt), iray(nt), psd7
      psdtitle(1:7,nt) = psd7(1:7)
    else
      psdtitle(1:20,nt) = psd20(1:20)
    endif

    read(io) izv,nql,delql,vql0
    zv(nt) = izv*UM
    delqnl(nt) =delql

    if (ipr == 1) write(6,'(/,1x,a2,2x,a2,2x,a3,2x,a4,/,1x,a60,/,        &
      &    1x,20a10,/," nql=",i4," delql=",f9.4)')                       &
           namel, icorrt, irel(nt), icore(nt), iray(nt), psdtitle(:,nt), &
           nql, delql

    if (nql > mxdlqp) then
      write(6,'("  Stopped in pw_rho_v_in_pseudo,  atom: ",a2,           &
        &    "  increase mxdlqp (potential) to ",i7)') nameat(nt), nql

      stop 49

    endif

    if (namel /= nameat(nt)) write(6,'("  *** warning in ",              &
      &    "pw_rho_v_in_pseudo   chemical symbols do not match",         &
      &    3x,a2,3x,a2)') namel,nameat(nt)

!     if(icorrt == 'ca') icorrt='CA'
!     if(icorrt == 'xa') icorrt='XA'
!     if(icorrt == 'wi') icorrt='WI'
!     if(icorrt == 'hl') icorrt='HL'
!     if(icorrt == 'pb') icorrt='PB'
    call chrcap(icorrt,2)

    if(icorrt /= author(1:2)) write(6,'("  *** warning in ",             &
       &    "pw_rho_v_in_pseudo:  correlation potential does not ",      &
       &    "match",3x,a2,3x,a2)') icorrt, author(1:2)
    icorr(nt) = icorrt

!   sum up vql0 for the alpha energy
!   and zv for the total valence charge

    ealpha = ealpha + vql0*natom(nt)
    ztot = ztot + zv(nt)*natom(nt)

!   read pseudopotentials

    nqnl(nt) = nql

    do m = -1,1
      norb(m) = 0
    enddo
    if(irel(nt) == 'rel') then
      read(io) norb(0),norb(-1),norb(1)
      if(norb(1) > norb(0) .or. norb(-1) > norb(0)) then
        write(6,'("  WARNING in pw_rho_v_in_pseudo,  orbitals:",        &
           &    i5,"  spin orbitals:",2i5)') norb(0),norb(-1),norb(1)
      endif
    else
      read(io) norb(0)
    endif

    if(norb(0) > 2*LMAX+2 .or. norb(-1) > 2*LMAX+2 .or. norb(1) > 2*LMAX+2) then
      write(6,'("  stopped in pw_rho_v_in_pseudo,   atom:  ",a2,         &
         &  "  program cannot accept more than ",i3," projectors")') nameat(nt), 2*LMAX+2

      stop 50

    endif

    if(irel(nt) == 'rel') then
      read(io) (lo(j,0),j=1,norb(0)),(lo(j,-1),j=1,norb(-1)),            &
               (lo(j,1),j=1,norb(1))
    else
      read(io) (lo(j,0),j=1,norb(0))
    endif

    if(irel(nt) /= 'rel') then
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

    if(irel(nt) == 'rel') then
      mmax = 1
    else
      mmax = 0
    endif
    do m = -mmax,mmax
    do j = 1,norb(m)

      if(lo(j,m) > LMAX) then
        write(6,'("  stopped in pw_rho_v_in_pseudo,  atom ",a2,          &
          &     "  program does noes not accept l=",i4,                  &
          &     " in potential")')  nameat(nt),lo(j,m)

        stop 51

      endif
      if(lo(j,m) < 0) then
        write(6,'("  stopped in pw_rho_v_in_pseudo  atom ",a2,           &
          &    "  program does noes not accept negative l in",           &
          &    " potential")') nameat(nt)

        stop 52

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
        write(6,'("  stopped in pw_rho_v_in_pseudo  atom ",a2,           &
          &    "  more than two projectors for l=",i4)')  nameat(nt),lo(j,m)

        stop 53

      endif
      if(nc == 1) ich(j,m) = lo(j,m) + LMAX+1
    enddo
    enddo

    do m = -1,1
    do l = 0,2*LMAX+1
      nkb(l,m,nt) = 0
    enddo
    enddo


    if(irel(nt) == 'rel') then
      read(io) (nkb(ich(j,0),0,nt),j=1,norb(0)),                         &
               (nkb(ich(j,-1),-1,nt),j=1,norb(-1)),                      &
               (nkb(ich(j,1),1,nt),j=1,norb(1))
    else
      read(io) (nkb(ich(j,0),0,nt),j=1,norb(0))
    endif

    if(irel(nt) /= 'rel') then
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
    if(irel(nt) == 'rel') then
      read(io) (eorb(ich(j,0),0),j=1,norb(0)),                           &
               (eorb(ich(j,-1),-1),j=1,norb(-1)),                        &
               (eorb(ich(j,1),1),j=1,norb(1))
    else
      read(io) (eorb(ich(j,0),0),j=1,norb(0))
    endif

!   reads the local potential vloc(-1 or 0,nt) should not be used!

    do j = 1,nql
      read(io) vloc(j,nt)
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
      if(irel(nt) == 'rel') then
        if(l == 0) then
          do j = 0,nqnl(nt)
            read(io) vkbraw(j,ic,0,nt)
          enddo
          do j = 0,nqnl(nt)
            vkbraw(j,ic,-1,nt) = vkbraw(j,ic,0,nt)
            vkbraw(j,ic, 1,nt) = vkbraw(j,ic,0,nt)
          enddo
        else
          do j = 0,nqnl(nt)
            read(io) vkbraw(j,ic,0,nt),vkbraw(j,ic,1,nt)
          enddo
          do j = 0,nqnl(nt)
            vkbraw(j,ic,-1,nt) = vkbraw(j,ic,0,nt) - ((l+1)*vkbraw(j,ic,1,nt))/2
            vkbraw(j,ic, 1,nt) = vkbraw(j,ic,0,nt) + (l*vkbraw(j,ic,1,nt))/2
          enddo
        endif
      else
        do j = 0,nqnl(nt)
          read(io) vkbraw(j,ic,0,nt)
        enddo
        do j = 0,nqnl(nt)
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
      read(io) dcor(j,nt)
    enddo
    dcor(-1,nt) = dcor(1,nt)
    dcor(0,nt) = dcor(1,nt) - (dcor(2,nt)-dcor(1,nt))/3

!   read valence charge

    do j=1,nql
      read(io) dval(j,nt)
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

    if(fversion >= '2026.0') then
      read(io) nqwf(nt), delqwf(nt), norbat(1,nt), n_bsets(nt)
    else
      read(io) nqwf(nt), delqwf(nt), norbat(1,nt)
      n_bsets(nt) = 1
    endif

    if(nqwf(nt)-1 > mxdlqp) then
      write(6,'("  stopped in pw_rho_v_in_pseudo,   atom ",a2,           &
        &     "  increase mxdlqp (wavefunction) to ",i7)')               &
              nameat(nt),nqwf(nt)-1

      stop 53

    endif
    if(n_bsets(nt) > mxdset) then
      write(6,'("  stopped in pw_rho_v_in_pseudo,    atom ",a2,          &
        &    "  program does not accept ",i4,  " basis sets.",           &
        &    "  Maximum is: ",i4)') nameat(nt),n_bsets(nt),mxdset

      stop 54

    endif

    do nb = 1,n_bsets(nt)

      if(fversion >= '2026.0') read(io) norbat(nb,nt)

      if(norbat(nb,nt) > mxdlao) then
        write(6,'("  stopped in pw_rho_v_in_pseudo,    atom ",a2,        &
          &    "  program does not accept ",i4,  " orbitals.",           &
          &    "  Maximum is: ",i4)') nameat(nt),norbat(nb,nt),mxdlao

        stop 55

      endif

      nskip = 0
      do n = 1,norbat(nb,nt)

        read(io) lorb(n-nskip,nb,nt),eorbwv

        l = lorb(n-nskip,nb,nt)

        if(l < 0) then
          write(6,'("  stopped in pw_rho_v_in_pseudo  reading ",         &
            &     "data for ",a2,"  program does noes not accept ",      &
            &     "negative l in wavefunctions")') nameat(nt)

          stop 56

        endif

        if(l > LMAX) then
          write(6,'("  WARNING in pw_rho_v_in_pseudo  reading ",         &
            &     "data for ",a2,"  code not written for l= ",i4,        &
            &     " in wavefunctions")') nameat(nt),l
          write(6,'("  skipping atomic orbital")')
          do j = 0,nqwf(nt)-1
            read(io) wvfao(j,n-nskip,nb,nt)
          enddo
          nskip = nskip+1
        else
          do j = 0,nqwf(nt)-1
            read(io) wvfao(j,n-nskip,nb,nt)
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

!   core kinetic energy density

    if(fversion >= '2026.1') then
      read(io) (tauc_q(j,nt),j=0,nql)
      tauc_q(-1,nt) = tauc_q(1,nt)
    else
      tauc_q(:,nt) = ZERO
    endif

!   converts to Hartree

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

! converts to Hartree

  ealraw = ealraw / 2

  return

  end subroutine pw_rho_v_in_pseudo
