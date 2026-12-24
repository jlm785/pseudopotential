!>  Writes an output file that is compatible with the parsec and siesta codes
!>
!>
!>  \author       FDP (parsec), Jose Luis Martins
!>  \version      6.2.1
!>  \date         200s?, 12 December 2025, 23 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_psd_out(itpars, filename, nameat, cftype,                &
      icorr, irel, nicore, iray, psdtitle, siestatitle,                  &
      npot, nr, a, b, r, zion, indv, ifcore,                             &
      vpsd, cdc, cdpsd, tauc,                                            &
      cfac, rcfac, ncp, norb, no, lo, iso, rc, zo, rpsi_ps,              &
      ev, evi,                                                           &
      mxdnr, mxdorb, mxdlc, mxdnw)

! it is based on FDP modifications in parsec's fork of the code.

! modified 25 May 2012  difference charge density.
! modified 12 April 2012 zo(norb)
! converted to f90, 21 May 2018. JLM
! Modified rpsi_ps, dimensions, 9 July 2021
! rpsi_ps. 2 November 2021. JLM
! psdtitle, 18 May 2022. JLM
! tauc, 12 December 2025. Emmi Gareis
! psd.pot with 17 significant digits (es24.16e3), read list-directed. 8 November 2026. claude+JLM
! a30 for the 30 characters of ' nl nls nr a b zion cfac rcfac'. 8 November 2026. claude+JLM
! no, iso, ev, evi, section with reference energies in psd.pot. 22 December 2026. claude          WARNING  new API
! occupation of each orbital in the section with reference energies. 23 December 2026. claude
! siesta file:  generation valence charge and configuration for channels with two orbitals. 23 December 2026. claude

! The partial core kinetic energy density is added at the end of the old parsec format.

! The internal file (psd.pot) ends with an optional section with the
! reference energies kb_conv cannot find by itself: orbitals with a
! fixed energy (empty orbitals, fifth field in atom.dat), and the
! orbitals of a channel with two orbitals (MRPP).  One line per
! orbital: n, l, 2*(j-l) or 2*s, order in the channel, 1 if the energy
! is fixed (0 if it is an eigenvalue), energy (Ry), occupation.  The
! occupation was added on 23 December 2026, older readers ignore it.

! The title of the siesta file (.psf) has only the first orbital of each l.
! If a channel has two orbitals (MRPP) the total valence charge of the
! generation and the configuration (for example 3s:4s:3p:3d:) are added
! after column 72 of the lines with the grid and the title, the optional
! fields that SIESTA reads (otherwise it would take the missing charge
! as an ionic charge).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

  integer, parameter                ::  lc = 4                           !  maximum valence angular momentum

! input

  integer, intent(in)               ::  mxdnr                            !<  dimension of the number of radial points
  integer, intent(in)               ::  mxdorb                           !<  dimension of the number of orbitals
  integer, intent(in)               ::  mxdlc                            !<  maximum angular momentum scattering channel
  integer, intent(in)               ::  mxdnw                            !<  dimension of number of wave-functions same l

  integer, intent(in)               ::  itpars                           !<  tape number
  character(len=*), intent(in)      ::  filename                         !<  file name for writing pseudopotential

  character(len=2), intent(in)      ::  cftype                           !<  indicates output for parsec (PA), siesta (SI) or internal (any other)

  character(len=2), intent(in)      ::  nameat                           !<  chemical symbot of the atom

  character(len=2), intent(in)      ::  icorr                            !<  correlation type
  character(len=3), intent(in)      ::  irel                             !<  relativistic/spin calculation isp/rel/nrl
  character(len=4), intent(in)      ::  nicore                           !<  codes type of partial core correction  nc/pcec/...

  character(len=10), intent(in)     ::  iray(6)                          !<  code version, date, type of pseudopotential
  character(len=10), intent(in)     ::  psdtitle(20)                     !<  configuration, code details
  character(len=70), intent(in)     ::  siestatitle                      !<  second title in new siesta format

  integer, intent(in)               ::  npot(-1:1)                       !<  number of pseudopotentials

  integer, intent(in)               ::  nr                               !<  number of the number of radial points
  real(REAL64), intent(in)          ::  a                                !<  r(i) = a*(exp(b*(i-1))-1)
  real(REAL64), intent(in)          ::  b                                !<  r(i) = a*(exp(b*(i-1))-1)
  real(REAL64), intent(in)          ::  r(nr)                            !<  radial grid points

  real(REAL64), intent(in)          ::  zion                             !<  ionic charge
  integer, intent(in)               ::  indv(0:lc,-1:1)                  !<  orbital for scattering channel l

  integer, intent(in)               ::  ifcore                           !<  0 no partial core correction, 1 partial core correction

  real(REAL64), intent(in)          ::  vpsd(mxdnr,0:lc,-1:1)            !<  r*ionic potential in Rydberg

  real(REAL64), intent(in)          ::  cdpsd(mxdnr,-1:1)                !<  valence charge density
  real(REAL64), intent(in)          ::  cdc(mxdnr)                       !<  core charge density
  real(REAL64), intent(in)          ::  tauc(mxdnr)                      !<  core kinetic energy density

  real(REAL64), intent(in)          ::  cfac                             !<  core correction factor
  real(REAL64), intent(in)          ::  rcfac                            !<  core correction radius

  integer, intent(in)               ::  ncp                              !<  number of core orbitals + 1
  integer, intent(in)               ::  norb                             !<  number of orbitals

  integer, intent(in)               ::  no(mxdorb)                       !<  principal quantum number n
  integer, intent(in)               ::  lo(mxdorb)                       !<  angular quantum number l
  integer, intent(in)               ::  iso(mxdorb)                      !<  2*spin or 2*(j-l)
  real(REAL64), intent(in)          ::  rc(0:lc)                         !<  orbital core radius
  real(REAL64), intent(in)          ::  zo(mxdorb)                       !<  orbital occupation

  real(REAL64), intent(in)      ::  rpsi_ps(mxdnr,mxdnw,0:mxdlc,-1:1)    !<  r*pseudo-wave-function

  real(REAL64), intent(in)          ::  ev(mxdorb)                       !<  orbital energy (Ry)
  real(REAL64), intent(in)          ::  evi(mxdorb)                      !<  fixed energy of an empty orbital (zero if not fixed)

! local

  real(REAL64)              ::  zelt

  integer       ::  nrm
  integer       ::  id                         !  identifies which is the old "down" potential
  character(len=20)  ::  fmtr                  !  format of the numbers, g20.12 (PARSEC, SIESTA) or es24.16e3 (psd.pot)
  character(len=40)  ::  fmth3, fmth5          !  formats of the line with a, b, zion (cfac, rcfac)

  integer            ::  nref                  !  number of reference energies written
  integer            ::  nch, kch              !  number of orbitals in the channel and order of the orbital
  integer            ::  ifixed                !  1 if the energy is fixed, 0 if it is an eigenvalue

  logical            ::  ltwo                  !  a channel has two orbitals (MRPP)
  real(REAL64)       ::  zgen                  !  total valence charge of the generation configuration
  real(REAL64)       ::  zshell                !  occupation of a shell (n, l)
  character(len=40)  ::  config                !  generation configuration, for example 3s:4s:3p:3d:
  logical            ::  lnew                  !  the shell (n, l) is not yet in config

! counters

  integer     ::  i, j, l, k

! constants

  real(REAL64), parameter      ::  ZERO = 0.0_REAL64
  real(REAL64), parameter      ::  EPS = 1.0E-20_REAL64
  character(len=1), parameter  ::  IL(0:lc) = (/'s','p','d','f','g'/)


! skip writing file

  if(itpars == 0) RETURN

! identify the type of calculation

  if(npot(1) /= 0) then
    if(npot(0) /=0) then
      write(6,*)
      write(6,*) '  Inconsistent input, not writing ',filename
      write(6,*) '  npot(0), npot(1) = ', npot(0), npot(1)
      write(6,*)

      RETURN

    else
      id = 1
    endif
  else
    if(npot(0) == 0) then
      write(6,*)
      write(6,*) '  Inconsistent input, not writing ',filename
      write(6,*) '  npot(0), npot(1) = ', npot(0), npot(1)
      write(6,*)

      RETURN

    else
      id = 0
    endif
  endif

  nrm = nr-1

  open(unit = itpars, file = filename, status = 'unknown', form = 'formatted')

! psd.pot is only read by kb_conv, list-directed with 4 numbers per line (old files
! also), and keeps the full precision (17 digits) of the "_REAL64" numbers, with an explicit E
! and a blank between them.  The files for other codes keep the traditional g20.12.

  if(cftype == 'SI' .or. cftype == 'PA') then
    fmtr = '(4(g20.12))'
    fmth3 = '(1x,2i3,i5,3g20.12,a20)'
    fmth5 = '(1x,2i3,i5,5g20.12,a30)'
  else
    fmtr = '(4(1x,es24.16e3))'
    fmth3 = '(1x,2i3,i5,3(1x,es24.16e3),a20)'
    fmth5 = '(1x,2i3,i5,5(1x,es24.16e3),a30)'
  endif

! channels with two orbitals, generation charge and configuration (siesta file)

  ltwo = .FALSE.
  zgen = ZERO
  config = ' '
  if(cftype == 'SI') then
    do i = ncp,norb
      zgen = zgen + zo(i)
      do j = ncp,norb
        if(j /= i .and. lo(j) == lo(i) .and. iso(j) == iso(i)) ltwo = .TRUE.
      enddo
    enddo
    k = 0
    do l = 0,lc
      do i = ncp,norb
        if(lo(i) /= l) cycle
        lnew = .TRUE.
        do j = ncp,i-1
          if(lo(j) == l .and. no(j) == no(i)) lnew = .FALSE.
        enddo
        zshell = ZERO
        do j = ncp,norb
          if(lo(j) == l .and. no(j) == no(i)) zshell = zshell + zo(j)
        enddo
        if(lnew .and. zshell > EPS .and. k+3 <= len(config) .and. no(i) < 10) then
          write(config(k+1:k+3),'(i1,a1,a1)') no(i), IL(l), ':'
          k = k + 3
        endif
      enddo
    enddo
  endif

  write(itpars,'(1x,a2,1x,a2,1x,a3,1x,a4)') nameat, icorr, irel, nicore
  write(itpars,'(1x,6a10)') (iray(j),j=1,6)
  if(cftype == 'SI' .and. ltwo) then
    write(itpars,'(1x,a70,1x,a)') siestatitle, trim(config)
  elseif(cftype == 'SI') then
    write(itpars,'(1x,a70)') siestatitle
  elseif(cftype == 'PA') then
    write(itpars,'(1x,7a10)') (psdtitle(j),j=1,7)
  else
    write(itpars,'(1x,20a10)') (psdtitle(j),j=1,20)
  endif

  if(cftype == 'SI' .and. ltwo) then
    write(itpars,'(1x,2i3,i5,4g20.12)') npot(id), npot(-1), nrm, a, b, zion, zgen
  elseif(cftype == 'SI') then
    write(itpars,'(1x,2i3,i5,3g20.12)') npot(id), npot(-1), nrm, a, b, zion
  else
    if (ifcore == 0) then
      write(itpars,fmth3) npot(id), npot(-1), nrm,                       &
           a, b, zion,' nl nls nr a b zion '
    else
      write(itpars,fmth5) npot(id), npot(-1), nrm,                       &
           a, b, zion, cfac, rcfac,' nl nls nr a b zion cfac rcfac'
    endif
  endif

  write(itpars,'(" Radial grid follows")')
  write(itpars,fmtr) (r(j),j=2,nr)

! Write the potentials

  if(irel == 'rel') then

    do l = 0,lc
      if (indv(l,1) /= 0) then
        write(itpars,'(" Average pseudopotential follows (l on next line)")')
        write(itpars,'(1x,i2)') l
        write(itpars,fmtr) (((l+1)*vpsd(j,l, 1) + l*vpsd(j,l,-1)) / (2*l+1) ,j=2,nr)
      endif
    enddo

    do l = 1,lc
      if (indv(l,1) /= 0) then
        write(itpars,'(" Spin-orbit pseudopotential follows (l on next line)")')
        write(itpars,'(1x,i2)') l
        write(itpars,fmtr) (2*(vpsd(j,l, 1) - vpsd(j,l,-1)) / (2*l+1) ,j=2,nr)
     endif
    enddo

  else

    do l = 0,lc
      if (indv(l,id) /= 0) then
        write(itpars,'(" Pseudopotential follows (l on next line)")')
        write(itpars,'(1x,i2)') l
        write(itpars,fmtr) (vpsd(j,l,id),j=2,nr)
      endif
    enddo

    do l = 0,lc
      if (indv(l,-1) /= 0) then
       write(itpars,'(" Minor comp. of Pseudop. follows (l on next line)")')
       write(itpars,'(1x,i2)') l
       write(itpars,fmtr) (vpsd(j,l,-1),j=2,nr)
      endif
    enddo

  endif

  write(itpars,'(" Core charge follows")')

  if (ifcore == 0) then
    write(itpars,fmtr) (ZERO,i=2,nr)
  else
    write(itpars,fmtr) (cdc(i),i=2,nr)
  end if

  write(itpars,'(" Valence charge follows")')
!jlm
       write(itpars,fmtr) ((cdpsd(i, 1)+cdpsd(i,-1)),i=2,nr)
!jlm
  do l = 0,lc
!   calculate number of electrons with this angular momentum
    if (indv(l,id) /= 0 .or. indv(l,-1) /= 0) then

      zelt = ZERO
      do j = ncp,norb
        if (lo(j) == l) zelt = zelt + zo(j)
      enddo
      if (indv(l,id) /= 0) then
        write(itpars,'(" Pseudo-wave-function follows (l, zelect, rc)")')
        write(itpars,'(1x,i2,1x,g20.12,1x,g20.12)') l,zelt,rc(l)
        write(itpars,fmtr) (rpsi_ps(j,1,l,id),j=2,nr)
      endif

    endif
  enddo

  if(cftype == 'AT') then
    write(itpars,'(" Core kinetic energy density follows")')
    write(itpars,fmtr) (tauc(i),i=2,nr)

!   reference energies (fixed, or channels with two orbitals), only if there are any

    do k = 1,2

      nref = 0
      do i = ncp,norb
        nch = 0
        kch = 0
        do j = ncp,norb
          if(lo(j) == lo(i) .and. iso(j) == iso(i)) then
            nch = nch + 1
            if(j <= i) kch = kch + 1
          endif
        enddo
        if(abs(evi(i)) > EPS .or. nch > 1) then
          nref = nref + 1
          if(k == 2) then
            ifixed = 0
            if(abs(evi(i)) > EPS) ifixed = 1
            write(itpars,'(1x,5i4,1x,es24.16e3,1x,f10.5)') no(i), lo(i), iso(i), kch, ifixed, ev(i), zo(i)
          endif
        endif
      enddo

      if(nref == 0) exit

      if(k == 1) then
        write(itpars,'(" Reference energies follow (number of lines, then n, l, ",  &
            &  "2(j-l) or 2s, order in channel, fixed, energy in Ry, occupation)")')
        write(itpars,'(1x,i4)') nref
      endif

    enddo

  endif

  close(unit = itpars)

  return

end subroutine atom_psd_out
