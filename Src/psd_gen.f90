!>  Manages the pseudopotential generation toolchain
!>
!>  \author       Jose Luis Martins
!>  \version      6.2.1
!>  \date         22 June 2021, 26 December 2026.
!>  \copyright    GNU Public License v2

program psd_gen

! names files, bit rot of files. 26 January 2026. JLM
! tapes >= 10 consistent with the other programs. 7 November 2026. claude+JLM
! core correction of the tested pseudopotential as default. 26 December 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

  integer, parameter                ::  lc = 4                           !  maximum valence angular momentum

! tape identification

  integer                           ::  iowrite                          !  default output tape

  integer                           ::  ioread                           !  default tape for reading
  character(len=8)                  ::  filein                           !  name of default tape for reading

  integer                           ::  ioae                             !  default tape for writing
  character(len=12)                 ::  fileae                           !  name of default tape for all-electron results

  integer                           ::  iopsd                            !  default tape for pseudopotential in old format
  character(len=10)                 ::  filepsd                          !  name of default tape for writing pseudopotential in old format

  integer                           ::  ioreal                           !  default tape for pseudopotential in real space (parsec) format
  character(len=7)                  ::  filereal                         !  name of default tape for reading pseudopotential in real space (parsec) format
  character(len=4)                  ::  sfilesiesta                      !<  suffix of default tape for writing pseudopotential in siesta format
  character(len=10)                 ::  sfileparsec                      !<  suffix of default tape for writing pseudopotential in parsec format

  integer                           ::  ioplot                           !  default tape for plot file
  character(len=8)                  ::  fileplot                         !  name of default tape for plot file

! core radii

  real(REAL64)                      ::  rc(0:lc)                         !  core radius r_c(l)
  real(REAL64)                      ::  cfac                             !  criteria for pseudo-core charge
  real(REAL64)                      ::  rcfac                            !  pseudo-core radius
  real(REAL64)                      ::  cfactau                          !  core correction factor for kinetic energy density

  real(REAL64)                      ::  rc_tab(0:lc)                     !  tabulated core radii
  real(REAL64)                      ::  rz(0:lc)                         !  zero radius l
  real(REAL64)                      ::  rx(0:lc)                         !  extrema radius l
  integer                           ::  lpmax                            !  maximum value of l in pseudo

! other variables

  integer                           ::  ifcore                           !  0: no partial core correction; 1 : xc partial core correction; 2 : not recommended
  integer               ::  ifcore_atm, ifcore_dat, ifcore_tab
  character(len=4)      ::  vtested                                     !  label of the tested pseudopotential named in atom.dat, 'NONE' if none or if its core radii were changed
  character(len=4)      ::  vfrom                                       !  the same, also if it was changed

  logical                           ::  lint                             !  interactive run


  lint = .TRUE.
!  lint = .FALSE.

  iowrite = 6

  ioread = 11
  filein = 'atom.dat'

  iopsd = 13
  filepsd = 'pseudo.dat'

  ioae = 12
  fileae = 'datafile.dat'

  ioreal = 14
  filereal = 'psd.pot'
  sfileparsec = '_POTRE.DAT'
  sfilesiesta = '.psf'

  ioplot = 15
  fileplot = 'plot.dat'


! gets default core radii, wave-function zero and extrema

  call atom_psd_core_radii(rc, cfac, rcfac, cfactau, rc_tab,             &
         rz, rx, lpmax,                                                  &
         iowrite, ioae, ioread, filein, fileae)

  if(lint) then

    call atom_psd_change_radii(lpmax, rc, rc_tab, rz, rx)

  endif

  call atom_psd_ifcore(ioread, filein, ioae, fileae, rc,                 &
           ifcore_atm, ifcore_dat, ifcore_tab, vtested, vfrom)

  if(lint) then

    call atom_psd_change_ifcore(ifcore_atm, ifcore_dat, ifcore_tab,      &
           vtested, ifcore)

  else

    if(ifcore_atm >= 0) then
      ifcore = ifcore_atm
    else
      ifcore = ifcore_tab
    endif

  endif

  if(lint) then

    call atom_psd_change_cfac(ifcore, cfac, rcfac, cfactau)

  endif

! constructs the pseudopotential

  call atom_psd_sub(rc, ifcore, cfac, rcfac, cfactau, .FALSE., vfrom,    &
         iowrite, ioae, fileae,                                          &
         iopsd, filepsd, ioreal, filereal, sfileparsec, sfilesiesta,     &
         ioplot, fileplot)


  stop

end program psd_gen
