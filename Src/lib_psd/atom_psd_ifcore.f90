!>  Finds the core correction recommendations.
!>  If the title of atom.dat names a tested pseudopotential (var=,
!>  written by atom_atm_write_sub) the table recommendation is the one
!>  of that tested pseudopotential, otherwise the one of the old table.
!>  The label is NONE if the core radii are no longer the tested ones.
!>
!>  \author       Jose Luis Martins
!>  \version      6.2.1
!>  \date         23 September 2021. 26 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_psd_ifcore(ioread, filein, ioae, fileae, rc,             &
           ifcore_atm, ifcore_dat, ifcore_tab, label, label_ini)

! recommendation of the tested pseudopotential named in the title
!    of atom.dat, label. 26 December 2026. claude
! label NONE if the core radii were changed, label_ini. 26 December 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

  integer, parameter          ::  LC = 4                                 !  maximum angular momentum in the tables
  integer, parameter          ::  MXDVAR = 9                             !  maximum number of tested pseudopotentials of an element


! input

  integer, intent(in)               ::  ioread                           !<  default tape for reading
  character(len=*), intent(in)      ::  filein                           !<  name of default tape for reading

  integer, intent(in)               ::  ioae                             !<  default tape for writing
  character(len=*), intent(in)      ::  fileae                           !<  name of default tape for all-electron results

  real(REAL64), intent(in)          ::  rc(0:LC)                         !<  core radius r_c(l), after the changes of the user

! output

  integer, intent(out)              ::  ifcore_atm                       !<  0: no partial core correction; 1 : xc partial core correction; 2 : not recommended. From filein
  integer, intent(out)              ::  ifcore_dat                       !<  0: no partial core correction; 1 : xc partial core correction; 2 : not recommended. From fileae
  integer, intent(out)              ::  ifcore_tab                       !<  0: no partial core correction; 1 : xc partial core correction; 2 : not recommended. From the tested pseudopotential or p_tbl_psd_pcc
  character(len=4), intent(out)     ::  label                            !<  label of the tested pseudopotential named in the title of filein, 'NONE' if none or if its core radii were changed
  character(len=4), intent(out)     ::  label_ini                        !<  label of the tested pseudopotential named in the title of filein, 'NONE' if none, also if it was changed

! local variables

  integer              ::  itype                                         !  type of calculation (-1 signals end of calculation)
  character(len=2)     ::  ctype                                         !  type of calculation flag
  character(len=10)    ::  ititle(5)                                     !  title of filein
  character(len=2)     ::  pcc                                           !  no pcc: pg; pcc: pe.
  character(len=2)     ::  nameat, name                                  !  chemical symbot of the atom
  logical              ::  lex
  integer              ::  lmaxp1

! the tested pseudopotential (only pcc is used here)

  integer                           ::  nvar                             !  number of tested pseudopotentials
  character(len=4)                  ::  vlist(MXDVAR)                    !  labels of tested pseudopotentials
  logical                           ::  lfound
  character(len=1)                  ::  ispp
  integer                           ::  ncore, nval
  integer                           ::  no(2*LC+1), lo(2*LC+1)
  real(REAL64)                      ::  zo(2*LC+1)
  real(REAL64)                      ::  rc_t(0:LC)                       !  core radii in the table
  real(REAL64)                      ::  cfac, rcfac
  real(REAL64)                      ::  cfactau
  integer                           ::  llocal
  character(len=30)                 ::  status

! constants

  real(REAL64), parameter    ::  EPSRC = 0.005_REAL64                    !  tolerance for core radii (as atom_psd_tested_match)

! counters

  integer     ::  n


  open (unit=ioae, file=trim(fileae), status='old', form='unformatted')

  read(ioae) itype
  ifcore_dat = itype - 1
  read(ioae)
  read(ioae)
  read(ioae) lmaxp1, nameat

  close (unit=ioae)


  label = 'NONE'

  inquire(file=filein, exist = lex)

  if(lex) then

    open(unit=ioread, file=trim(filein), status='OLD', form='FORMATTED')

    read(ioread,'(3x,a2,5a10)') ctype, ititle
    if(ctype /= 'ae') then
      read(ioread,*)
    endif
    read(ioread,'(3x,a2)') name

    ifcore_atm = 0
    if (ctype == 'pe') then
      ifcore_atm = 1
    elseif (ctype == 'ph') then
      ifcore_atm = 2
    endif

    if(ititle(2)(2:5) == 'var=') label = ititle(2)(6:9)

  else

    ifcore_atm =-1

  endif

  close(unit=ioread)


! recommendation of the tested pseudopotential, if label is one of them,
! otherwise of the old table

  lfound = .FALSE.
  if(label /= 'NONE') then
    call atom_p_tbl_tested(nameat, label, nvar, vlist, lfound,           &
        ispp, ncore, nval, no, lo, zo, rc_t, pcc, llocal,                &
        cfac, rcfac, cfactau, status,                                    &
        MXDVAR)
  endif

  if(.not. lfound) then
    label = 'NONE'
    call atom_p_tbl_psd_pcc(nameat, pcc, 0)
  endif

  ifcore_tab = 0
  if(pcc == 'pe') ifcore_tab = 1
  if(pcc == 'ph') ifcore_tab = 2

! with other core radii it is no longer the tested pseudopotential,
! but its core correction is still the recommended one

  label_ini = label

  if(lfound) then
    do n = 1,nval
      if(abs(rc(lo(n)) - rc_t(lo(n))) > EPSRC) label = 'NONE'
    enddo
  endif

  return

end subroutine atom_psd_ifcore
