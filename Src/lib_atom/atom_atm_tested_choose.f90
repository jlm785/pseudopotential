!>  Lets the user choose (interactive) among the tested pseudopotentials
!>  of an element, the old tables (educated guess), or the true Coulomb
!>  potential for H, He and Li.
!>  The default (empty line or end of input) is the first tested pseudopotential.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         12 November 2026. 28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_atm_tested_choose(nameat, lfull, vtype)

! Written 12 November 2026. JLM+claude
! ispp argument of atom_p_tbl_tested. 15 November 2026. claude
! explains the label MRPP. 26 December 2026. claude
! no, lo, zo dimensioned 2*LC+1 (MRPP, two orbitals with the same l). 26 December 2026. claude

! true Coulomb potential (FULL) for H, He and Li, lfull. 28 December 2026. claude

  implicit none

  integer, parameter          ::  REAL64 = selected_real_kind(12)

  integer, parameter          ::  LC = 4                                 !  maximum angular momentum in the tables
  integer, parameter          ::  MXDVAR = 9                             !  maximum number of tested pseudopotentials of an element
  integer, parameter          ::  IZFULL = 3                             !  heaviest element for the true Coulomb potential

! input

  character(len=2), intent(in)      ::  nameat                           !<  chemical symbol of the atom
  logical, intent(in)               ::  lfull                            !<  the true Coulomb potential can be chosen

! output

  character(len=4), intent(out)     ::  vtype                            !<  label of the chosen pseudopotential, 'NONE' for old tables, 'FULL' for the true Coulomb potential

! local variables

  integer                           ::  nvar                             !  number of tested pseudopotentials
  character(len=4)                  ::  vlist(MXDVAR)                    !  labels of tested pseudopotentials
  character(len=4)                  ::  vtmp(MXDVAR)
  integer                           ::  nvtmp
  logical                           ::  lfound

  character(len=1)                  ::  ispp
  integer                           ::  ncore, nval
  integer                           ::  no(2*LC+1), lo(2*LC+1)
  real(REAL64)                      ::  zo(2*LC+1)
  real(REAL64)                      ::  rc(0:LC)
  character(len=2)                  ::  pcc
  real(REAL64)                      ::  cfac, rcfac
  real(REAL64)                      ::  cfactau
  integer                           ::  llocal
  character(len=30)                 ::  status

  character(len=80)                 ::  line
  integer                           ::  ichoice, ios
  integer                           ::  nchoice                          !  number of choices
  integer                           ::  iz                               !  atomic number

! counters

  integer     ::  k


  call atom_p_tbl_tested(nameat, 'LIST', nvar, vlist, lfound,            &
      ispp, ncore, nval, no, lo, zo, rc, pcc, llocal,                    &
      cfac, rcfac, cfactau, status,                                      &
      MXDVAR)

  call atom_p_tbl_charge(nameat, iz)

  nchoice = nvar+1
  if(lfull .and. iz <= IZFULL) nchoice = nvar+2

  if(nchoice == 1) then

    vtype = 'NONE'

  else                                                                   !  there are tested pseudos for that element

    write(6,*)
    if(nvar > 0) then
      write(6,'("  Tested pseudopotentials for ",a,":")') trim(adjustl(nameat))
    else
      write(6,'("  Potentials for ",a,":")') trim(adjustl(nameat))
    endif
    write(6,*)
    do k = 1,nvar
      call atom_p_tbl_tested(nameat, vlist(k), nvtmp, vtmp, lfound,      &
          ispp, ncore, nval, no, lo, zo, rc, pcc, llocal,                &
          cfac, rcfac, cfactau, status,                                  &
          MXDVAR)
      write(6,'(4x,i2,3x,a4,3x,a30)') k, vlist(k), status
    enddo
    call atom_p_tbl_psd_tm2(nameat, rc, status)
    call chr_squeeze(status)
    if(len_trim(status) == 0) status = 'no information'
    write(6,'(4x,i2,3x,"NONE",3x,"old tables, core radii: ",a)')         &
         nvar+1, trim(status)
    if(nchoice == nvar+2) then
      write(6,'(4x,i2,3x,"FULL",3x,"true Coulomb potential, no ",        &
           &   "pseudopotential")') nvar+2
    endif
    write(6,*)
    do k = 1,nvar
      if(vlist(k) == 'MRPP') then
        write(6,'("  MRPP: multiple reference, semicore and valence ",   &
             &   "orbitals")')
        write(6,'("        with the same l, two KB projectors for that l")')
        write(6,*)
      endif
    enddo
    write(6,'("  Enter your choice (default 1)")')
    write(6,*)

    ichoice = 1
    read(5,'(a)',iostat=ios) line
    if(ios == 0) then
      read(line,*,iostat=ios) ichoice
      if(ios /= 0) ichoice = 1
    endif

    if(ichoice < 1 .or. ichoice > nchoice) then
      write(6,'("  Choice ",i5," out of range, using 1")') ichoice
      ichoice = 1
    endif

    if(ichoice == nvar+1) then
      vtype = 'NONE'
    elseif(ichoice == nvar+2) then
      vtype = 'FULL'
    else
      vtype = vlist(ichoice)
    endif

  endif

  return

end subroutine atom_atm_tested_choose
