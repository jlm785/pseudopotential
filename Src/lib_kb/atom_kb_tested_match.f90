!>  Checks if the local component of the Kleinman-Bylander form is the one
!>  of the tested pseudopotential named in the title of psd.pot (var=).
!>  If it is not, the label in the title is changed to NONE.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         26 December 2026, 29 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_tested_match(iowrite, nameat, llocal, psdtitle)

! Written 26 December 2026. claude

! The semi-local pseudopotential was already compared by
! atom_psd_tested_match.  The value of llocal is compared, not if the user
! answered that it should be changed.  All negative values are equivalent
! (maximum of the l-dependent potentials).

  implicit none

  integer, parameter          ::  REAL64 = selected_real_kind(12)

  integer, parameter          ::  LC = 4                                 !  maximum angular momentum in the tables
  integer, parameter          ::  MXDVAR = 9                             !  maximum number of tested pseudopotentials of an element

! input

  integer, intent(in)               ::  iowrite                          !<  default output tape

  character(len=2), intent(in)      ::  nameat                           !<  chemical symbol of the atom
  integer, intent(in)               ::  llocal                           !<  angular momentum for local potential (negative: maximum of l-dependent)

! input and output

  character(len=10), intent(inout)  ::  psdtitle(20)                     !<  pseudopotential parameters, the label is in psdtitle(11)

! local variables

  character(len=4)                  ::  label                            !  label of the tested pseudopotential

  integer                           ::  nvar                             !  number of tested pseudopotentials
  character(len=4)                  ::  vlist(MXDVAR)                    !  labels of tested pseudopotentials
  logical                           ::  lfound
  logical                           ::  lmatch                           !  the local potential is that of the tested pseudopotential
  character(len=1)                  ::  ispp

  integer                           ::  ncore, nval
  integer                           ::  no(2*LC+1), lo(2*LC+1)
  real(REAL64)                      ::  zo(2*LC+1)
  real(REAL64)                      ::  rc(0:LC)
  character(len=2)                  ::  pcc
  real(REAL64)                      ::  cfac, rcfac
  real(REAL64)                      ::  cfactau
  integer                           ::  llocal_t                         !  local component in the table
  character(len=30)                 ::  status


! old files have no label

  label = 'NONE'
  if(psdtitle(11)(2:5) == 'var=') label = psdtitle(11)(6:9)

  if(label /= 'NONE') then

    call atom_p_tbl_tested(nameat, label, nvar, vlist, lfound,           &
        ispp, ncore, nval, no, lo, zo, rc, pcc, llocal_t,                &
        cfac, rcfac, cfactau, status,                                    &
        MXDVAR)

    lmatch = lfound .and. (llocal == llocal_t .or.                       &
                           (llocal < 0 .and. llocal_t < 0))

    if(.not. lmatch) then

      write(psdtitle(11),'(" var=",a4,1x)') 'NONE'

      call not_tested_print(iowrite)
      if(iowrite /= 6) call not_tested_print(6)

    endif

  endif

  return

  contains

  subroutine not_tested_print(io)

    integer, intent(in)             ::  io                               !  output tape

    write(io,*)
    write(io,'("  The local potential is not the one of the tested ",    &
         &   "pseudopotential ",a,1x,a4)') trim(adjustl(nameat)), label
    write(io,'("  This pseudopotential was not tested")')
    write(io,*)

  end subroutine not_tested_print

end subroutine atom_kb_tested_match
