!>  Sets the default types of the atomic basis sets that were not chosen,
!>  and checks that the types are known and not repeated
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_basis_type(nameat, n_bsets, tbasis,                   &
         mxdset)

! written 28 December 2026 with the checks of atom_kb_basis_cutoff. claude

! A blank type is replaced by the default:  the first set is DZP, or
! TZP for hydrogen, and the others are SZ.
! TZ and TZP exist only for hydrogen (see atom_kb_basis_rule).

  implicit none

! input

  integer, intent(in)               ::  mxdset                           !<  dimension for number of atomic basis sets

  character(len=2), intent(in)      ::  nameat                           !<  chemical symbol of the element
  integer, intent(in)               ::  n_bsets                          !<  number of atomic basis sets

! input and output

  character(len=3), intent(inout)   ::  tbasis(mxdset)                   !<  type of basis (SZ, DZ, TZ, SZP, DZP, TZP), blank for the default

! local variables

  logical                           ::  lhyd                             !  the element is hydrogen
  character(len=3)                  ::  ch_temp, ch_temp2

! counters

  integer                           ::  i, j


  lhyd = (adjustl(nameat) == 'H ')

  do i = 1,n_bsets
    if(tbasis(i) == '   ') then
      if(i > 1) then
        tbasis(i) = 'SZ '
      elseif(lhyd) then
        tbasis(i) = 'TZP'
      else
        tbasis(i) = 'DZP'
      endif
    endif
  enddo

! check known type of basis

  do i = 1,n_bsets

    ch_temp = tbasis(i)
    call chrcap(ch_temp,3)

    if(ch_temp(1:2) == 'TZ' .and. .not. lhyd) then
      write(6,*)
      write(6,*) '  STOPPED in atom_kb_basis_type'
      write(6,*) '  The basis set ', ch_temp, ' is only for hydrogen'
      write(6,*)

      STOP

    endif

    if(ch_temp(1:2) /= 'SZ' .and. ch_temp(1:2) /= 'DZ' .and.             &
       ch_temp(1:2) /= 'TZ') then
      write(6,*)
      write(6,*) '  STOPPED in atom_kb_basis_type'
      write(6,*) '  Unrecognized type of atomic basis set ', ch_temp
      write(6,*)

      STOP

    endif

  enddo

! check repeated types

  do i = 1,n_bsets-1
  do j = i+1,n_bsets
    ch_temp = tbasis(i)
    ch_temp2 = tbasis(j)
    call chrcap(ch_temp,3)
    call chrcap(ch_temp2,3)
    if(ch_temp == ch_temp2) then
      write(6,*)
      write(6,*) '  STOPPED in atom_kb_basis_type'
      write(6,*) '  Duplicate kind of atomic basis set', i, j
      write(6,*) '  ', tbasis(i), '  ', tbasis(j)
      write(6,*)

      STOP

    endif
  enddo
  enddo

  return

end subroutine atom_kb_basis_type
