!>  Builds the legends of the basis-function curves:  basis set,
!>  name of the set (SZ, DZP,...) and zeta index or pol,
!>  for example "set 1 DZP zeta 2" or "set 1 DZP pol".
!>
!>  \author       claude+J.L.Martins
!>  \version      6.2.1
!>  \date         29 November 2026.
!>  \copyright    GNU Public License v2

subroutine atom_plot_kb_bas_legend(ib, labelb, lo_b, isetb, izetab, kindb, &
     legendb, numb)

! written 29 November 2026. claude+JLM

! The name is derived from the functions of the set, not from the type
! given in the input, which is not updated if the basis is changed
! interactively.  If every l without polarization function has the same
! number nz of functions (nz = 1,...,4), and every l with a polarization
! function has only that function, the name is SZ, DZ, TZ or QZ,
! followed by P if there are polarization functions.  Otherwise there
! is no name (for example "set 3 zeta 1").
! A confined orbital (psi) used for polarization is not recognized as
! such (s, p and d all with two functions is called DZ).
! Without set information (older plot_kb.dat) the legend is labelb.

  implicit none

! input

  integer, intent(in)               ::  numb                             !<  dimension of number of basis-functions

  integer, intent(in)               ::  ib                               !<  number of basis-functions
  character(len=12), intent(in)     ::  labelb(numb)                     !<  label of basis-functions
  integer, intent(in)               ::  lo_b(numb)                       !<  angular momentum of basis-functions
  integer, intent(in)               ::  isetb(numb)                      !<  basis set of the basis-function (0 if unknown)
  integer, intent(in)               ::  izetab(numb)                     !<  index of the basis-function for its l in the set
  character(len=3), intent(in)      ::  kindb(numb)                      !<  psi (confined), phi (energy derivative), pol (polarization)

! output

  character(len=*), intent(out)     ::  legendb(numb)                    !<  legend of basis-functions

! local variables

  character(len=3)      ::  name                                         !  SZ, DZP,...
  character(len=8)      ::  cnum
  integer               ::  lmax
  integer               ::  nfun, npol                                   !  number of functions and polarization functions of the set for l
  integer               ::  nz                                           !  common number of functions (0 if not yet known, -1 if not a standard set)
  logical               ::  lpol                                         !  the set has polarization functions

! constants

  character(len=1), parameter   ::  ZNAME(4) = (/'S','D','T','Q'/)

! counters

  integer     ::  i, j, l


  lmax = 0
  do i = 1,ib
    lmax = max(lmax, lo_b(i))
  enddo

  do i = 1,ib

    if(isetb(i) < 1) then

      legendb(i) = labelb(i)

    else

!     name of the set of function i

      nz = 0
      lpol = .FALSE.
      do l = 0,lmax
        nfun = 0
        npol = 0
        do j = 1,ib
          if(isetb(j) == isetb(i) .and. lo_b(j) == l) then
            nfun = nfun + 1
            if(kindb(j) == 'pol') npol = npol + 1
          endif
        enddo
        if(npol > 0) then
          lpol = .TRUE.
          if(nfun /= 1) nz = -1
        elseif(nfun > 0) then
          if(nz == 0) then
            nz = nfun
          elseif(nz /= nfun) then
            nz = -1
          endif
        endif
      enddo

      name = '   '
      if(nz >= 1 .and. nz <= 4) then
        name = ZNAME(nz)//'Z'
        if(lpol) name(3:3) = 'P'
      endif

      write(cnum,'(i0)') isetb(i)
      legendb(i) = 'set '//trim(cnum)
      if(name /= '   ') legendb(i) = trim(legendb(i))//' '//trim(name)
      if(kindb(i) == 'pol') then
        legendb(i) = trim(legendb(i))//' pol'
      else
        write(cnum,'(i0)') izetab(i)
        legendb(i) = trim(legendb(i))//' zeta '//trim(cnum)
      endif

    endif

  enddo

  return

end subroutine atom_plot_kb_bas_legend
