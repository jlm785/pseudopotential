!>  Asks for the radius at which the logarithmic derivatives are
!>  calculated, showing as a hint the core radii of the semi-local
!>  pseudopotential file, read from the parameters in its title
!>  as written by atom_psd_titles.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         30 November 2026.
!>  \copyright    GNU Public License v2

subroutine atom_plot_ln_rpoint(iopsd, filepsd, rpoint)

! question moved from atom_plot_ln_setup and atom_all, core radii hint. 30 November 2026. claude+JLM

! The title has for each angular momentum l present, in psdtitle(2*l+1)
! the configuration, for example "2p(  2.00)", and in psdtitle(2*l+2)
! the core radius, "  rc= 1.10" (format a1," rc=",f5.2) or, for
! spin-polarized, "0.00)s1.10" (format f4.2,")",a1,f4.2).
! Old files do not have psdtitle(8:20), so no f or g radii.
! The hint is not shown if the file cannot be read.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

  integer, parameter                ::  LC = 4                           !  maximum valence angular momentum

! input

  integer, intent(in)               ::  iopsd                            !<  tape number for the semi-local pseudopotential
  character(len=*), intent(in)      ::  filepsd                          !<  file name of the semi-local pseudopotential

! output

  real(REAL64), intent(out)         ::  rpoint                           !<  radius where log derivatives are calculated

! local variables

  real(REAL64)          ::  rc(0:LC)                                     !  core radii of the pseudopotential (zero if absent)

  character(len=2)      ::  namet, icorrt
  character(len=3)      ::  irel
  character(len=4)      ::  nicore
  character(len=10)     ::  iray(6)                                      !  date version and type of pseudopotential
  character(len=10)     ::  psdtitle(20)                                 !  pseudopotential parameters
  integer               ::  npotd, npotu, nrm
  real(REAL64)          ::  a, b, zion
  integer               ::  ios

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64
  character(len=1), parameter  ::  IL(0:4) = (/'s','p','d','f','g'/)

! counters

  integer     ::  i, l


! core radii from the title of the pseudopotential file

  do l = 0,LC
    rc(l) = ZERO
  enddo

  do i = 1,20
    psdtitle(i) = '          '
  enddo

  open(unit = iopsd, file = trim(filepsd), status = 'old', form = 'unformatted', iostat = ios)

  if(ios == 0) then

    read(iopsd, iostat = ios) namet, icorrt, irel, nicore,               &
        (iray(i),i=1,6), (psdtitle(i),i=1,7), npotd, npotu,              &
        nrm, a, b, zion, (psdtitle(i),i=8,20)

    if(ios /= 0) then
      rewind(iopsd)
      read(iopsd, iostat = ios) namet, icorrt, irel, nicore,             &
          (iray(i),i=1,6), (psdtitle(i),i=1,7)
    endif

    close(unit = iopsd)

    if(ios == 0) then
      do l = 0,min(LC,4)
        if(psdtitle(2*l+1)(2:2) == IL(l) .and. psdtitle(2*l+1)(3:3) == '(') then
          if(irel == 'isp') then
            read(psdtitle(2*l+2)(7:10),*,iostat=ios) rc(l)
          else
            read(psdtitle(2*l+2)(6:10),*,iostat=ios) rc(l)
          endif
          if(ios /= 0) rc(l) = ZERO
        endif
      enddo
    endif

  endif

! question

  write(6,*)' Enter distance (in a.u.) at which the'
  write(6,*)' logarithmic derivatives are calculated'
  if(maxval(rc) > ZERO) then
    write(6,'(a)', advance='no') '  Suggested value should be slightly larger than the core radii, r_c ='
    do l = 0,LC
      if(rc(l) > ZERO) write(6,'(f6.2," (",a1,")")', advance='no') rc(l), IL(l)
    enddo
    write(6,'(a)') ''
  endif
  read(5,*) rpoint
  write(6,*)
  write(6,*)

  return

end subroutine atom_plot_ln_rpoint
