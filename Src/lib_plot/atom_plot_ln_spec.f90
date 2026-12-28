!>  Writes a plain text description of the figure of the
!>  logarithmic derivatives of one scattering channel (fig_sfname.dat)
!>  to be plotted with matplotlib by Tools/atom_plot_mpl.py.
!>  It mirrors the gnuplot commands of atom_plot_ln_command,
!>  see atom_plot_spec for the format.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         30 November 2026, 28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_plot_ln_spec(iotape, sfname, rpoint,                     &
        x_min, x_max, y_min, y_max, lkb, isc, label,                     &
        nev, isc_ev, e_ev, d_ev, s_ev, ghost)

! moved from the log branch of atom_plot_spec, eigenvalue marks. 30 November 2026. claude+JLM
! warning of ghost states and wrong levels. 28 December 2026. claude+JLM

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  iotape                           !<  tape number
  character(len=4), intent(in)      ::  sfname                           !<  stem of file name (log1, log2,..., ln10,...)

  real(REAL64), intent(in)          ::  rpoint                           !<  radius of the log derivatives

  real(REAL64), intent(in)          ::  x_min                            !<  minimum of the x range
  real(REAL64), intent(in)          ::  x_max                            !<  maximum of the x range
  real(REAL64), intent(in)          ::  y_min                            !<  minimum of the y range
  real(REAL64), intent(in)          ::  y_max                            !<  maximum of the y range

  logical, intent(in)               ::  lkb                              !<  KB curve is included
  integer, intent(in)               ::  isc                              !<  scattering channel (column isc+1 of the files)
  character(len=*), intent(in)      ::  label                            !<  label of the channel

  integer, intent(in)               ::  nev                              !<  number of all-electron valence eigenvalues
  integer, intent(in)               ::  isc_ev(nev)                      !<  scattering channel of the eigenvalue (0 if not plotted)
  real(REAL64), intent(in)          ::  e_ev(nev)                        !<  eigenvalue (Ry)
  real(REAL64), intent(in)          ::  d_ev(nev)                        !<  all-electron log derivative at the eigenvalue (zero: failed)
  real(REAL64), intent(in)          ::  s_ev(nev)                        !<  its energy derivative (zero: failed)
  character(len=*), intent(in)      ::  ghost                            !<  warning of a ghost state in the channel (blank: no ghost)

! local variables

  character(len=12)      ::  fname
  character(len=7)       ::  cgh                                         !  mark of the KB curve in the legend
  character(len=13)      ::  lbl                                         !  legend of the points, only the first one
  real(REAL64)           ::  de                                          !  half width in energy of the tangent

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, ONE = 1.0_REAL64
  real(REAL64), parameter    ::  HALFLEN = 0.15_REAL64                   !  half length of the tangent (fraction of the axes)

! counter

  integer         ::  j


  fname = 'fig_'//sfname//'.dat'

  open(unit=iotape, file=trim(fname), status='unknown', form='formatted')

  write(iotape,'("# figure ",a4," for Tools/atom_plot_mpl.py")') sfname
  write(iotape,'("xrange = ",2es16.8)') x_min, x_max
  write(iotape,'("yrange = ",2es16.8)') y_min, y_max

  write(iotape,'("title = Logarithmic Derivatives at ",f5.2," (a.u.)")') rpoint
  cgh = ' '
  if(ghost /= ' ') then
    cgh = ', '//ghost(1:5)
    write(iotape,'("warning = ",a," in the KB pseudopotential")') trim(ghost)
  endif
  write(iotape,'("xlabel = Energy (Ry)")')
  write(iotape,'("ylabel = Log. Derivatives (1/a.u.)")')

  write(iotape,'("curve = log_true.gp | 1 | ",i3," | AE ",a," | solid | 2")')          &
      isc+1, trim(label)
  write(iotape,'("curve = log_ppot.gp | 1 | ",i3," | SL pseudo ",a," | solid | 3")')   &
      isc+1, trim(label)
  if(lkb) then
    write(iotape,'("curve = log_ppkb.gp | 1 | ",i3," | KB pseudo ",a,a," | dashed | 4")') &
        isc+1, trim(label), trim(cgh)
  endif

! eigenvalues, black (color index 8), tangents as in atom_plot_ln_command

  lbl = 'AE eigenvalue'
  do j = 1,nev
    if(isc_ev(j) == isc .and. d_ev(j) /= ZERO) then
      if(s_ev(j) /= ZERO) then
        de = HALFLEN / sqrt((ONE/(x_max-x_min))**2 + (s_ev(j)/(y_max-y_min))**2)
        write(iotape,'("segment = ",4es16.8," | dashed | 8")')                         &
            e_ev(j) - de, d_ev(j) - s_ev(j)*de, e_ev(j) + de, d_ev(j) + s_ev(j)*de
      endif
      write(iotape,'("point = ",2es16.8," | ",a," | 8")') e_ev(j), d_ev(j), trim(lbl)
      lbl = ' '
    endif
  enddo

  write(iotape,'("hline = 0.0")')

  close(iotape)

  return

end subroutine atom_plot_ln_spec
