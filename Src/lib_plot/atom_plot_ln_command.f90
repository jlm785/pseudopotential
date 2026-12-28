!>  Writes the file with gnuplot commands for the figure of the
!>  logarithmic derivatives of one scattering channel.
!>  The all-electron eigenvalues of the channel are marked by a point
!>  on the all-electron curve and a short dashed segment of its tangent,
!>  the value and energy derivative that a norm-conserving
!>  pseudopotential reproduces when the radius is outside the core radii.
!>  A ghost state is announced in red below the title and in the legend.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         30 November 2026, 28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_plot_ln_command(iotape, sfname, lpdf, rpoint,            &
        x_min, x_max, y_min, y_max, lkb, isc, label,                     &
        nev, isc_ev, e_ev, d_ev, s_ev, ghost)

! moved from the log branch of atom_plot_command, eigenvalue marks. 30 November 2026. claude+JLM
! warning of ghost states and wrong levels. 28 December 2026. claude+JLM

! The marks are in gnuplot datablocks ($eig, $tng), so they are
! clipped at the borders like the curves.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  iotape                           !<  tape number
  character(len=4), intent(in)      ::  sfname                           !<  stem of file name (log1, log2,..., ln10,...)

  logical, intent(in)               ::  lpdf                             !<  outputs a pdf file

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

  character(len=15)      ::  fname
  character(len=7)       ::  cgh                                         !  mark of the KB curve in the legend
  integer                ::  neig, ntng                                  !  number of points and tangents of the channel
  real(REAL64)           ::  de                                          !  half width in energy of the tangent

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, ONE = 1.0_REAL64
  real(REAL64), parameter    ::  HALFLEN = 0.15_REAL64                   !  half length of the tangent (fraction of the axes)

! counter

  integer         ::  j


  neig = 0
  ntng = 0
  do j = 1,nev
    if(isc_ev(j) == isc .and. d_ev(j) /= ZERO) then
      neig = neig + 1
      if(s_ev(j) /= ZERO) ntng = ntng + 1
    endif
  enddo

  fname = 'command_'//sfname//'.gp'

  open(unit=iotape, file=trim(fname), status='unknown', form='formatted')

  if(lpdf) then
    write(iotape,'("set term pdf color font ''Helvetica,12''")')
    write(iotape,'("set output ''",a4,".pdf''")') sfname
  else
    write(iotape,'("set term wxt persist")')
  endif

  write(iotape,'("unset label")')
  write(iotape,'("set key")')

  write(iotape,'("set format x ''%.1f''")')
  write(iotape,'("set format y ''%.1f''")')

  write(iotape,'("set yrange [",f5.1,":",f5.1,"]")')  y_min,y_max
  write(iotape,'("set xrange [",f5.1,":",f5.1,"]")')  x_min,x_max

  cgh = ' '
  if(ghost == ' ') then
    write(iotape,'("set title ''Logarithmic Derivatives at",f5.2," (a.u.)''")') rpoint
  else
    cgh = ', '//ghost(1:5)
    write(iotape,'("set title ""Logarithmic Derivatives at",f5.2," (a.u.)\n",a,    &
         &  " in the KB pseudopotential"" textcolor rgb ''red''")') rpoint, trim(ghost)
  endif

  write(iotape,'("set xlabel ''Energy (Ry)''")')
  write(iotape,'("set ylabel ''Log. Derivatives (1/a.u.)'' ")')

! eigenvalue points and tangent segments, one per block (blank line)

  if(neig > 0) then
    write(iotape,'("$eig << EOD")')
    do j = 1,nev
      if(isc_ev(j) == isc .and. d_ev(j) /= ZERO) then
        write(iotape,'(2es16.8)') e_ev(j), d_ev(j)
      endif
    enddo
    write(iotape,'("EOD")')
  endif

  if(ntng > 0) then
    write(iotape,'("$tng << EOD")')
    do j = 1,nev
      if(isc_ev(j) == isc .and. d_ev(j) /= ZERO .and. s_ev(j) /= ZERO) then
!       same length on the figure for any slope
        de = HALFLEN / sqrt((ONE/(x_max-x_min))**2 + (s_ev(j)/(y_max-y_min))**2)
        write(iotape,'(2es16.8)') e_ev(j) - de, d_ev(j) - s_ev(j)*de
        write(iotape,'(2es16.8)') e_ev(j) + de, d_ev(j) + s_ev(j)*de
        write(iotape,'(a)') ''
      endif
    enddo
    write(iotape,'("EOD")')
  endif

  write(iotape,'("plot \")')
  write(iotape,'("''log_true.gp'' using 1:",i0," ti ''AE ",a,"'' w li ls 2, \")')        &
      isc+1, trim(label)
  write(iotape,'("''log_ppot.gp'' using 1:",i0," ti ''SL pseudo ",a,"'' w li ls 3, \")') &
      isc+1, trim(label)
  if(lkb) then
    write(iotape,'("''log_ppkb.gp'' using 1:",i0," ti ''KB pseudo ",a,a,"'' w li ls 4, \")') &
        isc+1, trim(label), trim(cgh)
  endif

  if(ntng > 0) then
    write(iotape,'("$tng w li lc rgb ''black'' dt 2 notitle, \")')
  endif
  if(neig > 0) then
    write(iotape,'("$eig w p pt 7 ps 0.5 lc rgb ''black'' ti ''AE eigenvalue'', \")')
  endif

  write(iotape,'("0 w li ls 8  notitle")')

  close(iotape)

  return

end subroutine atom_plot_ln_command
