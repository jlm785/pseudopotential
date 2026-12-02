!>  Writes the file with gnuplot commands for the figure of the
!>  pseudo wave-function and basis functions of one angular momentum.
!>  The line style depends on the basis set, so that functions of
!>  different sets that coincide (first function of SZ and DZP) are seen.
!>
!>  \author       claude+J.L.Martins
!>  \version      6.2.1
!>  \date         29 November 2026.
!>  \copyright    GNU Public License v2

subroutine atom_plot_kb_bas_command(iotape, sfname, lpdf,                &
        x_min, x_max, y_min, y_max, nw, labelw, nbas, legend, iset)

! moved from the bas branch of atom_plot_command, longer legends,
! line style by basis set, gray pseudo wave-function. 29 November 2026. claude+JLM

! Basis set 1: solid lines.  Sets 2, 3, 4,...: thicker dashed, dash-dot
! and dotted lines, drawn after (over) set 1.  The color follows the
! order of the curves.  The pseudo wave-function (reference) is a
! thin gray dashed line, the color of the reference curves of atom_plot_mpl.py.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  iotape                           !<  tape number
  character(len=4), intent(in)      ::  sfname                           !<  stem of file name (basl)

  logical, intent(in)               ::  lpdf                             !<  outputs a pdf file

  real(REAL64), intent(in)          ::  x_min                            !<  minimum of the x range
  real(REAL64), intent(in)          ::  x_max                            !<  maximum of the x range
  real(REAL64), intent(in)          ::  y_min                            !<  minimum of the y range
  real(REAL64), intent(in)          ::  y_max                            !<  maximum of the y range

  integer, intent(in)               ::  nw                               !<  1 if the pseudo wave-function is in column 2, 0 otherwise
  character(len=*), intent(in)      ::  labelw                           !<  label of the pseudo wave-function
  integer, intent(in)               ::  nbas                             !<  number of basis functions (columns nw+2,...)
  character(len=*), intent(in)      ::  legend(nbas)                     !<  legend of the basis functions
  integer, intent(in)               ::  iset(nbas)                       !<  basis set of the basis functions (0 if unknown)

! local variables

  character(len=15)      ::  fname
  character(len=12)      ::  style                                       !  dash type and width of the set

! counter

  integer         ::  i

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

  write(iotape,'("set title ''Wave and Basis Functions for l = ",a1,"''")') sfname(4:4)

  write(iotape,'("set xlabel ''r [a.u.]''")')
  write(iotape,'("set ylabel ''rR(r)'' ")')

  write(iotape,'("plot \")')

  if(nw /= 0) then
    write(iotape,'("''",a4,".gp'' using 1:2 ti ''",a,"'' w li lc rgb ''#4D4D4D'' dt 2, \")') &
        sfname, trim(labelw)
  endif

  do i = 1,nbas
    if(iset(i) <= 1) then
      style = ' '
    elseif(iset(i) == 2) then
      style = ' dt 2 lw 3'
    elseif(iset(i) == 3) then
      style = ' dt 4 lw 3'
    else
      style = ' dt 3 lw 3'
    endif
    write(iotape,'("''",a4,".gp'' using 1:",i0," ti ''",a,"'' w li ls ",i0,a,", \")') &
        sfname, i+nw+1, trim(legend(i)), i, trim(style)
  enddo

  write(iotape,'("0 w li ls 8  notitle")')

  close(iotape)

  return

end subroutine atom_plot_kb_bas_command
