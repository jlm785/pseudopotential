!>  Writes a plain text description of the figure of the pseudo
!>  wave-function and basis functions of one angular momentum
!>  (fig_basl.dat) to be plotted with matplotlib by Tools/atom_plot_mpl.py.
!>  It mirrors the gnuplot commands of atom_plot_kb_bas_command.
!>
!>  \author       claude+J.L.Martins
!>  \version      6.2.1
!>  \date         29 November 2026.
!>  \copyright    GNU Public License v2

subroutine atom_plot_kb_bas_spec(iotape, sfname,                         &
        x_min, x_max, y_min, y_max, nw, labelw, nbas, legend, iset)

! moved from the bas branch of atom_plot_spec, longer legends,
! line style and width by basis set. 29 November 2026. claude+JLM

! Format of the file as in atom_plot_spec.  The curves of the basis
! functions have a seventh field, the line width relative to the default.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  iotape                           !<  tape number
  character(len=4), intent(in)      ::  sfname                           !<  stem of file name (basl)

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

  character(len=12)      ::  fname
  character(len=7)       ::  style                                       !  line style of the set
  real(REAL64)           ::  width                                       !  relative line width of the set

! counter

  integer         ::  i

! parameters

  real(REAL64), parameter           ::  UM = 1.0_REAL64


  fname = 'fig_'//sfname//'.dat'

  open(unit=iotape, file=trim(fname), status='unknown', form='formatted')

  write(iotape,'("# figure ",a4," for Tools/atom_plot_mpl.py")') sfname
  write(iotape,'("xrange = ",2es16.8)') x_min, x_max
  write(iotape,'("yrange = ",2es16.8)') y_min, y_max

  write(iotape,'("title = Wave and Basis Functions for l = ",a1)') sfname(4:4)
  write(iotape,'("xlabel = r [a.u.]")')
  write(iotape,'("ylabel = rR(r)")')

  if(nw /= 0) then
    write(iotape,'("curve = ",a4,".gp | 1 | 2 | ",a," | dashed | 0")')        &
        sfname, trim(labelw)
  endif

  do i = 1,nbas
    if(iset(i) <= 1) then
      style = 'solid'
      width = UM
    elseif(iset(i) == 2) then
      style = 'dashed'
      width = 2*UM
    elseif(iset(i) == 3) then
      style = 'dashdot'
      width = 2*UM
    else
      style = 'dotted'
      width = 2*UM
    endif
    write(iotape,'("curve = ",a4,".gp | 1 | ",i3," | ",a," | ",a," | ",i3," | ",f4.1)')  &
        sfname, i+nw+1, trim(legend(i)), trim(style), i, width
  enddo

  write(iotape,'("hline = 0.0")')

  close(iotape)

  return

end subroutine atom_plot_kb_bas_spec
