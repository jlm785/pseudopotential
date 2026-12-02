!>  Writes the files with data for subsequent plotting
!>  of wave-functions and potentials with gnuplot
!>
!>  \author       Peter Schuster, Manuel Maria Alemany, Jose Luis Martins
!>  \version      6.2.1
!>  \date         4 September 2021, 21 October 2021, 29 November 2026.
!>  \copyright    GNU Public License v2

subroutine atom_plot_kb_outdis(iowrite, iocomm, iotmp,                   &
     numw, numb, nump, nftp,                                             &
     iw, labelw, lo_w,                                                   &
     ib, labelb, lo_b, legendb, isetb,                                   &
     ip, labelp,                                                         &
     iq, labelq,                                                         &
     labelek,                                                            &
     labelv,                                                             &
     yminwp, ymaxwp, xmaxwb, yminp, ymaxp, yminq, ymaxq,                 &
     xmaxek, yminek, ymaxek, yminv, ymaxv,                               &
     labeltc, numbtc, xmaxtc, ymintc, ymaxtc,                            &
     labelte, numbte, xmaxte, yminte, ymaxte)

! adapted from all-electron+pseudopotential plot code.
! kinetic, 9 October 2021. JLM
! nump can be zero. 18 October 2021. JLM
! printing. iowrite. NEW interface. 21 October 2021. JLM
! xmaxwb, x range of the wave-function and basis plots. 7 November 2026. claude+JLM
! Fourier transform (kbtc) and truncation error (kbte) of the partial core kinetic
! energy density. 16 November 2026. claude+JLM
! basis functions: legend with set and zeta, line style by set
! (atom_plot_kb_bas_command). 29 November 2026. claude+JLM


  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  iowrite                          !<  default tape for writing

  integer, intent(in)               ::  iocomm                           !<  tape number for gnuplot command file
  integer, intent(in)               ::  iotmp                            !<  tape number for temporary files

  integer, intent(in)               ::  numw                             !<  dimension of number of wave-functions
  integer, intent(in)               ::  numb                             !<  dimension of number of basis-functions
  integer, intent(in)               ::  nump                             !<  dimension of projectors
  integer, intent(in)               ::  nftp                             !<  dimension of number of Fourier transform points

  integer, intent(in)               ::  iw                               !<  number of wave-functions
  character(len=12), intent(in)     ::  labelw(numw)                     !<  label of wave-functions
  integer, intent(in)               ::  lo_w(numw)                       !<  angular momentum of wave-function

  integer, intent(in)               ::  ib                               !<  number of basis-functions
  character(len=12), intent(in)     ::  labelb(numb)                     !<  label of basis-functions
  integer, intent(in)               ::  lo_b(numb)                       !<  angular momentum of wave-function
  character(len=*), intent(in)      ::  legendb(numb)                    !<  legend of basis-functions (set, zeta)
  integer, intent(in)               ::  isetb(numb)                      !<  basis set of the basis-function (0 if unknown)

  integer, intent(in)               ::  ip                               !<  number of projectors
  character(len=12), intent(in)     ::  labelp(nump)                     !<  label of projectors

  integer, intent(in)               ::  iq                               !<  number of projectors
  character(len=12), intent(in)     ::  labelq(nump)                     !<  label of projectors

  character(len=12), intent(in)     ::  labelek                          !<  label of kinetic energy

  character(len=12), intent(in)     ::  labelv                           !<  label local potential

  real(REAL64), intent(in)          ::  yminwp                           !<  minimum of y in the wave-function and basis plots
  real(REAL64), intent(in)          ::  ymaxwp                           !<  maximum of y in the wave-function and basis plots
  real(REAL64), intent(in)          ::  xmaxwb                           !<  largest radius of wave-functions and basis functions
  real(REAL64), intent(in)          ::  yminp                            !<  minimum of y in the KB projector plots
  real(REAL64), intent(in)          ::  ymaxp                            !<  maximum of y in the KB projector plots
  real(REAL64), intent(in)          ::  yminq                            !<  minimum of y in the KB projector transform plots
  real(REAL64), intent(in)          ::  ymaxq                            !<  maximum of y in the KB projector transform plots
  real(REAL64), intent(in)          ::  xmaxek                           !<  maximum of x in the kinetic energy plot
  real(REAL64), intent(in)          ::  yminek                           !<  minimum of y in the kinetic energy plot
  real(REAL64), intent(in)          ::  ymaxek                           !<  maximum of y in the kinetic energy plot
  real(REAL64), intent(in)          ::  yminv                            !<  minimum of y in the local potential plot
  real(REAL64), intent(in)          ::  ymaxv                            !<  maximum of y in the local potential plot

  character(len=12), intent(in)     ::  labeltc                          !<  label of the core kinetic energy density
  integer, intent(in)               ::  numbtc                           !<  number of q points of the core kinetic energy density (0 if absent)
  real(REAL64), intent(in)          ::  xmaxtc                           !<  maximum of x in the core kinetic energy density plot
  real(REAL64), intent(in)          ::  ymintc                           !<  minimum of y in the core kinetic energy density plot
  real(REAL64), intent(in)          ::  ymaxtc                           !<  maximum of y in the core kinetic energy density plot

  character(len=12), intent(in)     ::  labelte                          !<  label of the truncation error (reference volume)
  integer, intent(in)               ::  numbte                           !<  number of q points of the truncation error (0 if absent)
  real(REAL64), intent(in)          ::  xmaxte                           !<  maximum of x in the truncation error plot
  real(REAL64), intent(in)          ::  yminte                           !<  minimum of y in the truncation error plot
  real(REAL64), intent(in)          ::  ymaxte                           !<  maximum of y in the truncation error plot

! local variables

  character(len=12), allocatable    ::  label_wl(:)
  character(len=len(legendb)), allocatable  ::  legend_bl(:)
  integer, allocatable              ::  iset_bl(:)

  integer, allocatable              ::  ipoint_b(:)
  integer                           ::  ipoint_w

  real(REAL64)          ::  x_min, x_max                                 !  x range
  real(REAL64)          ::  y_min, y_max                                 !  y range

  integer               ::  lmax
  integer               ::  nbas, nw, nlabel

  character(len=4)      ::  sfname
  real(REAL64)          ::  zion                             !<  ionic charge

  logical               ::  lnew
  integer               ::  lcentr

! parameters

  real(REAL64), parameter   ::  ZERO = 0.0_REAL64, ONE = 1.0_REAL64
  real(REAL64), parameter   ::  HALF = 0.5_REAL64

! counters

  integer     ::  i, l


  write(iowrite,*)
  write(iowrite,*)'***************************************************'
  write(iowrite,*)'*** IF YOU PROCEED OTHER GNUPLOTS MAY BE KILLED ***'
  write(iowrite,*)'***************************************************'

  write(iowrite,*)
  write(iowrite,*)'PSEUDO AND BASIS WAVE-FUNCTIONS'
  write(iowrite,*)

  x_min = ZERO
  x_max = max(10*ONE, real(ceiling(xmaxwb - ONE/5),REAL64))

  y_min = HALF*floor(2*yminwp)
  y_max = HALF*(floor(2*ymaxwp)+1)

  lmax = 0
  do i = 1,numw
    if(lmax < lo_w(i)) lmax = lo_w(i)
  enddo
  do i = 1,numb
    if(lmax < lo_b(i)) lmax = lo_b(i)
  enddo

! loop over angular momentum of basis functions

  do l = 0,lmax

    write(sfname,'("bas",i1)') l

    ipoint_w = 0
    do i = 1,iw
      if(lo_w(i) == l) ipoint_w = i
    enddo

    nbas = 0
    do i = 1,ib
      if(lo_b(i) == l) nbas = nbas + 1
    enddo
    allocate(ipoint_b(nbas))
    nbas = 0
    do i = 1,ib
      if(lo_b(i) == l) then
        nbas = nbas + 1
        ipoint_b(nbas) = i
      endif
    enddo

    if(ipoint_w == 0) then
      nw = 0
    else
      nw = 1
    endif

    nlabel = max(nbas,nw)

    if(nlabel > 0) then

      allocate(label_wl(nlabel))
      allocate(legend_bl(nlabel))
      allocate(iset_bl(nlabel))
      do i = 1,nlabel
        label_wl(i) = '            '
        legend_bl(i) = ' '
        iset_bl(i) = 0
      enddo

      if(ipoint_w /= 0) then
        nw = 1
        label_wl(1) = labelw(ipoint_w)
      else
        nw = 0
      endif

      if(nbas > 0) then
        do i = 1,nbas
          legend_bl(i) = legendb(ipoint_b(i))
          iset_bl(i) = isetb(ipoint_b(i))
        enddo
      endif

      call atom_plot_kb_bas_command(iocomm, sfname, .FALSE.,             &
         x_min, x_max, y_min, y_max, nw, label_wl(1), nbas, legend_bl, iset_bl)

      call atom_plot_gnuplot(iotmp, sfname, 'run  ')

      call atom_plot_questions('range',x_min, x_max, y_min, y_max, lcentr, lnew)


      if(lnew) then

        call atom_plot_gnuplot(iotmp, sfname, 'kill ')

        call atom_plot_kb_bas_command(iocomm, sfname, .FALSE.,           &
            x_min, x_max, y_min, y_max, nw, label_wl(1), nbas, legend_bl, iset_bl)

       call atom_plot_gnuplot(iotmp, sfname, 'run  ')

      endif


      call atom_plot_questions('pdf  ',x_min, x_max, y_min, y_max, lcentr, lnew)

      call atom_plot_gnuplot(iotmp, sfname, 'kill ')

      if(lnew) then

        call atom_plot_kb_bas_command(iocomm, sfname, .TRUE.,            &
            x_min, x_max, y_min, y_max, nw, label_wl(1), nbas, legend_bl, iset_bl)

        call atom_plot_gnuplot(iotmp, sfname, 'run  ')

      endif



      deallocate(label_wl)
      deallocate(legend_bl)
      deallocate(iset_bl)

    endif

    deallocate(ipoint_b)

  enddo


! Local potetntial

  write(iowrite,*)
  write(iowrite,*)'LOCAL POTENTIAL'
  write(iowrite,*)
  write(iowrite,*)'REAL SPACE'
  write(iowrite,*)

  x_min = ZERO
  x_max = 5*ONE

  y_min = yminv
  y_max = ymaxv

  sfname = 'kbvk'

  call atom_plot_command(iocomm, sfname, 1, zion, 0, .FALSE.,            &
         x_min, x_max, y_min, y_max, 1, labelv, 0, labelb)

  call atom_plot_gnuplot(iotmp, sfname, 'run  ')


  call atom_plot_questions('range',x_min, x_max, y_min, y_max, lcentr, lnew)

  if(lnew) then

    call atom_plot_gnuplot(iotmp, sfname, 'kill ')

    call atom_plot_command(iocomm, sfname, 1, zion, 0, .FALSE.,          &
         x_min, x_max, y_min, y_max, 1, labelv, 0, labelb)

    call atom_plot_gnuplot(iotmp, sfname, 'run  ')

  endif


  call atom_plot_questions('pdf  ',x_min, x_max, y_min, y_max, lcentr, lnew)

  call atom_plot_gnuplot(iotmp, sfname, 'kill ')

  if(lnew) then

    call atom_plot_command(iocomm, sfname, 1, zion, 0, .TRUE.,           &
         x_min, x_max, y_min, y_max, 1, labelv, 0, labelb)

    call atom_plot_gnuplot(iotmp, sfname, 'run  ')

  endif


! projectors real space

  if(nump > 0) then

    write(iowrite,*)
    write(iowrite,*)'KLEINMAN & BYLANDER OPERATORS (PROJECTORS)'
    write(iowrite,*)
    write(iowrite,*)'REAL SPACE'
    write(iowrite,*)

    x_min = ZERO
    x_max = 5*ONE

    y_min = HALF*floor(2*yminp)
    y_max = HALF*(floor(2*ymaxp)+1)

    sfname = 'kbop'

    call atom_plot_command(iocomm, sfname, nump, zion, 0, .FALSE.,         &
           x_min, x_max, y_min, y_max, ip, labelp, 0, labelb)

    call atom_plot_gnuplot(iotmp, sfname, 'run  ')


    call atom_plot_questions('range',x_min, x_max, y_min, y_max, lcentr, lnew)

    if(lnew) then

      call atom_plot_gnuplot(iotmp, sfname, 'kill ')

      call atom_plot_command(iocomm, sfname, nump, zion, 0, .FALSE.,       &
           x_min, x_max, y_min, y_max, ip, labelp, 0, labelb)

      call atom_plot_gnuplot(iotmp, sfname, 'run  ')

    endif


    call atom_plot_questions('pdf  ',x_min, x_max, y_min, y_max, lcentr, lnew)

    call atom_plot_gnuplot(iotmp, sfname, 'kill ')

    if(lnew) then

      call atom_plot_command(iocomm, sfname, nump, zion, 0, .TRUE.,       &
           x_min, x_max, y_min, y_max, ip, labelp, 0, labelb)

      call atom_plot_gnuplot(iotmp, sfname, 'run  ')

    endif

  endif


! projetors reciprocal space


  if(nump > 0) then

    write(iowrite,*)
    write(iowrite,*)'RECIPROCAL SPACE'
    write(iowrite,*)

    x_min = ZERO
    x_max = 12*ONE

    y_min = HALF*floor(2*yminq)
    y_max = HALF*(floor(2*ymaxq)+1)

    sfname = 'kbtr'

    call atom_plot_command(iocomm, sfname, nftp, zion, 0, .FALSE.,         &
           x_min, x_max, y_min, y_max, iq, labelq, 0, labelb)

    call atom_plot_gnuplot(iotmp, sfname, 'run  ')


    call atom_plot_questions('range',x_min, x_max, y_min, y_max, lcentr, lnew)

    if(lnew) then

      call atom_plot_gnuplot(iotmp, sfname, 'kill ')

      call atom_plot_command(iocomm, sfname, nftp, zion, 0, .FALSE.,        &
           x_min, x_max, y_min, y_max, iq, labelq, 0, labelb)

      call atom_plot_gnuplot(iotmp, sfname, 'run  ')

    endif


    call atom_plot_questions('pdf  ',x_min, x_max, y_min, y_max, lcentr, lnew)

    call atom_plot_gnuplot(iotmp, sfname, 'kill ')

    if(lnew) then

      call atom_plot_command(iocomm, sfname, nftp, zion, 0, .TRUE.,        &
           x_min, x_max, y_min, y_max, iq, labelq, 0, labelb)

      call atom_plot_gnuplot(iotmp, sfname, 'run  ')

    endif

  endif


! integral kinetic energy

  write(iowrite,*)
  write(iowrite,*)'DIFFERENCE OF INTEGRAL OF KINETIC ENERGY'
  write(iowrite,*)
  write(iowrite,*)'RECIPROCAL SPACE'
  write(iowrite,*)

  x_min = ZERO
  x_max = xmaxek

  y_min = yminek
  y_max = ymaxek

  sfname = 'kbek'

  call atom_plot_command(iocomm, sfname, 1, zion, 0, .FALSE.,            &
         x_min, x_max, y_min, y_max, 1, labelek, 0, labelb)

  call atom_plot_gnuplot(iotmp, sfname, 'run  ')


  call atom_plot_questions('range',x_min, x_max, y_min, y_max, lcentr, lnew)

  if(lnew) then

    call atom_plot_gnuplot(iotmp, sfname, 'kill ')

    call atom_plot_command(iocomm, sfname, 1, zion, 0, .FALSE.,          &
         x_min, x_max, y_min, y_max, 1, labelek, 0, labelb)

    call atom_plot_gnuplot(iotmp, sfname, 'run  ')

  endif


  call atom_plot_questions('pdf  ',x_min, x_max, y_min, y_max, lcentr, lnew)

  call atom_plot_gnuplot(iotmp, sfname, 'kill ')

  if(lnew) then

    call atom_plot_command(iocomm, sfname, 1, zion, 0, .TRUE.,           &
         x_min, x_max, y_min, y_max, 1, labelek, 0, labelb)

    call atom_plot_gnuplot(iotmp, sfname, 'run  ')

  endif

! Fourier transform of the partial core kinetic energy density

  if(numbtc > 0) then

    write(iowrite,*)
    write(iowrite,*)'FOURIER TRANSFORM OF THE PARTIAL CORE KINETIC ENERGY DENSITY'
    write(iowrite,*)

    x_min = ZERO
    x_max = xmaxtc

    y_min = ymintc
    y_max = ymaxtc

    sfname = 'kbtc'

    call atom_plot_command(iocomm, sfname, 1, zion, 0, .FALSE.,          &
           x_min, x_max, y_min, y_max, 1, labeltc, 0, labelb)

    call atom_plot_gnuplot(iotmp, sfname, 'run  ')

    call atom_plot_questions('range',x_min, x_max, y_min, y_max, lcentr, lnew)

    if(lnew) then

      call atom_plot_gnuplot(iotmp, sfname, 'kill ')

      call atom_plot_command(iocomm, sfname, 1, zion, 0, .FALSE.,        &
           x_min, x_max, y_min, y_max, 1, labeltc, 0, labelb)

      call atom_plot_gnuplot(iotmp, sfname, 'run  ')

    endif

    call atom_plot_questions('pdf  ',x_min, x_max, y_min, y_max, lcentr, lnew)

    call atom_plot_gnuplot(iotmp, sfname, 'kill ')

    if(lnew) then

      call atom_plot_command(iocomm, sfname, 1, zion, 0, .TRUE.,         &
           x_min, x_max, y_min, y_max, 1, labeltc, 0, labelb)

      call atom_plot_gnuplot(iotmp, sfname, 'run  ')

    endif

  endif

! truncation error of the partial core kinetic energy density

  if(numbte > 0) then

    write(iowrite,*)
    write(iowrite,*)'TRUNCATION ERROR OF THE PARTIAL CORE KINETIC ENERGY DENSITY'
    write(iowrite,*)

    x_min = ZERO
    x_max = xmaxte

    y_min = yminte
    y_max = ymaxte

    sfname = 'kbte'

    call atom_plot_command(iocomm, sfname, 1, zion, 0, .FALSE.,          &
           x_min, x_max, y_min, y_max, 1, labelte, 0, labelb)

    call atom_plot_gnuplot(iotmp, sfname, 'run  ')

    call atom_plot_questions('range',x_min, x_max, y_min, y_max, lcentr, lnew)

    if(lnew) then

      call atom_plot_gnuplot(iotmp, sfname, 'kill ')

      call atom_plot_command(iocomm, sfname, 1, zion, 0, .FALSE.,        &
           x_min, x_max, y_min, y_max, 1, labelte, 0, labelb)

      call atom_plot_gnuplot(iotmp, sfname, 'run  ')

    endif

    call atom_plot_questions('pdf  ',x_min, x_max, y_min, y_max, lcentr, lnew)

    call atom_plot_gnuplot(iotmp, sfname, 'kill ')

    if(lnew) then

      call atom_plot_command(iocomm, sfname, 1, zion, 0, .TRUE.,         &
           x_min, x_max, y_min, y_max, 1, labelte, 0, labelb)

      call atom_plot_gnuplot(iotmp, sfname, 'run  ')

    endif

  endif


! cleanup

  call atom_plot_gnuplot(iotmp, sfname, 'clean')

  call atom_plot_questions('clean',x_min, x_max, y_min, y_max, lcentr, lnew)

  if(lnew) then
    call atom_plot_gnuplot(iotmp, sfname, 'files')
  endif


  return

end subroutine atom_plot_kb_outdis
