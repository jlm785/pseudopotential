!>  Writes the files with data for subsequent plotting
!>  of wave-functions, potentials, etc... with gnuplot
!>
!>  \author       Peter Schuster, Manuel Maria Alemany, Jose Luis Martins
!>  \version      6.2.0
!>  \date         4 September 2021, 25 October 2026, 17 November 2026.
!>  \copyright    GNU Public License v2

subroutine atom_plot_kb_outdat (iost, nmax, numw, numb, nump, nftp,      &
     iw, labelw, numbw, lo_w, wx, wy,                                    &
     ib, labelb, numbb, lo_b, bx, by,                                    &
     ip, labelp, numbp,       px, py,                                    &
     iq, labelq, numbq,       qx, qy,                                    &
     labelek, numbek, qek, ek,                                           &
     labelv, numbv, vr, vk,                                              &
     yminwp, ymaxwp, xmaxwb, yminp, ymaxp, yminq, ymaxq,                 &
     xmaxek, yminek, ymaxek, yminv, ymaxv,                               &
     numbtc, qtc, tc, xmaxtc, ymintc, ymaxtc,                            &
     numbte, qte, te, xmaxte, yminte, ymaxte)

! adapted from all-electron+pseudopotential plot code.
! kinetic, 9 October 2021. JLM
! nump can be zero. 18 October 2021. JLM
! es format and min/max indices for basis functions. 25 October 2026. claude
! es format for projectors, kinetic energy, local potential. 25 October 2026. claude
! xmaxwb, largest radius of wave-functions and basis functions. 7 November 2026. claude+JLM
! Fourier transform (kbtc.gp) and truncation error (kbte.gp) of the partial core
! kinetic energy density. 16 November 2026. claude+JLM
! range of kbte down to 10^-3 at least (reference line). 17 November 2026. claude+JLM

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  iost                             !<  files use tapes iost+1 to iost+4

  integer, intent(in)               ::  nmax                             !<  dimension of number of points
  integer, intent(in)               ::  numw                             !<  dimension of number of wave-functions
  integer, intent(in)               ::  numb                             !<  dimension of number of basis-functions
  integer, intent(in)               ::  nump                             !<  dimension of number of projectors
  integer, intent(in)               ::  nftp                             !<  dimension of number of Fourier transform points

  integer, intent(inout)            ::  iw                               !<  number of wave-functions
  character(len=12), intent(in)     ::  labelw(numw)                     !<  label of wave-functions
  integer, intent(in)               ::  numbw(numw)                      !<  index of wave-functions
  integer, intent(in)               ::  lo_w(numw)                       !<  angular momentum of wave-function
  real(REAL64), intent(in)          ::  wx(nmax,numw)                    !<  wave-functions, radial points
  real(REAL64), intent(in)          ::  wy(nmax,numw)                    !<  wave-functions, values

  integer, intent(in)               ::  ib                               !<  number of basis-functions
  character(len=12), intent(in)     ::  labelb(numb)                     !<  label of basis-functions
  integer, intent(in)               ::  numbb(numb)                      !<  index of basis-functions
  integer, intent(in)               ::  lo_b(numb)                       !<  angular momentum of wave-function
  real(REAL64), intent(in)          ::  bx(nmax,numb)                    !<  basis-functions, radial points
  real(REAL64), intent(in)          ::  by(nmax,numb)                    !<  basis-functions, values

  integer, intent(in)               ::  ip                               !<  number of projectors
  character(len=12), intent(in)     ::  labelp(nump)                     !<  label of projectors
  integer, intent(in)               ::  numbp(nump)                      !<  index of projectors
  real(REAL64), intent(in)          ::  px(nmax,nump)                    !<  KB projectors (real space), radial points
  real(REAL64), intent(in)          ::  py(nmax,nump)                    !<  KB projectors (real space), values

  integer, intent(in)               ::  iq                               !<  number of projectors
  character(len=12), intent(in)     ::  labelq(nftp)                     !<  label of projectors
  integer, intent(in)               ::  numbq(nftp)                      !<  index of projectors
  real(REAL64), intent(in)          ::  qx(nmax,nftp)                    !<  KB projectors (reciprocal space), wave-vectors
  real(REAL64), intent(in)          ::  qy(nmax,nftp)                    !<  KB projectors (reciprocal space), values

  character(len=12), intent(in)     ::  labelek                          !<  label of kinetic energy
  integer, intent(in)               ::  numbek                           !<  number of q points for kinetic energy
  real(REAL64), intent(in)          ::  qek(nmax)                        !<  kinetic energy integral, wave-vectors
  real(REAL64), intent(in)          ::  ek(nmax)                         !<  kinetic energy integral, values

  character(len=12), intent(in)     ::  labelv                           !<  label of local potential
  integer, intent(in)               ::  numbv                            !<  number of radial points for local potential
  real(REAL64), intent(in)          ::  vr(nmax)                         !<  local potential, radial points
  real(REAL64), intent(in)          ::  vk(nmax)                         !<  local potential, values

  integer, intent(in)               ::  numbtc                           !<  number of q points of the core kinetic energy density (0 if absent)
  real(REAL64), intent(in)          ::  qtc(nmax)                        !<  Fourier transform of the partial core kinetic energy density, wave-vectors
  real(REAL64), intent(in)          ::  tc(nmax)                         !<  Fourier transform of the partial core kinetic energy density, values

  integer, intent(in)               ::  numbte                           !<  number of q points of the truncation error (0 if absent)
  real(REAL64), intent(in)          ::  qte(nmax)                        !<  truncation error of the partial core kinetic energy density, wave-vectors
  real(REAL64), intent(in)          ::  te(nmax)                         !<  truncation error of the partial core kinetic energy density, values

! output

  real(REAL64), intent(out)         ::  yminwp                           !<  minimum of y in the wave-function and basis plots
  real(REAL64), intent(out)         ::  ymaxwp                           !<  maximum of y in the wave-function and basis plots
  real(REAL64), intent(out)         ::  xmaxwb                           !<  largest radius of wave-functions and basis functions
  real(REAL64), intent(out)         ::  yminp                            !<  minimum of y in the KB projector plots
  real(REAL64), intent(out)         ::  ymaxp                            !<  maximum of y in the KB projector plots
  real(REAL64), intent(out)         ::  yminq                            !<  minimum of y in the KB projector transform plots
  real(REAL64), intent(out)         ::  ymaxq                            !<  maximum of y in the KB projector transform plots
  real(REAL64), intent(out)         ::  xmaxek                           !<  maximum of x in the kinetic energy plot
  real(REAL64), intent(out)         ::  yminek                           !<  minimum of y in the kinetic energy plot
  real(REAL64), intent(out)         ::  ymaxek                           !<  maximum of y in the kinetic energy plot
  real(REAL64), intent(out)         ::  yminv                            !<  minimum of y in the local potential plot
  real(REAL64), intent(out)         ::  ymaxv                            !<  maximum of y in the local potential plot
  real(REAL64), intent(out)         ::  xmaxtc                           !<  maximum of x in the core kinetic energy density plot
  real(REAL64), intent(out)         ::  ymintc                           !<  minimum of y in the core kinetic energy density plot
  real(REAL64), intent(out)         ::  ymaxtc                           !<  maximum of y in the core kinetic energy density plot
  real(REAL64), intent(out)         ::  xmaxte                           !<  maximum of x in the truncation error plot
  real(REAL64), intent(out)         ::  yminte                           !<  minimum of y in the truncation error plot
  real(REAL64), intent(out)         ::  ymaxte                           !<  maximum of y in the truncation error plot

! local variables

  integer, allocatable              ::  ipoint_b(:)

  integer     ::  iob, lmax
  integer     ::  nbas, ipoint_w

  character(len=13)     ::  filename

! parameters

  real(REAL64), parameter                ::  ZERO = 0.0_REAL64, ONE = 1.0_REAL64
  character(len=1), parameter   ::  IL(7) = (/'s','p','d','f','g','h','i'/)

! counters

  integer     ::  i, kc, l


! opening gnuplot files to write to


  iob = iost+1

  lmax = 0
  do i = 1,numw
    if(lmax < lo_w(i)) lmax = lo_w(i)
  enddo
  do i = 1,numb
    if(lmax < lo_b(i)) lmax = lo_b(i)
  enddo

  yminwp = ZERO
  ymaxwp = ZERO

  xmaxwb = ZERO
  do i = 1,iw
    xmaxwb = max(xmaxwb, wx(numbw(i),i))
  enddo
  do i = 1,ib
    xmaxwb = max(xmaxwb, bx(numbb(i),i))
  enddo

  yminp = ZERO
  ymaxp = ZERO

  yminq = ZERO
  ymaxq = ZERO

  yminv = ZERO
  ymaxv = ZERO

! loop over angular momentum of basis functions

  do l = 0,lmax

    write(filename,'("bas",i1,".gp")') l
    open(unit = iob, file = filename, status = 'unknown', form = 'formatted')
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

      write(iob,'("#     r (a.u.)",3x,20(1x,a12))') (labelb(ipoint_b(i)),i=1,nbas)
      write(iob,'("#")')
      do i = 1,numbb(ipoint_b(1))
        write(iob,'(20(1x,es15.7))') bx(i,1),(by(i,ipoint_b(kc)),kc=1,nbas)
        do kc = 1,nbas
          if(by(i,ipoint_b(kc)) < yminwp) yminwp = by(i,ipoint_b(kc))
          if(by(i,ipoint_b(kc)) > ymaxwp) ymaxwp = by(i,ipoint_b(kc))
        enddo
      enddo

    else

      write(iob,'("#     r (a.u.)",3x,20(1x,a12))') labelw(ipoint_w),    &
                 (labelb(ipoint_b(i)),i=1,nbas)
      write(iob,'("#")')
      do i = 1,numbw(ipoint_w)
        write(iob,'(20(1x,es15.7))') wx(i,1),wy(i,ipoint_w),             &
                 (by(i,ipoint_b(kc)),kc=1,nbas)
        if(wy(i,ipoint_w) < yminwp) yminwp = wy(i,ipoint_w)
        if(wy(i,ipoint_w) > ymaxwp) ymaxwp = wy(i,ipoint_w)
        do kc = 1,nbas
          if(by(i,ipoint_b(kc)) < yminwp) yminwp = by(i,ipoint_b(kc))
          if(by(i,ipoint_b(kc)) > ymaxwp) ymaxwp = by(i,ipoint_b(kc))
        enddo
      enddo

    endif

    close(iob)
    deallocate(ipoint_b)

  enddo

! projectors (real space)

  if(nump > 0) then

    open(unit = iob, file = 'kbop.gp', status = 'unknown', form = 'formatted')

    write(iob,'("#     r (a.u.)",3x,20(1x,a12))') (labelp(i),i=1,ip)
    write(iob,'("#")')
    do i = 1,numbp(1)
      write(iob,'(20(1x,es15.7))') px(i,1),(py(i,kc),kc=1,ip)
      do kc = 1,ip
        if(py(i,kc) < yminp) yminp = py(i,kc)
        if(py(i,kc) > ymaxp) ymaxp = py(i,kc)
      enddo
    enddo

    close(iob)

  endif

! projectors (reciprocal space)

  if(nump > 0) then

    open(unit = iob, file = 'kbtr.gp', status = 'unknown', form = 'formatted')

    write(iob,'("#     q (1 / a.u.)",3x,20(1x,a12))') (labelq(i),i=1,iq)
    write(iob,'("#")')
    do i = 1,numbq(1)
      write(iob,'(20(1x,es15.7))') qx(i,1),(qy(i,kc),kc=1,iq)
      do kc = 1,iq
        if(qy(i,kc) < yminq) yminq = qy(i,kc)
        if(qy(i,kc) > ymaxq) ymaxq = qy(i,kc)
      enddo
    enddo

    close(iob)

  endif

! integral of kinetic energy (reciprocal space)

  open(unit = iob, file = 'kbek.gp', status = 'unknown', form = 'formatted')

  write(iob,'("#     q (1 / a.u.)",3x,20(1x,a12))') labelek
  write(iob,'("#")')
  do i = 1,numbek
    write(iob,'(2(1x,es15.7))') qek(i),ek(i)
  enddo
  xmaxek = 5*(floor(qek(numbek)/5)+1)
  ymaxek = (10*ONE)**floor(log10(ek(1))+1)
  yminek = (10*ONE)**floor(log10(ek(numbek)))

  close(iob)

! Local potential

  open(unit = iob, file = 'kbvk.gp', status = 'unknown', form = 'formatted')

  write(iob,'("#     r (a.u.)",7x,20(1x,a12))') labelv
  write(iob,'("#")')
  do i = 1,numbv
    write(iob,'(2(1x,es15.7))') vr(i), vk(i)
    if(yminv > vk(i)) yminv = vk(i)
    if(ymaxv < vk(i)) ymaxv = vk(i)
  enddo
  yminv = yminv - 0.2

  close(iob)

! Fourier transform of the partial core kinetic energy density (absolute value for the log scale)

  xmaxtc = ZERO
  ymintc = ZERO
  ymaxtc = ZERO

  if(numbtc > 0) then

    open(unit = iob, file = 'kbtc.gp', status = 'unknown', form = 'formatted')

    write(iob,'("#     q (1 / a.u.)",3x,"|tau_c(q)|",6x,"tau_c(q)")')
    write(iob,'("#")')
    ymintc = abs(tc(1))
    do i = 1,numbtc
      write(iob,'(3(1x,es15.7))') qtc(i), abs(tc(i)), tc(i)
      if(abs(tc(i)) > ymaxtc) ymaxtc = abs(tc(i))
      if(abs(tc(i)) > ZERO .and. abs(tc(i)) < ymintc) ymintc = abs(tc(i))
    enddo
    xmaxtc = 5*(floor(qtc(numbtc)/5)+1)
    ymaxtc = (10*ONE)**floor(log10(ymaxtc)+1)
    ymintc = max((10*ONE)**floor(log10(ymintc)), ymaxtc/(10*ONE)**12)

    close(iob)

  endif

! truncation error of the partial core kinetic energy density (decreasing)

  xmaxte = ZERO
  yminte = ZERO
  ymaxte = ZERO

  if(numbte > 0) then

    open(unit = iob, file = 'kbte.gp', status = 'unknown', form = 'formatted')

    write(iob,'("#     q (1 / a.u.)",3x,"error (Ry)")')
    write(iob,'("#")')
    do i = 1,numbte
      write(iob,'(2(1x,es15.7))') qte(i), te(i)
    enddo
    xmaxte = 5*ceiling(qte(numbte)/5)
    ymaxte = (10*ONE)**floor(log10(te(1))+1)
    yminte = ymaxte/(10*ONE)**12
    if(te(numbte) > ZERO) yminte = max((10*ONE)**floor(log10(te(numbte))), yminte)
    yminte = min(yminte, ONE/1000)

    close(iob)

  endif

  return

end subroutine atom_plot_kb_outdat
