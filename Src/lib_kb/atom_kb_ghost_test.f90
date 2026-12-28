!>  Find the 1st and 2nd eigenvalues for all angular
!>  momentum using just the local potential.  Print
!>  out results, this is used to find if any ghost
!>  states exist for the potential.
!>  See Gonze, Kackell, and Scheffler, Phy. Rev. B. 41, 12264 (1990)
!>  The ghosts are identified by counting levels in a box (atom_kb_ghost_box).
!>  It stops if the levels are very far from the semi-local ones.
!>
!>  \author       J.L.Martins
!>  \version      6.2.1
!>  \date         early 90s, May 2012, 28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_ghost_test(npot, lo, llocal, irel, nr, r, drdi, d2rodr,    &
         vscreen, vlocal, vionic, ev, nprkb, inorm, vkbproj, irayps,          &
         iowrite, mxdl, mxdnr)

! adapted from the old program jlm 22/5/2012
! converted to f90 10/6/2012
! mxdnr, mxdl, 17 August 2021. JLM
! Tolerance for scattering states. 22 May 2022. JLM
! channels with two projectors, atom_kb_ghost_box. 22 December 2026. claude
! all channels use atom_kb_ghost_box, the Gonze table is only printed. 28 December 2026. claude
! energies of the levels, spin-orbit average, stops if they are very wrong,
! the local channel is also tested (projectors of j = l+-1/2). 28 December 2026. claude

! The average (l e(l-1/2) + (l+1) e(l+1/2)) / (2l+1) of the levels is equal to the level
! without spin-orbit only in first order.  The largest difference for the 118 elements
! is 0.07 Ry (7p of Og), TOLSO is twice that value.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdl                             !<  dimension of angular momentum components
  integer, intent(in)               ::  mxdnr                            !<  dimension of radial grid points.

  integer, intent(in)               ::  iowrite                          !<  default tape for writing

  integer, intent(in)               ::  npot(-1:1)                       !<  number of orbitals to be calculated
  integer, intent(in)               ::  lo(mxdl+1,-1:1)                  !<  angular momentum of orbital
  integer, intent(in)               ::  llocal                           !< angular momentum for local potential (negative: maximum of l-dependent)

  character(len=3), intent(in)      ::  irel                             !<  flag for relativistic (r) or spin-polarized (s) original calculation

  integer, intent(in)               ::  nr                               !<  number of points in the radial grid
  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points   r(i) = a*(exp(b*i)-1), i=1,...,nr
  real(REAL64), intent(in)          ::  drdi(mxdnr)                      !<  (d r(i) / d i)
  real(REAL64), intent(in)          ::  d2rodr(mxdnr)                    !<  (d^2 r(i) / d i^2) / (d r / d i)
  real(REAL64), intent(in)          ::  vscreen(mxdnr)                   !<  screening potential
  real(REAL64), intent(in)          ::  vlocal(mxdnr)                    !<  r*local pseudopotential
  real(REAL64), intent(in)          ::  vionic(mxdnr,0:mxdl,-1:1)        !<  r*pseudopotential, -1: j=l-1/2;  0: average;  1:  j=l+1/2
  real(REAL64), intent(in)          ::  ev(0:mxdl,-1:1)                  !<  reference energy of the (first) projector (l,2j-2l)
  integer, intent(in)               ::  nprkb(0:mxdl,-1:1)               !<  number of projectors of channel (l,2j-2l)
  integer, intent(in)               ::  inorm(0:mxdl,-1:1,2)             !<  sign of denominator of KB operator
  real(REAL64), intent(in)          ::  vkbproj(mxdnr,0:mxdl,-1:1,2)     !<  kb-projector

! input and output

  character(len=10), intent(inout)     :: irayps(4)                      !<  type of pseudopotential

! local variables

  integer                        ::  l, jmax, iflag
  integer                        ::  ifar, ifmax                     !  0: KB levels agree; 1: far from; 2: very far from the semi-local levels
  real(REAL64)                   ::  evt
  real(REAL64)                   ::  eav, dev                        !  average of j=l-1/2 and j=l+1/2, and its deviation
  logical                        ::  lany                            !  ghost in some channel
  character(len=8)               ::  cj                              !  value of j for the warning
  logical                        ::  lghost                          !  ghost in the channel
  real(REAL64)                   ::  eghost                          !  energy of the ghost (it is in the printed levels)

! allocatable arrays

  real(REAL64), allocatable      ::  ev0(:), ev1(:)
  real(REAL64), allocatable      ::  e1sl(:,:), e1kb(:,:)            !  lowest semi-local and KB levels (l,2j-2l)
  real(REAL64), allocatable      ::  rpsi(:), drpsidr(:)
  real(REAL64), allocatable      ::  v(:)

! parameters

  real(REAL64), parameter          :: ZERO = 0.0_REAL64
  real(REAL64), parameter          :: TOL = 1.0E-06_REAL64
  real(REAL64), parameter          :: TOLSO = 0.15_REAL64            !  tolerance for the spin-orbit average (Ry)
  real(REAL64), parameter          :: FACSTOP = 10.0_REAL64          !  stops if the deviation is FACSTOP*TOLSO

! counters

  integer                        :: i, j, k


  allocate(ev0(0:mxdl),ev1(0:mxdl))
  allocate(e1sl(0:mxdl,-1:1),e1kb(0:mxdl,-1:1))
  allocate(rpsi(mxdnr),drpsidr(mxdnr))
  allocate(v(mxdnr))

  j = 0
  do i = 1,npot(j)

    l = lo(i,j)
    if (llocal /= l) then
      evt = ev(l,j)

      v(1) = zero
      do k = 2,nr
        v(k) = (vlocal(k)  + (l*(l+1)) /r(k)) / r(k)  + vscreen(k)
      enddo

      ev0(l) = evt
      call atom_atm_difnrl(nr, r, drdi, d2rodr, v, rpsi, drpsidr,        &
       l+1, l, ev0(l), iflag, TOL,                                       &
       iowrite, mxdnr)

      ev1(l) = evt
      call atom_atm_difnrl(nr, r, drdi, d2rodr, v, rpsi, drpsidr,        &
       l+2, l, ev1(l), iflag, TOL,                                       &
       iowrite, mxdnr)

    endif

  enddo

  jmax = 0
  if(irel == 'rel') jmax = 1

  write(iowrite,*)
  write(iowrite,*)
  write(iowrite,'("  Ghost State Test (X. Gonze et al)")')
  write(iowrite,*)
  write(iowrite,'("  l     j",4x,"0-node-eigen    1-node-eigen ",        &
         &   "      True-eigen   inorm")')
  write(iowrite,*)

  do j = -jmax,jmax

    do i = 1,npot(j)
      l = lo(i,j)

      if (llocal /= l .and. nprkb(l,j) == 1) then
        if(j == 0) then
          write(iowrite,'(1x,i2,9x,3(f12.6,4x),i2)')                     &
             l, ev0(l), ev1(l), ev(l,j), inorm(l,j,1)
        else
          write(iowrite,'(1x,i2,2x,i3,"/2  ",3(f12.6,4x),i2)')           &
             l, 2*l+j, ev0(l), ev1(l), ev(l,j), inorm(l,j,1)
        endif
      endif

    enddo

  enddo

! the decision is from the number of levels and their energies

  write(iowrite,*)
  write(iowrite,*)
  write(iowrite,'("  Ghost State Test (number of levels)")')
  write(iowrite,*)

  lany = .FALSE.
  ifmax = 0
  e1sl(:,:) = ZERO
  e1kb(:,:) = ZERO

  do j = -jmax,jmax

    do i = 1,npot(j)
      l = lo(i,j)

      call atom_kb_ghost_box(l, j, nr, r, drdi, d2rodr,                  &
         vscreen, vlocal, vionic(:,l,j), nprkb(l,j), inorm(l,j,:),       &
         vkbproj(:,l,j,:), lghost, eghost, e1sl(l,j), e1kb(l,j), ifar,   &
         iowrite, mxdnr)

      ifmax = max(ifmax,ifar)

      if(ifar > 0) then
        cj = ' '
        if(j /= 0) write(cj,'("j = ",i2,"/2")') 2*l+j
        call problem_print(iowrite,1)
        if(iowrite /= 6) call problem_print(6,1)
        if(.not. lany) then
          irayps(1) = ' W R O N G'
          irayps(2) = '  K B   L '
          irayps(3) = 'E V E L S '
          irayps(4) = '  !!!     '
        endif
      endif

      if(lghost) then
        lany = .TRUE.
        write(iowrite,'(//,"  WARNING:     GHOST STATE   GHOST!!!",//)')
        if(iowrite /= 6) then
          write(6,'(//,"  WARNING:     GHOST STATE   GHOST!!!",//)')
        endif
        irayps(1) = ' G H O S T'
        irayps(2) = '  S T A T '
        irayps(3) = 'E  P R E S'
        irayps(4) = ' E N T !!!'
      endif

    enddo

  enddo

! average of j = l-1/2 and j = l+1/2 with the scalar-relativistic level

  if(irel == 'rel') then

    write(iowrite,*)
    write(iowrite,'("  Lowest KB level (Ry):  l    j-average    without spin-orbit")')
    write(iowrite,*)

    do i = 1,npot(0)
      l = lo(i,0)

      if(l > 0) then
        eav = (l*e1kb(l,-1) + (l+1)*e1kb(l,1)) / (2*l+1)
        write(iowrite,'(22x,i4,2f14.6)') l, eav, e1kb(l,0)

        dev = abs(eav - e1kb(l,0))
        if(dev > TOLSO) then
          call problem_print(iowrite,2)
          if(iowrite /= 6) call problem_print(6,2)
          ifmax = max(ifmax,1)
        endif
        if(dev > FACSTOP*TOLSO) ifmax = 2
      endif

    enddo

  endif

! the KB files are written after this subroutine

  if(ifmax == 2) then
    call problem_print(iowrite,3)
    if(iowrite /= 6) call problem_print(6,3)

    STOP 1

  endif

  deallocate(ev0,ev1)
  deallocate(e1sl,e1kb)
  deallocate(rpsi,drpsidr)
  deallocate(v)

  return

  contains

  subroutine problem_print(io,itext)

    integer, intent(in)             ::  io                               !  output tape
    integer, intent(in)             ::  itext                            !  choice of text

    write(io,*)
    write(io,*)
    if(itext == 1) then

      write(io,'("  WARNING:   WRONG KB LEVEL, l = ",i2,2x,a,/,          &
         &   13x,"the lowest KB level is at ",f14.6," Ry",/,             &
         &   13x,"the semi-local one is at  ",f14.6," Ry")')             &
             l, cj, e1kb(l,j), e1sl(l,j)

    elseif(itext == 2) then

       write(io,'("  WARNING:   WRONG SPIN-ORBIT AVERAGE, l = ",i2,/,      &
         & 13x,"the j-average of the lowest KB level is ",f14.6," Ry",/,   &
         & 13x,"the level without spin-orbit is         ",f14.6," Ry")')   &
           l, eav, e1kb(l,0)

    elseif(itext == 3) then

       write(io,'("  STOPPED:   THIS KB PSEUDOPOTENTIAL IS NOT USABLE",//,    &
         &    "  Its levels are very far from those of the semi-local",       &
         &    " pseudopotential.",/,                                          &
         &    "  Change the local potential or the core radii.",/,            &
         &    "  The files with the KB pseudopotential were not written,",/,  &
         &    "  if they are in this directory they are from a previous",     &
         &    " calculation.")')

    endif
    write(io,*)
    write(io,*)

  end subroutine problem_print

end subroutine atom_kb_ghost_test
