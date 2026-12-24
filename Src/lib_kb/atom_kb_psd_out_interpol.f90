!>  Interpolates from the atom code grid to another grid,
!>  the local and non-local pseudopotentials, the wavefunctions
!>  and charge densities (core and valence).
!>  Used for the UPF and psp8 formats
!>
!>  \author       J.L.Martins
!>  \version      6.2.1
!>  \date         15 November 2024, 23 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_psd_out_interp(nr, r, nrupf, rupf, lso,               &
      vlocal, lmax_pot, vkbproj, lmax_psi, rpsi, rpsi2, cdv, cdc,        &
      vlocupf, vnlupf, chi, chi2, cdvupf, cdcupf,                        &
      mxdl, mxdnr)

! Extracted from atom_kb_psd_out_upf. 15 November 2024. JLM
! values at r = 0 from symmetric points (grid_interp_even). 8 November 2026. claude+JLM
! two projectors per channel. 22 December 2026. claude
! second wave-functions of channels with two orbitals (if not zero), rpsi2, chi2. 23 December 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! dimensions:

  integer, intent(in)               ::  mxdl                             !<  dimension of angular momentum components
  integer, intent(in)               ::  mxdnr                            !<  dimension of radial grid points.

! input:

  integer, intent(in)               ::  nr                               !<  number of points in the radial grid
  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points   r(i) = a*(exp(b*(i-1))-1), i=1,...,nr

  integer, intent(in)               ::  nrupf                            !<  number of points in the UPF grid
  real(REAL64), intent(in)          ::  rupf(nrupf)                      !<  radial grid points   rupf(i) = a*(exp(b*(i-1))), i=1,...,nrupf

  logical, intent(in)               ::  lso                              !<  indicates that spin-orbit is used

  real(REAL64), intent(in)          ::  vlocal(mxdnr)                    !<  r*local pseudopotential
  real(REAL64), intent(in)          ::  cdc(mxdnr)                       !<  4*pi*r**2 charge density of core
  real(REAL64), intent(in)          ::  cdv(mxdnr)                       !<  4*pi*r**2 charge density of valence.  kb_conv is not spin polarized...

  integer                           ::  lmax_pot                         !<  maximum angular momentum in potential
  real(REAL64), intent(in)          ::  vkbproj(mxdnr,0:mxdl,-1:1,2)     !<  kb-projector(r(i),l,2j-2l,k)

  integer, intent(in)               ::  lmax_psi                         !<  maximum angular momentum in wave-functions
  real(REAL64), intent(in)          ::  rpsi(mxdnr,0:mxdl,-1:1)          !<  wavefunctions (r(i),l,2j-2l).
  real(REAL64), intent(in)          ::  rpsi2(mxdnr,0:mxdl,-1:1)         !<  second wavefunctions of channels with two orbitals (zero otherwise)

! output

  real(REAL64), intent(out)         ::  vlocupf(nrupf)                   !<  local pseudopotential (not r*vlocal) for UPF
  real(REAL64), intent(out)         ::  vnlupf(nrupf,0:mxdl,-1:1,2)      !<  kb-projectors (multiplied by r) for UPF
  real(REAL64), intent(out)         ::  chi(nrupf,0:mxdl,-1:1)           !<  wavefunctions (r(i),l,2j-2l) for UPF (r*psi)
  real(REAL64), intent(out)         ::  chi2(nrupf,0:mxdl,-1:1)          !<  second wavefunctions for UPF (r*psi), zero if rpsi2 is zero
  real(REAL64), intent(out)         ::  cdcupf(nrupf)                    !<  charge density of core (rho, not 4*pi*r**2 rho).
  real(REAL64), intent(out)         ::  cdvupf(nrupf)                    !<  4*pi*r**2 charge density of valence.

! spline interpolation

  real(REAL64), allocatable        ::  yp(:),ypp(:),wlu(:,:)
  real(REAL64), allocatable        ::  ypi(:),yppi(:)

! other variables

  integer                          ::  ierr
  integer                          ::  jmin, jmax, imin
  integer                          ::  nrange, nrange_upf                !  maximum range of projectors in original and interpolated grids
  logical                          ::  lexit
  integer                          ::  ifail
  real(REAL64)                     ::  rzero(1)                          !  r = 0
  real(REAL64)                     ::  fzero(1,0:0)                      !  value of a function at r = 0
  real(REAL64)                     ::  errzero(0:0)                      !  estimate of its error
  real(REAL64), allocatable        ::  f(:)                              !  even function at r(2),...,r(nr)

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  PI4 = 16*atan(1.0_REAL64)
  real(REAL64), parameter    ::  EPS = epsilon(ZERO)

! counters

  integer       ::   i, j, l, kp


  allocate(yp(nr),ypp(nr),wlu(nr,3))
  allocate(ypi(nrupf),yppi(nrupf))

! interpolates local potential

  call splift (r, vlocal, yp, ypp, nr, wlu, ierr, 0, ZERO,ZERO,ZERO,ZERO)

  if(ierr /= 1) then
    write(6,*) '   STOPPED in atom_kb_psd_out_interp'
    write(6,*) '   error in splift vlocal'
    stop
  endif

  call splint (r, vlocal, ypp, nr, rupf, vlocupf, ypi, yppi, nrupf, ierr)

  if(ierr /= 1) then
    write(6,*) '   STOPPED in atom_kb_psd_out_interp'
    write(6,*) '   error in splint vlocal'
    stop
  endif

! value at r = 0 from vlocal(2)/r(2), vlocal(3)/r(3),... and their symmetric points

  allocate(f(nr-1))
  rzero(1) = ZERO

  imin = 1
  if(abs(rupf(1)) < EPS) then
    imin = 2
    do i = 2,nr
      f(i-1) = vlocal(i)/r(i)
    enddo
    call grid_interp_even(6, 0, nr-1, r(2:nr), f, 1, rzero, fzero, errzero, ifail, 1)
    if(ifail == 0) then
      vlocupf(1) = fzero(1,0)
    else
      vlocupf(1) = vlocupf(2)/rupf(2)
    endif
  endif
  do i = imin,nrupf
    vlocupf(i) = vlocupf(i)/rupf(i)
  enddo

! interpolates KB projectors

! first finds range

  nrange = nr
  lexit = .FALSE.
  do i = nr,1,-1
    do l = 0,lmax_pot

      if(lso) then
        jmin = -1
        jmax = 1
        if(l == 0) jmin = 0
      else
        jmin = 0
        jmax = 0
      endif

      do j = jmin,jmax
        if(abs(vkbproj(i,l,j,1)) > EPS/100 .or.                          &
           abs(vkbproj(i,l,j,2)) > EPS/100) then
          lexit = .TRUE.

          exit

        endif
      enddo

      if(lexit) exit

    enddo

    if(lexit) exit

    nrange = i

  enddo

  nrange_upf = nrupf
  do i = nrupf,1,-1

    if(rupf(i) < r(nrange)) exit

    nrange_upf = i
  enddo

! now makes sure it is an interpolation...

  nrange = nr
  do i = nr,1,-1

    if(r(i) < rupf(nrange_upf)) exit

    nrange = i
  enddo

  if(nrange == nr) then
    write(6,*) '   STOPPED in atom_kb_psd_out_interp'
    write(6,*) '   new grid is larger than old  ', r(nr), rupf(nrupf)
    stop
  endif

  vnlupf(:,:,:,:) = ZERO

  do l = 0,lmax_pot

    if(lso) then
      jmin = -1
      jmax = 1
      if(l == 0) jmin = 0
    else
      jmin = 0
      jmax = 0
    endif

    do j = jmin,jmax
    do kp = 1,2

      if(kp /= 2 .or. maxval(abs(vkbproj(:,l,j,2))) > EPS) then

        call splift (r, vkbproj(:,l,j,kp), yp, ypp, nr, wlu, ierr, 1,        &
                     ZERO,ZERO,ZERO,ZERO)

        if(ierr /= 1) then
          write(6,*) '   STOPPED in atom_kb_psd_out_interp'
          write(6,*) '   error in splift vkbproj  ', l
          stop
        endif

        call splint (r, vkbproj(:,l,j,kp), ypp, nr, rupf, vnlupf(:,l,j,kp),  &
                     ypi, yppi, nrange_upf, ierr)

        if(ierr /= 1) then
          write(6,*) '   STOPPED in atom_kb_psd_out_interp'
          write(6,*) '   error in splint vkbproj  ', l
          stop
        endif

        do i = 1,nrupf
          vnlupf(i,l,j,kp) = vnlupf(i,l,j,kp)*rupf(i)
        enddo

      endif

    enddo
    enddo

  enddo

! interpolates wave-functions

  do l = 0,lmax_psi

    if(lso) then
      jmin = -1
      jmax = 1
      if(l == 0) jmin = 0
    else
      jmin = 0
      jmax = 0
    endif

    do j = jmin,jmax

      call splift (r, rpsi(:,l,j), yp, ypp, nr, wlu, ierr, 1, ZERO,ZERO,ZERO,ZERO)

      if(ierr /= 1) then
        write(6,*) '   STOPPED in atom_kb_psd_out_interp'
        write(6,*) '   error in splift rpi', l
        stop
      endif

      call splint (r, rpsi(:,l,j), ypp, nr, rupf, chi(:,l,j), ypi, yppi, nrupf, ierr)

      if(ierr /= 1) then
        write(6,*) '   STOPPED in atom_kb_psd_out_interp'
        write(6,*) '   error in splint rpsi  ', l
        stop
      endif

      chi2(:,l,j) = ZERO
      if(maxval(abs(rpsi2(:,l,j))) > EPS) then

        call splift (r, rpsi2(:,l,j), yp, ypp, nr, wlu, ierr, 1, ZERO,ZERO,ZERO,ZERO)

        if(ierr /= 1) then
          write(6,*) '   STOPPED in atom_kb_psd_out_interp'
          write(6,*) '   error in splift rpsi2', l
          stop
        endif

        call splint (r, rpsi2(:,l,j), ypp, nr, rupf, chi2(:,l,j), ypi, yppi, nrupf, ierr)

        if(ierr /= 1) then
          write(6,*) '   STOPPED in atom_kb_psd_out_interp'
          write(6,*) '   error in splint rpsi2 ', l
          stop
        endif

      endif

    enddo

  enddo

! interpolates charge densities

  call splift (r, cdv, yp, ypp, nr, wlu, ierr, 1, ZERO,ZERO,ZERO,ZERO)

  if(ierr /= 1) then
    write(6,*) '   STOPPED in atom_kb_psd_out_interp'
    write(6,*) '   error in splift valence charge'
    stop
  endif

  call splint (r, cdv, ypp, nr, rupf, cdvupf, ypi, yppi, nrupf, ierr)

  if(ierr /= 1) then
    write(6,*) '   STOPPED in atom_kb_psd_out_interp'
    write(6,*) '   error in splint valence charge'
    stop
  endif


  call splift (r, cdc, yp, ypp, nr, wlu, ierr, 1, ZERO,ZERO,ZERO,ZERO)

  if(ierr /= 1) then
    write(6,*) '   STOPPED in atom_kb_psd_out_interp'
    write(6,*) '   error in splift core charge'
    stop
  endif

  call splint (r, cdc, ypp, nr, rupf, cdcupf, ypi, yppi, nrupf, ierr)

  if(ierr /= 1) then
    write(6,*) '   STOPPED in atom_kb_psd_out_interp'
    write(6,*) '   error in splint core charge'
    stop
  endif

! value at r = 0 from cdc(2)/r(2)**2, cdc(3)/r(3)**2,... and their symmetric points

  imin = 1
  if(abs(rupf(1)) < EPS) then

    imin = 2
    do i = 2,nr
      f(i-1) = cdc(i) / (PI4*r(i)*r(i))
    enddo
    call grid_interp_even(6, 0, nr-1, r(2:nr), f, 1, rzero, fzero, errzero, ifail, 1)
    if(ifail == 0) then
      cdcupf(1) = fzero(1,0)
    else
      cdcupf(1) = cdcupf(2) / (PI4*rupf(2)*rupf(2))
    endif

  endif

  do i = imin,nrupf
    cdcupf(i) = cdcupf(i) / (PI4*rupf(i)*rupf(i))
  enddo

  deallocate(f)


  return

end subroutine atom_kb_psd_out_interp

