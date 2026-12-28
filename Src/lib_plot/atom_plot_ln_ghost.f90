!>  Identifies the scattering channels of the Kleinman-Bylander
!>  pseudopotential that have a ghost state or a wrong level, and prepares the warning for
!>  the figures of the logarithmic derivatives.  A ghost state below the
!>  range of energies of the figure is not seen in the curves.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_plot_ln_ghost(nr, r, drdi, d2rodr,                       &
      nsc, lo, iso,                                                      &
      lmax_v, nprkb, vkbproj, vionic, vhxc, vlocal, inorm,               &
      ghost,                                                             &
      iowrite, mxdnr, mxdl, mxdsc)

! written 28 December 2026. claude+JLM
! lowest level far from the semi-local one. 28 December 2026. claude

! It is the test of atom_kb_ghost_test, with the levels in a box (atom_kb_ghost_box).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  iowrite                          !<  default tape for writing

  integer, intent(in)               ::  mxdnr                            !<  dimension of the number of radial points
  integer, intent(in)               ::  mxdl                             !<  dimension of angular momentum
  integer, intent(in)               ::  mxdsc                            !<  dimension of maximum scattering channels

  integer, intent(in)               ::  nr                               !<  number of radial points
  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points
  real(REAL64), intent(in)          ::  drdi(mxdnr)                      !<  d r(i) / d i
  real(REAL64), intent(in)          ::  d2rodr(mxdnr)                    !<  (d^2 r(i) / d i^2) / (d r / d i)

  integer, intent(in)               ::  nsc                              !<  number of scattering channels
  integer, intent(in)               ::  lo(mxdsc)                        !<  angular quantum number l
  integer, intent(in)               ::  iso(mxdsc)                       !<  2*spin or 2*(j-l)

  integer, intent(in)               ::  lmax_v                           !<  maximum angular momentum in pseudopotential
  real(REAL64), intent(in)          ::  vionic(mxdnr,0:mxdl,-1:1)        !<  r*semi-local pseudopotential in Rydberg
  real(REAL64), intent(in)          ::  vhxc(mxdnr,-1:1)                 !<  screening potential in Rydberg

  integer, intent(in)               ::  nprkb(0:mxdl,-1:1)               !<  number of projectors of channel (l,2j-2l)
  real(REAL64), intent(in)          ::  vkbproj(mxdnr,0:mxdl,-1:1,2)     !<  KB projector
  real(REAL64), intent(in)          ::  vlocal(mxdnr)                    !<  local potential
  integer, intent(in)               ::  inorm(0:mxdl,-1:1,2)             !<  sign of denominator of KB operator

! output

  character(len=*), intent(out)     ::  ghost(mxdsc)                     !<  warning for the figure (blank: no ghost, no wrong level)

! allocatable arrays

  real(REAL64), allocatable         ::  rvlocal(:)                       !  r*local potential

! local variables

  logical            ::  lghost                                          !  ghost in the channel
  real(REAL64)       ::  eghost                                          !  its energy
  real(REAL64)       ::  e1sl, e1kb                                      !  lowest semi-local and KB levels
  integer            ::  ifar                                            !  0: the KB levels agree with the semi-local levels
  character(len=12)  ::  cen

! counters

  integer            ::  i, j, l


  allocate(rvlocal(mxdnr))

  do j = 1,nr
    rvlocal(j) = r(j)*vlocal(j)
  enddo

  write(iowrite,*)
  write(iowrite,'("  Ghost State Test (number of levels)")')
  write(iowrite,*)

  do i = 1,nsc

    ghost(i) = ' '
    l = lo(i)

!   no projectors for l > lmax_v or in the local channel

    if(l <= lmax_v) then
      if(nprkb(l,iso(i)) > 0 .and. any(inorm(l,iso(i),:) /= 0)) then

        call atom_kb_ghost_box(l, iso(i), nr, r, drdi, d2rodr,           &
            vhxc(:,iso(i)), rvlocal, vionic(:,l,iso(i)),                 &
            nprkb(l,iso(i)), inorm(l,iso(i),:), vkbproj(:,l,iso(i),:),   &
            lghost, eghost, e1sl, e1kb, ifar,                            &
            iowrite, mxdnr)

        if(lghost) then
          write(cen,'(f12.2)') eghost
          ghost(i) = 'GHOST STATE at '//trim(adjustl(cen))//' Ry'
        elseif(ifar > 0) then
          write(cen,'(f12.2)') e1kb
          ghost(i) = 'WRONG LEVEL at '//trim(adjustl(cen))//' Ry'
        endif
        if(ghost(i) /= ' ') then
          write(6,'(/,"  WARNING:   ",a," in the KB pseudopotential, l = ",i2,/)')   &
              trim(ghost(i)), l
        endif

      endif
    endif

  enddo

  deallocate(rvlocal)

  return

end subroutine atom_plot_ln_ghost
