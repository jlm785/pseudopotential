!>  Finds the wave function and energies
!>  for a kleinman-Bylander type of potential.
!>  The non-local equation is solved directly (atom_kb_test_difnrl),
!>  the energy level from the previous iteration is only used
!>  to start the search.
!>
!>  \author       Norm Troullier, Jose Luis Martins, claude
!>  \version      6.2.1
!>  \date         1980s, 22 June 2021, 28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_test_dsolv2(iter, iconv,                              &
       nr, r, drdi, d2rodr,                                              &
       norb, no, lo, iso, zo,                                            &
       cdv, vhxc, ev, ek, ep,                                            &
       vlocal, nprkb, vkbproj, inorm,                                    &
       ifail, iowrite, mxdnr, mxdorb, mxdl)

! converted to fortran 90, March 1st 2018
! cleanup and new interface, July 2019. JLM
! exit bug. 22 June 2021. JLM
! mxdnr, mxdl, 17 September 2021. JLM
! KB term regularized at nodes of the previous wave-function. 25 October 2026. claude
! ifail instead of stop if a wave-function is not found. 8 November 2026. claude+JLM
! rpsi per orbital (two valence orbitals with the same l, MRPP). 20 December 2026. claude
! up to two projectors per channel. 22 December 2026. claude
! MAJOR REWRITING: direct solution of the non-local equation (the KB term was iterated as a local
!    potential, which may be unstable), rpsi is no longer needed. 28 December 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)


! input

  integer, intent(in)               ::  iowrite                          !<  default tape for writing

  integer, intent(in)               ::  mxdorb                           !<  dimension of the number of orbitals
  integer, intent(in)               ::  mxdnr                            !<  dimension of the number of radial points
  integer, intent(in)               ::  mxdl                             !<  dimension angular momentum

  integer, intent(in)               ::  iter                             !<  iteration number
  integer, intent(in)               ::  iconv                            !<  convergence flag (if iconv = 1, calculates Hartree energy)

  integer, intent(in)               ::  nr                               !<  number of radial points

  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points
  real(REAL64), intent(in)          ::  drdi(mxdnr)                      !<  d r(i) / d i
  real(REAL64), intent(in)          ::  d2rodr(mxdnr)                    !<  (d^2 r(i) / d i^2) / (d r / d i)

  integer, intent(in)               ::  norb                             !<  number of orbitals

  integer, intent(in)               ::  no(mxdorb)                       !<  principal quantum number n
  integer, intent(in)               ::  lo(mxdorb)                       !<  angular quantum number l
  integer, intent(in)               ::  iso(mxdorb)                      !<  2*spin or 2*(j-l)
  real(REAL64), intent(in)          ::  zo(mxdorb)                       !<  orbital occupation

  integer, intent(in)               ::  nprkb(0:mxdl,-1:1)               !<  number of projectors of channel (l,2j-2l)
  real(REAL64), intent(in)          ::  vkbproj(mxdnr,0:mxdl,-1:1,2)     !<  kb-projector
  real(REAL64), intent(in)          ::  vlocal(mxdnr)                    !<  local pseudopotential
  integer, intent(in)               ::  inorm(0:mxdl,-1:1,2)             !<  sign of denominator of KB operator

  real(REAL64), intent(in)          ::  vhxc(mxdnr,mxdorb)               !<  screening potential in Rydberg for each orbital

! output

  real(REAL64), intent(out)         ::  cdv(mxdnr,-1:1)                  !<  4*pi*r**2 * valence charge density

  real(REAL64), intent(out)         ::  ek(mxdorb)                       !<  orbital kinetic energy
  real(REAL64), intent(out)         ::  ep(mxdorb)                       !<  orbital potential energy

  integer, intent(out)              ::  ifail                            !<  0: ok;  iflag of the solver if a wave-function was not found;  9: an occupied orbital is not bound

! input and output

  real(REAL64), intent(inout)       ::  ev(mxdorb)                       !<  orbital energy

! allocatable work arrays

  real(REAL64), allocatable         ::  v(:)                             !  work array (potential)
  real(REAL64), allocatable         ::  ar(:), br(:)                     !  work array (wave-functions)

! local variables

  integer        ::  llp
  integer        ::  iflag

  real(REAL64)   ::  denr

  real(REAL64)   ::  prowav                                              !  projection of the wave-function

  logical        ::  lsp, lnosp

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64

! counters

  integer     ::  i, j, k, l, kp, js


  ifail = 0

  allocate(v(mxdnr))
  allocate(ar(mxdnr), br(mxdnr))

! Initialize arrays for charge density

  do i = 1,nr
    cdv(i,-1) = ZERO
    cdv(i, 0) = ZERO
    cdv(i, 1) = ZERO
  enddo

! Start the loop over orbitals.
! Note that spin zero is treated as down.

  do i = 1,norb

    if (no(i) > 0 .and. (zo(i) /= 0.0 .or. iconv /= 0)) then

      l  = lo(i)
      llp = l*(l+1)
      js = iso(i)

      do j = 2,nr
        v(j) = vlocal(j) + llp/(r(j)*r(j)) + vhxc(j,i)
      enddo
      v(1) = v(2)

!     the states of the channel are l+1, l+2, ...

      call atom_kb_test_difnrl(nr, r, drdi, d2rodr, v,                   &
          nprkb(l,js), inorm(l,js,:), vkbproj(:,l,js,:),                 &
          ar, br, no(i)-l, l, ev(i), iflag,                              &
          iowrite, mxdnr)

!     an unbound orbital (iflag = 1) is accepted in the intermediate iterations

      if(iflag > 1) then
        ifail = iflag
        write(iowrite,*)
        write(iowrite,'("  dsolv2: wave-function not found, iflag = ",   &
                  &  i3,"  iter = ",i3,"  iorb = ",i3)') iflag, iter, i
        write(iowrite,*)
      elseif(iflag == 1 .and. iconv == 1 .and. zo(i) > ZERO) then
        ifail = 9
        write(iowrite,*)
        write(iowrite,'("  dsolv2: an occupied orbital is not bound, iter = ",  &
                  &  i3,"  iorb = ",i3,"  ev = ",f12.6)') iter, i, ev(i)
        write(iowrite,*)
      endif

      if(ifail /= 0) then
        deallocate(v)
        deallocate(ar, br)

        return

      endif

!     Add to the charge density.
        do  j = 1,nr
          denr = zo(i) * ar(j) * ar(j)
          cdv(j,iso(i)) = cdv(j,iso(i)) + denr
        enddo

!     Compute various quantitities if last iteration.

      if (iconv == 1) then

        call atom_kb_test_orban(i, ar, br, nr, r, drdi,                  &
            norb, no, lo, zo, iso ,v, ev, ek, ep,                        &
            iowrite, mxdnr, mxdorb, mxdl)

!       adds the energy of the KB term

        do kp = 1,nprkb(l,js)
          prowav = ZERO
          do j = 2,nr
            prowav = prowav + drdi(j)*r(j)*vkbproj(j,l,js,kp)*ar(j)
          enddo
          ep(i) = ep(i) + inorm(l,js,kp)*prowav*prowav
        enddo

      endif

    endif

  enddo

! End loop over orbitals.

! redistribute density

  lsp = .FALSE.
  lnosp = .FALSE.
  do k = 1,norb
    if(iso(k) == 0) then
      lnosp = .TRUE.
    else
      lsp = .TRUE.
    endif
  enddo

! paranoid check

  if(lsp .and. lnosp) then
    write(6,*)
    write(6,*) '   Stopped in kb_test_dsolv2.  Inconsistent spin structure'
    write(6,*)

    STOP

  endif

  if(lsp) then
    do i = 1,nr
      cdv(i, 0) = cdv(i,-1) + cdv(i, 1)
    enddo
  else
    do i = 1,nr
      cdv(i,-1) = cdv(i, 0) / 2
      cdv(i, 1) = cdv(i, 0) / 2
    enddo
  endif

  deallocate(v)
  deallocate(ar, br)

  return

end subroutine atom_kb_test_dsolv2
