!>  Finds the wave function and energies
!>  for a kleinman-Bylander type of potential.
!>  The energy level and wave-function from the previous iteration is used
!>  as initial guess, and they must therefore be reasonable
!>  accurate.
!>
!>  \author       Norm Troullier, Jose Luis Martins
!>  \version      6.2.1
!>  \date         1980s, 22 June 2021, 22 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_test_dsolv2(iter, iconv,                              &
       nr, r, drdi, d2rodr,                                              &
       norb, no, lo, iso, zo,                                            &
       cdv, vhxc, ev, ek, ep,                                            &
       vlocal, nprkb, vkbproj, inorm, rpsi,                              &
       ifail, iowrite, mxdnr, mxdorb, mxdl)

! converted to fortran 90, March 1st 2018
! cleanup and new interface, July 2019. JLM
! exit bug. 22 June 2021. JLM
! mxdnr, mxdl, 17 September 2021. JLM
! KB term regularized at nodes of the previous wave-function. 25 October 2026. claude
! ifail instead of stop if a wave-function is not found. 8 November 2026. claude+JLM
! rpsi per orbital (two valence orbitals with the same l, MRPP). 20 December 2026. claude
! up to two projectors per channel. 22 December 2026. claude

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

  integer, intent(out)              ::  ifail                            !<  0: ok;  iflag of the solver if a wave-function was not found

! input and output

  real(REAL64), intent(inout)       ::  ev(mxdorb)                       !<  orbital energy

  real(REAL64), intent(inout)       ::  rpsi(mxdnr,mxdorb)               !<  wavefunctions (r(i),orbital)

! allocatable work arrays

  real(REAL64), allocatable         ::  v(:)                             !  work array (potential)
  real(REAL64), allocatable         ::  ar(:), br(:)                     !  work array (wave-functions)
  real(REAL64), allocatable         ::  work(:)                          !  work array (projector integration)
  real(REAL64), allocatable         ::  vkbt(:)                          !  KB term as a local potential

! local variables

  integer        ::  llp
  integer        ::  iflag

  real(REAL64)   ::  denr

  real(REAL64)   ::  revi

  real(REAL64)   ::  prowav(2)                                           !  sign times projection of the previous wave-function, per projector
  real(REAL64)   ::  vkbr                                                !  KB term times rpsi


  logical        ::  lsp, lnosp

  real(REAL64)   ::  rpsimax                                             !  max |rpsi| of previous wave-function in the range of the projector
  real(REAL64)   ::  projmax                                             !  max |vkbproj|, defines the range of the projectors
  logical        ::  lin1, lin2                                          !  inside the range of the projectors
  integer        ::  ja, jb                                              !  limits of region near a node

! constants

  real(REAL64), parameter    ::  ONE = 1.0_REAL64, ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  SMEV = 0.0001_REAL64
  real(REAL64), parameter    ::  TOL = 1.0E-12_REAL64
  real(REAL64), parameter    ::  FNODE = 0.05_REAL64                     !  region near node where |rpsi| < FNODE max |rpsi|
  real(REAL64), parameter    ::  PRANGE = 1.0E-8_REAL64                  !  projector range where |vkbproj| > PRANGE max |vkbproj|

! counters

  integer     ::  i, j, k, l, kp, js


  ifail = 0

  allocate(v(mxdnr))
  allocate(ar(mxdnr), br(mxdnr))
  allocate(work(mxdnr))
  allocate(vkbt(mxdnr))

  revi = 10.0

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

      if (ev(i) >= 0.0) ev(i) = -SMEV

!     Set up the potential, set the wave functionc array to zero-ar.

!     find the projector operator factor prowav

      l  = lo(i)
      llp = l*(l+1)

!     assume previous wave-function is similar to final

      js = iso(i)

      prowav = ZERO

      do kp = 1,nprkb(l,js)

        do k = 1,nr
          work(k) = drdi(k)*r(k)*rpsi(k,i)*vkbproj(k,l,js,kp)
        enddo

        do k = 1,nr-4,4
            prowav(kp) = prowav(kp) +  7*(work(k  )+work(k+4))           &
                                    + 32*(work(k+1)+work(k+3))           &
                                    + 12* work(k+2)
        enddo
        prowav(kp) = 2*inorm(l,js,kp)*prowav(kp) / (45*ONE)

      enddo

      do j = 1,nr
        ar(j) = ZERO
        br(j) = ZERO
      enddo

!     KB term as a local potential, it diverges at nodes of the previous
!     wave-function (lowest states of the pseudopotential have no nodes,
!     but intermediate iterations may).  Near a node inside the range of
!     the projector it is replaced by a linear interpolation in r.

      projmax = ZERO
      do kp = 1,max(1,nprkb(l,js))
        do j = 2,nr
          projmax = max(projmax,abs(vkbproj(j,l,js,kp)))
        enddo
      enddo
      rpsimax = ZERO
      do j = 2,nr
        if(inrange(j)) rpsimax = max(rpsimax,abs(rpsi(j,i)))
      enddo

      do j = 2,nr
        if(rpsi(j,i) /= ZERO) then
          vkbr = prowav(1)*vkbproj(j,l,js,1)
          if(nprkb(l,js) == 2) vkbr = vkbr + prowav(2)*vkbproj(j,l,js,2)
          vkbt(j) = vkbr*r(j)/rpsi(j,i)
        else
          vkbt(j) = ZERO
        endif
      enddo

      j = 3
      do while (j <= nr)
        lin1 = inrange(j-1)
        lin2 = inrange(j)
        if(rpsi(j-1,i)*rpsi(j,i) <= ZERO .and. (lin1 .or. lin2)) then
          ja = j-1
          do while (ja > 2 .and. abs(rpsi(ja,i)) < FNODE*rpsimax)
            ja = ja-1
          enddo
          jb = j
          do while (jb < nr .and. abs(rpsi(jb,i)) < FNODE*rpsimax)
            jb = jb+1
          enddo
          do k = ja+1,jb-1
            vkbt(k) = vkbt(ja) + (vkbt(jb)-vkbt(ja))*(r(k)-r(ja))/(r(jb)-r(ja))
          enddo
          j = jb+1
        else
          j = j+1
        endif
      enddo

      do j = 2,nr
        v(j) = vlocal(j) + llp/(r(j)*r(j)) + vhxc(j,i) + vkbt(j)
      enddo

!     Call the integration routine.

      call atom_atm_difnrl(nr, r, drdi, d2rodr, v, ar, br,               &
          no(i), lo(i), ev(i), iflag, TOL,                               &
          iowrite, mxdnr)

      if(iflag /= 0) then
        write(iowrite,*)
        write(iowrite,'("  dsolv2: wave-function not found, iflag = ",   &
                  &  i3,"  iter = ",i3,"  iorb = ",i3)') iflag, iter, i
        write(iowrite,*)

        if(iflag > 4) then
          ifail = iflag
          deallocate(v)
          deallocate(ar, br)
          deallocate(work)
          deallocate(vkbt)

          return

        endif

      endif

!     update wave-function for next try

      do k = 1,nr
        rpsi(k,i) = (ar(k) + 2*rpsi(k,i)) / 3
      enddo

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
  deallocate(work)
  deallocate(vkbt)

  return

  contains

! point j is inside the range of a projector of the channel (l,js)

  logical function inrange(j)

    integer, intent(in)       ::  j

    inrange = abs(vkbproj(j,l,js,1)) > PRANGE*projmax
    if(nprkb(l,js) == 2) inrange = inrange .or.                          &
                         abs(vkbproj(j,l,js,2)) > PRANGE*projmax

  end function inrange

end subroutine atom_kb_test_dsolv2
