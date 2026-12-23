!>  Reference energies and wave-functions of the Kleinman-Bylander projectors.
!>
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         22 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_reference(npot, lo, irel, nr, r, drdi, d2rodr,        &
        vionic, vscreen, ev, rpsi, nref, evref, lfix,                    &
        nprkb, ev_ref, rpsi_ref,                                         &
        iowrite, mxdl, mxdnr)

! written 22 December 2026. claude
! second reference of channels with two orbitals. 22 December 2026. claude

! The reference of a channel is the lowest eigenstate of its semi-local
! pseudopotential (atom_kb_wvfct), unless psd.pot gives a fixed energy
! for it (an empty orbital with a fixed energy in atom.dat).  The
! wave-function is then integrated outwards at that energy, up to 10 bohr.
! A channel with two orbitals (MRPP) has a second reference, at the fixed
! energy of its second orbital, or the eigenstate with one more node.
! The eigenstates are kept for the other uses (basis, output files).

  implicit none

  integer, parameter          ::  REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdl                             !<  dimension of angular momentum
  integer, intent(in)               ::  mxdnr                            !<  dimension of radial grid points.

  integer, intent(in)               ::  iowrite                          !<  default tape for writing

  integer, intent(in)               ::  npot(-1:1)                       !<  number of orbitals to be calculated
  integer, intent(in)               ::  lo(mxdl+1,-1:1)                  !<  angular momentum of orbital
  character(len=3), intent(in)      ::  irel                             !<  flag for relativistic (r) or spin-polarized (s) original calculation

  integer, intent(in)               ::  nr                               !<  number of points in the radial grid
  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points   r(i) = a*(exp(b*i)-1), i=1,...,nr
  real(REAL64), intent(in)          ::  drdi(mxdnr)                      !<  (d r(i) / d i)
  real(REAL64), intent(in)          ::  d2rodr(mxdnr)                    !<  (d^2 r(i) / d i^2) / (d r / d i)
  real(REAL64), intent(in)          ::  vionic(mxdnr,0:mxdl,-1:1)        !<  r*pseudopotential, -1: j=l-1/2;  0: average;  1:  j=l+1/2
  real(REAL64), intent(in)          ::  vscreen(mxdnr)                   !<  screening potential

  real(REAL64), intent(in)          ::  ev(0:mxdl,-1:1)                  !<  eigenvalues (l,2j-2l)
  real(REAL64), intent(in)          ::  rpsi(mxdnr,0:mxdl,-1:1)          !<  r*wavefunctions (r(i),l,2j-2l)

  integer, intent(in)               ::  nref(0:mxdl,-1:1)                !<  number of reference energies in psd.pot for channel (l,2j-2l), 0 if none
  real(REAL64), intent(in)          ::  evref(0:mxdl,-1:1,2)             !<  reference energies (Ry) of the orbitals of the channel
  logical, intent(in)               ::  lfix(0:mxdl,-1:1,2)              !<  the reference energy is fixed (not an eigenvalue)

! output

  integer, intent(out)              ::  nprkb(0:mxdl,-1:1)               !<  number of projectors of channel (l,2j-2l)
  real(REAL64), intent(out)         ::  ev_ref(0:mxdl,-1:1,2)            !<  reference energies of the projectors (l,2j-2l,k)
  real(REAL64), intent(out)         ::  rpsi_ref(mxdnr,0:mxdl,-1:1,2)    !<  r*reference wavefunctions (r(i),l,2j-2l,k)

! local allocatable arrays

  real(REAL64), allocatable         ::  v(:)                             !  effective potential
  real(REAL64), allocatable         ::  drpsidr(:)                       !  d rpsi / d r

! local variables

  integer                           ::  l, jmax
  integer                           ::  nrevi                            !  wave-function calculated up to r(nrevi)
  integer                           ::  iflag

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  REVI = 10.0_REAL64                      !  wave-function at a fixed energy calculated up to REVI
  real(REAL64), parameter    ::  TOL = 1.0E-12_REAL64

! counters

  integer               ::  i, j, k


  allocate(v(mxdnr))
  allocate(drpsidr(mxdnr))

  nprkb = 0
  ev_ref = ZERO
  rpsi_ref = ZERO

  jmax = 0
  if(irel == 'rel') jmax = 1

  do j = -jmax,jmax
    do i = 1,npot(j)
      l = lo(i,j)

      nprkb(l,j) = 1

      if(nref(l,j) > 0 .and. lfix(l,j,1)) then

!       fixed reference energy

        ev_ref(l,j,1) = evref(l,j,1)

        v(1) = ZERO
        do k = 2,nr
          v(k) = (vionic(k,l,j) + (l*(l+1))/r(k)) / r(k) + vscreen(k)
        enddo

        call atom_atm_difnrl_one(nr, r, drdi, d2rodr, v,                 &
            rpsi_ref(:,l,j,1), drpsidr,                                  &
            l, ev_ref(l,j,1), REVI, nrevi, iflag,                        &
            iowrite, mxdnr)

        if(iflag > 4) then
          write(6,*)
          write(6,'("   Stopped in atom_kb_reference: wave-function ",   &
             &  "at fixed energy not found, iflag = ",i3)') iflag
          write(6,'("   l, 2j-2l, energy = ",2i3,f12.6)') l, j, ev_ref(l,j,1)
          write(6,*)

          STOP

        endif

        write(iowrite,*)
        write(iowrite,'("   l = ",i2,", 2j-2l = ",i2,": fixed reference ",     &
             &  "energy ",f12.6," Ry (eigenvalue ",f12.6," Ry), up to r = ",   &
             &  f7.3)') l, j, ev_ref(l,j,1), ev(l,j), r(nrevi)

      else

!       lowest eigenstate

        ev_ref(l,j,1) = ev(l,j)
        do k = 1,nr
          rpsi_ref(k,l,j,1) = rpsi(k,l,j)
        enddo

      endif

!     second reference (two orbitals in the channel)

      if(nref(l,j) == 2) then

        nprkb(l,j) = 2
        ev_ref(l,j,2) = evref(l,j,2)

        v(1) = ZERO
        do k = 2,nr
          v(k) = (vionic(k,l,j) + (l*(l+1))/r(k)) / r(k) + vscreen(k)
        enddo

        if(lfix(l,j,2)) then

          call atom_atm_difnrl_one(nr, r, drdi, d2rodr, v,               &
              rpsi_ref(:,l,j,2), drpsidr,                                &
              l, ev_ref(l,j,2), REVI, nrevi, iflag,                      &
              iowrite, mxdnr)

          if(iflag > 4) then
            write(6,*)
            write(6,'("   Stopped in atom_kb_reference: second ",          &
               &  "wave-function at fixed energy not found, iflag = ",i3)') iflag
            write(6,'("   l, 2j-2l, energy = ",2i3,f12.6)') l, j, ev_ref(l,j,2)
            write(6,*)

            STOP

          endif

          write(iowrite,'("   l = ",i2,", 2j-2l = ",i2,": second ",           &
               &  "reference at fixed energy ",f12.6," Ry, up to r = ",f7.3)')  &
               l, j, ev_ref(l,j,2), r(nrevi)

        else

!         eigenstate with one node, the all-electron energy is the initial guess

          call atom_atm_difnrl(nr, r, drdi, d2rodr, v,                   &
              rpsi_ref(:,l,j,2), drpsidr,                                &
              l+2, l, ev_ref(l,j,2), iflag, TOL,                         &
              iowrite, mxdnr)

          if(iflag /= 0) then
            write(6,*)
            write(6,'("   WARNING in atom_kb_reference: second ",          &
               &  "eigenstate, iflag = ",i3)') iflag
            write(6,'("   l, 2j-2l, energy = ",2i3,f12.6)') l, j, ev_ref(l,j,2)
            write(6,*)

            if(iflag > 4) STOP

          endif

          write(iowrite,'("   l = ",i2,", 2j-2l = ",i2,": second ",           &
               &  "reference at eigenvalue ",f12.6," Ry (all-electron ",      &
               &  f12.6," Ry)")') l, j, ev_ref(l,j,2), evref(l,j,2)

        endif

      endif

    enddo
  enddo

  deallocate(v)
  deallocate(drpsidr)

  return

end subroutine atom_kb_reference
