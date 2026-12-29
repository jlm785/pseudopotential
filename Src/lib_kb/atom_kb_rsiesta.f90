!>  Finds the cutoff radius of an orbital with the SIESTA recipe
!>  (energy shift ESHIFT) and the radius with 99% of its charge
!>
!>  \author       J.L.Martins+claude
!>  \version      6.2.1
!>  \date         30 August 2021, 29 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_rsiesta(nr, r, drdi, d2rodr, veff, rpsi, l, ev,       &
         r_siesta, r_99,                                                 &
         iowrite, mxdnr)

! split from atom_kb_basis_cutoff, now also used by atom_kb_full. 28 December 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdnr                            !<  dimension of radial grid points.

  integer, intent(in)               ::  iowrite                          !<  default output tape

  integer, intent(in)               ::  nr                               !<  number of points in the radial grid
  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points   r(i) = a*(exp(b*i)-1), i=1,...,nr
  real(REAL64), intent(in)          ::  drdi(mxdnr)                      !<  d r(i) / d i
  real(REAL64), intent(in)          ::  d2rodr(mxdnr)                    !<  (d^2 r / d i^2) / (d r / d i)

  real(REAL64), intent(in)          ::  veff(mxdnr)                      !<  effective potential (Ry), includes the centrifugal potential
  real(REAL64), intent(in)          ::  rpsi(mxdnr)                      !<  wave-function of the orbital (times r)
  integer, intent(in)               ::  l                                !<  angular momentum of the orbital
  real(REAL64), intent(in)          ::  ev                               !<  eigenvalue of the orbital (Ry)

! output

  real(REAL64), intent(out)         ::  r_siesta                         !<  cutoff using the SIESTA recipe, 0 if the orbital is not bound
  real(REAL64), intent(out)         ::  r_99                             !<  radius with 99% of charge

! allocatable arrays

  real(REAL64), allocatable         ::  rpsib(:)                         !  solution at energy ev + ESHIFT
  real(REAL64), allocatable         ::  drpsibdr(:)                      !  d rpsib / d r

! local variables

  real(REAL64)                      ::  revi                             !  wave-function calculated up to revi
  integer                           ::  iflag                            !  iflag = 0: success; iflag = 1: failed to converge, iflag > 3: major error
  integer                           ::  nrevi                            !  wave-functions was calculated up to r(nrevi)

  real(REAL64)                      ::  factor
  integer                           ::  ll

! constants

  real(REAL64), parameter           ::  ZERO = 0.0_REAL64
  real(REAL64), parameter           ::  SMALL = 1.0E-6_REAL64

! Hard coded constants

  real(REAL64), parameter           ::  ESHIFT = 0.02_REAL64             !  energy shift (Ry) of the SIESTA recipe

! counters

  integer                           ::  j


  r_siesta = ZERO

  factor = ZERO
  ll = 4
  do j = 2,nr
    factor = factor + ll*rpsi(j)*rpsi(j)*drdi(j) / 3
    ll = 6 - ll
    r_99 = r(j)

    if(factor > 0.99) exit

  enddo

! siesta recipe: last node of the solution at energy ev + ESHIFT

  if(ev < -SMALL) then

    allocate(rpsib(mxdnr))
    allocate(drpsibdr(mxdnr))

    revi = 1.5*r_99
    call atom_atm_difnrl_one(nr, r, drdi, d2rodr, veff, rpsib,           &
        drpsibdr, l, ev+ESHIFT, revi, nrevi, iflag,                      &
        iowrite, mxdnr)

    do j = 2,nrevi-1
      if(rpsib(j)*rpsib(j-1) < ZERO) then
        r_siesta = (rpsib(j)*r(j-1)-rpsib(j-1)*r(j)) / (rpsib(j)-rpsib(j-1))
      endif
    enddo

    deallocate(rpsib)
    deallocate(drpsibdr)

  endif

  return

end subroutine atom_kb_rsiesta
