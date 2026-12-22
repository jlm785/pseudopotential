!>  Calculates the kinetic energy density for a given orbital
!>  See Gareis, Schelter, Kummel PRB 114, 165112 (2026) for the nonrelativistic case
!>  Doumont, Tran, Blaha PRB 105, 195138 (2022), Eqs. (1) and (5), for the relativistic case
!>
!>  \author       Emmi Gareis
!>  \version      6.2.0
!>  \date         2025, 3 January 2026. 11 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_atm_tau(ispp, ar, br, nr, r,                             &
      lo, iso, ev, v, tau,                                               &
      mxdnr)

! Written in atom_atm_orban by Emmi Gareis in collaboration with Ingo Schelter and Stephan Kümmel.
! Separated in an autonomous subroutine, 3 January 2025. JLM
! Bug introduced by JLM (l+1=l) eliminated by EG. 14 April 2026. EG
!    Relativistic case: positive definite tau from the derivatives of the major and minor
! components, the previous form was the symmetric tau - lap(rho)/4 (rydberg). 12 November 2026. JLM+claude
! Reference for the relativistic positive definite tau (Doumont, Tran, Blaha). 11 December 2026. claude+JLM


! In the relativistic case the positive definite kinetic energy density
! is calculated from the radial derivatives of the major and minor components
! tau = (2j+1)/(4 pi) [ (dG/dr)^2 + l(l+1) G^2/r^2 + (dF/dr)^2 + l'(l'+1) F^2/r^2 ]
! G = ar/r, F = br/r, l(l+1) = lambda(lambda+1), l'(l'+1) = lambda(lambda-1)
! It is the definition used for the core states in
! Doumont, Tran, Blaha PRB 105, 195138 (2022), Eqs. (1) and (5),
! here in Rydberg units (without their factor 1/2).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)


! input

  integer, intent(in)               ::  mxdnr                            !<  dimension of the number of radial points

  character(len=1), intent(in)      ::  ispp                             !<  spin polarization  ' ', 's', 'r'

  real(REAL64), intent(in)          ::  ar(mxdnr)                        !<  radial wave-function u = rR(r)  (integral ar**2 = 1) or major component radial wave-function u = rR(r)
  real(REAL64), intent(in)          ::  br(mxdnr)                        !<  d ar / d r    or  minor component (integral ar**2 + br**2 = 1)

  integer, intent(in)               ::  nr                               !<  dimension of the number of radial points

  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points

  integer, intent(in)               ::  lo                               !<  angular quantum number l
  integer, intent(in)               ::  iso                              !<  2*spin or 2*(j-l)

  real(REAL64), intent(in)          ::  ev                               !<  orbital energy

  real(REAL64), intent(in)          ::  v(mxdnr)                         !<  KS-potential

! output

  real(REAL64), intent(out)         ::  tau(mxdnr)                       !<  orbital core kinetic energy density (gradient version)

! local alocatable arrays


! local

  real(REAL64)           ::  jo                                          !  spin-orbit-coupling related quantum number j
  integer                ::  lambda                                      !  eigenvalue of the spin-orbit-coupling related operator K acting on the spherical spinors
  real(REAL64)           ::  aror2                                       !  ar / r^2

  real(REAL64)           ::  tauSecondTermValue                          !  contribution to tau from l-quantum number from theta and phi gradient contribution

  real(REAL64)           ::  dgdr, dfdr                                  !  d(ar/r)/dr, d(br/r)/dr
  real(REAL64)           ::  bror2                                       !  br / r^2

  real(REAL64)           ::  arder                                       !  d ar / d r derivative of major spinor component
  real(REAL64)           ::  brder                                       !  d br / d r derivative of minor spinor component

! constants

  real(REAL64), parameter    ::  ONE = 1.0_REAL64, ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  AI = 137.035999177_REAL64               ! speed of light in hartree atomic units (1/alpha)
  real(REAL64), parameter    ::  PI = 4*atan(ONE)

! counters

  integer          ::  i


  tauSecondTermValue = ((2*lo+1)*(lo+1)*lo) / (4*PI)

  if (ispp == 'r') then

    jo = abs(lo + (iso * ONE)/2)

    if (iso == 1) then              !relativistic case for spin +1/2 orbital
      lambda = -(lo + 1)
    else                            !relativistic case for spin -1/2 orbital
      lambda = lo
    endif
    do i = 2, nr

!     contribution of i-th orbital to tau in the relativistic case
!     major component orbital angular momentum l, l(l+1) = lambda(lambda+1)
!     minor component orbital angular momentum l', l'(l'+1) = lambda(lambda-1)

      arder = -(lambda/r(i))*ar(i) + (ev - v(i) + 4*AI*AI) * (br(i)/(2*AI))
      brder = +(lambda/r(i))*br(i) - (ev - v(i)) * (ar(i)/(2*AI))

      aror2 = ar(i)/(r(i)*r(i))
      bror2 = br(i)/(r(i)*r(i))
      dgdr = arder/r(i) - aror2
      dfdr = brder/r(i) - bror2

      tau(i) = ((2*jo +1)/(4*PI)) *                                            &
                 (  dgdr*dgdr + (lambda*(lambda+1))*aror2*aror2                &
                  + dfdr*dfdr + (lambda*(lambda-1))*bror2*bror2  )
    enddo

  else

    do i = 2,nr

!     contribution of i-th orbital to tau in the nonrelativistic case

      aror2 = ar(i)/(r(i)*r(i))
      tau(i) = ((br(i)/r(i) - aror2)*(br(i)/r(i) - aror2))*(2*lo +1)/(4*PI) +  &
              aror2*aror2*tauSecondTermValue
    enddo

  endif

  tau(1) = ZERO

  return

end subroutine atom_atm_tau
