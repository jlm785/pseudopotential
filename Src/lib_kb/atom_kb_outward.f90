!>  Solution, regular at the origin, of the radial Schrodinger equation
!>  with a local potential and up to two Kleinman-Bylander projectors,
!>  for a given energy.  The non-local equation is solved directly,
!>  without iterations.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_outward(js, npr, mtop, g, nprj, isgn, s, z, mxdnr)

! extracted from atom_kb_test_difnrl. 28 December 2026. claude

! The equation for z = u / sqrt(dr/di) in the mesh index i is
!     z'' = g z + sum_k s_k sigma_k <s_k|z>,    g = (dr/di)**2 (v - e) + b**2/4,
! sigma_k are the signs (isgn).  The solution is
!     z = c_0 y_0 + sum_k c_k y_k,     y_0'' = g y_0,     y_k'' = g y_k + s_k,
! integrated with the Numerov method, with  c_k = sigma_k <s_k|z>,
! a linear system of the dimension of the number of projectors.
! It is solved with determinants, there are no divisions, so any energy is accepted.
! The normalization of z is arbitrary.
! The solutions of the inhomogeneous equations can have an arbitrary
! multiple of the homogeneous solution.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdnr                            !<  dimension of the number of radial points

  integer, intent(in)               ::  js                               !<  first point, z(js-1) = 0
  integer, intent(in)               ::  npr                              !<  last point in the range of the projectors
  integer, intent(in)               ::  mtop                             !<  the solution is calculated up to mtop+1, mtop+1 > npr
  real(REAL64), intent(in)          ::  g(mxdnr)                         !<  z'' = g z + ...

  integer, intent(in)               ::  nprj                             !<  number of projectors (0, 1 or 2)
  integer, intent(in)               ::  isgn(2)                          !<  signs of the projectors (+1 or -1)
  real(REAL64), intent(in)          ::  s(mxdnr,2)                       !<  r vkbproj (dr/di)**(3/2)

! output

  real(REAL64), intent(out)         ::  z(mxdnr)                         !<  u / sqrt(dr/di), zero beyond mtop+1

! allocatable arrays

  real(REAL64), allocatable         ::  y(:,:)                           !  homogeneous solution and solutions for each source

! local variables

  real(REAL64)       ::  a0(2), am(2,2), c(0:2)

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, ONE = 1.0_REAL64

! counters

  integer            ::  i, j, k


  allocate(y(mtop+1,0:2))

  y(:,:) = ZERO
  y(js,0) = ONE
  do j = js,mtop
    y(j+1,0) = (2*y(j,0)*(ONE + 5*g(j)/12) - y(j-1,0)*(ONE - g(j-1)/12))  &
                / (ONE - g(j+1)/12)
  enddo
  do k = 1,nprj
    do j = js,mtop
      y(j+1,k) = (2*y(j,k)*(ONE + 5*g(j)/12) - y(j-1,k)*(ONE - g(j-1)/12)  &
                  + (s(j+1,k) + 10*s(j,k) + s(j-1,k))/12) / (ONE - g(j+1)/12)
    enddo
  enddo

! coefficients,  (1 - S A) c = c_0 S a_0,  c_0 = det(1 - S A)

  do k = 1,nprj
    a0(k) = isgn(k)*sum(s(2:npr,k)*y(2:npr,0))
    do i = 1,nprj
      am(k,i) = -isgn(k)*sum(s(2:npr,k)*y(2:npr,i))
    enddo
    am(k,k) = am(k,k) + ONE
  enddo

  c(:) = ZERO
  if(nprj == 0) then
    c(0) = ONE
  elseif(nprj == 1) then
    c(0) = am(1,1)
    c(1) = a0(1)
  else
    c(0) = am(1,1)*am(2,2) - am(1,2)*am(2,1)
    c(1) = a0(1)*am(2,2) - am(1,2)*a0(2)
    c(2) = am(1,1)*a0(2) - a0(1)*am(2,1)
  endif

  z(:) = ZERO
  do j = 2,mtop+1
    z(j) = c(0)*y(j,0) + c(1)*y(j,1) + c(2)*y(j,2)
  enddo

  deallocate(y)

  return

end subroutine atom_kb_outward
