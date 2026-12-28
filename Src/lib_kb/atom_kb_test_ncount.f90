!>  Number of eigenvalues below e of a radial Schrodinger equation with a
!>  local potential and up to two Kleinman-Bylander projectors, in a box with
!>  u(0) = 0, u(r(nr)) = 0.  It is exact for the Numerov discretization, for
!>  any e.  The number of nodes of the wave-functions of a non-local
!>  potential does not give this information.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         28 December 2026.
!>  \copyright    GNU Public License v2

integer function atom_kb_test_ncount(js, nr, g, nprj, isgn, s, mxdnr)

! written 28 December 2026. claude

! The equation for y = u / sqrt(dr/di) in the mesh index i is
!     y'' = g y + sum_k s_k sigma_k <s_k|y>,    g = (dr/di)**2 (v - e) + b**2/4,
! sigma_k are the signs.  For Y = y - y''/12 the Numerov equations are
!     - Y(i+1) + 2 Y(i) - Y(i-1) + q g Y + sum_kl q s_k C_kl <q s_l|Y> = 0,
!     q = 1 / (1 - g/12),   C**-1 = sigma - <s_k|q|s_l> / 12,
! a symmetric matrix B + W C W^T.  The number of its negative eigenvalues is given
! by the inertia of the bordered matrix (Haynsworth, as in atom_kb_ghost_box),
!     N = neg(B) + neg(-C**-1 - W^T B**-1 W) - neg(-C**-1) .

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdnr                            !<  dimension of the number of radial points

  integer, intent(in)               ::  js                               !<  first point, y(js-1) = 0
  integer, intent(in)               ::  nr                               !<  last point, y(nr) = 0
  real(REAL64), intent(in)          ::  g(mxdnr)                         !<  y'' = g y + ...

  integer, intent(in)               ::  nprj                             !<  number of projectors (0, 1 or 2)
  integer, intent(in)               ::  isgn(2)                          !<  signs of the projectors (+1 or -1)
  real(REAL64), intent(in)          ::  s(mxdnr,2)                       !<  r vkbproj (dr/di)**(3/2)

! local variables

  real(REAL64)       ::  q
  real(REAL64)       ::  p, pold                                         !  pivots
  real(REAL64)       ::  x(2)                                            !  L^-1 W, B = L P L^T
  real(REAL64)       ::  c0(2,2), cm(2,2)                                !  - C**-1,  - C**-1 - W^T B**-1 W

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, ONE = 1.0_REAL64
  real(REAL64), parameter    ::  PIVMIN = 1.0E-30_REAL64

! counters

  integer            ::  i, k, n, nneg


  nneg = 0
  c0(:,:) = ZERO
  cm(:,:) = ZERO
  x(:) = ZERO
  pold = ONE

  do i = js,nr-1
    q = ONE / (ONE - g(i)/12)
    p = 2*ONE + q*g(i)
    if(i > js) p = p - ONE/pold
    if(abs(p) < PIVMIN) p = -PIVMIN
    if(p < ZERO) nneg = nneg + 1
    do k = 1,nprj
      x(k) = q*s(i,k) + x(k)/pold
    enddo
    do n = 1,nprj
      do k = 1,nprj
        c0(k,n) = c0(k,n) + q*s(i,k)*s(i,n)/12
        cm(k,n) = cm(k,n) - x(k)*x(n) / p
      enddo
    enddo
    pold = p
  enddo

  do k = 1,nprj
    c0(k,k) = c0(k,k) - ONE*isgn(k)
  enddo
  do n = 1,nprj
    do k = 1,nprj
      cm(k,n) = cm(k,n) + c0(k,n)
    enddo
  enddo

  atom_kb_test_ncount = nneg + negative(cm) - negative(c0)

  return

  contains

! number of negative eigenvalues of a symmetric matrix of dimension nprj

  integer function negative(a)

    real(REAL64), intent(in)        ::  a(2,2)

    negative = 0
    if(nprj == 1) then
      if(a(1,1) < ZERO) negative = 1
    elseif(nprj == 2) then
      if(a(1,1)*a(2,2) - a(1,2)*a(2,1) < ZERO) then
        negative = 1
      elseif(a(1,1) + a(2,2) < ZERO) then
        negative = 2
      endif
    endif

  end function negative

end function atom_kb_test_ncount
