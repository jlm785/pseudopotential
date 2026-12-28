!>  Finds the nst-th state (eigenvalue and wave-function) of a radial
!>  Schrodinger equation with a local potential and up to two
!>  Kleinman-Bylander projectors,
!>
!>     - u'' + v u + sum_k s_k chi_k <chi_k|u> = ev u,   chi_k = r vkbproj_k,
!>
!>  with u(0) = 0, u(r(nr)) = 0.  The non-local equation is solved directly,
!>  it does not use a previous wave-function.  States are identified by
!>  counting the eigenvalues, not the nodes, which have no meaning
!>  for a non-local potential.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_test_difnrl(nr, r, drdi, d2rodr, v,                   &
      nprkb, inorm, vkbproj,                                             &
      rpsi, drpsidr, nst, l, ev, iflag,                                  &
      iowrite, mxdnr)

! written 28 December 2026. claude

! 1. The state is bracketed by bisection with the number of eigenvalues below a given
!    energy (atom_kb_test_ncount), for the same Numerov equations that are used in 2 and 3.
!
! 2. For a given energy the regular solution beyond the range of the projectors is
!       u = c_0 u_0 + sum_k c_k u_k,
!    u_0 is a solution of the homogeneous local equation, and u_k of
!       - u_k'' + (v - ev) u_k = - chi_k ,
!    with c_k = s_k <chi_k|u>, a linear system of the dimension of the number of
!    projectors.  It is solved with determinants, there are no divisions.
!
! 3. The energy is corrected with the mismatch at a point rm outside the range of
!    the projectors with the solution integrated inwards (Cooley),
!       delta ev = u(rm) (u'(rm-) - u'(rm+)) / int u**2 dr,
!    valid also for the separable hermitian potential.  If the result is
!    outside of the bracket it is replaced by a bisection.
!
! The point rm is where |u_out u_in| is largest, that is, where the state has the
! largest density (the diagonal of the Green function).  It may be inside or outside
! the centrifugal barrier for resonances of l = 2 or 3.
!
! 4. For very deep states (ghosts) c_0 u_0 + c_1 u_1 is a small difference of large
!    numbers.  They are below all the states of the local potential, so
!    u = - sum_k a_k (H_loc - ev)**-1 chi_k  is obtained from a positive definite
!    tridiagonal system, with the energy from the bisection.
!
! The equations are written for y = u / sqrt(dr/di) in the mesh index.
! Assumes the logarithmic mesh r(i) = a (exp(b(i-1)) - 1), d2rodr = b.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdnr                            !<  dimension of the number of radial points

  integer, intent(in)               ::  iowrite                          !<  default tape for writing

  integer, intent(in)               ::  nr                               !<  number of radial points
  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points
  real(REAL64), intent(in)          ::  drdi(mxdnr)                      !<  d r(i) / d i
  real(REAL64), intent(in)          ::  d2rodr(mxdnr)                    !<  (d^2 r(i) / d i^2) / (d r / d i)

  real(REAL64), intent(in)          ::  v(mxdnr)                         !<  local effective potential in Rydberg, including l(l+1)/r**2

  integer, intent(in)               ::  nprkb                            !<  number of projectors (0, 1 or 2)
  integer, intent(in)               ::  inorm(2)                         !<  sign of the projectors (0: the projector is not used)
  real(REAL64), intent(in)          ::  vkbproj(mxdnr,2)                 !<  kb-projectors

  integer, intent(in)               ::  nst                              !<  order of the state in the channel (1 is the lowest)
  integer, intent(in)               ::  l                                !<  angular momentum

! output

  real(REAL64), intent(out)         ::  rpsi(mxdnr)                      !<  radial wave-function u = rR(r)  (integral rpsi**2 = 1)
  real(REAL64), intent(out)         ::  drpsidr(mxdnr)                   !<  d rpsi / d r

  integer, intent(out)              ::  iflag                            !<  0: ok;  1: ok, but the state is not bound;  5: energy did not converge;  6: inconsistent mesh

! input and output

  real(REAL64), intent(inout)       ::  ev                               !<  orbital energy, any value is accepted as input

! allocatable arrays

  real(REAL64), allocatable         ::  g(:)                             !  y'' = g y + s
  real(REAL64), allocatable         ::  s(:,:)                           !  sources, chi_k (dr/di)**(3/2)
  real(REAL64), allocatable         ::  y(:,:)                           !  outward solutions, homogeneous and of each source
  real(REAL64), allocatable         ::  yin(:)                           !  inward solution
  real(REAL64), allocatable         ::  z(:)                             !  total solution

! local variables

  integer            ::  nprj                                            !  number of projectors used
  integer            ::  isgn(2)                                         !  their signs
  integer            ::  js                                              !  first point, y(js-1) = 0
  integer            ::  npr                                             !  last point in the range of the projectors
  integer            ::  nctp                                            !  classical turning point
  integer            ::  ninf                                            !  practical infinity
  integer            ::  mtop                                            !  last point of the outward integration
  integer            ::  mat                                             !  matching point

  real(REAL64)       ::  b
  real(REAL64)       ::  elo, ehi                                        !  bracket of the energy
  real(REAL64)       ::  de, deold
  real(REAL64)       ::  a0(2), am(2,2), c(0:2)
  real(REAL64)       ::  pstr                                            !  strength of the projector, int chi_k**2 dr, in Rydberg
  real(REAL64)       ::  pmax, action, fac, res, znorm, zmax, dens, densmax
  integer            ::  ll
  logical            ::  lconv
  logical            ::  ldeep                                           !  very deep state
  real(REAL64)       ::  q, p

! external

  integer, external  ::  atom_kb_test_ncount

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, ONE = 1.0_REAL64
  real(REAL64), parameter    ::  PRANGE = 1.0E-10_REAL64                 !  range of the projector, |vkbproj| > PRANGE max |vkbproj|
  real(REAL64), parameter    ::  PSTRMIN = 1.0E-12_REAL64                !  weaker projectors are neglected
  real(REAL64), parameter    ::  ACTMAX = 300.0_REAL64                   !  practical infinity, wave-function ~ exp(-ACTMAX)
  real(REAL64), parameter    ::  EBIS = 1.0E-6_REAL64                    !  relative width of the bracket of the energy
  real(REAL64), parameter    ::  TOL = 1.0E-12_REAL64                    !  relative tolerance of the energy
  real(REAL64), parameter    ::  TOLPREC = 1.0E-9_REAL64                 !  accepted if the correction no longer decreases
  real(REAL64), parameter    ::  ACTDEEP = 8.0_REAL64                    !  very deep state, wave-function ~ exp(-ACTDEEP) in the range of the projectors
  integer, parameter         ::  ITMAX = 100

! counters

  integer            ::  i, j, k, it


  iflag = 0
  b = d2rodr(2)

  do j = 1,mxdnr
    rpsi(j) = ZERO
    drpsidr(j) = ZERO
  enddo

! projectors that are used, and their range.
! for l > 0 u(r(2)) ~ r(2)**(l+1) is neglected, as g(2) is not small

  js = 2
  if(l > 0) js = 3

  nprj = 0
  npr = 6
  allocate(s(mxdnr,2))
  s(:,:) = ZERO
  do k = 1,nprkb
    if(inorm(k) /= 0) then
      pmax = ZERO
      pstr = ZERO
      do j = 2,nr
        pmax = max(pmax,abs(vkbproj(j,k)))
        pstr = pstr + (r(j)*vkbproj(j,k))**2 * drdi(j)
      enddo

!     the projector of the local channel may be numerical noise

      if(pstr > PSTRMIN) then
        nprj = nprj + 1
        isgn(nprj) = sign(1,inorm(k))
        do j = js,nr
          if(abs(vkbproj(j,k)) > PRANGE*pmax) then
            s(j,nprj) = r(j)*vkbproj(j,k)*drdi(j)*sqrt(drdi(j))
            npr = max(npr,j)
          endif
        enddo
      endif
    endif
  enddo

  if(npr > nr-20) then
    iflag = 6
    deallocate(s)

    return

  endif

  allocate(g(mxdnr), y(nr,0:2))

! brackets the energy, starting from the input value.
! at elo there are less than nst eigenvalues, at ehi at least nst

  de = (ONE + abs(ev)) / 100
  elo = ev - de
  do while (nbelow(elo) >= nst)
    de = 4*de
    elo = elo - de
  enddo
  de = (ONE + abs(ev)) / 100
  ehi = ev + de
  do while (nbelow(ehi) < nst)
    de = 4*de
    ehi = ehi + de
  enddo

  do while (ehi - elo > EBIS*(ONE + abs(ehi)))
    ev = (elo + ehi) / 2
    if(nbelow(ev) >= nst) then
      ehi = ev
    else
      elo = ev
    endif
  enddo

  ev = (elo + ehi) / 2

! very deep state, the centrifugal term is not relevant

  action = ZERO
  do j = js,npr
    action = action + drdi(j)*sqrt(max(v(j)-l*(l+1)/(r(j)*r(j))-ev,ZERO))
  enddo
  ldeep = .FALSE.
  if(nprj > 0 .and. action > ACTDEEP) then
    j = nbelow(ev)
    ldeep = (atom_kb_test_ncount(js, ninf, g, 0, isgn, s, mxdnr) == 0)
  endif

  if(ldeep) then

!   energy

    do it = 1,ITMAX
      if(ehi - elo < TOL*(ONE + abs(ev))) exit
      if(nbelow(ev) >= nst) then
        ehi = ev
      else
        elo = ev
      endif
      ev = (elo + ehi) / 2
    enddo
    lconv = .TRUE.
    de = ehi - elo
    j = nbelow(ev)

!   solves B y_k = q s_k  (see atom_kb_test_ncount), z has the inverse of the pivots

    y(:,:) = ZERO
    allocate(z(nr))
    z(:) = ZERO
    do j = js,ninf-1
      q = ONE / (ONE - g(j)/12)
      p = 2*ONE + q*g(j)
      if(j > js) p = p - z(j-1)
      z(j) = ONE / p
      do k = 1,nprj
        y(j,k) = q*s(j,k)
        if(j > js) y(j,k) = y(j,k) + y(j-1,k)*z(j-1)
      enddo
    enddo
    do k = 1,nprj
      do j = ninf-1,js,-1
        y(j,k) = (y(j,k) + y(j+1,k)) * z(j)
      enddo
    enddo

!   combination of the two projectors, (C**-1 + W^T B**-1 W) a = 0

    c(:) = ZERO
    c(1) = ONE
    if(nprj == 2) then
      am(:,:) = ZERO
      do j = js,npr
        q = ONE / (ONE - g(j)/12)
        do i = 1,2
          do k = 1,2
            am(k,i) = am(k,i) + q*s(j,k)*(y(j,i) - s(j,i)/12)
          enddo
        enddo
      enddo
      am(1,1) = am(1,1) + isgn(1)
      am(2,2) = am(2,2) + isgn(2)
      if(abs(am(1,1)) > abs(am(2,2))) then
        c(1) = -am(1,2)
        c(2) = am(1,1)
      else
        c(1) = am(2,2)
        c(2) = -am(2,1)
      endif
    endif

    z(:) = ZERO
    do j = js,ninf-1
      z(j) = (c(1)*(y(j,1)-s(j,1)/12) + c(2)*(y(j,2)-s(j,2)/12)) / (ONE - g(j)/12)
    enddo

  else

!   improves the energy

    deold = ehi - elo
    lconv = .FALSE.
    allocate(yin(nr), z(nr))

    do it = 1,ITMAX

!     updates the bracket, and g, mtop and ninf

      if(nbelow(ev) >= nst) then
        ehi = ev
      else
        elo = ev
      endif

!     outward integration.  The solutions of the inhomogeneous equations
!     can have an arbitrary multiple of the homogeneous solution.

      y(:,:) = ZERO
      y(js,0) = ONE
      do j = js,mtop
        y(j+1,0) = (2*y(j,0)*(ONE + 5*g(j)/12) - y(j-1,0)*(ONE - g(j-1)/12))    &
                    / (ONE - g(j+1)/12)
      enddo
      do k = 1,nprj
        do j = js,mtop
          y(j+1,k) = (2*y(j,k)*(ONE + 5*g(j)/12) - y(j-1,k)*(ONE - g(j-1)/12)   &
                      + (s(j+1,k) + 10*s(j,k) + s(j-1,k))/12) / (ONE - g(j+1)/12)
        enddo
      enddo

!     coefficients,  (1 - S A) c = c_0 S a_0,  c_0 = det(1 - S A)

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

!     inward integration

      yin(:) = ZERO
      yin(ninf-1) = ONE
      do j = ninf-1,npr+2,-1
        yin(j-1) = (2*yin(j)*(ONE + 5*g(j)/12) - yin(j+1)*(ONE - g(j+1)/12))    &
                    / (ONE - g(j-1)/12)
      enddo
      zmax = ZERO
      do j = npr+1,ninf
        zmax = max(zmax,abs(yin(j)))
      enddo

!     matching point

      mat = npr+2
      densmax = ZERO
      do j = npr+2,mtop
        dens = abs(z(j)*(yin(j)/zmax))*drdi(j)*drdi(j)
        if(dens > densmax) then
          densmax = dens
          mat = j
        endif
      enddo

      fac = ONE / z(mat)
      do j = 2,mat
        z(j) = fac*z(j)
      enddo
      fac = ONE / yin(mat)
      do j = mat+1,nr
        z(j) = fac*yin(j)
      enddo

!     mismatch of the derivatives, from the Numerov equation at the matching point

      res = z(mat+1)*(ONE - g(mat+1)/12) + z(mat-1)*(ONE - g(mat-1)/12)         &
            - 2*z(mat)*(ONE + 5*g(mat)/12)
      znorm = ZERO
      do j = 2,nr
        znorm = znorm + z(j)*z(j)*drdi(j)*drdi(j)
      enddo
      de = -z(mat)*res / znorm

      if(abs(de) < TOL*(ONE + abs(ev)) .or. ehi-elo < TOL*(ONE + abs(ev)) .or.  &
         (abs(de) < TOLPREC*(ONE + abs(ev)) .and. abs(de) >= abs(deold))) then
        lconv = .TRUE.

        exit

      endif

      if(ev+de > elo .and. ev+de < ehi) then
        ev = ev + de
      else
        ev = (elo + ehi) / 2
      endif
      deold = de

    enddo

    deallocate(yin)

  endif

  if(.not. lconv) then
    iflag = 5
    write(iowrite,*)
    write(iowrite,'("   atom_kb_test_difnrl: the energy did not converge, state = ",   &
         &  i3,"  l = ",i3,"  ev = ",f14.6,"  correction = ",e12.4)') nst, l, ev, de
    write(iowrite,*)
  elseif(ev > min(v(nr),ZERO)) then
    iflag = 1
  endif

! wave-function, positive near the origin, normalized as in atom_atm_difnrl

  zmax = ZERO
  do j = 2,nr
    zmax = max(zmax,abs(z(j)))
  enddo
  fac = ONE
  do j = 2,nr
    if(abs(z(j)) > zmax/100) then
      if(z(j) < ZERO) fac = -ONE

      exit

    endif
  enddo

  do j = 2,nr
    rpsi(j) = fac*z(j)*sqrt(drdi(j))
  enddo

  znorm = ZERO
  ll = 4
  do j = 2,nr
    znorm = znorm + ll*rpsi(j)*rpsi(j)*drdi(j)
    ll = 6 - ll
  enddo
  znorm = znorm / 3

  do j = 2,nr
    rpsi(j) = rpsi(j) / sqrt(znorm)
  enddo

! derivative, central differences in the mesh index (error of order 6)

  do j = 2,4
    drpsidr(j) = (l+1)*rpsi(j) / r(j)
  enddo
  if(l == 0) drpsidr(1) = drpsidr(2)
  do j = 5,nr-3
    drpsidr(j) = (45*(rpsi(j+1)-rpsi(j-1)) - 9*(rpsi(j+2)-rpsi(j-2))          &
                  + (rpsi(j+3)-rpsi(j-3))) / (60*drdi(j))
  enddo
  drpsidr(nr-2) = (rpsi(nr-1)-rpsi(nr-3)) / (2*drdi(nr-2))
  drpsidr(nr-1) = (rpsi(nr)-rpsi(nr-2)) / (2*drdi(nr-1))
  drpsidr(nr) = (rpsi(nr)-rpsi(nr-1)) / drdi(nr)

  deallocate(s)
  deallocate(g, y, z)

  return

  contains

! number of states below e, updates g, the turning point and the practical infinity.
! beyond r(ninf) the mesh may be too coarse for the Numerov method if e is very low (ghosts)

  integer function nbelow(e)

    real(REAL64), intent(in)        ::  e

    integer                         ::  jj

    g(1) = ZERO
    do jj = 2,nr
      g(jj) = drdi(jj)*drdi(jj)*(v(jj) - e) + b*b/4
    enddo

    nctp = 2
    do jj = nr,2,-1
      if(v(jj) < e) then
        nctp = jj

        exit

      endif
    enddo

    mtop = min(max(npr+2,nctp),nr-10)

    ninf = nr
    action = ZERO
    do jj = mtop,nr
      action = action + drdi(jj)*sqrt(max(v(jj)-e,ZERO))
      if(action > ACTMAX) then
        ninf = min(max(jj,mtop+10),nr)

        exit

      endif
    enddo

    nbelow = atom_kb_test_ncount(js, ninf, g, nprj, isgn, s, mxdnr)

  end function nbelow

end subroutine atom_kb_test_difnrl
