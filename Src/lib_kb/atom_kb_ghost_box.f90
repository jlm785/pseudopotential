!>  Ghost test of a channel with two projectors.  The Gonze test applies
!>  to one projector, so the lowest eigenvalues of the semi-local and of
!>  the Kleinman-Bylander hamiltonians of the channel are compared in a
!>  box of radius RBOX, with the finite difference hamiltonian of
!>  atom_kb_wvfct (tridiagonal for u sqrt(dr/di)).
!>
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         22 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_ghost_box(l, j, nr, r, drdi, d2rodr,                  &
     vscreen, vlocal, vionic, inorm, vkbproj, lghost,                    &
     iowrite, mxdnr)

! written 22 December 2026. claude

! The number of eigenvalues below E of the KB hamiltonian
! A + W S W^T (A local, tridiagonal, W the projectors, S their signs)
! is counted exactly with the inertia of the bordered matrix
! (Haynsworth): N_KB(E) = N_A(E) + neg(-S^-1 - W^T (A-E)^-1 W) - neg(-S^-1),
! N_A from the Sturm sequence of A - E, which also factorizes A - E.
! The eigenvalues are found by bisection.  A ghost (or a missing state)
! is signaled if N_KB differs from n between the n-th and (n+1)-th
! semi-local eigenvalues, for n = 1, ..., NLEV-1.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdnr                            !<  dimension of radial grid points.

  integer, intent(in)               ::  iowrite                          !<  default tape for writing

  integer, intent(in)               ::  l                                !<  angular momentum
  integer, intent(in)               ::  j                                !<  2j-2l (or 0)

  integer, intent(in)               ::  nr                               !<  number of points in the radial grid
  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points   r(i) = a*(exp(b*i)-1), i=1,...,nr
  real(REAL64), intent(in)          ::  drdi(mxdnr)                      !<  d r(i) / d i
  real(REAL64), intent(in)          ::  d2rodr(mxdnr)                    !<  (d^2 r(i) / d i^2) / (d r / d i)

  real(REAL64), intent(in)          ::  vscreen(mxdnr)                   !<  screening potential
  real(REAL64), intent(in)          ::  vlocal(mxdnr)                    !<  r*local pseudopotential
  real(REAL64), intent(in)          ::  vionic(mxdnr)                    !<  r*semi-local pseudopotential of the channel
  integer, intent(in)               ::  inorm(2)                         !<  sign of the KB energy of the projectors
  real(REAL64), intent(in)          ::  vkbproj(mxdnr,2)                 !<  kb-projectors of the channel

! output

  logical, intent(out)              ::  lghost                           !<  a ghost (or a missing state) was found

! allocatable arrays

  real(REAL64), allocatable         ::  dsl(:), dloc(:)                  !  diagonals of the semi-local and local hamiltonians
  real(REAL64), allocatable         ::  sd(:)                            !  sub-diagonal
  real(REAL64), allocatable         ::  w(:,:)                           !  projectors in the u sqrt(dr/di) representation
  real(REAL64), allocatable         ::  q(:)                             !  pivots of the LDL^T factorization
  real(REAL64), allocatable         ::  x(:)                             !  work array

! local variables

  integer                    ::  m                                       !  dimension of the matrices
  integer                    ::  nbox                                    !  last radial point inside the box
  integer                    ::  llp
  real(REAL64)               ::  c1, c2
  real(REAL64)               ::  esl(4), ekbe(4)                         !  eigenvalues
  real(REAL64)               ::  elow, emid, e1

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64, ONE = 1.0_REAL64
  real(REAL64), parameter    ::  RBOX = 10.0_REAL64                      !  radius of the box (bohr)
  real(REAL64), parameter    ::  ETOL = 1.0E-10_REAL64                   !  tolerance of the eigenvalues (Ry)
  integer, parameter         ::  NLEV = 4                                !  number of eigenvalues compared

! counters

  integer                    ::  i, k, n


  nbox = nr
  do k = 2,nr
    if(r(k) > RBOX) then
      nbox = k-1

      exit

    endif
  enddo
  m = nbox-1

  allocate(dsl(m), dloc(m), sd(m))
  allocate(w(m,2))
  allocate(q(m), x(m))

! finite difference hamiltonians as in atom_kb_wvfct

  c2 = -ONE/d2rodr(1)**2
  c1 = -2*c2 + ONE/4
  c1 = c1*d2rodr(1)**2
  c2 = c2*d2rodr(1)**2

  llp = l*(l+1)
  sd(1) = ZERO
  do k = 2,nbox
    i = k-1
    dsl(i) = c1/drdi(k)**2 + (vionic(k) + llp/r(k)) / r(k) + vscreen(k)
    dloc(i) = c1/drdi(k)**2 + (vlocal(k) + llp/r(k)) / r(k) + vscreen(k)
    if(k > 2) sd(i) = c2 / (drdi(k)*drdi(k-1))
    do n = 1,2
      w(i,n) = r(k)*vkbproj(k,n)*sqrt(drdi(k))
    enddo
  enddo

! lowest eigenvalues by bisection

  elow = ZERO
  do i = 1,m
    e1 = min(dsl(i),dloc(i)) - abs(sd(i))
    if(i < m) e1 = e1 - abs(sd(i+1))
    elow = min(elow,e1)
  enddo
  do n = 1,2
    if(inorm(n) < 0) elow = elow - sum(w(:,n)*w(:,n))
  enddo
  elow = elow - ONE

  do n = 1,NLEV
    esl(n) = eig(.FALSE.,n)
    ekbe(n) = eig(.TRUE.,n)
  enddo

! counts between semi-local eigenvalues

  lghost = .FALSE.
  do n = 1,NLEV-1
    emid = (esl(n) + esl(n+1)) / 2
    if(ncount(.TRUE.,emid) /= n) lghost = .TRUE.
  enddo

  if(j == 0) then
    write(iowrite,'(1x,i2,9x,"two projectors, levels in a box of ",f5.1,    &
       &  " bohr (Ry):")') l, RBOX
  else
    write(iowrite,'(1x,i2,2x,i3,"/2  two projectors, levels in a box of ",  &
       &  f5.1," bohr (Ry):")') l, 2*l+j, RBOX
  endif
  write(iowrite,'(8x,"semi-local ",4f12.6)') (esl(n),n=1,NLEV)
  write(iowrite,'(8x,"KB         ",4f12.6)') (ekbe(n),n=1,NLEV)

  deallocate(dsl, dloc, sd)
  deallocate(w)
  deallocate(q, x)

  return

  contains

! number of eigenvalues below e of the semi-local (lkb false) or KB (lkb true) hamiltonian

  integer function ncount(lkb, e)

    logical, intent(in)             ::  lkb
    real(REAL64), intent(in)        ::  e

    real(REAL64)       ::  cm(2,2), det, tr, pivmin
    integer            ::  ii, mm, nn, nneg

    pivmin = 1.0E-30_REAL64

    nneg = 0
    do ii = 1,m
      if(lkb) then
        q(ii) = dloc(ii) - e
      else
        q(ii) = dsl(ii) - e
      endif
      if(ii > 1) q(ii) = q(ii) - sd(ii)*sd(ii) / q(ii-1)
      if(abs(q(ii)) < pivmin) q(ii) = -pivmin
      if(q(ii) < ZERO) nneg = nneg + 1
    enddo

    if(lkb) then

!     C = -S^-1 - W^T (A-E)^-1 W, with the LDL^T factors of A - E

      do nn = 1,2
        x(1) = w(1,nn)
        do ii = 2,m
          x(ii) = w(ii,nn) - (sd(ii)/q(ii-1))*x(ii-1)
        enddo
        do ii = 1,m
          x(ii) = x(ii) / q(ii)
        enddo
        do ii = m-1,1,-1
          x(ii) = x(ii) - (sd(ii+1)/q(ii))*x(ii+1)
        enddo
        do mm = 1,2
          cm(mm,nn) = -sum(w(:,mm)*x(:))
        enddo
      enddo

      do nn = 1,2
        cm(nn,nn) = cm(nn,nn) - ONE/inorm(nn)
        if(inorm(nn) > 0) nneg = nneg - 1
      enddo

      det = cm(1,1)*cm(2,2) - cm(1,2)*cm(2,1)
      tr = cm(1,1) + cm(2,2)
      if(det < ZERO) then
        nneg = nneg + 1
      elseif(tr < ZERO) then
        nneg = nneg + 2
      endif

    endif

    ncount = nneg

  end function ncount

! n-th eigenvalue by bisection

  real(REAL64) function eig(lkb, n)

    logical, intent(in)             ::  lkb
    integer, intent(in)             ::  n

    real(REAL64)       ::  ea, eb, ec, step
    integer            ::  it

    ea = elow
    step = ONE
    eb = ZERO
    do while (ncount(lkb,eb) < n)
      ea = eb
      eb = eb + step
      step = 2*step
    enddo
    if(ea == elow .and. ncount(lkb,ea) >= n) ea = 2*elow

    do it = 1,200
      ec = (ea + eb) / 2
      if(ncount(lkb,ec) >= n) then
        eb = ec
      else
        ea = ec
      endif
      if(eb - ea < ETOL) exit
    enddo

    eig = (ea + eb) / 2

  end function eig

end subroutine atom_kb_ghost_box
