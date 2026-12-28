!>  Fills the arrays with the log derivatives for later plotting
!>  for the Kleinman-Bylander type of pseudopotential
!>
!>  \author       Norm Troullier, Manuel Maria Alemany, Jose Luis Martins, claude
!>  \version      6.2.1
!>  \date         1980s and 1990s, 21 August 2021. 28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_plot_ln_kb(npoint, numtotal, ehist, dlogx,               &
       nr, r, drdi, d2rodr,                                              &
       nsc, lo, iso,                                                     &
       lmax_v, nprkb, vkbproj, vhxc, vlocal, inorm,                      &
       mxdnr, mxdl, mxdsc, mxdpts)


! extracted from lnplot.f and converted fo f90
! mxdsc. 25 September 2021. JLM
! no projector for l > lmax_v (pseudopotential lmax), ehist(numev). 25 October 2026. claude
! up to two projectors per channel. 22 December 2026. claude
! MAJOR REWRITING: direct solution of the non-local equation (atom_kb_outward).
!    The KB term was iterated as a local potential, which could fail or
!    be unstable.  vionic is no longer needed. 28 December 2026. claude

! The solution includes the full range of the projectors, even if it is larger than r(npoint).

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdnr                            !<  dimension of the number of radial points
  integer, intent(in)               ::  mxdl                             !<  dimension of angular momentum
  integer, intent(in)               ::  mxdsc                            !<  dimension of maximum scattering channels
  integer, intent(in)               ::  mxdpts                           !<  dimension of number of histogram points

  integer, intent(in)               ::  npoint                           !<  log derivatives calculated at r(npoint)

  integer, intent(in)               ::  numtotal                         !<  number of energy in histogram
  real(REAL64), intent(in)          ::  ehist(mxdpts)                    !<  energy in histogram

  integer, intent(in)               ::  nr                               !<  dimension of the number of radial points
  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points
  real(REAL64), intent(in)          ::  drdi(mxdnr)                      !<  d r(i) / d i
  real(REAL64), intent(in)          ::  d2rodr(mxdnr)                    !<  (d^2 r(i) / d i^2) / (d r / d i)

  integer, intent(in)               ::  nsc                              !<  number of scattering channels
  integer, intent(in)               ::  lo(mxdsc)                        !<  angular quantum number l
  integer, intent(in)               ::  iso(mxdsc)                       !<  2*spin or 2*(j-l)

  integer, intent(in)               ::  lmax_v                           !<  maximum angular momentum in pseudopotential

  real(REAL64), intent(in)          ::  vhxc(mxdnr,-1:1)                 !<  screening potential in Rydberg

  integer, intent(in)               ::  nprkb(0:mxdl,-1:1)               !<  number of projectors of channel (l,2j-2l)
  real(REAL64), intent(in)          ::  vkbproj(mxdnr,0:mxdl,-1:1,2)     !<  KB projector
  real(REAL64), intent(in)          ::  vlocal(mxdnr)                    !<  local potential
  integer, intent(in)               ::  inorm(0:mxdl,-1:1,2)             !<  sign of denominator of KB operator

! output

  real(REAL64), intent(out)         ::  dlogx(mxdpts,mxdsc)              !<  logarithmic derivatives (zero: failed)

! allocatable work arrays

  real(REAL64), allocatable         ::  v(:)                             !  local potential with the centrifugal term
  real(REAL64), allocatable         ::  g(:)                             !  z'' = g z + ...
  real(REAL64), allocatable         ::  s(:,:)                           !  scaled projectors
  real(REAL64), allocatable         ::  z(:)                             !  r R(r) / sqrt(dr/di)

! local variables

  integer            ::  l, np
  integer            ::  js                                              !  first point of the solution
  integer            ::  npr                                             !  last point in the range of the projectors
  integer            ::  nprj                                            !  number of projectors used
  integer            ::  isgn(2)                                         !  their signs
  integer            ::  mtop                                            !  last point of the integration
  real(REAL64)       ::  dz                                              !  d z / d i

! constants

  real(REAL64), parameter    ::  ONE = 1.0_REAL64, ZERO = 0.0_REAL64

! counters

  integer     ::  i, j, numev


  allocate(v(mxdnr))
  allocate(g(mxdnr))
  allocate(s(mxdnr,2))
  allocate(z(mxdnr))

  dlogx(:,:) = ZERO

  do i = 1,nsc

    l = lo(i)
    do j = 2,nr
      v(j) = vlocal(j) + vhxc(j,iso(i)) + l*(l+1)/(r(j)*r(j))
    enddo

!   for l > lmax_v there is no projector, only the local potential

    np = 0
    if(l <= lmax_v) np = nprkb(l,iso(i))

    call atom_kb_sources(nr, r, drdi, l, np,                             &
        inorm(min(l,lmax_v),iso(i),:), vkbproj(:,min(l,lmax_v),iso(i),:),   &
        js, npr, nprj, isgn, s,                                          &
        mxdnr)

    mtop = min(max(npoint+2,npr),nr-1)

    do numev = 1,numtotal

      g(1) = ZERO
      do j = 2,mtop+1
        g(j) = drdi(j)*drdi(j)*(v(j) - ehist(numev)) + d2rodr(j)*d2rodr(j)/4
      enddo

      call atom_kb_outward(js, npr, mtop, g, nprj, isgn, s, z, mxdnr)

!     central differences in the mesh index (error of order 6)

      if(z(npoint) /= ZERO) then
        dz = (45*(z(npoint+1)-z(npoint-1)) - 9*(z(npoint+2)-z(npoint-2)) &
              + (z(npoint+3)-z(npoint-3))) / 60
        dlogx(numev,i) = (dz/z(npoint) + d2rodr(npoint)/2) / drdi(npoint) - ONE/r(npoint)
      endif

    enddo

  enddo

  deallocate(v)
  deallocate(g)
  deallocate(s)
  deallocate(z)

  return

end subroutine atom_plot_ln_kb
