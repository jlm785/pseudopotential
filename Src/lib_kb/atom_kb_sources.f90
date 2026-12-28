!>  Prepares the Kleinman-Bylander projectors of a channel for the direct
!>  solution of the radial Schrodinger equation in the mesh index:
!>  chooses the projectors that are used, finds their range
!>  and scales them.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_sources(nr, r, drdi, l, nprkb, inorm, vkbproj,        &
      js, npr, nprj, isgn, s,                                            &
      mxdnr)

! extracted from atom_kb_test_difnrl. 28 December 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdnr                            !<  dimension of the number of radial points

  integer, intent(in)               ::  nr                               !<  number of radial points
  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points
  real(REAL64), intent(in)          ::  drdi(mxdnr)                      !<  d r(i) / d i

  integer, intent(in)               ::  l                                !<  angular momentum
  integer, intent(in)               ::  nprkb                            !<  number of projectors (0, 1 or 2)
  integer, intent(in)               ::  inorm(2)                         !<  sign of the projectors (0: the projector is not used)
  real(REAL64), intent(in)          ::  vkbproj(mxdnr,2)                 !<  kb-projectors

! output

  integer, intent(out)              ::  js                               !<  first point of the solution, y(js-1) = 0
  integer, intent(out)              ::  npr                              !<  last point in the range of the projectors
  integer, intent(out)              ::  nprj                             !<  number of projectors used
  integer, intent(out)              ::  isgn(2)                          !<  their signs (+1 or -1)
  real(REAL64), intent(out)         ::  s(mxdnr,2)                       !<  r vkbproj (dr/di)**(3/2)

! local variables

  real(REAL64)       ::  pmax
  real(REAL64)       ::  pstr                                            !  strength of the projector, int (r vkbproj)**2 dr, in Rydberg

! constants

  real(REAL64), parameter    ::  ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  PRANGE = 1.0E-10_REAL64                 !  range of the projector, |vkbproj| > PRANGE max |vkbproj|
  real(REAL64), parameter    ::  PSTRMIN = 1.0E-12_REAL64                !  weaker projectors are neglected

! counters

  integer            ::  j, k


! for l > 0 u(r(2)) ~ r(2)**(l+1) is neglected, as the centrifugal term is not small

  js = 2
  if(l > 0) js = 3

  nprj = 0
  npr = 6
  isgn(:) = 1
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

  return

end subroutine atom_kb_sources
