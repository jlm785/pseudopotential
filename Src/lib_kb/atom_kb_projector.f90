!>  Calculates the KB projectors from the semi-local potentials
!>  See L.Kleinman and D.M.Bylander, Phys.Rev.Lett. 48, 1425 (1982).
!>
!>  A channel with two reference functions phi_1, phi_2 gets two
!>  projectors.
!>
!>  \author       Norm troullier, J.L.Martins, claude
!>  \version      6.2.1
!>  \date         early 90s, May 2012, 22 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_projector(npot, lo, nr, r, drdi, irel, llocal,        &
      vlocal, vionic, nprkb, psi,  inorm, vkbproj,                       &
      iowrite, mxdl, mxdnr)


! adapted from the old program jlm 22/5/2012
!
! The projector is |vkb Ylm>(inorm)<Ylm vkb| with inorm =-1,0,1
! bug in inorm(l=0,j=1) corrected 25/5/2014
! mxdl, mxdnr, iowrite, 20 September 2021. JLM
! Initialize output to zero (not needed). 16 November 2024. JLM
! two projectors for channels with two reference functions (Hamann). 22 December 2026. claude


! A channel with two reference functions phi_1, phi_2 gets two
! projectors, D. R. Hamann, Phys. Rev. B 88, 085117 (2013), eqs. 20-24,
! based on D. Vanderbilt, Phys. Rev. B 41, 7892 (1990):
! chi_i = (V_l - V_loc) phi_i, B_ij = <phi_i|chi_j> (symmetric, as
! there is one semi-local potential), and the non-local operator
! sum_ij |chi_i> (B^-1)_ij <chi_j| is diagonalized, with B rescaled by
! the norms of the chi_i, into sum_k |beta_k> (1/b_k) <beta_k|.
! The projector with the larger |b_k| comes first, and the component
! of chi_1 in each projector is positive.  The chi_i vanish beyond the
! radius where V_l - V_loc is roundoff, as a reference function that
! is not bound does not decay.


  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdl                             !<  dimension of angular momentum components
  integer, intent(in)               ::  mxdnr                            !<  dimension of radial grid points.

  integer, intent(in)               ::  iowrite                          !<  default tape for writing

  integer, intent(in)               ::  npot(-1:1)                       !<  number of orbitals to be calculated
  integer, intent(in)               ::  lo(mxdl+1,-1:1)                  !<  angular momentum of orbital
  integer, intent(in)               ::  nr                               !<  number of points in the radial grid
  real(REAL64), intent(in)          ::  r(mxdnr)                         !<  radial grid points   r(i) = a*(exp(b*i)-1), i=1,...,nr
  real(REAL64), intent(in)          ::  drdi(mxdnr)                      !<  d r(i) / d i
  character(len=3), intent(in)      ::  irel                             !<  flag for relativistic (r) or spin-polarized (s) original calculation
  real(REAL64), intent(in)          ::  vionic(mxdnr,0:mxdl,-1:1)        !<  r*pseudopotential
  integer, intent(in)               ::  llocal                           !<  choice of local potential                                                      !
  real(REAL64), intent(in)          ::  vlocal(mxdnr)                    !<  r*local pseudopotential
  integer, intent(in)               ::  nprkb(0:mxdl,-1:1)               !<  number of projectors (reference functions) of channel (l,2j-2l)
  real(REAL64), intent(in)          ::  psi(mxdnr,0:mxdl,-1:1,2)         !<  reference wavefunctions (r(i),l,2j-2l,k).

! output

  integer, intent(out)              ::  inorm(0:mxdl,-1:1,2)             !<  sign of denominator of KB operator
  real(REAL64), intent(out)         ::  vkbproj(mxdnr,0:mxdl,-1:1,2)     !<  kb-projector

! allocatable arrays

  real(REAL64), allocatable         ::  w(:)
  real(REAL64), allocatable         ::  dv(:)                            !  V_l - V_loc
  real(REAL64), allocatable         ::  chi(:,:)                         !  (V_l - V_loc) phi_i

! local variables

  integer                    ::  l, jmax
  real(REAL64)               ::  anorm, a2norm, ratio

  real(REAL64)               ::  bmat(2,2)                               !  <phi_i|chi_j> rescaled by the norms of chi
  real(REAL64)               ::  cnorm(2)                                !  norm of chi_i
  real(REAL64)               ::  bev(2)                                  !  eigenvalues of bmat
  real(REAL64)               ::  u(2,2)                                  !  eigenvectors of bmat
  real(REAL64)               ::  bmid, bdif, xn, tmp
  real(REAL64)               ::  dvmax                                   !  max |V_l - V_loc| r
  integer                    ::  nrcut                                   !  last point where V_l - V_loc is not roundoff
  integer                    ::  m, n

! parameters

  real(REAL64), parameter    ::  ONE = 1.0_REAL64, ZERO = 0.0_REAL64
  real(REAL64), parameter    ::  EPS = 1.0E-8_REAL64
  real(REAL64), parameter    ::  DVTOL = 1.0E-12_REAL64                  !  relative size of roundoff in V_l - V_loc

! counters

  integer                    ::  i, j, k, kp


  write(iowrite,*)
  write(iowrite,'("   Constructing the projectors")')
  write(iowrite,*)

  allocate(w(nr))
  allocate(dv(nr))
  allocate(chi(nr,2))

  inorm(:,:,:) = 0
  vkbproj(:,:,:,:) = ZERO

  jmax=0
  if(irel == 'rel') jmax = 1
  do j = -jmax,jmax
    do i = 1,npot(j)

      l = lo(i,j)
      do k = 2,30
        dv(k) = vionic(k,l,j)/r(k) - vlocal(k)/r(k)
      enddo

      do k = 31,nr
        dv(k) = (vionic(k,l,j)-vlocal(k)) / r(k)
      enddo
      dv(1) = dv(2)

      if(nprkb(l,j) == 2 .and. .not. (llocal == l .and. (j == 0 .or. l == 0))) then

!       two projectors (Hamann)

        dvmax = ZERO
        do k = 2,nr
          dvmax = max(dvmax,abs(vionic(k,l,j)-vlocal(k)))
        enddo
        nrcut = 1
        do k = nr,2,-1
          if(abs(vionic(k,l,j)-vlocal(k)) > DVTOL*dvmax) then
            nrcut = k

            exit

          endif
        enddo

        do n = 1,2
          do k = 1,nr
            chi(k,n) = ZERO
            if(k <= nrcut) chi(k,n) = dv(k)*psi(k,l,j,n)
            w(k) = chi(k,n)*chi(k,n)
          enddo
          call atom_atm_integ(cnorm(n),w,drdi,nr)
          cnorm(n) = sqrt(cnorm(n))
        enddo

        do n = 1,2
        do m = 1,2
          do k = 1,nr
            w(k) = psi(k,l,j,m)*chi(k,n)
          enddo
          call atom_atm_integ(bmat(m,n),w,drdi,nr)
        enddo
        enddo
        tmp = (bmat(1,2) + bmat(2,1)) / 2
        bmat(1,2) = tmp
        bmat(2,1) = tmp
        do n = 1,2
        do m = 1,2
          bmat(m,n) = bmat(m,n) / (cnorm(m)*cnorm(n))
        enddo
        enddo

!       eigenvalues and eigenvectors of the symmetric 2x2 matrix, larger |b| first

        bmid = (bmat(1,1) + bmat(2,2)) / 2
        bdif = sqrt(((bmat(1,1) - bmat(2,2))/2)**2 + bmat(1,2)**2)
        bev(1) = bmid + bdif
        bev(2) = bmid - bdif
        if(abs(bev(2)) > abs(bev(1))) then
          tmp = bev(1)
          bev(1) = bev(2)
          bev(2) = tmp
        endif

        do kp = 1,2
          if(abs(bmat(1,1) - bev(kp)) > abs(bmat(2,2) - bev(kp))) then
            u(1,kp) = bmat(1,2)
            u(2,kp) = bev(kp) - bmat(1,1)
          else
            u(1,kp) = bev(kp) - bmat(2,2)
            u(2,kp) = bmat(1,2)
          endif
          xn = sqrt(u(1,kp)**2 + u(2,kp)**2)
          if(xn < EPS) then
            u(1,kp) = 2 - kp
            u(2,kp) = kp - 1
          else
            u(1,kp) = u(1,kp) / xn
            u(2,kp) = u(2,kp) / xn
          endif
          if(u(1,kp) < ZERO) then
            u(1,kp) = -u(1,kp)
            u(2,kp) = -u(2,kp)
          endif
        enddo

        if(abs(bev(2)) < EPS*abs(bev(1))) then
          write(iowrite,*)
          write(iowrite,'(" WARNING in atom_kb_projector: nearly ",       &
             &  "singular two-projector matrix, b = ",2e15.7)') bev(1), bev(2)
          write(iowrite,'("     EXPECT DISASTER   ")')
          write(iowrite,*)
        endif

        do kp = 1,2
          if(bev(kp) < ZERO) then
            inorm(l,j,kp) = -1
          else
            inorm(l,j,kp) = 1
          endif
          do k = 2,nr
            vkbproj(k,l,j,kp) = (u(1,kp)*chi(k,1)/cnorm(1) +              &
                                 u(2,kp)*chi(k,2)/cnorm(2)) /             &
                                (r(k)*sqrt(abs(bev(kp))))
          enddo
          if(l == 0) then
            vkbproj(1,l,j,kp) = vkbproj(2,l,j,kp)
          else
            vkbproj(1,l,j,kp) = ZERO
          endif
        enddo

        if(j == 0) then
          write(iowrite,'(1x,"  two projectors for l= ",i3,9x,           &
             &  " b = ",2f12.4,"  (r < ",f7.3,")")') l, bev(1), bev(2),  &
             r(nrcut)
        else
          write(iowrite,'(1x,"  two projectors for l= ",i3," j= ",i3,    &
             &  "/2 b = ",2f12.4,"  (r < ",f7.3,")")') l, 2*l+j,         &
             bev(1), bev(2), r(nrcut)
        endif

        cycle

      endif

!     calculate the normalizing coefficient for nonlocal parts,
!     uses bode's rule for integration.

      do k = 1,nr
        w(k) = psi(k,l,j,1)*psi(k,l,j,1)*dv(k)
      enddo

      call atom_atm_integ(anorm,w,drdi,nr)

      do k = 1,nr
        w(k) = abs(w(k))
      enddo

      call atom_atm_integ(a2norm,w,drdi,nr)


!jlm
      if (abs(anorm) < sqrt(EPS)*a2norm .and. llocal /= l .and. a2norm > EPS) then
        write(iowrite,*)
        write(iowrite,'(" WARNING in atom_kb_projector: small anorm")')
        write(iowrite,'(" anorm, a2norm = ",2e15.7)') anorm, a2norm
        write(iowrite,*)
      endif
      if (llocal == l .and. (j == 0 .or. l == 0)) then
!jlm
        inorm(l,j,1) = 0
        anorm = ONE
      else
        if (anorm < ZERO) then
          inorm(l,j,1) = -1
          anorm = sqrt(-anorm)
        elseif(anorm > ZERO) then
          inorm(l,j,1) = 1
          anorm = sqrt(anorm)
        else
          if(a2norm > EPS) then
            write(iowrite,*)
            write(iowrite,'("     EXPECT DISASTER   ")')
            write(iowrite,*)
          endif
          inorm(l,j,1) = 0
          anorm = ONE
        endif
      endif


      if (inorm(l,j,1) /= 0) then

        if ( a2norm /= ZERO) then
          ratio = anorm*anorm/a2norm
          if(j == 0) then
            write(iowrite,'(1x,"  ratio for l= ",i3,9x," is ",f12.4)')   &
                l,inorm(l,j,1)*ratio
          else
            write(iowrite,'(1x,"  ratio for l= ",i3," j= ",i3,"/2 is ",f12.4)')   &
                 l,2*l+j,inorm(l,j,1)*ratio
          endif
        endif
      endif

!     calculate projector, note that is stored as psi(r)deltav(r).

      if (inorm(l,j,1) == 0) then
        do k = 1,nr
          vkbproj(k,l,j,1) = ZERO
        enddo
      else
        do k = 2,nr
          vkbproj(k,l,j,1) = (psi(k,l,j,1)/r(k)) * dv(k) / anorm
        enddo
        if(l == 0) then
          vkbproj(1,l,j,1) = vkbproj(2,l,j,1)
        else
          vkbproj(1,l,j,1) = ZERO
        endif
      endif

    enddo             !     end loop over orbitals

  enddo               !     end loop over spin-orbit

  write(iowrite,*)

  deallocate(w)
  deallocate(dv)
  deallocate(chi)

  return

end subroutine atom_kb_projector
