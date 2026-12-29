!>  Finds the parameters that describe the default atomic basis sets
!>  based on the SIESTA radii.  One set of rules for all elements,
!>  with a triple zeta set that is only for hydrogen.
!>
!>
!>  \author       claude+J.L.Martins
!>  \version      6.2.1
!>  \date         3 November 2026, 28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_basis_rule(n_bsets, tbasis, lmax_pot, l_occ,          &
         nwf, r_siesta, lmax_bas, n_bas, r_bas, nz_bas,                  &
         iowrite, mxdl, mxdset)

! written 3 November 2026 from the rules in atom_kb_basis_cutoff. claude+JLM
! one perturbative polarization function (SIESTA) for SZP and DZP. 5 November 2026. claude+JLM
! channels with two orbitals (MRPP), nwf, r_siesta(l,k). 23 December 2026. claude
! TZ and TZP for hydrogen. 28 December 2026. claude


! Angular momenta:  atomic orbitals for l = 0,...,la with
! la = max(highest occupied l, lmax_pot - 1), and, if the type of basis
! ends with P, polarization orbitals for l = la + 1 (if la + 1 <= LPOLMAX).
! (H: s + p polarization.  Li, Be, Na: s + p pol.  Mg, K, Ca,...: s, p + d pol.
! p-block: s, p + d pol.  Transition metals: s, p, d + f pol.
! Lanthanides and actinides with f electrons: s, p, d, f.)
!
! Cutoff radii:
!   atomic orbitals       r_c(l) = min( max( F_l r_siesta(l), RMIN ), RMAX )
!                         F_l = FAC_S for l = 0, FAC_L for l > 0
!   polarization          r_c(la) (the cutoff of the polarized orbital)
!
! SZ: one function for each l.  DZ: the second function is the relaxed
! energy derivative of the first (r_bas = 0).
! TZ: only for hydrogen.  The first function is that of SZ, the second is a
! confined orbital with the short cutoff RTZ, and the third is
! the relaxed energy derivative of the second (r_bas = 0).
! The 1s orbital contracts when hydrogen makes a bond, which the energy
! derivative of the first function, with its large cutoff, does not describe.
! RTZ was chosen with the H2 (Pa3) crystal and CH4, with the Coulomb
! potential and with the pseudopotential (cpw, 60 Ha), December 2026.
! P: one polarization function (SZP, DZP and TZP), the perturbative
! polarization of the first function of la with most nodes (nz_bas = -1),
! as in SIESTA, with its cutoff.
!
! A channel with two orbitals (MRPP, semicore and valence) has first
! one confined semicore orbital (no node, SZ), then the functions of
! the valence orbital (one node, nz_bas = 1, SZ or DZ), with the cutoff
! from r_siesta of each orbital.  The polarization function is then
! that of the valence orbital.
!
! The constants were chosen comparing the atomic orbital (DZP) and
! plane-wave total energies with cpw for the elemental solids of
! H to U (with the confinement of atom_kb_orbitals), November 2026.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdl                             !<  array dimension for basis angular momentum
  integer, intent(in)               ::  mxdset                           !<  dimension for number of atomic basis sets

  integer, intent(in)               ::  iowrite                          !<  default output tape

  integer, intent(in)               ::  n_bsets                          !<  number of atomic basis sets
  character(len=3), intent(in)      ::  tbasis(mxdset)                   !<  type of basis (SZ, DZ, TZ, SZP, DZP, TZP)

  integer, intent(in)               ::  lmax_pot                         !<  maximum angular momentum for potential
  integer, intent(in)               ::  l_occ                            !<  highest angular momentum of a bound occupied orbital
  integer, intent(in)               ::  nwf(0:mxdl)                      !<  number of orbitals of the channel l (2 for MRPP)
  real(REAL64), intent(in)          ::  r_siesta(0:mxdl,2)               !<  cutoff using the SIESTA recipe, orbital k of the channel l

! output

  integer, intent(out)              ::  lmax_bas(mxdset)                 !<  maximum angular momentum in basis
  integer, intent(out)              ::  n_bas(0:mxdl,mxdset)             !<  basis functions for angular momentum l
  real(REAL64), intent(out)         ::  r_bas(4,0:mxdl,mxdset)           !<  cutoff for the basis (up to quadruple zeta), 0: energy derivative of previous
  integer, intent(out)              ::  nz_bas(4,0:mxdl,mxdset)          !<  number of non-trivial zeroes in basis function

! local variables

  integer                           ::  la                               !  highest l of the atomic (not polarization) orbitals
  integer                           ::  nzeta                            !  1 (SZ), 2 (DZ) or 3 (TZ)
  real(REAL64)                      ::  rc_l(0:mxdl,2)                   !  cutoff of the atomic orbitals, orbital k of the channel l
  logical                           ::  ltz                              !  there is a TZ set
  character(len=3)                  ::  ch_temp

! constants

  real(REAL64), parameter           ::  ZERO = 0.0_REAL64

  real(REAL64), parameter           ::  FAC_S = 1.45_REAL64              !  r_c / r_siesta for l = 0
  real(REAL64), parameter           ::  FAC_L = 1.15_REAL64              !  r_c / r_siesta for l > 0
  real(REAL64), parameter           ::  RMIN = 6.0_REAL64                !  smallest cutoff (bohr)
  real(REAL64), parameter           ::  RMAX = 9.0_REAL64                !  largest cutoff (bohr)
  real(REAL64), parameter           ::  RTZ = 2.5_REAL64                 !  cutoff of the second function of TZ (bohr)
  integer, parameter                ::  LPOLMAX = 3                      !  no polarization orbitals above f

! counters

  integer                           ::  i, k, l


  la = max(l_occ, lmax_pot-1, 0)
  if(la > mxdl) then
    write(6,*)
    write(6,*) '  Stopped in atom_kb_basis_rule:'
    write(6,*) '  la = ',la,' mxdl = ',mxdl

    STOP

  endif

  rc_l = ZERO
  do l = 0,la
    do k = 1,nwf(l)
      if(l == 0) then
        rc_l(l,k) = min( max( FAC_S*r_siesta(l,k), RMIN ), RMAX )
      else
        rc_l(l,k) = min( max( FAC_L*r_siesta(l,k), RMIN ), RMAX )
      endif
    enddo
  enddo

  ltz = .FALSE.

  do i = 1,n_bsets

    ch_temp = tbasis(i)
    call chrcap(ch_temp,3)

    nzeta = 1
    if(ch_temp(1:2) == 'DZ') nzeta = 2
    if(ch_temp(1:2) == 'TZ') nzeta = 3

    n_bas(:,i) = 0
    r_bas(:,:,i) = ZERO
    nz_bas(:,:,i) = 0

    lmax_bas(i) = la
    do l = 0,la
      if(nwf(l) == 2) then
        n_bas(l,i) = 1 + nzeta
        r_bas(1,l,i) = rc_l(l,1)
        r_bas(2,l,i) = rc_l(l,2)
        nz_bas(2,l,i) = 1
      else
        n_bas(l,i) = nzeta
        r_bas(1,l,i) = rc_l(l,1)
        if(nzeta == 3) r_bas(2,l,i) = RTZ
      endif
    enddo

    if(ch_temp(3:3) == 'P') then
      if(la+1 <= LPOLMAX .and. la+1 <= mxdl) then
        lmax_bas(i) = la+1
        n_bas(la+1,i) = 1
        r_bas(1,la+1,i) = rc_l(la,nwf(la))
        nz_bas(1,la+1,i) = -1
      else
        write(iowrite,'(/,"   No polarization orbitals (l = ",i2,          &
            &   ") in basis set ",i3)') la+1, i
      endif
    endif

!   last zeta of DZ and TZ is the relaxed energy derivative of the previous (r_bas = 0)

    if(nzeta == 3) ltz = .TRUE.

  enddo

  write(iowrite,'(/,"   Basis cutoff radii (bohr)",/)')
  write(iowrite,'("    l    r_siesta      r_c")')
  do l = 0,la
    write(iowrite,'(i5,2f11.4)') l, r_siesta(l,1), rc_l(l,1)
    if(nwf(l) == 2) then
      write(iowrite,'(i5,2f11.4,a,i2)') l, r_siesta(l,2), rc_l(l,2),     &
          '   second (valence) orbital of l = ', l
    endif
  enddo
  if(ltz) write(iowrite,'(i5,11x,f11.4,"   second orbital of the triple zeta")') 0, RTZ
  if(la+1 <= LPOLMAX) then
    write(iowrite,'(i5,11x,f11.4,"   perturbative polarization of l = ",i2)') la+1, rc_l(la,nwf(la)), la
  endif

  return

end subroutine atom_kb_basis_rule
