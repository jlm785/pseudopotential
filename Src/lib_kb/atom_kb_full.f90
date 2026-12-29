!>  Writes the file in KB format with the true Coulomb potential of
!>  the nucleus (H, He, Li), without a pseudopotential, and with
!>  the basis functions of the all-electron atom.
!>
!>  \author       claude
!>  \version      6.2.1
!>  \date         28 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_full(tbasis, n_bsets, nql_z, delql, lint,             &
         iowrite, ioae, fileae, iokb, sfilekb,                           &
         mxdset)

! Written 28 December 2026. claude

! All the electrons are valence electrons.  The local potential is
! -8 pi Z / q**2 (Ry), there are no KB projectors and no core charge.
! The orbitals, density and screening potential are those of
! the self-consistent all-electron calculation (datafile.dat).
!
! The basis functions follow the rules of the pseudopotentials
! (atom_kb_basis_rule).  In Li, 1s and 2s are treated as the semicore and
! valence orbitals of a channel with two orbitals (MRPP).
!
! The wave-functions have a cusp at the nucleus, psi(q) ~ 1/q**4, and the
! kinetic energy for large q decays as 1/q**3.  The number of points of
! the Fourier grid is therefore proportional to Z, and the kinetic energy
! beyond the grid is extrapolated for the suggested cutoffs.
!
! The Fourier transforms use ft_radial also for the density, the 4 point
! formula of ft_charge on the radial grid is not accurate for large q.

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdset                           !<  dimension for number of atomic basis sets

  integer, intent(in)               ::  nql_z                            !<  number of points for the Fourier grid divided by the nuclear charge
  real(REAL64), intent(in)          ::  delql                            !<  spacing of points in Fourier grid

  logical, intent(in)               ::  lint                             !<  interactive run

  integer, intent(in)               ::  iowrite                          !<  default output tape

  integer, intent(in)               ::  ioae                             !<  default tape for all-electron results
  character(len=*), intent(in)      ::  fileae                           !<  name of default tape for all-electron results

  integer, intent(in)               ::  iokb                             !<  default tape for pseudopotential in KB format
  character(len=*), intent(in)      ::  sfilekb                          !<  suffix for default tape for writing pseudopotential in KB format

! input and output

  integer, intent(inout)            ::  n_bsets                          !<  number of atomic basis sets
  character(len=3), intent(inout)   ::  tbasis(mxdset)                   !<  type of basis, blank for the default

! array dimensions

  integer                           ::  mxdnr                            !  dimension of the number of radial points
  integer                           ::  mxdorb                           !  dimension of the number of orbitals
  integer                           ::  mxdl                             !  dimension for angular momentum
  integer                           ::  mxdbas                           !  dimension for the number of basis functions

! variables of the all-electron calculation

  integer                           ::  itype                            !  type of calculation (not used)
  character(len=2)                  ::  icorr                            !  correlation type
  character(len=1)                  ::  ispp                             !  spin polarization  ' ', 's', 'r'
  character(len=2)                  ::  nameat                           !  chemical symbol of the atom
  integer                           ::  lmax                             !  maximum angular momentum
  integer                           ::  nr                               !  number of radial points
  real(REAL64)                      ::  a, b                             !  r(i) = a*(exp(b*(i-1))-1)
  integer                           ::  norb                             !  number of orbitals
  integer                           ::  ncore                            !  number of orbitals treated as core (not used)
  real(REAL64)                      ::  znuc                             !  nuclear charge
  real(REAL64)                      ::  zel                              !  electron charge

  real(REAL64), allocatable         ::  r(:)                             !  radial grid points
  real(REAL64), allocatable         ::  drdi(:)                          !  d r(i) / d i
  real(REAL64), allocatable         ::  d2rodr(:)                        !  (d^2 r / d i^2) / (d r / d i)
  integer, allocatable              ::  no(:), lo(:), iso(:)             !  quantum numbers of the orbitals
  real(REAL64), allocatable         ::  zo(:)                            !  orbital occupation
  real(REAL64), allocatable         ::  evorb(:)                         !  orbital energy
  real(REAL64), allocatable         ::  cdc(:), tauc(:)                  !  core densities (not used)
  real(REAL64), allocatable         ::  vionic(:,:,:)                    !  r*potential of the nucleus (Ry)
  real(REAL64), allocatable         ::  vhxc(:,:)                        !  screening potential (Ry)

! orbitals by channel

  integer, allocatable              ::  nwf(:)                           !  number of occupied orbitals of l
  real(REAL64), allocatable         ::  zwf(:,:)                         !  occupation of orbital k of l
  real(REAL64), allocatable         ::  rpsi(:,:,:,:)                    !  wave-functions (r(i),l,2j-2l,k)
  real(REAL64), allocatable         ::  ev(:,:)                          !  eigenvalue of the first orbital of l (l,2j-2l)
  real(REAL64), allocatable         ::  r_sie(:,:)                       !  cutoff using the SIESTA recipe of orbital k of l
  real(REAL64), allocatable         ::  r_99(:)                          !  radius with 99% of charge of the first orbital of l
  real(REAL64), allocatable         ::  ar(:), br(:), veff(:)            !  wave-function, derivative and effective potential
  real(REAL64), allocatable         ::  cdv(:)                           !  4*pi*r**2 charge density
  integer                           ::  l_occ                            !  highest l of an occupied orbital

! basis functions

  integer, allocatable              ::  lmax_bas(:)                      !  maximum angular momentum in basis
  integer, allocatable              ::  n_bas(:,:)                       !  basis functions for angular momentum l
  real(REAL64), allocatable         ::  r_bas(:,:,:)                     !  cutoff for the basis, 0: energy derivative of previous
  integer, allocatable              ::  nz_bas(:,:,:)                    !  number of non-trivial zeroes in basis function

  integer, allocatable              ::  norbas(:)                        !  number of basis functions
  real(REAL64), allocatable         ::  rpsi_b(:,:,:)                    !  basis wavefunctions (r(i),n).
  integer, allocatable              ::  lo_b(:,:)                        !  angular momentum of basis function
  character(len=3), allocatable     ::  kind_bas(:,:)                    !  psi, phi or pol
  integer, allocatable              ::  nodes_bas(:,:)                   !  number of nodes of basis function
  real(REAL64), allocatable         ::  rc_bas(:,:)                      !  cutoff radius of basis function
  real(REAL64), allocatable         ::  ev_bas(:,:)                      !  energy of basis function (Ry)

! Fourier transforms

  integer                           ::  nql                              !  number of points for the Fourier grid
  real(REAL64), allocatable         ::  qp(:)                            !  Fourier grid points
  real(REAL64), allocatable         ::  vlocft(:)                        !  Fourier transform of the Coulomb potential
  real(REAL64), allocatable         ::  vkbprft(:,:,:,:)                 !  no projectors
  real(REAL64), allocatable         ::  cdvft(:)                         !  Fourier transform of the charge density
  real(REAL64), allocatable         ::  zeroft(:)                        !  no core charge or core kinetic energy density
  real(REAL64), allocatable         ::  basft(:,:,:)                     !  Fourier (Bessel) transform of the basis functions
  real(REAL64), allocatable         ::  ektot(:), ekwf(:)                !  Cumulative kinetic energy of wave-functions in Fourier space

! suggested cutoffs

  real(REAL64)                      ::  ektail                           !  kinetic energy beyond the Fourier grid
  real(REAL64)                      ::  qcut                             !  wave-vector of the cutoff
  integer                           ::  iecut(3)                         !  suggested cutoffs (Ha): bands, pressure, partial core tau

! header of the file

  character(len=9)                  ::  dated                            !  date of calculation
  character(len=5)                  ::  version                          !  program version
  character(len=10)                 ::  irdate, irvers                   !  date and version of the calculation
  character(len=10)                 ::  irayps(4)                        !  type of potential
  character(len=10)                 ::  psdtitle(20)                     !  configuration and label
  character(len=30)                 ::  filekb                           !  name of the file

  integer, allocatable              ::  lo_p(:,:)                        !  angular momentum of the potentials
  integer                           ::  npot(-1:1)                       !  number of potentials
  integer, allocatable              ::  nprkb(:,:), inorm(:,:,:)         !  no projectors
  real(REAL64), allocatable         ::  ev_ref(:,:,:)                    !  no projectors

! other variables

  real(REAL64)                      ::  r99, cnorm

! constants

  real(REAL64), parameter           ::  ZERO = 0.0_REAL64, ONE = 1.0_REAL64
  real(REAL64), parameter           ::  PI = 4*atan(ONE)
  real(REAL64), parameter           ::  SMALL = 1.0E-6_REAL64
  real(REAL64), parameter           ::  TOLCUT(2) = (/ 0.005_REAL64, 0.0004_REAL64 /)   !  missing kinetic energy (Ry) at the cutoffs, as in atom_kb_sub

  integer, parameter                ::  IZMAX = 3                        !  heaviest element

  character(len=1), parameter       ::  LNAME(0:4) = (/'s', 'p', 'd', 'f', 'g'/)

! counters

  integer                           ::  i, j, k, l, n, nb


  call atom_psd_dat_in_size(ioae, fileae, mxdl, mxdnr, mxdorb)

  mxdl = mxdl + 2

  allocate(r(mxdnr), drdi(mxdnr), d2rodr(mxdnr))
  allocate(no(mxdorb), lo(mxdorb), iso(mxdorb))
  allocate(zo(mxdorb), evorb(mxdorb))
  allocate(cdc(mxdnr), tauc(mxdnr))
  allocate(vionic(mxdnr,0:mxdl,-1:1))
  allocate(vhxc(mxdnr,-1:1))

  call atom_psd_dat_in(ioae, fileae, itype, icorr, ispp, lmax,           &
      nr, a, b, r, drdi, d2rodr,                                         &
      nameat, norb, ncore, no, lo, iso, zo, znuc, zel,                   &
      cdc, vionic, vhxc, evorb, tauc,                                    &
      mxdnr, mxdorb, mxdl)

  if(nint(znuc) > IZMAX) then
    write(6,*)
    write(6,'("  Stopped in atom_kb_full:  the true Coulomb potential ", &
         &   "is only for H, He and Li")')
    write(6,*)

    STOP

  endif

  if(ispp /= ' ') then
    write(6,*)
    write(6,'("  Stopped in atom_kb_full:  the calculation must be ",    &
         &   "non-relativistic and not spin-polarized")')
    write(6,*)

    STOP

  endif

! default types of basis

  call atom_kb_basis_type(nameat, n_bsets, tbasis,                       &
      mxdset)

  write(6,*)
  write(6,*) '  Using the true Coulomb potential, there is no pseudopotential'
  write(6,*)

  write(iowrite,*)
  write(iowrite,*)
  write(iowrite,'("   True Coulomb potential of ",a2," (no pseudopotential)")') nameat

! the potential of the nucleus is the same for all l

  do l = 0,mxdl
    do i = 1,nr
      vionic(i,l,0) = -2*znuc
    enddo
  enddo

! recalculates the occupied orbitals and the density

  allocate(nwf(0:mxdl), zwf(0:mxdl,2))
  allocate(rpsi(mxdnr,0:mxdl,-1:1,2))
  allocate(ev(0:mxdl,-1:1))
  allocate(r_sie(0:mxdl,2), r_99(0:mxdl))
  allocate(ar(mxdnr), br(mxdnr), veff(mxdnr))
  allocate(cdv(mxdnr))

  nwf = 0
  zwf = ZERO
  rpsi = ZERO
  ev = ZERO
  r_sie = ZERO
  r_99 = ZERO
  cdv = ZERO
  l_occ = 0

  psdtitle = '          '
  n = 0

  do i = 1,norb
    if(zo(i) > SMALL) then

      l = lo(i)
      nwf(l) = nwf(l) + 1
      if(nwf(l) > 2) then
        write(6,*)
        write(6,*) '  Stopped in atom_kb_full:'
        write(6,*) '  more than two occupied orbitals with l = ',l
        write(6,*)

        STOP

      endif
      k = nwf(l)
      if(l > l_occ) l_occ = l

      call atom_psd_ae_orb(ispp, nr, r, drdi, d2rodr, veff, ar, br,      &
          no(i), l, iso(i), znuc, evorb(i), .FALSE.,                     &
          vionic(:,l,0), vhxc(:,0),                                      &
          iowrite, mxdnr)

      zwf(l,k) = zo(i)
      if(k == 1) ev(l,0) = evorb(i)
      do j = 1,nr
        rpsi(j,l,0,k) = ar(j)
        cdv(j) = cdv(j) + zo(i)*ar(j)*ar(j)
      enddo

      veff(1) = veff(2)
      call atom_kb_rsiesta(nr, r, drdi, d2rodr, veff, ar, l, evorb(i),   &
          r_sie(l,k), r99,                                               &
          iowrite, mxdnr)
      if(k == 1) r_99(l) = r99

      if(n < 5) then
        n = n+1
        write(psdtitle(n),'(i2,a1,"(",f5.2,")")') no(i), LNAME(l), zo(i)
      endif

    endif
  enddo

  write(iowrite,'(/,"   Orbital energies",//,5x,"n",5x,"l",13x,"e",/)')
  do i = 1,norb
    if(zo(i) > SMALL) write(iowrite,'(i6,i6,4x,f14.6)') no(i), lo(i), evorb(i)
  enddo

! angular momenta and cutoff radii of the atomic basis sets

  do l = 0,mxdl
    nwf(l) = max(nwf(l),1)
  enddo

  allocate(lmax_bas(mxdset))
  allocate(n_bas(0:mxdl,mxdset))
  allocate(r_bas(4,0:mxdl,mxdset))
  allocate(nz_bas(4,0:mxdl,mxdset))

  lmax_bas = 0
  n_bas = 0
  r_bas = ZERO
  nz_bas = 0

  call atom_kb_basis_rule(n_bsets, tbasis, l_occ, l_occ,                 &
      nwf, r_sie, lmax_bas, n_bas, r_bas, nz_bas,                        &
      iowrite, mxdl, mxdset)

  if(lint) then

    call atom_kb_setup_basis(n_bsets, tbasis,                            &
        lmax_bas, n_bas, r_bas, nz_bas, r_sie(:,1), r_99,                &
        mxdl, mxdset)

  endif

! confined basis functions

  allocate(norbas(mxdset))

  norbas = 0
  mxdbas = 0
  do nb = 1,n_bsets
    do l = 0,lmax_bas(nb)
      norbas(nb) = norbas(nb) + n_bas(l,nb)
    enddo
    if(mxdbas < norbas(nb)) mxdbas = norbas(nb)
  enddo

  allocate(rpsi_b(mxdnr,mxdbas,mxdset))
  allocate(lo_b(mxdbas,mxdset))
  allocate(kind_bas(mxdbas,mxdset), nodes_bas(mxdbas,mxdset))
  allocate(rc_bas(mxdbas,mxdset), ev_bas(mxdbas,mxdset))
  allocate(lo_p(mxdl+1,-1:1))

  npot = 0
  npot(0) = mxdl+1
  lo_p = 0
  do l = 0,mxdl
    lo_p(l+1,0) = l
  enddo

  call atom_kb_orbitals(nr, r, drdi, d2rodr, vionic, vhxc(:,0), ev,      &
         npot, lo_p,                                                     &
         n_bsets, lmax_bas, n_bas, r_bas, nz_bas,                        &
         rpsi_b, lo_b, kind_bas, nodes_bas, rc_bas, ev_bas,              &
         iowrite,                                                        &
         mxdnr, mxdl, mxdbas, mxdset)

! Fourier transforms

  nql = nql_z*nint(znuc)

  write(iowrite,*)
  write(iowrite,'("   The Fourier grid will range from q = 0.0000 to",   &
       &  f10.4, "  with steps of ",f10.4)') nql*delql, delql
  write(iowrite,'("   (local potential complete up to a plane-wave ",    &
       &  "cutoff of",i7," Ha)")') nint((nql*delql)**2 / 8)

  allocate(qp(0:nql))
  allocate(vlocft(0:nql), cdvft(0:nql), zeroft(0:nql))
  allocate(vkbprft(0:nql,0:mxdl,-1:1,2))
  allocate(basft(0:nql,mxdbas,mxdset))
  allocate(ektot(0:nql), ekwf(0:nql))

  do j = 0,nql
    qp(j) = j*delql
  enddo

  zeroft = ZERO
  vkbprft = ZERO
  basft = ZERO

  vlocft(0) = ZERO
  do j = 1,nql
    vlocft(j) = -8*PI*znuc / (qp(j)*qp(j))
  enddo

! density,  ft_radial has a factor of sqrt(2/pi) and a factor r in the integrand

  ar(1) = ZERO
  do i = 2,nr
    ar(i) = cdv(i) / r(i)
  enddo

  call ft_radial(nr-1, nql, r, drdi, qp, ar, cdvft, 0)

  do j = 0,nql
    cdvft(j) = sqrt(PI/2)*cdvft(j)
  enddo

  do nb = 1,n_bsets
    do i = 1,norbas(nb)

      l = lo_b(i,nb)
      call ft_radial(nr-1, nql, r, drdi, qp, rpsi_b(:,i,nb), basft(:,i,nb), l)

      cnorm = sqrt((2*l+1)/(4*PI))
      do j = 0,nql
        basft(j,i,nb) = cnorm*basft(j,i,nb)
      enddo

    enddo
  enddo

! suggested cutoffs

  ektot = ZERO
  do k = 1,2
    if(maxval(zwf(:,k)) > SMALL) then

      npot(0) = 0
      do l = 0,l_occ
        if(zwf(l,k) > SMALL) then
          npot(0) = npot(0) + 1
          lo_p(npot(0),0) = l
        endif
      enddo

      call atom_kb_kinetic(npot, lo_p, zwf(:,k), 'nrl', nr, r, drdi,     &
          nql, delql, rpsi(:,:,:,k), ekwf,                               &
          mxdl, mxdnr, nql)

      do j = 0,nql
        ektot(j) = ektot(j) + ekwf(j)
      enddo

    endif
  enddo

! ektot(infinity) - ektot(q) = c / q**3

  ektail = (ektot(nql) - ektot(nql/2)) / 7

  do i = 1,2
    if(ektail > TOLCUT(i)) then
      qcut = nql*delql*(ektail/TOLCUT(i))**(ONE/3)
    else
      qcut = nql*delql
      do j = nql,0,-1
        if(ektot(nql) + ektail - ektot(j) > TOLCUT(i)) exit
        qcut = j*delql
      enddo
    endif
    iecut(i) = nint(qcut*qcut/2)
  enddo
  iecut(3) = 0

  write(iowrite,*)
  write(iowrite,*) '  Suggested range of kinetic energy cutoff'
  write(iowrite,*) '  for plane-wave calculations:'
  write(iowrite,*)
  write(iowrite,*) '  lower  cutoff (bands)   ',iecut(1),' Ha'
  write(iowrite,*) '  higher cutoff (pressure)',iecut(2),' Ha'
  write(iowrite,'("   (kinetic energy beyond the Fourier grid",es9.1," Ry)")') ektail
  write(iowrite,*)

! writes the file, without projectors

  call zedate(dated)
  call atom_version(version)
  irdate = dated
  irvers = 'atom '//version

  irayps(1) = '  True Cou'
  irayps(2) = 'lomb poten'
  irayps(3) = 'tial      '
  irayps(4) = '          '
  psdtitle(11) = ' var=FULL '

  filekb = trim(adjustl(nameat))//sfilekb

  allocate(nprkb(0:mxdl,-1:1), inorm(0:mxdl,-1:1,2))
  allocate(ev_ref(0:mxdl,-1:1,2))

  npot = 0
  nprkb = 0
  inorm = 0
  ev_ref = ZERO

  call atom_kb_psd_out_four(iokb, filekb,                                &
         nameat, icorr, 'nrl', 'nc  ', irdate, irvers, irayps, psdtitle, &
         iecut,                                                          &
         nql, nql, delql, nql, delql, znuc, ZERO,                        &
         npot, lo_p, ev, nprkb, ev_ref, inorm, vkbprft,                  &
         vlocft, zeroft, cdvft, zeroft,                                  &
         n_bsets, norbas, lo_b, basft,                                   &
         mxdl, nql, nql, mxdbas, mxdset)

  write(6,*)
  write(6,'("   Wrote ",a," with the true Coulomb potential")') trim(filekb)
  write(6,'("   Suggested plane-wave cutoffs:",i7," Ha (bands)",i7,      &
       &    " Ha (pressure)")') iecut(1), iecut(2)
  write(6,*)

  deallocate(r, drdi, d2rodr)
  deallocate(no, lo, iso, zo, evorb)
  deallocate(cdc, tauc, vionic, vhxc)

  deallocate(nwf, zwf, rpsi, ev, r_sie, r_99)
  deallocate(ar, br, veff, cdv)

  deallocate(lmax_bas, n_bas, r_bas, nz_bas)
  deallocate(norbas, rpsi_b, lo_b, kind_bas, nodes_bas, rc_bas, ev_bas)

  deallocate(qp, vlocft, vkbprft, cdvft, zeroft, basft)
  deallocate(ektot, ekwf)

  deallocate(lo_p, nprkb, inorm, ev_ref)

  return

end subroutine atom_kb_full
