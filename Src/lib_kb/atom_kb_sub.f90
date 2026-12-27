!>  Converts a semi-local pseudopotential to the Kleinman and Bylander
!>  form, PRL 48, 1425 (1982) and writes files in several formats with the
!>  KB operators in both real and Fourier space.
!>
!>  \author       Norm Troullier, J.L.Martins
!>  \version      6.2.1
!>  \date         November 90, May 2012, 26 December 2026.
!>  \copyright    GNU Public License v2

subroutine atom_kb_sub(llocal, nql, delql, nqbas, delqbas,               &
         n_bsets, lmax_bas, n_bas, r_bas, nz_bas,                        &
         iowrite, ioreal, filereal, iokb, sfilekb,                       &
         ioupf, sfileupf, sfilepsp8,                                     &
         iopsdkb, filepsdkb, ioplot, fileplot,                           &
         mxdnr, mxdl, mxdset)

!
! The program uses          RYDBERG UNITS
!
!
! the first version was written by Norm Troullier while at the U. of MN                 *
! and was Copyright Norm Troullier and Jose Luis Martins
! and  Version 1.25 was Dated Nov. 12, 1990
! Minor modifications by jlm, 2/2/96, 13/6/97, 11/2001, 10/2002, 1/2008
!
! This version was written in May 2012, breaking the long program in subroutines
! and adding the spin-orbit.
! Transform from program to subroutine, July 2021. JLM
! evl, vsiesta. 28 September 2021. JLM
! kinetic, 4 October 2021. JLM
! ev for scattering basis functions. 19 October 2021. JLM
! printing. 21 October 2021. JLM
! psdtitle. 19 May 2022. JLM
! dated. 25 May 2022. JLM
! more than one atomic basis set. 14 January 2026. JLM
! tauc, 7 January 2026. JLM
! fileparsec -> filereal, 26 January 2026. JLM
! confined orbitals moved to atom_kb_orbitals, up to 4 zeta. 24 October 2026. JLM+claude
! psml file. 28 October 2026. claude
! rpsi(:,:,0) to atom_kb_plot, rpsi initialized. 24 October 2026. JLM+claude
! basis function labels to plot_kb.dat. 7 November 2026. claude+JLM
! Fourier transform of the partial core kinetic energy density to plot_kb.dat. 16 November 2026. claude+JLM
! cutoff of the partial core kinetic energy density (atom_kb_tauc_cutoff), suggested cutoffs
!   to the title of _POTKB_F.DAT. 17 November 2026. claude+JLM
! reference energies of the projectors (atom_kb_reference), fixed energies from psd.pot. 22 December 2026. claude
! TOLTAU 0.05 -> 0.03 Ry. 10 December 2026. claude+JLM
! two projectors for channels with two orbitals (MRPP). 22 December 2026. claude
! second orbital of MRPP channels in the basis and the UPF and psml files, ev2, rpsi2, nwfout. 23 December 2026. claude

! The second orbital of a channel with two orbitals (MRPP) is written
! in the UPF and psml files (wave-function and valence configuration)
! if it is occupied or bound.  An empty unbound orbital (a state of the
! box) is not written.
! label NONE if llocal is not the one of the tested pseudopotential. 26 December 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  mxdnr                            !<  dimension of the number of radial points
  integer, intent(in)               ::  mxdl                             !<  dimension for angular momentum
  integer, intent(in)               ::  mxdset                           !<  dimension for number of atomic basis sets

  integer, intent(in)               ::  iowrite                          !<  default output tape

  integer, intent(in)               ::  ioreal                           !<  default tape for pseudopotential in real space (parsec) format
  character(len=*), intent(in)      ::  filereal                         !<  name of default tape for reading pseudopotential in real space (parsec) format

  integer, intent(in)               ::  iokb                             !<  default tape for pseudopotential in KB format
  character(len=*), intent(in)      ::  sfilekb                          !<  suffix for default tape for writing pseudopotential in KB format

  integer, intent(in)               ::  ioupf                            !<  default tape for pseudopotential in UPF format
  character(len=*), intent(in)      ::  sfileupf                         !<  suffix for default tape for writing pseudopotential in UPF format
  character(len=*), intent(in)      ::  sfilepsp8                        !<  suffix for default tape for writing pseudopotential in psp8 abinit format

  integer , intent(in)              ::  iopsdkb                          !<  default tape for KB pseudopotential in real space
  character(len=15), intent(in)     ::  filepsdkb                        !<  name of default tape for writeing KB pseudopotential in real space

  integer, intent(in)               ::  ioplot                           !<  tape for later plotting
  character(len=*), intent(in)      ::  fileplot                         !<  name of file with plot information

  integer, intent(in)               ::  llocal                           !<  angular momentum for local potential (negative: maximum of l-dependent)
  integer, intent(in)               ::  nql                              !<  number of points for the Fourier grid of local potential and densities
  real(REAL64), intent(in)          ::  delql                            !<  spacing of points in Fourier grid

  integer, intent(in)               ::  nqbas                            !<  number of points for the Fourier grid of basis
  real(REAL64), intent(in)          ::  delqbas                          !<  spacing of points in Fourier grid for basis set

  integer, intent(in)               ::  n_bsets                          !<  number of atomic basis sets
  integer,intent(in)                ::  lmax_bas(mxdset)                 !<  maximum angular momentum in basis
  integer,intent(in)                ::  n_bas(0:mxdl,mxdset)             !<  basis functions for angular momentum l
  real(REAL64), intent(in)          ::  r_bas(4,0:mxdl,mxdset)           !<  cutoff for the basis (up to quadruple zeta), 0: energy derivative of previous
  integer, intent(in)               ::  nz_bas(4,0:mxdl,mxdset)          !<  number of non-trivial zeroes in basis function

! Size of arrays

  integer                           ::  lmax_pot                         !  maximum number of angular momentum components
  integer                           ::  nrmax                            !  dimension of radial grid points.
  integer                           ::  nqmax                            !  maximum number of fourier grid points for potential

! general variables

  character(len=9)                  ::  dated                            !  date of calculation
  character(len=5)                  ::  version                          !  program version (should be the same as in atomic program)

  character(len=30)                 ::  filekb                           !  name of default tape for writing pseudopotential in KB format
  character(len=30)                 ::  fileupf                          !  name of default tape for writing pseudopotential in upf format
  character(len=30)                 ::  filepsp8                         !  name of default tape for writing pseudopotential in psp8 format
  character(len=30)                 ::  filepsml                         !  name of default tape for writing pseudopotential in psml format

! variables from the output file of psd_gen

  character(len=2)                  ::  nameat                           !  chemical symbol of the element
  character(len=2)                  ::  icorr                            !  correlation used in the calculation
                                                                         !      ca -> Ceperley-Alder LDA parametrized by Perdew-Zunger
                                                                         !      pw -> Ceperley-Alder LDA parametrized by Perdew-Wang 92
                                                                         !      pb -> The pbe GGA
  character(len=3)                  ::  irel                             !  flag for relativistic (r) or spin-polarized (s) original calculation
                                                                         !      nrl -> non-relativistic and non-spin-polarized
                                                                         !      rel -> relativistic (includes spin-orbid)
                                                                         !      isp -> spin-polarized non-relativistic (no spin-orbit)
  character(len=4)                  ::  nicore                           !  flag for core correction
                                                                         !      nc   -> no core correction
                                                                         !      pcec -> partial core correction
                                                                         !      fcec -> full core correction
  character(len=10)                 ::  irdate,irvers                    !  date and version of original calculation
  character(len=10)                 ::  irayps(4)                        !  type of pseudopotential
  character(len=10)                 ::  psdtitle(20)                     !  pseudopotential parameters
  integer                           ::  npot(-1:1)                       !  number of orbitals (s,p,d,...). -1:  j=l-1/2.  0:  average.  1:  j=l+1/2
                                                                         !      meaning depends on irel
  integer                           ::  nr                               !  number of points in the radial grid
  real(REAL64)                      ::  a,b                              !  constants used to generate the radial grid
  real(REAL64), allocatable         ::  r(:)                             !  radial grid points   r(i) = a*(exp(b*i)-1), i=1,...,nr
  real(REAL64)                      ::  zion                             !  ionic charge
  integer, allocatable              ::  lo(:,:)                          !  angular momentum of orbital
  real(REAL64), allocatable         ::  vionic(:,:,:)                    !  r*pseudopotential. -1:  j=l-1/2.  0:  average.  1:  j=l+1/2
  real(REAL64), allocatable         ::  cdc(:)                           !  4*pi*r**2 charge density of core
  real(REAL64), allocatable         ::  cdv(:)                           !  4*pi*r**2 charge density of valence.  kb_conv is not spin polarized...
  real(REAL64), allocatable         ::  tauc(:)                          !  core kinetic energy density (4*pi*r^2 total or partial)

! variables for KB-pseudopotential

  integer                           ::  nqnl                             !  number of points for the Fourier grid of non-local potential
  real(REAL64), allocatable         ::  drdi(:)                          !  d r(i) / d i
  real(REAL64), allocatable         ::  d2rodr(:)                        !  (d^2 r / d i^2) / (d r / d i)

  integer                           ::  ifcore                           !  derived from nicore
  real(REAL64)                      ::  totvel                           !  total number of valence electrons
  real(REAL64), allocatable         ::  vscreen(:)                       !  screening potential
  real(REAL64), allocatable         ::  vlocal(:)                        !  r*local pseudopotential
  integer, allocatable              ::  inorm(:,:,:)                     !  sign of denominator of KB operator (l,2j-2l,k)
  real(REAL64), allocatable         ::  vkbproj(:,:,:,:)                 !  kb-projector(r(i),l,2j-2l,k)

! variables for wavefunctions

  real(REAL64), allocatable         ::  ev(:,:)                          !  eigenvalues (l,2j-2l).
  real(REAL64), allocatable         ::  rpsi(:,:,:)                      !  wavefunctions (r(i),l,2j-2l).
  real(REAL64), allocatable         ::  ev2(:,:)                         !  second eigenvalues of channels with two orbitals (l,2j-2l).
  real(REAL64), allocatable         ::  rpsi2(:,:,:)                     !  second wavefunctions of channels with two orbitals (r(i),l,2j-2l).
  integer, allocatable              ::  nwfout(:)                        !  number of pseudo-wave-functions of l in the UPF and psml files

  integer, allocatable              ::  nref(:,:)                        !  number of reference energies in psd.pot for channel (l,2j-2l), 0 if none
  real(REAL64), allocatable         ::  evref(:,:,:)                     !  reference energies in psd.pot (l,2j-2l,k)
  logical, allocatable              ::  lfix(:,:,:)                      !  the reference energy in psd.pot is fixed (not an eigenvalue)
  integer, allocatable              ::  nqref(:,:,:)                     !  principal quantum numbers of the reference orbitals in psd.pot (l,2j-2l,k)
  real(REAL64), allocatable         ::  zoref(:,:,:)                     !  occupations of the reference orbitals in psd.pot (l,2j-2l,k)

  integer, allocatable              ::  nkb(:,:)                         !  number of projectors of channel (l,2j-2l)
  real(REAL64), allocatable         ::  ev_ref(:,:,:)                    !  reference energies of the projectors (l,2j-2l,k)
  real(REAL64), allocatable         ::  rpsi_ref(:,:,:,:)                !  reference wavefunctions of the projectors (r(i),l,2j-2l,k)

  real(REAL64), allocatable         ::  zo(:)                            !  orbital occupation (negative if abesent)
  real(REAL64), allocatable         ::  rc(:)                            !  core radius

  integer, allocatable              ::  norbas(:)                        !  number of basis functions

  real(REAL64), allocatable         ::  rpsi_b(:,:,:)                    !  basis wavefunctions (r(i),n).

  integer, allocatable              ::  lo_b(:,:)                        !  angular momentum of basis function
  character(len=3), allocatable     ::  kind_bas(:,:)                    !  psi, phi or pol
  integer, allocatable              ::  nodes_bas(:,:)                   !  number of nodes of basis function
  real(REAL64), allocatable         ::  rc_bas(:,:)                      !  cutoff radius of basis function
  real(REAL64), allocatable         ::  ev_bas(:,:)                      !  energy of basis function (Ry)

! variables for Fourier transform of wavefunctions and potentials

  real(REAL64), allocatable         ::  basft(:,:,:)                     !  Fourier (Bessel) transform of the radial wavefunction
  real(REAL64), allocatable         ::  vlocft(:)                        !  Fourier transform of local pseudopotential
  real(REAL64)                      ::  vql0                             !  zero frequency of the integral without the Coulomb part
  real(REAL64), allocatable         ::  vkbprft(:,:,:,:)                 !  Fourier transform of kb-projector
  real(REAL64), allocatable         ::  cdcft(:)                         !  Fourier transform of 4*pi*r**2 charge density of core
  real(REAL64), allocatable         ::  cdvft(:)                         !  Fourier transform of 4*pi*r**2 charge density of valence.  kb_conv is not spin polarized...
  real(REAL64), allocatable         ::  taucft(:)                        !  Fourier transform of 4*pi*r**2 kinetic energy density of core.

  real(REAL64), allocatable         ::  ektot(:)                         !  Cumulative kineti energy of wave-functions in Fourier space

  real(REAL64), allocatable         ::  errtau(:)                        !  truncation error of the partial core kinetic energy density (Ry)
  real(REAL64)                      ::  omega                            !  volume of the sphere with 90% of the valence charge (bohr^3)
  real(REAL64)                      ::  qtau                             !  wave-vector where errtau = TOLTAU
  integer                           ::  iecut(3)                         !  suggested cutoffs (Ha): bands, pressure, partial core tau

! other local variables

  real(REAL64)                      ::  rtry
  real(REAL64)                      ::  qb, qa

  character(len=5)                  ::  scorr

  integer                           ::  mxdbas                           !  dimension for the number of atomic functions

! constants

  real(REAL64), parameter           ::  ZERO = 0.0_REAL64, ONE = 1.0_REAL64
  real(REAL64), parameter           ::  SMALL = 1.0E-6_REAL64
  real(REAL64), parameter           ::  TOLTAU = 0.03_REAL64             !  tolerance for the truncation error of tau_c (Ry), provisional

! counters

  integer                           ::  i, j, l, nb



  write(6,*)
  write(6,*) '  Constructing KB operator and basis functions'
  write(6,*)

  call zedate(dated)
  call atom_version(version)

  write(iowrite,*)
  write(iowrite,*)
  write(iowrite,'("   Kleinman-Bylander pseudopotential conversion")')
  write(iowrite,'("   and Bessel/Fourier transform program. Version  ",a5)') version
  write(iowrite,*)
  write(iowrite,'("   Run on ",a10)') dated
  write(iowrite,*)

  call atom_kb_psd_in_real_size(ioreal, filereal, lmax_pot, nrmax)

  write(iowrite,'("   Size of arrays:   lmax = ",i5,"    mxdnr = ",i8)')  &
               lmax_pot, mxdnr

! check dimensions and allocate the arrays (paranoid check)

  if(nrmax < 1 .or. lmax_pot < 0) then
    write(6,*)
    write(6,'("   NEGATIVE DIMENSIONS,  mxdnr = ",i7,"  LMAX = ",i7)')   &
                 mxdnr, lmax_pot
    write(6,*)

    STOP

  endif

  if(lmax_pot > mxdl) then
    write(6,*)
    write(6,'("   lmax = ",i7," is greater than mxdl = ",i7)')           &
                 lmax_pot, mxdl
    write(6,*)

    STOP

  endif

  if(nrmax > mxdnr) then
    write(6,*)
    write(6,'("   nrmax = ",i7," is greater than mxdnr = ",i7)')         &
                 nrmax, mxdnr
    write(6,*)

    STOP

  endif

  allocate(r(mxdnr))
  allocate(lo(mxdl+1,-1:1))
  allocate(vionic(mxdnr,0:mxdl,-1:1))
  allocate(cdc(mxdnr),cdv(mxdnr))
  allocate(tauc(mxdnr))

  allocate(zo(0:mxdl))
  allocate(rc(0:mxdl))

  allocate(ev(0:mxdl,-1:1))
  allocate(rpsi(mxdnr,0:mxdl,-1:1))
  allocate(ev2(0:mxdl,-1:1))
  allocate(rpsi2(mxdnr,0:mxdl,-1:1))
  allocate(nwfout(0:mxdl))

  allocate(nref(0:mxdl,-1:1))
  allocate(evref(0:mxdl,-1:1,2))
  allocate(lfix(0:mxdl,-1:1,2))
  allocate(nqref(0:mxdl,-1:1,2))
  allocate(zoref(0:mxdl,-1:1,2))

  r = ZERO
  lo = 0
  vionic = ZERO
  rpsi = ZERO
  cdc = ZERO
  cdv = ZERO

! reads the pseudopotential data file


  call atom_kb_psd_in_real(ioreal, filereal,                             &
         nameat, icorr, irel, nicore, irdate, irvers, irayps, psdtitle,  &
         npot, nr, a, b, r, zion, lo, vionic, cdc, cdv, tauc,            &
         zo, rc, rpsi(:,:,0),                                            &
         nref, evref, lfix, nqref, zoref,                                &
         lmax_pot, mxdnr, mxdl)

! the label of the title is NONE if the local potential is not the tested one

  call atom_kb_tested_match(iowrite, nameat, llocal, psdtitle)

  write(iowrite,*)
  write(iowrite,'("   The semi-local pseudopotential for ",a2,           &
       &  " was created on ",a10)') nameat, irdate
  write(iowrite,'("   with atomic program version ",a10)') irvers
  write(iowrite,'("   Pseudopotential type: ",4a10)') (irayps(i),i=1,4)
  write(iowrite,*)
  write(iowrite,'("   Pseudo parameters: ")')
  write(iowrite,'(3x,20a10)') (psdtitle(i),i=1,20)
  write(iowrite,*)


  nqmax = nql

  nqnl = nql

  write(iowrite,*)
  write(iowrite,'("   The Fourier grid will range from q = 0.0000 to",  &
       &  f10.4, "  with steps of ",f10.4)') nql*delql, delql

! some setup

  write(irayps(4),'("kb-loc=",i2,1X)') llocal

  if (nicore == 'nc  ') then
    ifcore = 0
  elseif(nicore == 'pcec' .or. nicore == 'fcec') then
    ifcore = 1
  else
    ifcore = 2
  endif

  allocate(drdi(mxdnr))
  allocate(d2rodr(mxdnr))

! paranoid check

  do i = 1,nr
    rtry = a*(exp(b*(i-1))-ONE)

    if(abs(rtry - r(i)) > SMALL) then
      write(iowrite,'("   INCOMPATIBLE  a, b r(i) ")')

      STOP

    endif

    drdi(i) = (r(i)+a)*b
    d2rodr(i) = b
  enddo

  allocate(vscreen(mxdnr))

  call atom_kb_screen(nr, r, drdi, cdv, cdc, icorr, ifcore, totvel, vscreen,   &
         iowrite, mxdnr)

  write(iowrite,*)
  write(iowrite,'("   Total valence electrons = ",f14.6)') totvel

  if(abs(totvel - zion) > SMALL) then
    write(iowrite,*)
    write(iowrite,'("   Ionic charge:",f14.6)') zion - totvel
  endif

! make ev zero for scattering basis functions

  do i = -1,1
  do l = 1,mxdl
    ev(l,i) = ZERO
  enddo
  enddo


  call atom_kb_wvfct(npot, lo, irel, nr, r, drdi, d2rodr,                &
         vionic, vscreen, nref, ev, rpsi, ev2, rpsi2,                    &
         iowrite, mxdl, mxdnr)

! second orbital of a channel with two orbitals in the files if occupied or bound

  do l = 0,mxdl
    nwfout(l) = 1
    if(nref(l,0) == 2) then
      if(zoref(l,0,2) > SMALL .or. ev2(l,0) < -SMALL) nwfout(l) = 2
    endif
  enddo

  allocate(nkb(0:mxdl,-1:1))
  allocate(ev_ref(0:mxdl,-1:1,2))
  allocate(rpsi_ref(mxdnr,0:mxdl,-1:1,2))

  call atom_kb_reference(npot, lo, irel, nr, r, drdi, d2rodr,            &
         vionic, vscreen, ev, rpsi, ev2, rpsi2, nref, evref, lfix,       &
         nkb, ev_ref, rpsi_ref,                                          &
         iowrite, mxdl, mxdnr)

  write(iowrite,'(/,"   Orbital energies",//,5x,"n",5x,"l",13x,"e",/)')
  do i=1,npot(0)
    write(iowrite,'(i6,i6,4x,f14.6)') lo(i,0)+1,lo(i,0),ev(lo(i,0),0)
    if(nref(lo(i,0),0) == 2) then
      write(iowrite,'(i6,i6,4x,f14.6)') lo(i,0)+2,lo(i,0),ev2(lo(i,0),0)
    endif
  enddo

  if(irel == 'rel') then
    write(iowrite,'(/,5x,"n",5x,"l",5x,"j",15x,"e",/)')
    do i=1,npot(1)
      write(iowrite,'(i6,i6,i6,"/2",4x,f14.6)')                          &
               lo(i,1)+1,lo(i,1),2*lo(i,1)+1,ev(lo(i,1),1)
      if(nref(lo(i,1),1) == 2) then
        write(iowrite,'(i6,i6,i6,"/2",4x,f14.6)')                        &
               lo(i,1)+2,lo(i,1),2*lo(i,1)+1,ev2(lo(i,1),1)
      endif
    enddo
    do i=1,npot(-1)
      write(iowrite,'(i6,i6,i6,"/2",4x,f14.6)')                          &
               lo(i,-1)+1,lo(i,-1),2*lo(i,-1)-1,ev(lo(i,-1),-1)
      if(nref(lo(i,-1),-1) == 2) then
        write(iowrite,'(i6,i6,i6,"/2",4x,f14.6)')                        &
               lo(i,-1)+2,lo(i,-1),2*lo(i,-1)-1,ev2(lo(i,-1),-1)
      endif
    enddo

  endif

  allocate(ektot(0:nqmax))


  write(iowrite,*)
  write(iowrite,'("  Calculating Bessel transforms may take a few seconds ")')
  write(iowrite,*)
  write(iowrite,*) '  Suggested range of kinetic energy cutoff'
  write(iowrite,*) '  for plane-wave calculations:'
  write(iowrite,*)

  call atom_kb_kinetic(npot, lo, zo, irel, nr, r, drdi,                  &
     nqbas, delqbas, rpsi, ektot,                                        &
     mxdl, mxdnr, nqmax)

  qa = nqbas*delqbas
  qb =  nqbas*delqbas
  do j = nqbas,0,-1
    if(abs(ektot(nqbas)-ektot(j)) < 0.0004) qa = j*delqbas
    qb = j*delqbas
    if(abs(ektot(nqbas)-ektot(j)) > 0.005) exit
  enddo

  iecut(1) = nint(qb*qb/2)
  iecut(2) = nint(qa*qa/2)

  write(iowrite,*) '  lower  cutoff (bands)   ',iecut(1),' Ha'
  write(iowrite,*) '  higher cutoff (pressure)',iecut(2),' Ha'
  write(iowrite,*)

! cutoff for the partial core kinetic energy density (meta-GGA), E = q^2/2 Ha

  allocate(taucft(0:nqmax))
  allocate(errtau(0:nqmax))

  call atom_kb_tauc_cutoff(nr, r, drdi, cdv, tauc,                       &
         nql, delql, TOLTAU, taucft, omega, errtau, qtau,                &
         mxdnr, nqmax)

  iecut(3) = nint(qtau*qtau/2)

  write(iowrite,*) '  partial core tau cutoff ',iecut(3),' Ha'
  if(errtau(0) == ZERO) then
    write(iowrite,'("   (no core kinetic energy density)")')
  else
    write(iowrite,'("   (error of tau_c",es8.1," Ry in",f7.1," bohr^3)")')  &
               TOLTAU, omega
    if(qtau > nql*delql) then
      write(iowrite,'("   (extrapolated beyond the Fourier grid, q >",f6.1,")")')  &
               nql*delql
    endif
  endif
  write(iowrite,*)

  allocate(vlocal(mxdnr))

  call atom_kb_choose_local(npot, lo, llocal, nr, r, vionic, vlocal,     &
      mxdl, mxdnr)


  allocate(inorm(0:mxdl,-1:1,2))
  allocate(vkbproj(mxdnr,0:mxdl,-1:1,2))
  vkbproj = ZERO


  call atom_kb_projector(npot, lo, nr, r, drdi, irel, llocal,            &
      vlocal, vionic, nkb, rpsi_ref, inorm, vkbproj,                     &
      iowrite, mxdl, mxdnr)


!   Find the 1st and 2nd eigenvalues for all angular
!   momentum using just the local potential.  Print
!   out results, this is used to find if any ghost
!   states exist for the potential.  See (preprint)paper
!   of Gonze, Kackell, and Scheffler, Phy. Rev. B.


  call atom_kb_ghost_test(npot, lo, llocal, irel, nr, r, drdi, d2rodr,   &
     vscreen, vlocal, vionic, ev_ref(:,:,1), nkb, inorm, vkbproj, irayps, &
     iowrite, mxdl, mxdnr)

! writes a file with the results in real space

  call atom_kb_psd_out_real(iopsdkb, filepsdkb,                          &
      nameat, icorr, irel, nicore, irdate, irvers, irayps, psdtitle,     &
      npot, lo, nr, a, b, r, zion,                                       &
      vlocal, nkb, inorm, vkbproj,                                       &
      cdc, cdv,                                                          &
      mxdl, mxdnr)

! finds the number of basis functions

  allocate(norbas(mxdset))

  mxdbas = 0
  do nb = 1, n_bsets
    norbas(nb) = 0
    do l = 0,lmax_bas(nb)
      norbas(nb) = norbas(nb) + n_bas(l,nb)
    enddo
    if(mxdbas < norbas(nb)) mxdbas = norbas(nb)
  enddo

! finds the confined wavefunctions

  allocate(rpsi_b(mxdnr,mxdbas,mxdset))
  allocate(lo_b(mxdbas,mxdset))
  allocate(kind_bas(mxdbas,mxdset), nodes_bas(mxdbas,mxdset))
  allocate(rc_bas(mxdbas,mxdset), ev_bas(mxdbas,mxdset))

  call atom_kb_orbitals(nr, r, drdi, d2rodr, vionic, vscreen, ev,        &
         npot, lo,                                                       &
         n_bsets, lmax_bas, n_bas, r_bas, nz_bas,                        &
         rpsi_b, lo_b, kind_bas, nodes_bas, rc_bas, ev_bas,              &
         iowrite,                                                        &
         mxdnr, mxdl, mxdbas, mxdset)

! calculates the Fourier transforms


  write(iowrite,*)
  write(iowrite,'("  Calculating Bessel transforms may take a few seconds ")')
  write(iowrite,*)


  allocate(vlocft(0:nqmax))
  allocate(vkbprft(0:nqmax,0:mxdl,-1:1,2))
  allocate(cdcft(0:nqmax))
  allocate(cdvft(0:nqmax))
  allocate(basft(0:nqbas,mxdbas,mxdset))


  call atom_kb_pot_four(npot, lo, irel, nicore, nr, r, drdi, zion,       &
         nql, nqnl, delql, nqbas, delqbas, vlocal, inorm, vkbproj,       &
         cdc, cdv,                                                       &
         vlocft, vql0, vkbprft, cdcft, cdvft, basft,                     &
         n_bsets, norbas, lo_b, rpsi_b,                                  &
         mxdl, mxdnr, nqmax, nqbas, mxdbas, mxdset)


! pseudo file names

  if(icorr == 'pw' .or. icorr == 'ca' .or. icorr == 'PW' .or. icorr == 'CA') then
    scorr = '_LDA_'
  elseif(icorr == 'pb' .or. icorr == 'PB') then
    scorr = '_GGA_'
  else
    scorr = '_UNK_'
  endif

  if(nameat(1:1) == ' ') then
    filekb = nameat(2:2)//sfilekb
    fileupf = nameat(2:2)//scorr//sfileupf
    filepsp8 = nameat(2:2)//sfilepsp8
    filepsml = nameat(2:2)//'.psml'
  elseif(nameat(2:2) == ' ') then
    filekb = nameat(1:1)//sfilekb
    fileupf = nameat(1:1)//scorr//sfileupf
    filepsp8 = nameat(1:1)//sfilepsp8
    filepsml = nameat(1:1)//'.psml'
  else
    filekb = nameat//sfilekb
    fileupf = nameat//scorr//sfileupf
    filepsp8 = nameat//sfilepsp8
    filepsml = nameat//'.psml'
  endif

  call atom_kb_psd_out_four(iokb, filekb,                                &
         nameat, icorr, irel, nicore, irdate, irvers, irayps, psdtitle,  &
         iecut,                                                          &
         nql, nqnl, delql, nqbas, delqbas, zion, vql0,                   &
         npot, lo, ev, nkb, ev_ref, inorm, vkbprft,                      &
         vlocft, cdcft, cdvft, taucft,                                   &
         n_bsets, norbas, lo_b, basft,                                   &
         mxdl, nqmax, nqbas, mxdbas, mxdset)

  call atom_kb_psd_out_upf(ioupf, fileupf,                               &
         nameat, icorr, irel, nicore, irdate, irvers, irayps, psdtitle,  &
         nr, r,  zion, vlocal, cdc, cdv,                                 &
         llocal, lmax_pot, nkb, vkbproj, inorm, lmax_pot, rpsi,          &
         nwfout, nqref, zoref, rpsi2,                                    &
         mxdl, mxdnr)

  call atom_kb_psd_out_psp8(ioupf, filepsp8,                             &
         nameat, icorr, irel, nicore, irvers, psdtitle,                  &
         nr, r,  zion, vlocal, cdc, cdv,                                 &
         llocal, lmax_pot, nkb, vkbproj, inorm, lmax_pot, rpsi,          &
         mxdl, mxdnr)

  call atom_kb_psd_out_psml(ioupf, filepsml,                             &
         nameat, icorr, irel, nicore, irdate, irvers, irayps, psdtitle,  &
         nr, r, drdi, zion, npot, lo, vionic, rc,                        &
         vlocal, llocal, nkb, vkbproj, inorm, ev, rpsi, zo, cdc, cdv,    &
         nwfout, nqref, zoref, ev2, rpsi2,                               &
         mxdl, mxdnr)

  call atom_kb_plot(ioplot, fileplot, irel, nr, r, vlocal,               &
      rpsi(:,:,0), rpsi_b, nqbas, delqbas, ektot,                        &
      npot, lo, n_bsets, norbas, lo_b,                                   &
      kind_bas, nodes_bas, rc_bas, ev_bas,                               &
      inorm(:,:,1), vkbproj(:,:,:,1), nqnl, delql, vkbprft(:,:,:,1),     &
      nql, taucft, omega, errtau,                                        &
      mxdnr, nqmax, mxdl, mxdbas, mxdset)


  deallocate(r)
  deallocate(lo)
  deallocate(vionic)
  deallocate(cdc,cdv)

  deallocate(zo)
  deallocate(rc)

  deallocate(ev)
  deallocate(rpsi)
  deallocate(ev2, rpsi2, nwfout)

  deallocate(nref, evref, lfix, nqref, zoref)
  deallocate(nkb, ev_ref, rpsi_ref)

  deallocate(drdi)
  deallocate(d2rodr)

  deallocate(vscreen)

  deallocate(ektot)

  deallocate(vlocal)

  deallocate(inorm)
  deallocate(vkbproj)

  deallocate(rpsi_b)
  deallocate(lo_b)
  deallocate(kind_bas, nodes_bas, rc_bas, ev_bas)

  deallocate(vlocft)
  deallocate(vkbprft)
  deallocate(cdcft)
  deallocate(cdvft)
  deallocate(taucft)
  deallocate(errtau)
  deallocate(basft)

  return

end subroutine atom_kb_sub

