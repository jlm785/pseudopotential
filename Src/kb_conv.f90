!>  Constructs the Kleinman-Bylander format pseudopotential
!>
!>  \author       Jose Luis Martins
!>  \version      6.2.1
!>  \date         June 2021. 28 December 2026.
!>  \copyright    GNU Public License v2


program kb_conv

! Written June 2021. JLM
! name of input file, 26 January 2026. JLM
! up to quadruple zeta basis, 24 October 2026. JLM+claude
! tbasis, lmax_bas allocated with mxdset, 24 October 2026. JLM+claude
! tapes >= 10 consistent with the other programs. 7 November 2026. claude+JLM
! llocal of tested pseudopotentials. 12 November 2026. JLM+claude
! default types of basis in atom_kb_basis_type (TZP for H). 28 December 2026. claude

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)


  integer                           ::  iowrite                          !  default output tape

  integer                           ::  ioreal                           !  default tape for pseudopotential in real space (parsec) format
  character(len=7)                  ::  filereal                         !  name of default tape for reading pseudopotential in real space (parsec) format

  integer                           ::  iokb                             !  default tape for pseudopotential in KB format
  character(len=12)                 ::  sfilekb                          !  suffix for default tape for writing pseudopotential in KB format

  integer                           ::  ioupf                            !  default tape for pseudopotential in UPF format
  character(len=6)                  ::  sfileupf                         !  suffix for default tape for writing pseudopotential in UPF format
  character(len=5)                  ::  sfilepsp8                        !  suffix for default tape for writing pseudopotential in psp8 abinit format

  integer                           ::  iopsdkb                          !  default tape for KB pseudopotential in real space
  character(len=15)                 ::  filepsdkb                        !  name of default tape for writeing KB pseudopotential in real space

  integer                           ::  ioplotkb                         !  tape for later plotting
  character(len=15)                 ::  fileplotkb                       !  name of file with plot information

  integer                           ::  llocal                           !  angular momentum for local potential (negative: maximum of l-dependent)
  integer                           ::  nql                              !  number of points for the Fourier grid of local potential and densities
  real(REAL64)                      ::  delql                            !  spacing of points in Fourier grid

  logical                           ::  lint                             !  interactive run

  integer                           ::  lmax_pot                         !  maximum angular momentum in potential

  integer                           ::  mxdl                             !  dimension for angular momentum
  integer                           ::  mxdnr                            !  dimension for radial grid
  integer                           ::  mxdset                           !  dimension for number of atomic basis sets
  character(len=2)                  ::  nameat                           !  chemical symbol of the element

  integer                           ::  n_bsets                          !  number of atomic basis sets

  integer, allocatable              ::  lmax_bas(:)                      !  maximum angular momentum in basis
  character(len=3), allocatable     ::  tbasis(:)                        !  type of basis

  integer, allocatable              ::  n_bas(:,:)                       !  basis functions for angular momentum l
  real(REAL64), allocatable         ::  r_bas(:,:,:)                     !  cutoff for the basis (up to quadruple zeta), 0: energy derivative of previous
  integer, allocatable              ::  nz_bas(:,:,:)                    !  number of non-trivial zeroes in basis function
  real(REAL64), allocatable         ::  r_siesta(:)                      !  cutoff using the SIESTA recipe
  real(REAL64), allocatable         ::  r_99(:)                          !  radius with 99% of charge

  lint = .TRUE.
!  lint = .FALSE.

  iowrite = 6

  ioreal = 14
  filereal = 'psd.pot'

  iokb = 18
  sfilekb = '_POTKB_F.DAT'

  ioupf = 19
  sfileupf = 'TM.UPF'
  sfilepsp8 = '.psp8'

  iopsdkb = 16
  filepsdkb = 'pseudokb.dat   '

  ioplotkb = 17
  fileplotkb = 'plot_kb.dat    '

  llocal = -1
  nql = 4000
  delql = 0.01_REAL64

! default basis sets, the blank types are chosen in atom_kb_basis_type

  n_bsets = 2
  mxdset = n_bsets + 2

  allocate(tbasis(mxdset))
  allocate(lmax_bas(mxdset))

  tbasis(:) = '   '
  lmax_bas(:) = 0


  call atom_kb_psd_in_real_size(ioreal, filereal, lmax_pot, mxdnr)

! give enough headroom for larger basis sets, increase if needed

  mxdl = lmax_pot + 2

  allocate(n_bas(0:mxdl,mxdset))
  allocate(r_bas(4,0:mxdl,mxdset))
  allocate(nz_bas(4,0:mxdl,mxdset))
  allocate(r_siesta(0:mxdl))
  allocate(r_99(0:mxdl))

  call atom_kb_basis_cutoff(n_bsets, tbasis, lmax_pot, nameat,           &
      lmax_bas, n_bas, r_bas, nz_bas, r_siesta, r_99,                    &
      iowrite, ioreal, filereal,                                         &
      mxdl, mxdset, mxdnr)

! llocal of the tested pseudopotential or from table

  call atom_kb_llocal_default(nameat, llocal, iowrite, ioreal, filereal)

  if(llocal > lmax_pot) llocal = lmax_pot

  if(lint) then

    call atom_kb_setup_pseudo(llocal, lmax_pot, nql, delql)

    call atom_kb_setup_basis(n_bsets, tbasis,                            &
        lmax_bas, n_bas, r_bas, nz_bas, r_siesta, r_99,                  &
        mxdl, mxdset)

  endif

  call atom_kb_sub(llocal, nql, delql, nql, delql,                       &
      n_bsets, lmax_bas, n_bas, r_bas, nz_bas,                           &
      iowrite, ioreal, filereal, iokb, sfilekb,                          &
      ioupf, sfileupf, sfilepsp8,                                        &
      iopsdkb, filepsdkb, ioplotkb, fileplotkb,                          &
      mxdnr, mxdl, mxdset)

  deallocate(n_bas, r_bas, nz_bas)
  deallocate(r_siesta, r_99)
  deallocate(tbasis)
  deallocate(lmax_bas)

  stop

end program kb_conv


