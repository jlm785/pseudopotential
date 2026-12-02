!>  constructs the partial core correction. core charge,
!>  first and second derivatives are conserved at the
!>  point icore. interpolation is done with Lagrange formula.
!>  the core function is exp(ac+bc*r**2+cc*r**4)
!>
!>  The keyword pccform chooses the form of the function:
!>    'r2r4'  exp(ac+bc*r**2+cc*r**4), value, first and second derivatives
!>            continuous, Fourier transform decays as q**-5 (default)
!>    'r2r6'  exp(ac+bc*r**2+cc*r**4+dc*r**6), also the third derivative
!>            continuous, Fourier transform decays as q**-6
!>    'r4r6'  exp(ac+cc*r**4+dc*r**6) (bc = 0), flat at the origin, value,
!>            first and second derivatives continuous, decays as q**-5
!>
!>  \author       Manuel Maria Alemany, Jose Luis Martins, claude
!>  \version      6.2.0
!>  \date         January 2000, 5 July 2021, 17 November 2026
!>  \copyright    GNU Public License v2

subroutine atom_psd_pcc_exp(nr, icore, pccform, ac, bc, cc, dc, r, cdc)

! Converted to fortran90. 5 July 2021. JLM
! optional r**6 term, lr6, replaced by the form keyword pccform. 17 November 2026. claude+JLM

  implicit none

  integer, parameter          :: REAL64 = selected_real_kind(12)

! input

  integer, intent(in)               ::  nr                               !<  number of radial points

  real(REAL64), intent(in)          ::  r(nr)                            !<  radial grid

  integer, intent(in)               ::  icore                            !<  partial core correction for r < r(icore)
  character(len=4), intent(in)      ::  pccform                          !<  form of the function: 'r2r4', 'r2r6' or 'r4r6'

! output

  real(REAL64), intent(out)         ::  ac                               !<  constant term of the exponent of the core function
  real(REAL64), intent(out)         ::  bc                               !<  coefficient of r**2 (zero for 'r4r6')
  real(REAL64), intent(out)         ::  cc                               !<  coefficient of r**4
  real(REAL64), intent(out)         ::  dc                               !<  coefficient of r**6 (zero for 'r2r4')

! input and output

  real(REAL64), intent(inout)       ::  cdc(nr)                          !<  core charge density

! local variables

  integer, parameter       ::  nn = 5
  real(REAL64)             ::  dr_k(-nn:nn), ddr_k(-nn:nn)
  real(REAL64)             ::  cdc_sca(-nn:nn)
  integer                  ::  in1, in2
  real(REAL64)             ::  f1, f2
  real(REAL64)             ::  dr, ddr
  real(REAL64)             ::  cdcp,cdcpp,ddcdc
  real(REAL64)             ::  dddr_k(-nn:nn)                            !  weights of the third derivative
  real(REAL64)             ::  p(0:2*nn)                                 !  coefficients of a Lagrange polynomial
  real(REAL64)             ::  denom
  real(REAL64)             ::  dddr, dddcdc, cdcppp
  real(REAL64)             ::  rc, rc2

! constants

  real(REAL64), parameter    ::  ONE = 1.0_REAL64, ZERO = 0.0_REAL64

! counters

  integer     ::  i, in, jn, kn, ln, ip, np


  if ( (icore - nn) < 1 .or. (icore + nn) > nr ) then
    write(6,*)
    write(6,*)
    write(6,*)  ' error in psd_pcc_exp : '
    write(6,*)  ' derivatives at r(icore) not calculated'
    write(6,*)  ' icore, nn, nr = ', icore, nn, nr

    stop

  endif

  do i = -nn,nn
    cdc_sca(i)= log(cdc(i+icore)) - 2*log(r(i+icore))
  enddo

  in1 =-nn
  in2 = nn

  do in = in1,in2
    if (in == 0) then
      dr_k(in) = ZERO
      do jn = in1,in2
        if (jn /= 0) dr_k(in) = dr_k(in) + ONE/(0 - jn)
      enddo
    else
      f1 = ONE
      f2 = ONE
      do jn = in1,in2
        if (jn /= in .and. jn /= 0) f1 = f1 * (0  - jn)
        if (jn /= in)               f2 = f2 * (in - jn)
      enddo
      dr_k(in) = f1 / f2
    endif
  enddo

  dr = ZERO
  do in = in1,in2
    dr = dr + dr_k(in) * r(icore+in)
  enddo

  cdcp = ZERO
  do in  = in1,in2
    cdcp = cdcp + dr_k(in) * cdc_sca(in)
  enddo
  cdcp = cdcp / dr

  do in = in1,in2
    ddr_k(in)= ZERO
    if (in == 0) then
      do jn = in1,in2
        if (jn /= 0) then
          do kn = jn+1,in2
            if (kn /= 0) ddr_k(in) = ddr_k(in) + (2*ONE) / ((0 - jn)*(0 - kn))
          enddo
        endif
      enddo
    else
      f2 = ONE
      do jn = in1,in2
        if (jn /= in) then
          f2 = f2 * (in - jn)
          do kn = jn+1,in2
            if (kn /= in) then
              f1 = 2*ONE
              do ln = in1,in2
                if (ln /= in .and. ln /= jn .and. ln /= kn) f1 = f1 * (0 - ln)
              enddo
              ddr_k(in) = ddr_k(in) + f1
            endif
          enddo
        endif
      enddo
      ddr_k(in) = ddr_k(in) / f2
    endif
  enddo

  ddr   = ZERO
  ddcdc = ZERO
  do in = in1,in2
    ddr   = ddr   + ddr_k(in) * r(icore+in)
    ddcdc = ddcdc + ddr_k(in) * cdc_sca(in)
  enddo

  cdcpp = (ddcdc - ddr * cdcp) / dr**2

  select case (pccform)

  case ('r2r4')

    dc = ZERO

    cc = r(icore) * cdcpp - cdcp
    cc = cc / (8 * r(icore)**3)

    bc = cdcp - 4 * cc * r(icore)**3
    bc = bc / (2 * r(icore))

    ac = cdc_sca(0) - bc*r(icore)**2 - cc*r(icore)**4

  case ('r2r6')

!   weights of the third derivative: 6 times the coefficient of x**3
!   of the Lagrange polynomial prod_{jn/=in} (x-jn)/(in-jn)

    do in = in1,in2
      p = ZERO
      p(0) = ONE
      np = 0
      denom = ONE
      do jn = in1,in2
        if (jn /= in) then
          np = np + 1
          do ip = np,1,-1
            p(ip) = p(ip-1) - jn*p(ip)
          enddo
          p(0) = -jn*p(0)
          denom = denom * (in - jn)
        endif
      enddo
      dddr_k(in) = 6*p(3) / denom
    enddo

    dddr   = ZERO
    dddcdc = ZERO
    do in = in1,in2
      dddr   = dddr   + dddr_k(in) * r(icore+in)
      dddcdc = dddcdc + dddr_k(in) * cdc_sca(in)
    enddo

    cdcppp = (dddcdc - 3*cdcpp*dr*ddr - cdcp*dddr) / dr**3

!   ac + bc*r**2 + cc*r**4 + dc*r**6 and its first three derivatives at r(icore)

    rc = r(icore)
    rc2 = rc*rc

    dc = ( cdcppp/(24*rc) - (cdcpp - cdcp/rc)/(8*rc2) ) / (2*rc2)
    cc = cdcppp/(24*rc) - 5*dc*rc2
    bc = (cdcp/rc - 4*cc*rc2 - 6*dc*rc2*rc2) / 2
    ac = cdc_sca(0) - ((dc*rc2 + cc)*rc2 + bc)*rc2

  case ('r4r6')

!   ac + cc*r**4 + dc*r**6 and its first two derivatives at r(icore)

    rc = r(icore)
    rc2 = rc*rc

    dc = (cdcpp - 3*cdcp/rc) / (12*rc2*rc2)
    cc = (cdcp/rc - 6*dc*rc2*rc2) / (4*rc2)
    bc = ZERO
    ac = cdc_sca(0) - (dc*rc2 + cc)*rc2*rc2

  case default

    write(6,*)
    write(6,*)
    write(6,*)  ' error in psd_pcc_exp : '
    write(6,*)  ' unknown form of the partial core ', pccform
    write(6,*)

    stop

  end select

  if(pccform == 'r2r4') then
    do i = 1,icore
        cdc(i)= r(i)*r(i) *             &
                exp( (cc*r(i)*r(i) + bc) * r(i)*r(i) + ac )
    enddo
  else
    do i = 1,icore
      cdc(i)= r(i)*r(i) *                                                &
              exp( ((dc*r(i)*r(i) + cc)*r(i)*r(i) + bc) * r(i)*r(i) + ac )
    enddo
  endif

  return

end subroutine atom_psd_pcc_exp
