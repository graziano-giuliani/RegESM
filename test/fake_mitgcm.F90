!-----------------------------------------------------------------------
!
!     This file is part of ITU RegESM.
!
!     ITU RegESM is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!-----------------------------------------------------------------------
!
!     Test of the data exchange (make check): stand-in for MITgcm, with
!     the names used by mod_esmf_ocn_mit.F90. It runs on 4 processors.
!
module mod_mit_gcm
  implicit none
  public
  integer, parameter :: sNx = 16, sNy = 11, OLx = 2, OLy = 2
  integer, parameter :: nSx = 1, nSy = 1, nPx = 2, nPy = 2, nr = 2
  integer, parameter :: Nx = sNx*nSx*nPx, Ny = sNy*nSy*nPy
  integer :: myXGlobalLo, myYGlobalLo
  character(len=9) :: TheCalendar = 'gregorian'
  integer :: startdate_1 = 19790801, startdate_2 = 0
  real*8 :: starttime = 0.0d0, deltaT = 3600.0d0

  integer, parameter :: HAS_ESMF_USTRESS = 1, HAS_ESMF_VSTRESS = 2
  integer, parameter :: HAS_ESMF_HFLUX = 3, HAS_ESMF_SFLUX = 4
  integer, parameter :: HAS_ESMF_SWFLUX = 5, HAS_ESMF_UWIND = 6
  integer, parameter :: HAS_ESMF_VWIND = 7, HAS_ESMF_WSPEED = 8
  integer, parameter :: HAS_ESMF_ATEMP = 9, HAS_ESMF_AQH = 10
  integer, parameter :: HAS_ESMF_LWFLUX = 11, HAS_ESMF_EVAP = 12
  integer, parameter :: HAS_ESMF_PRECIP = 13, HAS_ESMF_SNOWPRECIP = 14
  integer, parameter :: HAS_ESMF_SWDOWN = 15, HAS_ESMF_LWDOWN = 16
  integer, parameter :: HAS_ESMF_APRESSURE = 17, HAS_ESMF_RUNOFF = 18
  integer, parameter :: HAS_ESMF_LHFX = 19, HAS_ESMF_SHFX = 20
  logical :: what_is_in_ESMF(20) = .false.

  real*8, dimension(1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy) :: xC, yC,    &
    xG, yG, rA, R_low, etan, sflux, hflux
  real*8, dimension(1-OLx:sNx+OLx,1-OLy:sNy+OLy,nr,nSx,nSy) :: maskC,  &
    maskW, maskS, theta, salt, uvel, vvel
  real*8, dimension(1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy) ::            &
    ustress_ESMF, vstress_ESMF, hl_ESMF, hs_ESMF, hflux_ESMF,          &
    sflux_ESMF, swflux_ESMF, uwind_ESMF, vwind_ESMF, wspeed_ESMF,      &
    atemp_ESMF, aqh_ESMF, lwflux_ESMF, evap_ESMF, precip_ESMF,         &
    snowprecip_ESMF, swdown_ESMF, lwdown_ESMF, apressure_ESMF,         &
    runoff_ESMF
end module mod_mit_gcm

module fake_ocean
  use mpi
  use check_fields
  use mod_mit_gcm
  implicit none
  public
  ! Without data in the first hour, then one exchange per hour in two days
  integer, parameter :: nexch = 47
  character(len=4), parameter :: vars(9) = [ 'psfc', 'taux', 'tauy',   &
    'evap', 'prec', 'lhfx', 'shfx', 'swrd', 'lwrd' ]
  ! From the units of the atmosphere to those of MITgcm: water in m/s, and
  ! latent, sensible and shortwave fluxes positive upward (exfield.tbl)
  real*8, parameter :: fac(9) = [ 1.0d0, 1.0d0, 1.0d0, 1.0d-3, 1.0d-3, &
    -1.0d0, -1.0d0, -1.0d0, 1.0d0 ]
  integer :: ocomm, hour
  type(check) :: c(21)

  contains

  subroutine set_sst()
    theta = 0.0d0
    where ( maskC(:,:,1,1,1) > 0.5d0 )
      theta(:,:,1,1,1) = sst_field(xC(:,:,1,1), yC(:,:,1,1), hour)
    end where
  end subroutine set_sst

  subroutine test_field(k, val)
    integer, intent(in) :: k
    real*8, intent(in) :: val(1-OLx:sNx+OLx,1-OLy:sNy+OLy)
    real*8 :: ref(1-OLx:sNx+OLx,1-OLy:sNy+OLy), scal, off
    logical :: sea(1-OLx:sNx+OLx,1-OLy:sNy+OLy)
    logical :: halo(1-OLx:sNx+OLx,1-OLy:sNy+OLy)
    ref = atm_field(vars(k), xC(:,:,1,1), yC(:,:,1,1), hour)*fac(k)
    ! Pressure: the error is on the part which changes
    off = 0.0d0
    if ( vars(k) == 'psfc' ) off = 101000.0d0
    scal = abs(atm_field(vars(k), 15.0d0, 40.0d0, hour)*fac(k)-off)
    sea = maskC(:,:,1,1,1) > 0.5d0
    halo = sea
    halo(1:sNx,1:sNy) = .false.
    sea = sea .and. .not. halo
    call add_error(c(k), val, ref, sea, scal, ocomm)
    call add_error(c(9+k), val, ref, halo, scal, ocomm)
  end subroutine test_field

  ! Each river must bring its discharge to the sea close to its mouth
  subroutine test_rivers()
    real*8 :: loc(nriv+2), glob(nriv+2), v(nriv,1), r(nriv,1), q
    integer :: i, j, k, ierr
    loc = 0.0d0
    do j = 1, sNy
      do i = 1, sNx
        q = runoff_ESMF(i,j,1,1)*rA(i,j,1,1)
        loc(nriv+1) = loc(nriv+1)+q
        if ( maskC(i,j,1,1,1) < 0.5d0 ) loc(nriv+2) = loc(nriv+2)+abs(q)
        do k = 1, nriv
          if ( abs(xC(i,j,1,1)-rivlon(k)) < 1.0d0 .and.                &
               abs(yC(i,j,1,1)-coast(rivlon(k))) < 1.0d0 ) then
            loc(k) = loc(k)+q
          end if
        end do
      end do
    end do
    call mpi_allreduce(loc, glob, nriv+2, mpi_double_precision,        &
                       mpi_sum, ocomm, ierr)
    v(:,1) = glob(1:nriv)
    do k = 1, nriv
      r(k,1) = river_dis(k, hour/24)
    end do
    call add_error(c(19), v, r, spread([(.true.,k=1,nriv)],2,1),       &
                   sum(rivdis), ocomm)
    call add_error(c(20), reshape(glob(nriv+1:nriv+1),[1,1]),          &
                   reshape([sum(r)],[1,1]), reshape([.true.],[1,1]),   &
                   sum(rivdis), ocomm)
    call add_error(c(21), reshape(glob(nriv+2:nriv+2),[1,1]),          &
                   reshape([0.0d0],[1,1]), reshape([.true.],[1,1]),    &
                   sum(rivdis), ocomm)
  end subroutine test_rivers

end module fake_ocean

subroutine MIT_INIT(mpic, iloop, myTime, myIter, myThid)
  use fake_ocean
  implicit none
  integer :: mpic, iloop, myIter, myThid
  real*8 :: myTime
  real*8, parameter :: dx = 0.32d0, re = 6371.0d3
  integer :: rank, nproc, ierr, i, j, ig, jg, k
  character(len=4), parameter :: kinds(2) = [ 'sea ', 'halo' ]

  call mpi_comm_dup(mpic, ocomm, ierr)
  call mpi_comm_rank(ocomm, rank, ierr)
  call mpi_comm_size(ocomm, nproc, ierr)
  if ( nproc /= nPx*nPy ) then
    write(*,*) 'The stand-in for the ocean needs ', nPx*nPy, ' processors'
    call mpi_abort(mpi_comm_world, 1, ierr)
  end if
  ! Order of the processors of MITgcm
  myXGlobalLo = 1+(rank/nPy)*sNx
  myYGlobalLo = 1+mod(rank,nPy)*sNy
  maskC = 0.0d0
  do j = 1-OLy, sNy+OLy
    do i = 1-OLx, sNx+OLx
      ig = myXGlobalLo-1+i
      jg = myYGlobalLo-1+j
      xG(i,j,1,1) = 10.0d0+(ig-1)*dx
      yG(i,j,1,1) = 36.5d0+(jg-1)*dx
      xC(i,j,1,1) = xG(i,j,1,1)+0.5d0*dx
      yC(i,j,1,1) = yG(i,j,1,1)+0.5d0*dx
      rA(i,j,1,1) = (re*dx*d2r)**2*cos(yC(i,j,1,1)*d2r)
      if ( ig >= 1 .and. ig <= Nx .and. jg >= 1 .and. jg <= Ny ) then
        if ( is_sea(xC(i,j,1,1), yC(i,j,1,1)) ) maskC(i,j,:,1,1) = 1.0d0
      end if
    end do
  end do
  maskW = maskC
  maskS = maskC
  R_low = -1000.0d0
  etan = 0.0d0
  sflux = 0.0d0
  hflux = 0.0d0
  salt = 38.0d0
  uvel = 0.0d0
  vvel = 0.0d0
  ! What is not received must be found as wrong
  ustress_ESMF = bad
  vstress_ESMF = bad
  hl_ESMF = bad
  hs_ESMF = bad
  swflux_ESMF = bad
  lwflux_ESMF = bad
  evap_ESMF = bad
  precip_ESMF = bad
  apressure_ESMF = bad
  runoff_ESMF = bad
  do i = 1, 2
    do k = 1, 9
      c((i-1)*9+k) = new_check('OCN', vars(k)//' from ATM, '//kinds(i), &
                               nexch, 0.02d0, 0.10d0)
    end do
    ! The stress is uniform: only the rotation of the vector counts
    c((i-1)*9+2:(i-1)*9+3)%rmslim = 1.0d-4
    c((i-1)*9+2:(i-1)*9+3)%maxlim = 1.0d-4
  end do
  c(19) = new_check('OCN', 'rdis from RTM, at each mouth', nexch,       &
                    1.0d-5, 1.0d-5)
  c(20) = new_check('OCN', 'rdis from RTM, total', nexch, 1.0d-5, 1.0d-5)
  c(21) = new_check('OCN', 'rdis from RTM, none on land', nexch,        &
                    1.0d-5, 1.0d-5)
  hour = 0
  call set_sst()
  iloop = 1
  myTime = starttime
  myIter = 0
  myThid = 1
end subroutine MIT_INIT

subroutine MIT_RUN(numIter, iloop, myTime, myIter, myThid)
  use fake_ocean
  implicit none
  integer :: numIter, iloop, myIter, myThid
  real*8 :: myTime
  if ( hour > 0 ) then
    call test_field(1, apressure_ESMF)
    call test_field(2, ustress_ESMF)
    call test_field(3, vstress_ESMF)
    call test_field(4, evap_ESMF)
    call test_field(5, precip_ESMF)
    call test_field(6, hl_ESMF)
    call test_field(7, hs_ESMF)
    call test_field(8, swflux_ESMF)
    call test_field(9, lwflux_ESMF)
    call test_rivers()
  end if
  hour = hour+nint(numIter*deltaT/3600.0d0)
  myIter = myIter+numIter
  iloop = iloop+numIter
  myTime = myTime+numIter*deltaT
  call set_sst()
end subroutine MIT_RUN

subroutine MIT_FINALIZE(myTime, myIter, myThid)
  use fake_ocean
  implicit none
  integer :: myIter, myThid
  real*8 :: myTime
  call report(c, ocomm)
end subroutine MIT_FINALIZE
