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
!     the names used by mod_esmf_ocn_mit.F90, on a domain of 32 x 22.
!
!     By default one tile of 16 x 11 for each of 4 processors. With the
!     environment variable FAKE_OCN_TILE="sNx sNy" the domain is cut in
!     tiles of that size, the tiles without sea are left out (blank tiles
!     of pkg/exch2) and the others are shared among the processors, in
!     order, as MITgcm does: their number must divide the active tiles.
!     The grid files read by the coupler for the blank tiles (LONC.bin,
!     LATC.bin, LONG.bin, LATG.bin) are written in the run directory.
!
module mod_mit_gcm
  implicit none
  public
  integer, parameter :: Nx = 32, Ny = 22, OLx = 2, OLy = 2, nr = 2
  integer :: sNx = 16, sNy = 11, nSx = 1, nSy = 1
  character(len=9) :: TheCalendar = 'gregorian'
  integer :: startdate_1 = 19790801, startdate_2 = 0
  real*8 :: starttime = 0.0d0, deltaT = 3600.0d0

  ! Tiles, as in ENEA_TILES.h of MITgcm
  integer :: enea_fNx = Nx, enea_fNy = Ny, enea_nTiles
  integer, allocatable :: enea_tBaseX(:), enea_tBaseY(:)
  integer, allocatable :: enea_myTile(:,:)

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

  real*8, allocatable, dimension(:,:,:,:) :: xC, yC, xG, yG, rA,        &
    R_low, etan, sflux, hflux
  real*8, allocatable, dimension(:,:,:,:,:) :: maskC, maskW, maskS,     &
    theta, salt, uvel, vvel
  real*8, allocatable, dimension(:,:,:,:) ::                            &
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
  real*8, parameter :: dx = 0.32d0, re = 6371.0d3
  integer :: ocomm, hour
  type(check) :: c(21)

  contains

  ! Coordinates of the corner and of the centre of the global cell (i,j)
  real*8 function lon_g(i)
    integer, intent(in) :: i
    lon_g = 10.0d0+(i-1)*dx
  end function lon_g
  real*8 function lat_g(j)
    integer, intent(in) :: j
    lat_g = 36.5d0+(j-1)*dx
  end function lat_g

  subroutine set_sst()
    theta = 0.0d0
    where ( maskC(:,:,1,:,:) > 0.5d0 )
      theta(:,:,1,:,:) = sst_field(xC, yC, hour)
    end where
  end subroutine set_sst

  ! One call of add_error for all the tiles of the processor
  subroutine test_field(k, val)
    integer, intent(in) :: k
    real*8, intent(in) :: val(1-OLx:,1-OLy:,:,:)
    real*8, allocatable :: ref(:,:,:,:)
    logical, allocatable :: sea(:,:,:,:), halo(:,:,:,:)
    real*8 :: scal, off
    integer :: n
    n = (sNx+2*OLx)*(sNy+2*OLy)
    allocate(ref, mold=val)
    allocate(sea(1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy))
    allocate(halo(1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy))
    ref = atm_field(vars(k), xC, yC, hour)*fac(k)
    ! Pressure: the error is on the part which changes
    off = 0.0d0
    if ( vars(k) == 'psfc' ) off = 101000.0d0
    scal = abs(atm_field(vars(k), 15.0d0, 40.0d0, hour)*fac(k)-off)
    sea = maskC(:,:,1,:,:) > 0.5d0
    halo = sea
    halo(1:sNx,1:sNy,:,:) = .false.
    sea = sea .and. .not. halo
    call add_error(c(k), reshape(val,[n,nSx*nSy]),                      &
                   reshape(ref,[n,nSx*nSy]), reshape(sea,[n,nSx*nSy]),  &
                   scal, ocomm)
    call add_error(c(9+k), reshape(val,[n,nSx*nSy]),                    &
                   reshape(ref,[n,nSx*nSy]), reshape(halo,[n,nSx*nSy]), &
                   scal, ocomm)
  end subroutine test_field

  ! Each river must bring its discharge to the sea close to its mouth
  subroutine test_rivers()
    real*8 :: loc(nriv+2), glob(nriv+2), v(nriv,1), r(nriv,1), q
    integer :: i, j, k, bi, bj, ierr
    loc = 0.0d0
    do bj = 1, nSy
      do bi = 1, nSx
        do j = 1, sNy
          do i = 1, sNx
            q = runoff_ESMF(i,j,bi,bj)*rA(i,j,bi,bj)
            loc(nriv+1) = loc(nriv+1)+q
            if ( maskC(i,j,1,bi,bj) < 0.5d0 ) then
              loc(nriv+2) = loc(nriv+2)+abs(q)
            end if
            do k = 1, nriv
              if ( abs(xC(i,j,bi,bj)-rivlon(k)) < 1.0d0 .and.          &
                   abs(yC(i,j,bi,bj)-coast(rivlon(k))) < 1.0d0 ) then
                loc(k) = loc(k)+q
              end if
            end do
          end do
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

  ! Tiles: position of all of them and those of this processor
  subroutine set_tiles(rank, nproc)
    integer, intent(in) :: rank, nproc
    character(len=32) :: env
    integer :: ls, ntx, nty, t, i, j, n, nact, ierr
    logical, allocatable :: active(:)
    call get_environment_variable('FAKE_OCN_TILE', env, length=ls)
    if ( ls > 0 ) then
      read(env,*) sNx, sNy
    else
      sNx = 16
      sNy = 11
    end if
    if ( mod(Nx,sNx) /= 0 .or. mod(Ny,sNy) /= 0 ) then
      write(*,*) 'FAKE_OCN_TILE: the tiles must divide ', Nx, Ny
      call mpi_abort(mpi_comm_world, 1, ierr)
    end if
    ntx = Nx/sNx
    nty = Ny/sNy
    enea_nTiles = ntx*nty
    allocate(enea_tBaseX(enea_nTiles), enea_tBaseY(enea_nTiles))
    allocate(active(enea_nTiles))
    do t = 1, enea_nTiles
      enea_tBaseX(t) = mod(t-1,ntx)*sNx
      enea_tBaseY(t) = ((t-1)/ntx)*sNy
      active(t) = .false.
      do j = 1, sNy
        do i = 1, sNx
          if ( is_sea(lon_g(enea_tBaseX(t)+i)+0.5d0*dx,                 &
                      lat_g(enea_tBaseY(t)+j)+0.5d0*dx) ) then
            active(t) = .true.
          end if
        end do
      end do
    end do
    ! Without FAKE_OCN_TILE all the tiles are used, as before
    if ( ls == 0 ) active = .true.
    nact = count(active)
    if ( mod(nact,nproc) /= 0 ) then
      write(*,*) 'FAKE_OCN_TILE: ', nact, ' active tiles for ', nproc,  &
                 ' processors'
      call mpi_abort(mpi_comm_world, 1, ierr)
    end if
    nSx = nact/nproc
    nSy = 1
    allocate(enea_myTile(nSx,nSy))
    n = 0
    do t = 1, enea_nTiles
      if ( .not. active(t) ) cycle
      n = n+1
      if ( (n-1)/nSx == rank ) enea_myTile(mod(n-1,nSx)+1,1) = t
    end do
    if ( rank == 0 ) then
      write(*,'(a,2i4,a,i4,a,i4,a,i3,a)') ' FAKE OCN - tiles ', sNx, sNy, &
        ', ', enea_nTiles, ' tiles, ', enea_nTiles-nact, ' blank, ',    &
        nSx, ' for each processor'
    end if
  end subroutine set_tiles

  ! Grid files of the curvilinear grid, for the blank tiles
  subroutine write_grid_files()
    real*4 :: a(Nx,Ny)
    integer :: i, j, k, u
    character(len=8), parameter :: fname(4) = [ 'LONC.bin', 'LATC.bin', &
                                                'LONG.bin', 'LATG.bin' ]
    do k = 1, 4
      do j = 1, Ny
        do i = 1, Nx
          select case (k)
          case (1)
            a(i,j) = real(lon_g(i)+0.5d0*dx)
          case (2)
            a(i,j) = real(lat_g(j)+0.5d0*dx)
          case (3)
            a(i,j) = real(lon_g(i))
          case (4)
            a(i,j) = real(lat_g(j))
          end select
        end do
      end do
      open(newunit=u, file=fname(k), access='stream', form='unformatted', &
           convert='big_endian', status='replace')
      write(u) a
      close(u)
    end do
  end subroutine write_grid_files

end module fake_ocean

subroutine MIT_INIT(mpic, iloop, myTime, myIter, myThid)
  use fake_ocean
  implicit none
  integer :: mpic, iloop, myIter, myThid
  real*8 :: myTime
  integer :: rank, nproc, ierr, i, j, ig, jg, k, bi, bj, t
  character(len=4), parameter :: kinds(2) = [ 'sea ', 'halo' ]

  call mpi_comm_dup(mpic, ocomm, ierr)
  call mpi_comm_rank(ocomm, rank, ierr)
  call mpi_comm_size(ocomm, nproc, ierr)
  call set_tiles(rank, nproc)
  if ( rank == 0 ) call write_grid_files()
  call mpi_barrier(ocomm, ierr)

  allocate(xC(1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy))
  allocate(yC, xG, yG, rA, R_low, etan, sflux, hflux, mold=xC)
  allocate(ustress_ESMF, vstress_ESMF, hl_ESMF, hs_ESMF, hflux_ESMF,    &
           sflux_ESMF, swflux_ESMF, uwind_ESMF, vwind_ESMF,             &
           wspeed_ESMF, atemp_ESMF, aqh_ESMF, lwflux_ESMF, evap_ESMF,   &
           precip_ESMF, snowprecip_ESMF, swdown_ESMF, lwdown_ESMF,      &
           apressure_ESMF, runoff_ESMF, mold=xC)
  allocate(maskC(1-OLx:sNx+OLx,1-OLy:sNy+OLy,nr,nSx,nSy))
  allocate(maskW, maskS, theta, salt, uvel, vvel, mold=maskC)

  maskC = 0.0d0
  do bj = 1, nSy
    do bi = 1, nSx
      t = enea_myTile(bi,bj)
      do j = 1-OLy, sNy+OLy
        do i = 1-OLx, sNx+OLx
          ig = enea_tBaseX(t)+i
          jg = enea_tBaseY(t)+j
          xG(i,j,bi,bj) = lon_g(ig)
          yG(i,j,bi,bj) = lat_g(jg)
          xC(i,j,bi,bj) = xG(i,j,bi,bj)+0.5d0*dx
          yC(i,j,bi,bj) = yG(i,j,bi,bj)+0.5d0*dx
          rA(i,j,bi,bj) = (re*dx*d2r)**2*cos(yC(i,j,bi,bj)*d2r)
          if ( ig >= 1 .and. ig <= Nx .and. jg >= 1 .and. jg <= Ny ) then
            if ( is_sea(xC(i,j,bi,bj), yC(i,j,bi,bj)) ) then
              maskC(i,j,:,bi,bj) = 1.0d0
            end if
          end if
        end do
      end do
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
