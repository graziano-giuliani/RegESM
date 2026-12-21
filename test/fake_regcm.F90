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
!     Test of the data exchange (make check): stand-in for RegCM, with
!     the names used by mod_esmf_atm_rcm.F90. The grid is a rotated one, so
!     that the wind stress must be rotated to the geographic directions.
!
module mod_constants
  implicit none
  public
  real(8), parameter :: mathpi = 3.14159265358979323846d0
  real(8), parameter :: d_100 = 100.0d0, regrav = 1.0d0/9.80665d0
  real(8), parameter :: degrad = mathpi/180.0d0, raddeg = 180.0d0/mathpi
  real(8), parameter :: halfpi = mathpi/2.0d0, erkm = 6371.229d0
end module mod_constants

module mod_dynparam
  implicit none
  public
  integer :: iy = 32, jx = 42, kz = 10, nproc = 1, idynamic = 3
  integer :: ide1, ide2, jde1, jde2, ice1, ice2, jce1, jce2
  integer :: ici1, ici2, jci1, jci2
  real(8) :: ptop = 0.0d0, clat = 40.0d0, clon = 15.0d0
  real(8) :: plat = 48.0d0, plon = 195.0d0, xcone = 0.0d0
  character(len=6) :: iproj = 'ROTLLR'
  character(len=16) :: calendar = 'gregorian'
end module mod_dynparam

module mod_runparams
  implicit none
  public
  real(8) :: dtsrf = 3600.0d0, dxsq = 40000.0d0**2
  integer :: idate0 = 1979080100, idate1 = 1979080100
  integer :: idate2 = 1979080300
  real(8), pointer, contiguous :: sigma(:) => null()
end module mod_runparams

module mod_date
  implicit none
  public
  contains
  subroutine split_idate(idate, y, m, d, h)
    integer, intent(in) :: idate
    integer, intent(out) :: y, m, d, h
    y = idate/1000000
    m = mod(idate/10000,100)
    d = mod(idate/100,100)
    h = mod(idate,100)
  end subroutine split_idate
end module mod_date

module mod_mppparam
  implicit none
  public
  type model_area
    logical :: has_bdyleft, has_bdyright, has_bdytop, has_bdybottom
  end type model_area
  type(model_area) :: ma
end module mod_mppparam

module mod_atm_interface
  implicit none
  public
  type domain
    real(8), pointer, contiguous, dimension(:,:) :: ht => null(), &
      mask => null(), area => null(), dlat => null(), dlon => null(), &
      xlat => null(), xlon => null()
  end type domain
  type(domain) :: mddom
  type slice
    real(8), pointer, contiguous, dimension(:,:,:) :: za => null()
  end type slice
  type(slice) :: atms
end module mod_atm_interface

module mod_hgt
  implicit none
  public
  interface htsig
    module procedure htsig_none
  end interface htsig
  interface nonhydrost
    module procedure nonhydrost_none
  end interface nonhydrost
  contains
  ! Used only for the fields on levels, not in this test
  subroutine htsig_none(t, h, ps, ht, sig, j1, j2, i1, i2, k)
    real(8), pointer, contiguous :: t(:,:,:), h(:,:,:), ps(:,:), ht(:,:)
    real(8), pointer, contiguous :: sig(:)
    integer :: j1, j2, i1, i2, k
  end subroutine htsig_none
  subroutine nonhydrost_none(h, t, t0, ps, pt, ht, j1, j2, i1, i2, k)
    real(8), pointer, contiguous :: h(:,:,:), t(:,:,:), t0(:,:,:)
    real(8), pointer, contiguous :: ps(:,:), ht(:,:)
    real(8) :: pt
    integer :: j1, j2, i1, i2, k
  end subroutine nonhydrost_none
end module mod_hgt

module mod_update
  implicit none
  public
  type exp_data
    real(8), pointer, contiguous, dimension(:,:) :: psfc, tsfc, qsfc, &
      swrd, lwrd, dlwr, lhfx, shfx, prec, evap, wndu, wndv, rnof, snow, &
      taux, tauy, wspd, wdir, ustr, nflx, sflx, dswr, rhoa
  end type exp_data
  type exp_data3d
    real(8), pointer, contiguous, dimension(:,:,:) :: u, v, w, t, q, &
      cldfrc, cldlwc
  end type exp_data3d
  type imp_data
    real(8), pointer, contiguous, dimension(:,:) :: sst, sit, msk, zo, &
      ustar
  end type imp_data
  type(exp_data) :: exportFields
  type(exp_data3d) :: exportFields3d
  type(imp_data) :: importFields

  contains

  subroutine new_field(p)
    use mod_dynparam, only : jce1, jce2, ice1, ice2
    real(8), pointer, contiguous, intent(inout) :: p(:,:)
    allocate(p(jce1:jce2,ice1:ice2))
    p = 1.0d20
  end subroutine new_field

  subroutine RCM_Allocate()
    use mod_dynparam, only : jci1, jci2, ici1, ici2
    call new_field(exportFields%psfc)
    call new_field(exportFields%tsfc)
    call new_field(exportFields%qsfc)
    call new_field(exportFields%swrd)
    call new_field(exportFields%lwrd)
    call new_field(exportFields%dlwr)
    call new_field(exportFields%lhfx)
    call new_field(exportFields%shfx)
    call new_field(exportFields%prec)
    call new_field(exportFields%evap)
    call new_field(exportFields%wndu)
    call new_field(exportFields%wndv)
    call new_field(exportFields%snow)
    call new_field(exportFields%taux)
    call new_field(exportFields%tauy)
    call new_field(exportFields%wspd)
    call new_field(exportFields%wdir)
    call new_field(exportFields%ustr)
    call new_field(exportFields%nflx)
    call new_field(exportFields%sflx)
    call new_field(exportFields%dswr)
    call new_field(exportFields%rhoa)
    call new_field(importFields%sst)
    call new_field(importFields%sit)
    call new_field(importFields%msk)
    call new_field(importFields%zo)
    call new_field(importFields%ustar)
    ! As in RegCM the runoff has only the internal points
    allocate(exportFields%rnof(jci1:jci2,ici1:ici2))
    exportFields%rnof = 1.0d20
  end subroutine RCM_Allocate
end module mod_update

module mod_regcm_interface
  use mpi
  use check_fields
  use mod_constants
  use mod_dynparam
  use mod_atm_interface
  use mod_mppparam
  use mod_update
  use mod_runparams
  implicit none
  private
  public :: RCM_initialize, RCM_run, RCM_finalize
  real(8), parameter :: ds = 0.4d0    ! grid size, degrees
  integer :: acomm
  real(8), allocatable, dimension(:,:) :: cosd, sind
  type(check) :: c(2)

  contains

  ! First and last index of a processor, as in RegCM
  subroutine split(n, np, ip, a, b)
    integer, intent(in) :: n, np, ip
    integer, intent(out) :: a, b
    a = ip*(n/np)+min(ip,mod(n,np))+1
    b = a+n/np-1
    if ( ip < mod(n,np) ) b = b+1
  end subroutine split

  ! Geographic position of a point of the rotated grid (dot index)
  subroutine rotated_ll(ri, rj, lat, lon)
    real(8), intent(in) :: ri, rj
    real(8), intent(out) :: lat, lon
    real(8) :: p0, l0, a, b, x, y, z, x0, y0, z0
    p0 = (90.0d0-plat)*degrad
    l0 = (plon-180.0d0)*degrad
    x0 = cos(p0)*cos(clat*degrad)*cos(clon*degrad-l0)+ &
         sin(p0)*sin(clat*degrad)
    y0 = cos(clat*degrad)*sin(clon*degrad-l0)
    z0 = -sin(p0)*cos(clat*degrad)*cos(clon*degrad-l0)+ &
         cos(p0)*sin(clat*degrad)
    a = asin(z0)+(ri-(iy+1)*0.5d0)*ds*degrad
    b = atan2(y0,x0)+(rj-(jx+1)*0.5d0)*ds*degrad
    x = cos(p0)*cos(a)*cos(b)-sin(p0)*sin(a)
    y = cos(a)*sin(b)
    z = sin(p0)*cos(a)*cos(b)+cos(p0)*sin(a)
    lat = asin(z)*raddeg
    lon = (l0+atan2(y,x))*raddeg
  end subroutine rotated_ll

  subroutine RCM_initialize(mpiCommunicator)
    integer, intent(in), optional :: mpiCommunicator
    integer :: rank, ierr, n1, n2, p1, p2, i, j
    real(8) :: la, lo, la2, lo2, e, n
    call mpi_comm_dup(mpiCommunicator, acomm, ierr)
    call mpi_comm_rank(acomm, rank, ierr)
    call mpi_comm_size(acomm, nproc, ierr)
    if ( nproc < 4 ) then
      n1 = 1
      n2 = nproc
    else
      n2 = (nint(sqrt(dble(nproc)))/2)*2
      do while ( mod(nproc,n2) /= 0 )
        n2 = n2+1
      end do
      n1 = nproc/n2
    end if
    p1 = mod(rank,n1)
    p2 = rank/n1
    call split(iy, n1, p1, ide1, ide2)
    call split(jx, n2, p2, jde1, jde2)
    ma%has_bdybottom = p1 == 0
    ma%has_bdytop = p1 == n1-1
    ma%has_bdyleft = p2 == 0
    ma%has_bdyright = p2 == n2-1
    ice1 = ide1
    ice2 = ide2
    jce1 = jde1
    jce2 = jde2
    if ( ma%has_bdytop ) ice2 = ice2-1
    if ( ma%has_bdyright ) jce2 = jce2-1
    ici1 = ice1
    ici2 = ice2
    jci1 = jce1
    jci2 = jce2
    if ( ma%has_bdybottom ) ici1 = ici1+1
    if ( ma%has_bdytop ) ici2 = ici2-1
    if ( ma%has_bdyleft ) jci1 = jci1+1
    if ( ma%has_bdyright ) jci2 = jci2-1
    allocate(mddom%dlat(jde1:jde2,ide1:ide2))
    allocate(mddom%dlon, mddom%xlat, mddom%xlon, mddom%mask, mddom%area, &
             mddom%ht, mold=mddom%dlat)
    allocate(cosd(jde1:jde2,ide1:ide2), sind(jde1:jde2,ide1:ide2))
    mddom%ht = 0.0d0
    do i = ide1, ide2
      do j = jde1, jde2
        call rotated_ll(dble(i), dble(j), mddom%dlat(j,i), mddom%dlon(j,i))
        call rotated_ll(i+0.5d0, j+0.5d0, mddom%xlat(j,i), mddom%xlon(j,i))
        ! Direction of the x axis of the grid, from the positions
        call rotated_ll(i+0.5d0, j+0.51d0, la, lo)
        call rotated_ll(i+0.5d0, j+0.49d0, la2, lo2)
        e = (lo-lo2)*cos(mddom%xlat(j,i)*degrad)
        n = la-la2
        cosd(j,i) = e/hypot(e,n)
        sind(j,i) = n/hypot(e,n)
        mddom%mask(j,i) = merge(0.0d0, 2.0d0, &
                                is_sea(mddom%xlon(j,i), mddom%xlat(j,i)))
        mddom%area(j,i) = (ds*degrad*erkm*1000.0d0)**2* &
                          cos((i+0.5d0-(iy+1)*0.5d0)*ds*degrad)
      end do
    end do
    c(1) = new_check('ATM', 'sst from OCN, sea', 47, 0.2d0, 0.5d0)
    c(2) = new_check('ATM', 'sst from OCN, none on land', 47, 0.0d0, 0.0d0)
  end subroutine RCM_initialize

  subroutine test_sst(hour)
    integer, intent(in) :: hour
    real(8), dimension(jci1:jci2,ici1:ici2) :: lo, la, val, ref
    logical, dimension(jci1:jci2,ici1:ici2) :: inside
    lo = mddom%xlon(jci1:jci2,ici1:ici2)
    la = mddom%xlat(jci1:jci2,ici1:ici2)
    val = importFields%sst(jci1:jci2,ici1:ici2)
    ref = sst_field(lo, la, hour)+273.16d0
    inside = lo > 10.5d0 .and. lo < 19.7d0 .and. la > 37.0d0 .and. &
             la < 43.0d0
    call add_error(c(1), val, ref, inside .and. la < coast(lo)-0.8d0, &
                   1.0d0, acomm)
    ! On land the missing value, which RegCM does not use
    where ( val > 1.0d10 )
      val = 0.0d0
    else where
      val = 1.0d0
    end where
    ref = 0.0d0
    call add_error(c(2), val, ref, inside .and. la > coast(lo)+0.8d0, &
                   1.0d0, acomm)
  end subroutine test_sst

  subroutine RCM_run(t1, t2)
    real(8), intent(in) :: t1, t2
    integer :: hour, day, i, j
    real(8) :: lo, la, te, tn, part
    ! At the first call there is not yet an ocean
    if ( t1 > 0.5d0 ) call test_sst(nint(t1/3600.0d0))
    hour = nint(t2/3600.0d0)
    day = (hour+23)/24
    ! RegCM gives the runoff accumulated from the beginning of the day
    part = (hour-24*(day-1))/24.0d0
    do i = ice1, ice2
      do j = jce1, jce2
        lo = mddom%xlon(j,i)
        la = mddom%xlat(j,i)
        if ( mddom%mask(j,i) < 1.0d0 ) then
          te = atm_field('taux', lo, la, hour)
          tn = atm_field('tauy', lo, la, hour)
          ! Components on the axes of the grid
          exportFields%taux(j,i) = te*cosd(j,i)+tn*sind(j,i)
          exportFields%tauy(j,i) = -te*sind(j,i)+tn*cosd(j,i)
          exportFields%evap(j,i) = atm_field('evap', lo, la, hour)
          exportFields%prec(j,i) = atm_field('prec', lo, la, hour)
          exportFields%lhfx(j,i) = atm_field('lhfx', lo, la, hour)
          exportFields%shfx(j,i) = atm_field('shfx', lo, la, hour)
          exportFields%swrd(j,i) = atm_field('swrd', lo, la, hour)
          exportFields%lwrd(j,i) = atm_field('lwrd', lo, la, hour)
          exportFields%psfc(j,i) = atm_field('psfc', lo, la, hour)
        else
          exportFields%taux(j,i) = bad
          exportFields%tauy(j,i) = bad
          exportFields%evap(j,i) = bad
          exportFields%prec(j,i) = bad
          exportFields%lhfx(j,i) = bad
          exportFields%shfx(j,i) = bad
          exportFields%swrd(j,i) = bad
          exportFields%lwrd(j,i) = bad
          exportFields%psfc(j,i) = bad
        end if
      end do
    end do
    do i = ici1, ici2
      do j = jci1, jci2
        if ( mddom%mask(j,i) < 1.0d0 ) then
          exportFields%rnof(j,i) = 0.5d0
        else
          exportFields%rnof(j,i) = part*runoff_field(mddom%xlon(j,i), &
                                                     mddom%xlat(j,i), day)
        end if
      end do
    end do
  end subroutine RCM_run

  subroutine RCM_finalize()
    call report(c, acomm)
  end subroutine RCM_finalize

end module mod_regcm_interface
