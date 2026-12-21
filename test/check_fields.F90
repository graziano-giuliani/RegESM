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
!     Test of the data exchange (make check): analytic fields known to
!     the three stand-in models, and report of the errors.
!
!     Each model computes what it must receive from the other ones at its
!     own points and at its own time: a wrong interpolation, unit, sign,
!     wind rotation, mask or time gives an error larger than the limits.
!
module check_fields
  use mpi
  implicit none
  public

  integer, parameter :: dp = kind(1.0d0)
  real(dp), parameter :: d2r = 3.14159265358979323846d0/180.0d0

  ! River outlets: longitude, and discharge (m^3/s) of day 1
  integer, parameter :: nriv = 3
  real(dp), parameter :: rivlon(nriv) = [ 12.0d0, 15.0d0, 18.0d0 ]
  real(dp), parameter :: rivdis(nriv) = [ 100.0d0, 250.0d0, 700.0d0 ]

  ! Values in the points where a field has no meaning: they must stay there
  real(dp), parameter :: bad = 1.0d6

  type check
    character(len=5) :: comp = ' '
    character(len=36) :: what = ' '
    integer :: ncall = 0
    integer :: needed = 0
    real(dp) :: rms = 0.0d0
    real(dp) :: emax = 0.0d0
    real(dp) :: rmslim = 0.0d0
    real(dp) :: maxlim = 0.0d0
  end type check

  contains

  ! Latitude of the coast: sea on the south, land on the north
  elemental real(dp) function coast(lon)
    real(dp), intent(in) :: lon
    coast = 40.5d0+0.8d0*sin((lon-15.0d0)*40.0d0*d2r)
  end function coast

  elemental logical function is_sea(lon, lat)
    real(dp), intent(in) :: lon, lat
    is_sea = lat < coast(lon)
  end function is_sea

  ! Change with the time: consecutive hours are always very different
  elemental real(dp) function tfac(hour)
    integer, intent(in) :: hour
    tfac = 1.0d0+0.25d0*mod(hour,5)
  end function tfac

  ! Fields of the atmosphere in its units, valid at the given hour
  elemental real(dp) function atm_field(var, lon, lat, hour)
    character(len=4), intent(in) :: var
    real(dp), intent(in) :: lon, lat
    integer, intent(in) :: hour
    real(dp) :: wave
    wave = sin(15.0d0*lon*d2r)*cos(15.0d0*lat*d2r)
    select case (var)
      case ('psfc')
        atm_field = 101000.0d0+(500.0d0+300.0d0*wave)*tfac(hour)
      case ('taux')         ! eastward
        atm_field = 0.10d0*tfac(hour)
      case ('tauy')         ! northward
        atm_field = 0.05d0*tfac(hour)
      case ('evap')
        atm_field = 3.0d-5*(1.0d0+0.3d0*wave)*tfac(hour)
      case ('prec')
        atm_field = 5.0d-5*(1.0d0-0.3d0*wave)*tfac(hour)
      case ('lhfx')
        atm_field = 90.0d0*(1.0d0+0.3d0*wave)*tfac(hour)
      case ('shfx')
        atm_field = 20.0d0*(1.0d0-0.3d0*wave)*tfac(hour)
      case ('swrd')
        atm_field = 150.0d0*(1.0d0+0.2d0*wave)*tfac(hour)
      case ('lwrd')
        atm_field = 60.0d0*(1.0d0-0.2d0*wave)*tfac(hour)
      case default
        atm_field = bad
    end select
  end function atm_field

  ! Mean runoff (mm/s) of a day, over land
  elemental real(dp) function runoff_field(lon, lat, day)
    real(dp), intent(in) :: lon, lat
    integer, intent(in) :: day
    runoff_field = 1.0d-5*(1.0d0+0.3d0*sin(15.0d0*lon*d2r)* &
                                       cos(15.0d0*lat*d2r))*day
  end function runoff_field

  ! Sea surface temperature (C) at the given hour
  elemental real(dp) function sst_field(lon, lat, hour)
    real(dp), intent(in) :: lon, lat
    integer, intent(in) :: hour
    sst_field = 16.0d0+4.0d0*sin(15.0d0*lon*d2r)*cos(15.0d0*lat*d2r)+ &
                2.0d0*tfac(hour)
  end function sst_field

  ! Discharge of a river in a day: nothing before the end of the first one
  elemental real(dp) function river_dis(k, day)
    integer, intent(in) :: k, day
    river_dis = 0.0d0
    if ( day > 0 ) river_dis = rivdis(k)*(0.5d0+0.5d0*day)
  end function river_dis

  ! A new check: needed is the number of exchanges in the whole run
  function new_check(comp, what, needed, rmslim, maxlim) result(c)
    character(len=*), intent(in) :: comp, what
    integer, intent(in) :: needed
    real(dp), intent(in) :: rmslim, maxlim
    type(check) :: c
    c%comp = comp
    c%what = what
    c%needed = needed
    c%rmslim = rmslim
    c%maxlim = maxlim
  end function new_check

  ! One exchange: relative error in the points of the mask, on all the
  ! processors. Without any point the check fails.
  subroutine add_error(c, val, ref, mask, scal, comm)
    type(check), intent(inout) :: c
    real(dp), intent(in) :: val(:,:), ref(:,:), scal
    logical, intent(in) :: mask(:,:)
    integer, intent(in) :: comm
    real(dp) :: s(2), g(2), e, em, gm
    integer :: i, j, ierr
    s = 0.0d0
    em = 0.0d0
    do j = 1, size(val,2)
      do i = 1, size(val,1)
        if ( mask(i,j) ) then
          e = abs(val(i,j)-ref(i,j))/scal
          if ( .not. e < 1.0d10 ) e = 1.0d10      ! also NaN
          s(1) = s(1)+1.0d0
          s(2) = s(2)+e*e
          em = max(em, e)
        end if
      end do
    end do
    call mpi_allreduce(s, g, 2, mpi_double_precision, mpi_sum, comm, ierr)
    call mpi_allreduce(em, gm, 1, mpi_double_precision, mpi_max, comm, ierr)
    c%ncall = c%ncall+1
    if ( g(1) < 0.5d0 ) then
      c%rms = 1.0d10
    else
      c%rms = max(c%rms, sqrt(g(2)/g(1)))
    end if
    c%emax = max(c%emax, gm)
  end subroutine add_error

  subroutine report(c, comm)
    type(check), intent(in) :: c(:)
    integer, intent(in) :: comm
    integer :: i, rank, ierr
    character(len=6) :: res
    call mpi_comm_rank(comm, rank, ierr)
    if ( rank /= 0 ) return
    do i = 1, size(c)
      res = 'OK'
      if ( c(i)%ncall /= c(i)%needed .or. c(i)%rms > c(i)%rmslim .or. &
           c(i)%emax > c(i)%maxlim ) res = 'FAILED'
      write(*,'(1x,5a,i4,a,i4,2(a,es8.1,a,es8.1),a)') 'CHECK ', &
        c(i)%comp, c(i)%what, res, ' exchanges', c(i)%ncall, ' of', &
        c(i)%needed, ', error rms', c(i)%rms, ' (limit', c(i)%rmslim, &
        ') max', c(i)%emax, ' (limit', c(i)%maxlim, ')'
    end do
    flush(6)
  end subroutine report

end module check_fields
