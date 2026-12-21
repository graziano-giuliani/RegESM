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
!     Test of the data exchange (make check): stand-in for CHyM, with the
!     names used by mod_esmf_rtm_chym.F90
!
module mod_chym_param
  implicit none
  public
  integer :: nlc = 36, nbc = 24
  real, allocatable, dimension(:,:) :: chym_lat, chym_lon, chym_lsm
  real, allocatable, dimension(:,:) :: chym_area, chym_runoff, chym_dis
  real, allocatable, dimension(:,:,:) :: corner_lat, corner_lon
end module mod_chym_param

module mod_chym_iface
  use mpi
  use check_fields
  use mod_chym_param
  implicit none
  private
  public :: chym_init, chym_start, chym_run, chym_finalize
  integer, parameter :: ndays = 2
  integer :: rcomm, iriv(nriv), jriv(nriv)
  type(check) :: c(2)

  contains

  subroutine chym_init(mpiCommunicator)
    integer, intent(in), optional :: mpiCommunicator
    real(dp), parameter :: dx = 0.25d0, re = 6371.0d0
    real(dp) :: lo, la
    integer :: i, j, k, ierr
    call mpi_comm_dup(mpiCommunicator, rcomm, ierr)
    allocate(chym_lat(nlc,nbc), chym_lon(nlc,nbc), chym_lsm(nlc,nbc))
    allocate(chym_area(nlc,nbc), chym_runoff(nlc,nbc), chym_dis(nlc,nbc))
    allocate(corner_lat(4,nlc,nbc), corner_lon(4,nlc,nbc))
    do j = 1, nbc
      do i = 1, nlc
        lo = 10.6d0+(i-0.5d0)*dx
        la = 38.2d0+(j-0.5d0)*dx
        chym_lon(i,j) = real(lo)
        chym_lat(i,j) = real(la)
        corner_lon(:,i,j) = real(lo+0.5d0*dx*[-1,1,1,-1])
        corner_lat(:,i,j) = real(la+0.5d0*dx*[-1,-1,1,1])
        chym_area(i,j) = real((re*dx*d2r)**2*cos(la*d2r))
      end do
    end do
    ! As in CHyM the outlets are sea cells: the last ones before the coast
    chym_lsm = 0.0
    do k = 1, nriv
      i = minloc(abs(chym_lon(:,1)-real(rivlon(k))), dim=1)
      do j = 1, nbc
        if ( .not. is_sea(real(chym_lon(i,j),dp), &
                          real(chym_lat(i,j),dp)) ) exit
      end do
      iriv(k) = i
      jriv(k) = j-1
      chym_lsm(i,j-1) = 1000.0
    end do
    chym_dis = 0.0
    chym_runoff = real(bad)
    c(1) = new_check('RTM', 'rnof from ATM, land', ndays, 0.02d0, 0.10d0)
    c(2) = new_check('RTM', 'rnof from ATM, no value of the sea', ndays, &
                     0.0d0, 0.0d0)
  end subroutine chym_init

  subroutine chym_start(imon, iday)
    integer, intent(in) :: imon, iday
  end subroutine chym_start

  subroutine chym_run(istart, iend, imon, iday, iyear)
    integer, intent(in) :: istart, iend, imon, iday
    integer, intent(in), optional :: iyear
    real(dp), dimension(nlc,nbc) :: lo, la, val, ref
    integer :: k
    lo = chym_lon
    la = chym_lat
    val = chym_runoff
    ! Received in m/s, mean of the day
    ref = runoff_field(lo, la, istart)*1.0d-3
    ! Far from the coast: the land masks of the two grids are different
    call add_error(c(1), val, ref, la > coast(lo)+0.8d0, &
                   1.0d-8*istart, rcomm)
    ! On the sea the coupler gives the value of the closest land point,
    ! never the one of the atmosphere over the sea
    val = max(val/ref-2.0d0, 0.0d0)
    call add_error(c(2), val, 0.0d0*ref, spread([(.true.,k=1,nlc)],2,nbc), &
                   1.0d0, rcomm)
    chym_dis = 0.0
    do k = 1, nriv
      chym_dis(iriv(k),jriv(k)) = real(river_dis(k, iend))
    end do
  end subroutine chym_run

  subroutine chym_finalize()
    call report(c, rcomm)
  end subroutine chym_finalize

end module mod_chym_iface
