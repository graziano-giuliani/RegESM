!=======================================================================
! Regional Earth System Model (RegESM)
! Copyright (c) 2013-2019 Ufuk Turuncoglu
! Licensed under the MIT License.
!=======================================================================
#define FILENAME "util/mod_shared.F90"

!-----------------------------------------------------------------------
! Module file for generic utilities
!-----------------------------------------------------------------------

module mod_shared
  use mod_types

  implicit none

  interface gc_latlon
    module procedure gc_latlon_r8
  end interface gc_latlon

  contains

!-----------------------------------------------------------------------
!   Calculate distance between grid points and given origin (plon,plat)
!   Haversine Formula (from R.W. Sinnott, "Virtues of the Haversine",
!   Sky and Telescope, vol. 68, no. 2, 1984, p. 159) - km
!-----------------------------------------------------------------------

    subroutine gc_latlon_r8(plon, plat, imin, imax, jmin, jmax,       &
                            lon, lat, distance)
      implicit none

      real(8), intent(in) :: plon
      real(8), intent(in) :: plat
      integer, intent(in) :: imin, imax, jmin, jmax
      real(8), intent(in) :: lon(imin:imax,jmin:jmax)
      real(8), intent(in) :: lat(imin:imax,jmin:jmax)
      real(8), intent(inout) :: distance(imin:imax,jmin:jmax)
      integer :: i, j
      real(8) :: dlon, dlat, a, c, r

      do i = imin, imax
        do j = jmin, jmax
          dlon = lon(i,j)-plon
          dlat = lat(i,j)-plat
          a = sin(dlat*D2R/2.0d0)**2+cos(plat*D2R)*                     &
              cos(lat(i,j)*D2R)*sin(dlon*D2R/2.0d0)**2
          c = 2.0d0*asin(min(1.0d0,a**0.5d0))
          r = 6378.0d0-21.0d0*sin(lat(i,j)*D2R)
          distance(i,j) = r*c
        end do
      end do
    end subroutine gc_latlon_r8

    subroutine print_matrix(inp, imin, imax, jmin, jmax,              &
                            iskip, jskip, pet, id, header)
      implicit none

      integer, intent(in) :: imin, imax, jmin, jmax
      real(8) , intent(in) :: inp(imin:imax,jmin:jmax)
      integer, intent(in) :: iskip, jskip, pet, id
      character(len=*), intent(in) :: header

      integer :: i, j
      character(100) :: fmt_123

!-----------------------------------------------------------------------
!     Write data
!-----------------------------------------------------------------------

      write(id, fmt="('PET(',I2,') - ',A)") pet, trim(header)

      write(fmt_123, fmt="('(/, 5X, ', I3, 'I10)')") (imax-imin)+1
      write(id, fmt=trim(fmt_123))  (i, i=imin, imax, iskip)

      write(fmt_123, fmt="('(I5, ', I3, 'F10.4)')") imax
      do j=jmin, jmax, jskip
        write(id, fmt=trim(fmt_123)) j, (inp(i,j),i=imin, imax, iskip)
      end do
    end subroutine print_matrix

    subroutine get_ij(vm, plon, plat, i, j, rc)
      implicit none

      type(ESMF_VM), intent(in) :: vm
      real(8), intent(in) :: plon, plat
      integer, intent(inout) :: i, j
      integer, intent(inout) :: rc

      integer :: k, ii, jj, localPet, petCount, sendData(2)
      integer :: imin, imax, jmin, jmax
      real(8), allocatable :: distance(:,:)
      real(8) :: mdistance

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Query VM
!-----------------------------------------------------------------------

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Query grid index belongs to cross points and upper and lower
!     limit of the coordinate  arrays
!-----------------------------------------------------------------------

      k = minloc(models(Iocean)%mesh(:)%gtype, dim=1,                   &
                 mask=(models(Iocean)%mesh(:)%gtype == Icross))

      imin = lbound(models(Iocean)%mesh(k)%glon, dim=1)
      imax = ubound(models(Iocean)%mesh(k)%glon, dim=1)
      jmin = lbound(models(Iocean)%mesh(k)%glon, dim=2)
      jmax = ubound(models(Iocean)%mesh(k)%glon, dim=2)

!-----------------------------------------------------------------------
!     Allocate variables.
!-----------------------------------------------------------------------

      if (.not. allocated(distance)) then
        allocate(distance(imin:imax,jmin:jmax))
        distance = ZERO_R8
      end if

!-----------------------------------------------------------------------
!     Calculate distance (in km) between given point and grids.
!-----------------------------------------------------------------------

      call gc_latlon(plon, plat, imin, imax, jmin, jmax,                &
                     models(Iocean)%mesh(k)%glon,                       &
                     models(Iocean)%mesh(k)%glat, distance)

!-----------------------------------------------------------------------
!     Get local minimum distance and location.
!-----------------------------------------------------------------------

      mdistance = minval(distance, mask=(models(Iocean)%mesh(k)%gmsk == &
                         models(Iocean)%isLand))

      i = 0
      j = 0
      do jj = jmin, jmax
        do ii = imin, imax
          if (distance(ii,jj) == mdistance) then
            i = ii
            j = jj
            exit
          end if
        end do
      end do

!-----------------------------------------------------------------------
!     Broadcast grid indices of grid point that has the mininum distance
!     to the diven point across the PETs
!-----------------------------------------------------------------------

      sendData = ZERO_I4
      sendData(1) = i
      sendData(2) = j
      call ESMF_VMBroadcast(vm, bcstData=sendData, count=2,             &
                            rootPet=0, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      i = sendData(1)
      j = sendData(2)

!-----------------------------------------------------------------------
!     Deallocated temporary variables
!-----------------------------------------------------------------------

      if (allocated(distance)) deallocate(distance)

    end subroutine get_ij

    subroutine get_ll(vm, i, j, plon, plat, rc)
      implicit none

      type(ESMF_VM), intent(in) :: vm
      integer, intent(in) :: i, j
      real(8), intent(inout) :: plon, plat
      integer, intent(inout) :: rc

      integer :: k, ii, jj, localPet, petCount
      integer :: imin, imax, jmin, jmax
      real(8) :: sendData(2)

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Query VM
!-----------------------------------------------------------------------

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Query grid index belongs to cross points and upper and lower
!     limit of the coordinate  arrays
!-----------------------------------------------------------------------

      k = minloc(models(Iocean)%mesh(:)%gtype, dim=1,                   &
                 mask=(models(Iocean)%mesh(:)%gtype == Icross))

      imin = lbound(models(Iocean)%mesh(k)%glon, dim=1)
      imax = ubound(models(Iocean)%mesh(k)%glon, dim=1)
      jmin = lbound(models(Iocean)%mesh(k)%glon, dim=2)
      jmax = ubound(models(Iocean)%mesh(k)%glon, dim=2)

!-----------------------------------------------------------------------
!     Get latitude and longitude values of specified grid point
!-----------------------------------------------------------------------

      plon = MISSING_R8
      plat = MISSING_R8

      do jj = jmin, jmax
        do ii = imin, imax
          if (i == ii .and. j == jj) then
            plon = models(Iocean)%mesh(k)%glon(ii,jj)
            plat = models(Iocean)%mesh(k)%glat(ii,jj)
            exit
          end if
        end do
      end do

!-----------------------------------------------------------------------
!     Broadcast coordinate pair using global VM
!-----------------------------------------------------------------------

      sendData = ZERO_R8
      sendData(1) = plon
      sendData(2) = plat
      call ESMF_VMBroadcast(vm, bcstData=sendData, count=2,             &
                            rootPet=0, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      plon = sendData(1)
      plat = sendData(2)

    end subroutine get_ll

#ifdef CHYM_SUPPORT
    subroutine init_rivers(vm, ptr, Nx, Ny, rc)
      implicit none

      integer, intent(in) :: Nx, Ny
      real(8), dimension(:,:) , intent(in) :: ptr
      type(ESMF_VM), intent(in) :: vm
      integer, intent(inout) :: rc

      integer :: i, j, k, r, localPet, petCount
      integer :: numrivers, numcand
      integer :: ibuffer(1)
      real(8) :: dbuffer(1)
      logical , dimension(Nx,Ny) :: is_river
      logical :: allRivers

      rc = ESMF_SUCCESS
      numrivers = 0

!-----------------------------------------------------------------------
!     Query VM
!-----------------------------------------------------------------------

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      ! With neardtos each river outlet comes on one ocean point only: all
      ! of them are good. With nearstod an outlet can be on more points or
      ! on none, and only the isolated points are taken.
      k = get_varid(models(Iocean)%importField, 'rmsk')
      allRivers = models(Iocean)%importField(k)%itype == Indtos

      numcand = 0
      if ( localPet == 0 .and. allRivers ) then
        is_river = ptr > 0.0
        numcand = count(is_river)
        numrivers = numcand
      else if ( localPet == 0 ) then
        is_river = .false.
        do j = 2, Ny-1
          do i = 2, Nx-1
            if ( ptr(i,j) > 0.0 ) then
              is_river(i,j) = .true.
            end if
          end do
        end do
        numcand = count(is_river)
        do j = 2, Ny-1
          do i = 2, Nx-1
            if ( is_river(i,j) ) then
              if ( count( is_river(i-1:i+1,j-1:j+1) ) == 1 ) then
                numrivers = numrivers + 1
              else
                is_river(i,j) = .false.
              end if
            end if
          end do
        end do
      end if

      ibuffer(1) = numrivers
      call ESMF_VMBroadcast(vm, bcstData=ibuffer, count=1,            &
                            rootPet=0, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                             line=__LINE__, file=FILENAME)) return
      numrivers = ibuffer(1)

      if ( localPet == 0 ) then
        write(6,*) 'NUMBER OF RIVERS IN INITRIVERS: ', numrivers
        ! Points with a neighbouring river point are dropped above, and the
        ! discharge they carry never reaches the ocean. Report it.
        if ( numcand > numrivers ) then
          write(6,*) 'WARNING: ', numcand-numrivers, ' OF ', numcand,    &
                     ' RIVER POINTS DROPPED (NOT ISOLATED IN 3x3).',     &
                     ' THEIR DISCHARGE IS LOST: INCREASE THE OUTLET',    &
                     ' SEPARATION IN THE RIVER MODEL.'
        end if
      end if

      if ( numrivers .gt. 0 ) then

        if (.not. allocated(rivers)) allocate(rivers(numrivers))

        if (localPet == 0 ) then
          k = minloc(models(Iocean)%mesh(:)%gtype, dim=1, &
                     mask=(models(Iocean)%mesh(:)%gtype == Icross))
          r = 0
          do j=1,Ny
            do i=1,Nx
              if ( is_river(i,j) ) then
                r = r + 1
                rivers(r)%isActive = 1
                rivers(r)%eRadius = 12.0d0*ptr(i,j)**0.17 - 10.0d0
                rivers(r)%iindex = i
                rivers(r)%jindex = j
                rivers(r)%lon = models(Iocean)%mesh(k)%glon(i,j)
                rivers(r)%lat = models(Iocean)%mesh(k)%glat(i,j)
              end if
            end do
          end do
        else
          do r = 1, numrivers
            rivers(r)%isActive = ZERO_I4
            rivers(r)%eRadius = ZERO_R8
            rivers(r)%iindex = ZERO_I4
            rivers(r)%jindex = ZERO_I4
            rivers(r)%lon = ZERO_R8
            rivers(r)%lat = ZERO_R8
          end do
        end if

        do r = 1 , numrivers
          ibuffer(1) = rivers(r)%isActive
          call ESMF_VMBroadcast(vm, bcstData=ibuffer, count=1,          &
                                rootPet=0, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                                 line=__LINE__, file=FILENAME)) return
          rivers(r)%isActive = ibuffer(1)

          dbuffer(1) = rivers(r)%eRadius
          call ESMF_VMBroadcast(vm, bcstData=dbuffer, count=1,          &
                                rootPet=0, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                                 line=__LINE__, file=FILENAME)) return
          rivers(r)%eRadius = dbuffer(1)

          ibuffer(1) = rivers(r)%iindex
          call ESMF_VMBroadcast(vm, bcstData=ibuffer, count=1,          &
                                rootPet=0, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                                 line=__LINE__, file=FILENAME)) return
          rivers(r)%iindex = ibuffer(1)

          ibuffer = rivers(r)%jindex
          call ESMF_VMBroadcast(vm, bcstData=ibuffer, count=1,          &
                                rootPet=0, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                                 line=__LINE__, file=FILENAME)) return
          rivers(r)%jindex = ibuffer(1)

          dbuffer(1) = rivers(r)%lon
          call ESMF_VMBroadcast(vm, bcstData=dbuffer, count=1,          &
                                rootPet=0, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                                 line=__LINE__, file=FILENAME)) return
          rivers(r)%lon = dbuffer(1)

          dbuffer(1) = rivers(r)%lat
          call ESMF_VMBroadcast(vm, bcstData=dbuffer, count=1,          &
                                rootPet=0, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                                 line=__LINE__, file=FILENAME)) return
          rivers(r)%lat = dbuffer(1)
        end do
      else
        write(0,*) 'NO RIVERS FOUND!'
        call ESMF_LogSetError(ESMF_FAILURE, rcToReturn=rc,        &
                 msg='River model cannot find any available river!')
      end if
      if (localPet == 0 ) then
        write(6,*) 'RIVER INITIALIZATION COMPLETE.'
      end if

    end subroutine init_rivers
#endif

!-----------------------------------------------------------------------
!   Map closest ocean grids to the river points
!   The effective radius is used to find the set of ocean grids
!   The algorithm runs on PET = 0 beacuse only root PET
!   has global view of grid coordinates
!-----------------------------------------------------------------------

    subroutine map_rivers(vm, rc)
      implicit none
      type(ESMF_VM), intent(in) :: vm
      integer, intent(inout) :: rc

      integer :: i, j, k, r, np, ngood, localPet, petCount, nRiver
      integer :: imin, imax, jmin, jmax, pos(2), ibuffer(1)
      real(ESMF_KIND_R8), dimension(:,:), allocatable :: distance
      real(ESMF_KIND_R8), dimension(:), allocatable :: dbuffer2
      real(ESMF_KIND_R8) :: totalArea, expectedArea, dbuffer1(1)
      real(ESMF_KIND_R8) :: wsum
      real(ESMF_KIND_R8), dimension(:,:), allocatable :: mapping

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Query VM
!-----------------------------------------------------------------------

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      ! get number of specified rivers
      nRiver = size(rivers, dim=1)

      do r = 1, nRiver
        if (allocated(rivers(r)%mapTable)) deallocate(rivers(r)%mapTable)
        rivers(r)%mapSize = ZERO_I4
        rivers(r)%mapArea = ZERO_R8
      end do

      if (localPet == 0) then
        ! get index of used grid stencil (algorithm uses cross points)
        k = minloc(models(Iocean)%mesh(:)%gtype, dim=1,                 &
                   mask=(models(Iocean)%mesh(:)%gtype == Icross))

        ! get limits
        imin = lbound(models(Iocean)%mesh(k)%glon, dim=1)
        imax = ubound(models(Iocean)%mesh(k)%glon, dim=1)
        jmin = lbound(models(Iocean)%mesh(k)%glon, dim=2)
        jmax = ubound(models(Iocean)%mesh(k)%glon, dim=2)

        ! allocate temporary distance array
        if (.not. allocated(distance)) then
          allocate(distance(imin:imax,jmin:jmax))
        end if

        do r = 1, nRiver
          if ( rivers(r)%isActive > 0 ) then
            ! calculate distance to river point
            distance = ZERO_R8
            call gc_latlon(rivers(r)%lon, rivers(r)%lat,                &
                           imin, imax, jmin, jmax,                      &
                           models(Iocean)%mesh(k)%glon,                 &
                           models(Iocean)%mesh(k)%glat, distance)

            ! find closest ocean model grid
            pos = minloc(distance, mask=(models(Iocean)%mesh(k)%gmsk == &
                         models(Iocean)%isOcean))

            ! check position indices and skip loop
            if (any(pos == 0)) then
              cycle
            end if

            ! calculate distance to closest ocean model grid
            distance = ZERO_R8
            call gc_latlon(models(Iocean)%mesh(k)%glon(pos(1),pos(2)),  &
                           models(Iocean)%mesh(k)%glat(pos(1),pos(2)),  &
                           imin, imax, jmin, jmax,                      &
                           models(Iocean)%mesh(k)%glon,                 &
                           models(Iocean)%mesh(k)%glat, distance)

            ! total ocean area within the first-guess radius
            totalArea = sum(models(Iocean)%mesh(k)%gare,                &
                            mask=(distance <= rivers(r)%eRadius .and.   &
                                  models(Iocean)%mesh(k)%gmsk ==        &
                                  models(Iocean)%isOcean))

            if (totalArea == ZERO_R8 ) then
              write(*,fmt='(A,I5,A)') "[error] - River area null "//&
                    "for river [", r, "]"
              write(*,fmt='(A)')"[error] - Review mapping! "
              call ESMF_Finalize(endflag=ESMF_END_ABORT)
            end if

            ! Re-scale the radius to take care if river mouth is
            ! not normal to a planar coast (area not a half cirle)
            ! Area is in square meters, eRadius is in km.
            expectedArea = 0.5d0*pi*(1000.0d0*rivers(r)%eRadius)**2
            rivers(r)%eRadius = min(rivers(r)%eRadius * &
                 ((expectedArea/totalArea)**0.15d0),200.0d0)

            ! count the mapped ocean points, then fill the table
            np = count(distance <= rivers(r)%eRadius .and.              &
                       models(Iocean)%mesh(k)%gmsk ==                   &
                       models(Iocean)%isOcean)
            if (np > MAX_MAPPED_GRID) then
              write(*,fmt='(A,I5,A)') "[error] - Try to reduce "//      &
                    "effective radius for river [", r, "]"
              write(*,fmt='(A,I5)')"[error] - Number of effected "//    &
                    "ocean grid points greater than ", MAX_MAPPED_GRID
              call ESMF_Finalize(endflag=ESMF_END_ABORT)
            else if ( np <= 0 ) then
              write(*,fmt='(A,I5,A)') "[error] - River "//              &
                    "mouth with no ocean points in radius [", r, "]"
              write(*,fmt='(A)')"[error] - Number of effected "//       &
                    "ocean grid points null"
              call ESMF_Finalize(endflag=ESMF_END_ABORT)
            end if

            allocate(mapping(3,np))
            ngood = 0
            totalArea = ZERO_R8
            wsum = ZERO_R8
            do i = imin, imax
              do j = jmin, jmax
                if ((distance(i,j) <= rivers(r)%eRadius .and.         &
                    (models(Iocean)%mesh(k)%gmsk(i,j) ==              &
                     models(Iocean)%isOcean))) then
                  ngood = ngood+1
                  ! calculate total area of mapped ocean grid points
                  totalArea = totalArea+models(Iocean)%mesh(k)%gare(i,j)
                  mapping(1,ngood) = i
                  mapping(2,ngood) = j
                  ! weight decreasing with the distance from the mouth
                  mapping(3,ngood) = river_shape(distance(i,j),         &
                                                 rivers(r)%eRadius)
                  wsum = wsum+mapping(3,ngood)*                         &
                         models(Iocean)%mesh(k)%gare(i,j)
                end if
              end do
            end do

            rivers(r)%mapSize = ngood
            rivers(r)%mapArea = totalArea
            allocate(rivers(r)%mapTable(3,ngood))
            ! weights (1/m2): the flux on a point is the discharge times
            ! its weight, and the sum of weight*area is one, so that the
            ! whole discharge is delivered
            do i = 1, ngood
              rivers(r)%mapTable(1,i) = mapping(1,i)
              rivers(r)%mapTable(2,i) = mapping(2,i)
              rivers(r)%mapTable(3,i) = mapping(3,i)/wsum
            end do
            deallocate(mapping)
          end if
        end do

        ! deallocate temporary distance array
        if (allocated(distance)) then
          deallocate(distance)
        end if
      end if

!-----------------------------------------------------------------------
!     Broadcast map data
!-----------------------------------------------------------------------

      do r = 1, nRiver
        if (rivers(r)%isActive > 0) then
          ! broadcast number of grid effected by each river
          ibuffer(1) = rivers(r)%mapSize
          call ESMF_VMBroadcast(vm, bcstData=ibuffer, count=1,          &
                                rootPet=0, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                                 line=__LINE__, file=FILENAME)) return
          rivers(r)%mapSize = ibuffer(1)
          np = rivers(r)%mapSize
          if (.not. allocated(rivers(r)%mapTable)) then
            allocate(rivers(r)%mapTable(3,np))
          end if

          ! broadcast total surface area effected by each river
          dbuffer1(1) = rivers(r)%mapArea
          call ESMF_VMBroadcast(vm, bcstData=dbuffer1, count=1,         &
                                rootPet=0, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                                 line=__LINE__, file=FILENAME)) return
          rivers(r)%mapArea = dbuffer1(1)

          ! broadcast info of effected grid points (i, j and weight)
          allocate(dbuffer2(3*np))
          dbuffer2 = reshape(rivers(r)%mapTable, [3*np])
          call ESMF_VMBroadcast(vm, bcstData=dbuffer2,                  &
                                count=3*np, rootPet=0, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc,                          &
                                 msg=ESMF_LOGERR_PASSTHRU,              &
                                 line=__LINE__, file=FILENAME)) return
          rivers(r)%mapTable = reshape(dbuffer2, [3,np])
          deallocate(dbuffer2)
        end if
      end do
    end subroutine map_rivers

!-----------------------------------------------------------------------
!   Relative weight of an ocean point at distance d (km) from the river
!   mouth, for a river of effective radius R (km): a Gaussian of standard
!   deviation R/2, one at the mouth and exp(-2) = 0.14 at the edge of the
!   radius. About 45% of the discharge falls within R/2 of the mouth
!   (instead of 25% with a uniform weight), where the river plume is
!   freshest. Same weight for all the points if R is zero.
!-----------------------------------------------------------------------

    pure real(ESMF_KIND_R8) function river_shape(d, R)
      implicit none
      real(ESMF_KIND_R8), intent(in) :: d, R
      if (R > ZERO_R8) then
        river_shape = exp(-2.0d0*(d/R)**2)
      else
        river_shape = ONE_R8
      end if
    end function river_shape

!-----------------------------------------------------------------------
!   Capitalize each letter if it is lowecase
!-----------------------------------------------------------------------

    pure function to_upper (str) result (string)
      implicit none

      character(*), intent(in) :: str
      character(len(str)) :: string

      integer :: ic, i
      character(26), parameter :: cap = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
      character(26), parameter :: low = 'abcdefghijklmnopqrstuvwxyz'
      string = str
      do i = 1, len_trim(str)
        ic = index(low, str(i:i))
        if (ic > 0) string(i:i) = cap(ic:ic)
      end do
    end function to_upper

!-----------------------------------------------------------------------
!   Lowercase any letter if uppercase
!-----------------------------------------------------------------------

    pure function to_lower (str) result (string)
      implicit none

      character(*), intent(in) :: str
      character(len(str)) :: string

      integer :: ic, i
      character(26), parameter :: cap = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
      character(26), parameter :: low = 'abcdefghijklmnopqrstuvwxyz'

      string = str
      do i = 1, len_trim(str)
        ic = index(cap, str(i:i))
        if (ic > 0) string(i:i) = low(ic:ic)
      end do
    end function to_lower

!-----------------------------------------------------------------------
!   Replace text with replacement in the given string
!-----------------------------------------------------------------------

    function replace_str (str, text, repl) result (string)
      implicit none

      character(*), intent(in) :: str
      character(*), intent(in) :: text
      character(*), intent(in) :: repl
      character(len(str)-len(text)+len(repl)) :: string

      integer :: ind, s1, s2
      string = str
      s1 = len(text)
      s2 = len(repl)
      do
        ind = index(string, text(1:s1))
        if (ind == 0) then
          exit
        else
          string = string(1:ind-1)//repl(1:s2)//string(ind+s1:)
        end if
      end do
    end function replace_str

    function auto_tile (ain) result (aout)
      implicit none
      integer, intent(in) :: ain
      integer :: aout(2)

      integer :: i, j, atmp, divisor
      integer :: arr(100)

      atmp = ain
      i = 0
      do
        if (mod(atmp,2) /= 0 .or. atmp == 1) exit
        i = i+1
        atmp = atmp/2
        arr(i) = 2
      end do

      divisor = 3
      do
        if (divisor > atmp) exit
        do
          if (mod(atmp,divisor) /= 0 .or. atmp == 1) exit
          i = i+1
          atmp = atmp/divisor
          arr(i) = divisor
        end do
        divisor = divisor+2
      end do

      aout = 1
      if (i > 1) then
        do j = 1, i-1
          aout(1) = aout(1)*arr(j)
        end do
        aout(2) = arr(i)
      else
        aout(1) = i
        aout(2) = 1
      end if
    end function auto_tile

end module mod_shared
