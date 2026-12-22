!=======================================================================
! Regional Earth System Model (RegESM)
! Copyright (c) 2013-2019 Ufuk Turuncoglu
! Licensed under the MIT License.
!=======================================================================
#define FILENAME "util/mod_utils.F90"

!-----------------------------------------------------------------------
! Module file for generic utilities
!-----------------------------------------------------------------------

module mod_utils

  use ESMF

  use mod_types

  implicit none

  interface UTIL_VMBroadcast
    module procedure UTIL_VMBroadcastI4
  end interface UTIL_VMBroadcast

  contains

    subroutine UTIL_FindUnmapped(srcField, dstField,                  &
                                 srcLandMask, dstLandMask,            &
                                 srcMId, dstMId, itype, rc)
      implicit none

      type(ESMF_Field), intent(in) :: srcField
      type(ESMF_Field), intent(in) :: dstField
      integer, intent(in) :: srcLandMask
      integer, intent(in) :: dstLandMask
      integer, intent(in) :: srcMId
      integer, intent(in) :: dstMId
      integer, intent(in) :: itype
      integer, intent(out) :: rc

      integer :: cLbnd(2), cUbnd(2)
      integer :: i, j, k, srcTermProcessing, localDECount
      character(ESMF_MAXSTR) :: fname
      real(ESMF_KIND_R8), dimension(:,:), pointer :: ptr2d, bdy2d
      integer(ESMF_KIND_I4), dimension(:,:), pointer :: msk2d

      type(ESMF_Grid) :: grid
      type(ESMF_Field) :: aField, bField, cField
      type(ESMF_UnmappedAction_Flag) :: unmap
      type(ESMF_RegridMethod_Flag) :: regridMethod
      type(ESMF_RouteHandle) :: routeHandle
      type(ESMF_StaggerLoc) :: sLoc

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Create dummy fields
!-----------------------------------------------------------------------

      fname = 'const_1'
      aField = UTIL_FieldCreate(srcField, fname, ONE_R8,                &
                                srcLandMask, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      fname = 'const_2'
      bField = UTIL_FieldCreate(dstField, fname, MISSING_R8,            &
                                dstLandMask, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      fname = 'const_3'
      cField = UTIL_FieldCreate(dstField, fname, ZERO_R8, -1, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Create 1st routehandle
!     Used to find the boundary of the destination grid
!-----------------------------------------------------------------------

      unmap = ESMF_UNMAPPEDACTION_IGNORE
      if (srcMId == Iatmos) then
        regridMethod = ESMF_REGRIDMETHOD_NEAREST_STOD
      else
        regridMethod = ESMF_REGRIDMETHOD_NEAREST_DTOS
      end if

      srcTermProcessing = 0

      call ESMF_FieldRegridStore(srcField=aField,                       &
                                 dstField=bField,                       &
                                 srcMaskValues=(/srcLandMask,           &
                                                 NODATA_MASK/),         &
                                 dstMaskValues=(/dstLandMask,           &
                                                 NODATA_MASK/),         &
                                 unmappedaction=unmap,                  &
                                 routeHandle=routeHandle,               &
                                 regridmethod=regridMethod,             &
                                 srcTermProcessing=srcTermProcessing,   &
                                 ignoreDegenerate=.true.,               &
                                 rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Perform regrid using 1st routehandle
!-----------------------------------------------------------------------

      call ESMF_FieldRegrid(aField, bField, routeHandle,                &
                            zeroregion=ESMF_REGION_EMPTY,               &
                            termorderflag=ESMF_TERMORDER_SRCSEQ,        &
                            rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Create 2nd routehandle
!     Used to find the unmapped grid cells
!-----------------------------------------------------------------------

      unmap = ESMF_UNMAPPEDACTION_IGNORE
      call UTIL_RegridMethod(itype, regridMethod, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      call ESMF_FieldRegridStore(srcField=aField,                       &
                                 dstField=cField,                       &
                                 srcMaskValues=(/srcLandMask,           &
                                                 NODATA_MASK/),         &
                                 dstMaskValues=(/dstLandMask,           &
                                                 NODATA_MASK/),         &
                                 unmappedaction=unmap,                  &
                                 routeHandle=routeHandle,               &
                                 regridmethod=regridMethod,             &
                                 normType=ESMF_NORMTYPE_FRACAREA,       &
                                 srcTermProcessing=srcTermProcessing,   &
                                 ignoreDegenerate=.true.,               &
                                 rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Perform regrid using 2nd routehandle
!-----------------------------------------------------------------------

      call ESMF_FieldRegrid(aField, cField, routeHandle,                &
                            zeroregion=ESMF_REGION_TOTAL,               &
                            termorderflag=ESMF_TERMORDER_SRCSEQ,        &
                            rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Query result field
!-----------------------------------------------------------------------

      call ESMF_FieldGet(cField, grid=grid, staggerloc=sLoc, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get number of local DEs in the grid
!-----------------------------------------------------------------------

      call ESMF_GridGet(grid, localDECount=localDECount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      do k = 0, localDECount-1

!-----------------------------------------------------------------------
!       Get pointer from fields
!-----------------------------------------------------------------------

        call ESMF_FieldGet(bField, localDe=k, farrayPtr=bdy2d, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

        call ESMF_FieldGet(cField, localDe=k, farrayPtr=ptr2d,            &
                           computationalLBound=cLbnd,                     &
                           computationalUBound=cUbnd, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!       Get pointer from grid (mask item)
!-----------------------------------------------------------------------

        call ESMF_GridGetItem(grid, ESMF_GRIDITEM_MASK, staggerloc=sLoc,  &
                              localDe=k, farrayPtr=msk2d, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Modify masking to split mapped and unmapped grid cells
!-----------------------------------------------------------------------

        do i = cLbnd(1), cUbnd(1)
          do j = cLbnd(2), cUbnd(2)
            if ((bdy2d(i,j) < TOL_R8).and.(msk2d(i,j) /= dstLandMask)   &
                .and.(msk2d(i,j) /= NODATA_MASK)) then
              if (ptr2d(i,j) < ONE_R8/2.0d0) then
                msk2d(i,j) = UNMAPPED_MASK
              else
                msk2d(i,j) = MAPPED_MASK
              end if
            end if
          end do
        end do

!-----------------------------------------------------------------------
!       Nullify pointer to make sure that it does not point on a random
!       part in the memory
!-----------------------------------------------------------------------

        if (associated(ptr2d)) then
          nullify(ptr2d)
        end if
        if (associated(bdy2d)) then
          nullify(bdy2d)
        end if
        if (associated(msk2d)) then
          nullify(msk2d)
        end if

      end do

!-----------------------------------------------------------------------
!     Remove temporary fields
!-----------------------------------------------------------------------

      call ESMF_FieldDestroy(aField, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_FieldDestroy(bField, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_FieldDestroy(cField, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

    end subroutine UTIL_FindUnmapped

    function UTIL_FieldCreate(field, fname, initVal, dstLandMask, rc)
      implicit none

      type(ESMF_Field) :: UTIL_FieldCreate

      type(ESMF_Field), intent(in) :: field
      character(*), intent(in) :: fname
      real(ESMF_KIND_R8), intent(in) :: initVal
      integer(ESMF_KIND_I4), intent(in) :: dstLandMask
      integer, intent(out) :: rc

      integer :: i, j, k, localDECount
      integer :: cLbnd(2), cUbnd(2)
      real(ESMF_KIND_R8), dimension(:,:), pointer :: ptr2d
      integer(ESMF_KIND_I4), dimension(:,:), pointer :: msk2d
      integer(ESMF_KIND_I4), allocatable, dimension(:,:) :: tlw, tuw

      type(ESMF_Grid) :: grid
      type(ESMF_DistGrid) :: distGrid
      type(ESMF_ArraySpec) :: arraySpec
      type(ESMF_StaggerLoc) :: staggerLoc

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Query field
!-----------------------------------------------------------------------

      call ESMF_FieldGet(field, arrayspec=arraySpec,                    &
                         grid=grid, staggerloc=staggerLoc, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Query grid
!-----------------------------------------------------------------------

      call ESMF_GridGet(grid, distgrid=distGrid,                        &
                        localDECount=localDECount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Allocate arrays for totalLWidth, totalUWidth and query field
!-----------------------------------------------------------------------

      if (.not. allocated(tlw)) then
        allocate(tlw(2,localDECount))
        allocate(tuw(2,localDECount))
      end if

      call ESMF_FieldGet(field, totalLWidth=tlw, totalUWidth=tuw, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Create field from base field attributes
!-----------------------------------------------------------------------

      ! the halo widths are the same for all the DEs
      if (localDECount >= 1) then
        UTIL_FieldCreate = ESMF_FieldCreate(grid, arraySpec,            &
                                            staggerloc=staggerLoc,      &
                                            totalLWidth=tlw(:,1),       &
                                            totalUWidth=tuw(:,1),       &
                                            name=trim(fname), rc=rc)
      else
        UTIL_FieldCreate = ESMF_FieldCreate(grid, arraySpec,            &
                                            staggerloc=staggerLoc,      &
                                            name=trim(fname), rc=rc)
      end if
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      do k = 0, localDECount-1

!-----------------------------------------------------------------------
!       Get pointer from field
!-----------------------------------------------------------------------

        call ESMF_FieldGet(UTIL_FieldCreate, localDe=k, farrayPtr=ptr2d,  &
                           computationalLBound=cLbnd,                     &
                           computationalUBound=cUbnd, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!       Get pointer from grid (mask item)
!-----------------------------------------------------------------------

        call ESMF_GridGetItem(grid, ESMF_GRIDITEM_MASK,                   &
                              staggerloc=staggerLoc,                      &
                              localDe=k, farrayPtr=msk2d, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!       Initialize pointer
!-----------------------------------------------------------------------

        do i = cLbnd(1), cUbnd(1)
          do j = cLbnd(2), cUbnd(2)
            if (msk2d(i,j) /= dstLandMask) then
              ptr2d(i,j) = initVal
            else
              ptr2d(i,j) = MISSING_R8
            end if
          end do
        end do

!-----------------------------------------------------------------------
!       Nullify pointer to make sure that it does not point on a random
!       part in the memory
!-----------------------------------------------------------------------

        if (associated(ptr2d)) then
          nullify(ptr2d)
        end if
        if (associated(msk2d)) then
          nullify(msk2d)
        end if

      end do

!-----------------------------------------------------------------------
!     Deallocate temporary fields
!-----------------------------------------------------------------------

      if (allocated(tlw)) then
        deallocate(tlw)
        deallocate(tuw)
      end if

!-----------------------------------------------------------------------
!     Check consistency of the created field
!-----------------------------------------------------------------------

      call ESMF_FieldValidate(UTIL_FieldCreate, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

    end function UTIL_FieldCreate

    function UTIL_CalcIntegral(vm, field, maskval, rc)
      implicit none

      real(ESMF_KIND_R8) :: UTIL_CalcIntegral

      type(ESMF_VM), intent(in) :: vm
      type(ESMF_Field), intent(in) :: field
      integer(ESMF_KIND_I4), intent(in) :: maskval(:)
      integer, intent(out) :: rc

      integer :: cLbnd(2), cUbnd(2)
      integer :: i, j, k, localDECount, localPet, petCount
      real(ESMF_KIND_R8), pointer :: ptrField(:,:)
      real(ESMF_KIND_R8), pointer :: ptrArea(:,:)
      integer(ESMF_KIND_I4), pointer :: ptrMask(:,:)
      real(8) :: total_de(1), total_global(1)
      character(ESMF_MAXSTR) :: fname

      type(ESMF_Grid) :: grid
      type(ESMF_StaggerLoc) :: sLoc

      UTIL_CalcIntegral = ZERO_R8
      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Query VM
!-----------------------------------------------------------------------

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get number of local DEs
!-----------------------------------------------------------------------

      call ESMF_FieldGet(field, grid=grid, staggerloc=sLoc, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_GridGet(grid, localDECount=localDECount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      total_de(1) = ZERO_R8
      do k = 0, localDECount-1

!-----------------------------------------------------------------------
!       Get field pointers
!-----------------------------------------------------------------------

        call ESMF_FieldGet(field, localDe=k, farrayPtr=ptrField,          &
                           computationalLBound=cLbnd,                     &
                           computationalUBound=cUbnd, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!       Get pointer from grid (area item)
!-----------------------------------------------------------------------

        call ESMF_GridGetItem(grid, ESMF_GRIDITEM_AREA, staggerloc=sLoc,  &
                              localDe=k, farrayPtr=ptrArea, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!       Get pointer from grid (mask item)
!-----------------------------------------------------------------------

        call ESMF_GridGetItem(grid, ESMF_GRIDITEM_MASK, staggerloc=sLoc,  &
                              localDe=k, farrayPtr=ptrMask, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!       Calculate integral for each local DE and PET
!-----------------------------------------------------------------------

        do i = cLbnd(1), cUbnd(1)
          do j = cLbnd(2), cUbnd(2)
            if (any(ptrMask(i,j) == maskval)) then
              total_de(1) = total_de(1)+ptrField(i,j)*ptrArea(i,j)
            end if
          end do
        end do

!-----------------------------------------------------------------------
!       Nullify pointer to make sure that it does not point on a random
!       part in the memory
!-----------------------------------------------------------------------

        if (associated(ptrField)) then
          nullify(ptrField)
        end if
        if (associated(ptrArea)) then
          nullify(ptrArea)
        end if
        if (associated(ptrMask)) then
          nullify(ptrMask)
        end if

      end do

!-----------------------------------------------------------------------
!     Debug: write sum of each PETs
!-----------------------------------------------------------------------

      if (debugLevel > 2) then
        call ESMF_FieldGet(field, name=fname, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
        write(*,20) localPet, k, total_de(1), trim(fname)
        call ESMF_VMBarrier(vm, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Collect integral from PETs and calculate global one
!-----------------------------------------------------------------------

      call ESMF_VMAllReduce(vm, total_de, total_global, 1,              &
                            ESMF_REDUCE_SUM, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      UTIL_CalcIntegral = total_global(1)

!-----------------------------------------------------------------------
!     Debug: write global sum
!-----------------------------------------------------------------------

      if (debugLevel > 1) then
        if (localPet == 0) then
          write(*,30) localPet, total_global(1), trim(fname)
        end if
        call ESMF_VMBarrier(vm, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                             line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Format definition
!-----------------------------------------------------------------------

 20   format(" PET(",I3.3,") - DE(",I2.2,                               &
             ") - INTEGRAL = ",E14.5," (",A,")")
 30   format(" PET(",I3.3,") - GLOBAL INTEGRAL = ",E14.5," (",A,")")

    end function UTIL_CalcIntegral

    subroutine UTIL_AdjustField(vm, field, maskval, error, rc)

      type(ESMF_VM), intent(in) :: vm
      type(ESMF_Field), intent(inout) :: field
      integer(ESMF_KIND_I4), intent(in) :: maskval(:)
      real(ESMF_KIND_R8), intent(in) :: error
      integer, intent(out) :: rc

      integer :: cLbnd(2), cUbnd(2)
      integer :: i, j, k, localDECount, localPet, petCount
      real(ESMF_KIND_R8), pointer :: ptrField(:,:)
      real(ESMF_KIND_R8), pointer :: ptrArea(:,:)
      integer(ESMF_KIND_I4), pointer :: ptrMask(:,:)
      real(ESMF_KIND_R8) :: total_de(1), total_global(1)
      real(ESMF_KIND_R8) :: error_unit
      character(ESMF_MAXSTR) :: fname

      type(ESMF_Grid) :: grid
      type(ESMF_StaggerLoc) :: sLoc

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Query VM
!-----------------------------------------------------------------------

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get number of local DEs
!-----------------------------------------------------------------------

      call ESMF_FieldGet(field, grid=grid, name=fname,                  &
                         staggerloc=sLoc, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_GridGet(grid, localDECount=localDECount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      total_de(1) = ZERO_R8

      do k = 0, localDECount-1

!-----------------------------------------------------------------------
!       Get pointer from grid (area item)
!-----------------------------------------------------------------------

        call ESMF_GridGetItem(grid, ESMF_GRIDITEM_AREA, staggerloc=sLoc,  &
                              localDe=k, farrayPtr=ptrArea, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!       Get pointer from grid (mask item)
!-----------------------------------------------------------------------

        call ESMF_GridGetItem(grid, ESMF_GRIDITEM_MASK, staggerloc=sLoc,  &
                              localDe=k, farrayPtr=ptrMask, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!       Calculate total area of matched region
!-----------------------------------------------------------------------

        cLbnd(1) = lbound(ptrMask, dim=1)
        cUbnd(1) = ubound(ptrMask, dim=1)
        cLbnd(2) = lbound(ptrMask, dim=2)
        cUbnd(2) = ubound(ptrMask, dim=2)

        do i = cLbnd(1), cUbnd(1)
          do j = cLbnd(2), cUbnd(2)
            if (any(ptrMask(i,j) == maskval)) then
              total_de(1) = total_de(1)+ptrArea(i,j)
            end if
          end do
        end do

!-----------------------------------------------------------------------
!       Nullify pointer to make sure that it does not point on a random
!       part in the memory
!-----------------------------------------------------------------------

        if (associated(ptrArea)) then
          nullify(ptrArea)
        end if
        if (associated(ptrMask)) then
          nullify(ptrMask)
        end if

      end do

!-----------------------------------------------------------------------
!     Collect calculated total area from PETs
!-----------------------------------------------------------------------

      total_global(1) = ZERO_R8
      call ESMF_VMAllReduce(vm, total_de, total_global, 1,              &
                            ESMF_REDUCE_SUM, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Calculate error per unit area
!-----------------------------------------------------------------------

      error_unit = error/total_global(1)
      if (localPet == 0) then
        write(*,40) localPet, total_global(1), error_unit, trim(fname)
      end if

!-----------------------------------------------------------------------
!     Adjust field using error
!-----------------------------------------------------------------------

      do k = 0, localDECount-1

!-----------------------------------------------------------------------
!       Get field pointers
!-----------------------------------------------------------------------

        call ESMF_FieldGet(field, localDe=k, farrayPtr=ptrField,          &
                           computationalLBound=cLbnd,                     &
                           computationalUBound=cUbnd, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!       Get pointer from grid (mask item)
!-----------------------------------------------------------------------

        call ESMF_GridGetItem(grid, ESMF_GRIDITEM_MASK, staggerloc=sLoc,  &
                              localDe=k, farrayPtr=ptrMask, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!       Add error
!-----------------------------------------------------------------------

        do i = cLbnd(1), cUbnd(1)
          do j = cLbnd(2), cUbnd(2)
            if (any(ptrMask(i,j) == maskval)) then
              ptrField(i,j) = ptrField(i,j)-error_unit
            end if
          end do
        end do

!-----------------------------------------------------------------------
!       Nullify pointer to make sure that it does not point on a random
!       part in the memory
!-----------------------------------------------------------------------

        if (associated(ptrField)) then
          nullify(ptrField)
        end if
        if (associated(ptrMask)) then
          nullify(ptrMask)
        end if

      end do

!-----------------------------------------------------------------------
!     Format definition
!-----------------------------------------------------------------------

 40   format(" PET(",I3.3,") - AVGERAGE DIFF = ",2E14.5," (",A,")")

    end subroutine UTIL_AdjustField

    subroutine UTIL_RegridMethod(itype, regridMethod, rc)
      implicit none

!-----------------------------------------------------------------------
!     ESMF regrid method for the interpolation type of the field table
!-----------------------------------------------------------------------

      integer, intent(in) :: itype
      type(ESMF_RegridMethod_Flag), intent(out) :: regridMethod
      integer, intent(out) :: rc

      rc = ESMF_SUCCESS
      select case (itype)
      case (Ibilin)
        regridMethod = ESMF_REGRIDMETHOD_BILINEAR
      case (Iconsv)
        regridMethod = ESMF_REGRIDMETHOD_CONSERVE
      case (Icons2)
        regridMethod = ESMF_REGRIDMETHOD_CONSERVE_2ND
      case (Instod)
        regridMethod = ESMF_REGRIDMETHOD_NEAREST_STOD
      case (Indtos)
        regridMethod = ESMF_REGRIDMETHOD_NEAREST_DTOS
      case default
        regridMethod = ESMF_REGRIDMETHOD_BILINEAR
        call ESMF_LogSetError(ESMF_FAILURE, rcToReturn=rc,              &
             msg='interpolation type is not supported: '//INTPDES(itype))
      end select

    end subroutine UTIL_RegridMethod

    subroutine UTIL_CheckOutlets(vm, rivField, ocnField, outletMask,    &
                                 ocnLandMask, maxDist, rc)
      implicit none

!-----------------------------------------------------------------------
!     With the neardtos interpolation each river outlet goes to the
!     nearest ocean point, however far it is. Find that point for every
!     outlet, and mask the outlets which are more than maxDist km away
!     (i.e. on a sea which is not in the ocean model).
!-----------------------------------------------------------------------

      type(ESMF_VM), intent(in) :: vm
      type(ESMF_Field), intent(in) :: rivField, ocnField
      integer, intent(in) :: outletMask, ocnLandMask
      real(ESMF_KIND_R8), intent(in) :: maxDist
      integer, intent(out) :: rc

      integer :: i, j, k, n, localDECount, localPet, srcTermProcessing
      integer :: cLbnd(2), cUbnd(2)
      integer :: snd(2), rcv(2)
      real(ESMF_KIND_R8) :: dist, dsnd(1), drcv(1)
      real(ESMF_KIND_R8), parameter :: d2r = pi/180.0d0
      integer(ESMF_KIND_I4), allocatable :: notOutlet(:)
      real(ESMF_KIND_R8), pointer :: ptr2d(:,:), crd2d(:,:)
      real(ESMF_KIND_R8), pointer :: plon(:,:), plat(:,:)
      integer(ESMF_KIND_I4), pointer :: msk2d(:,:)
      type(ESMF_Grid) :: grid
      type(ESMF_StaggerLoc) :: sLoc
      type(ESMF_Field) :: ocnCrd(2), rivCrd(2)
      type(ESMF_RouteHandle) :: routeHandle

      rc = ESMF_SUCCESS

      call UTIL_NotOutlet(outletMask, notOutlet)

      call ESMF_VMGet(vm, localPet=localPet, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Longitude and latitude of the ocean points as fields
!-----------------------------------------------------------------------

      call ESMF_FieldGet(ocnField, grid=grid, staggerloc=sLoc, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      call ESMF_GridGet(grid, localDECount=localDECount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      do n = 1, 2
        ocnCrd(n) = UTIL_FieldCreate(ocnField, 'ocn_crd', ZERO_R8, -1,rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

        rivCrd(n) = UTIL_FieldCreate(rivField, 'riv_crd', MISSING_R8,   &
                                     -1, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

        do k = 0, localDECount-1
          call ESMF_FieldGet(ocnCrd(n), localDe=k, farrayPtr=ptr2d,     &
                             computationalLBound=cLbnd,                 &
                             computationalUBound=cUbnd, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

          call ESMF_GridGetCoord(grid, coordDim=n, localDE=k,           &
                                 staggerloc=sLoc, farrayPtr=crd2d, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

          do j = cLbnd(2), cUbnd(2)
            do i = cLbnd(1), cUbnd(1)
              ptr2d(i,j) = crd2d(i,j)
            end do
          end do
          nullify(ptr2d, crd2d)
        end do
      end do

!-----------------------------------------------------------------------
!     Coordinates of the ocean point nearest to each outlet
!-----------------------------------------------------------------------

      srcTermProcessing = 0
      call ESMF_FieldRegridStore(srcField=ocnCrd(1),                    &
                                 dstField=rivCrd(1),                    &
                                 srcMaskValues=(/ocnLandMask/),         &
                                 dstMaskValues=notOutlet,               &
                                 unmappedaction=                        &
                                   ESMF_UNMAPPEDACTION_IGNORE,          &
                                 routeHandle=routeHandle,               &
                                 regridmethod=                          &
                                   ESMF_REGRIDMETHOD_NEAREST_STOD,      &
                                 srcTermProcessing=srcTermProcessing,   &
                                 ignoreDegenerate=.true., rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      do n = 1, 2
        call ESMF_FieldRegrid(ocnCrd(n), rivCrd(n), routeHandle,        &
                              zeroregion=ESMF_REGION_SELECT, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      end do
      call ESMF_FieldRegridRelease(routeHandle, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Mask the outlets which are too far
!-----------------------------------------------------------------------

      call ESMF_FieldGet(rivField, grid=grid, staggerloc=sLoc, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      call ESMF_GridGet(grid, localDECount=localDECount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      snd = 0
      dsnd = ZERO_R8
      do k = 0, localDECount-1
        call ESMF_FieldGet(rivCrd(1), localDe=k, farrayPtr=plon,        &
                           computationalLBound=cLbnd,                   &
                           computationalUBound=cUbnd, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

        call ESMF_FieldGet(rivCrd(2), localDe=k, farrayPtr=plat, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

        call ESMF_GridGetItem(grid, ESMF_GRIDITEM_MASK, staggerloc=sLoc,&
                              localDe=k, farrayPtr=msk2d, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

        call ESMF_GridGetCoord(grid, coordDim=1, localDE=k,             &
                               staggerloc=sLoc, farrayPtr=ptr2d, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

        call ESMF_GridGetCoord(grid, coordDim=2, localDE=k,             &
                               staggerloc=sLoc, farrayPtr=crd2d, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

        do j = cLbnd(2), cUbnd(2)
          do i = cLbnd(1), cUbnd(1)
            if (msk2d(i,j) /= outletMask) cycle
            snd(1) = snd(1)+1
            ! haversine distance, km
            dist = sin((plat(i,j)-crd2d(i,j))*d2r/2.0d0)**2 +           &
                   cos(plat(i,j)*d2r)*cos(crd2d(i,j)*d2r)*              &
                   sin((plon(i,j)-ptr2d(i,j))*d2r/2.0d0)**2
            dist = 2.0d0*6371.0d0*asin(min(ONE_R8,sqrt(dist)))
            if (dist > maxDist) then
              snd(2) = snd(2)+1
              msk2d(i,j) = FAROUT_MASK
            else
              dsnd(1) = max(dsnd(1), dist)
            end if
          end do
        end do
        nullify(plon, plat, msk2d, ptr2d, crd2d)
      end do

      call ESMF_VMAllReduce(vm, snd, rcv, 2, ESMF_REDUCE_SUM, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      call ESMF_VMAllReduce(vm, dsnd, drcv, 1, ESMF_REDUCE_MAX, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      if (localPet == 0) then
        write(*,50) rcv(1), rcv(1)-rcv(2), drcv(1), rcv(2), maxDist
      end if

      do n = 1, 2
        call ESMF_FieldDestroy(ocnCrd(n), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

        call ESMF_FieldDestroy(rivCrd(n), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      end do

 50   format(' RIVER OUTLETS : ',I6,', to the ocean ',I6,               &
             ' (max distance ',F6.1,' km), left out ',I6,               &
             ' (more than ',F6.1,' km from the sea)')

    end subroutine UTIL_CheckOutlets

    subroutine UTIL_NotOutlet(outletMask, list)
      implicit none

!-----------------------------------------------------------------------
!     All the mask values of a river grid point which is not an outlet.
!     The ATM-RTM connector with extrapolation changes the land points
!     to MAPPED_MASK and UNMAPPED_MASK.
!-----------------------------------------------------------------------

      integer, intent(in) :: outletMask
      integer(ESMF_KIND_I4), allocatable, intent(out) :: list(:)

      list = [ 1-outletMask, MAPPED_MASK, UNMAPPED_MASK, FAROUT_MASK,   &
               NODATA_MASK ]

    end subroutine UTIL_NotOutlet

    subroutine UTIL_VMBroadcastI4(vm, var, rootPet, rc)
      implicit none

      type(ESMF_VM), intent(in) :: vm
      integer, intent(inout) :: var
      integer, intent(in) :: rootPet
      integer, intent(inout) :: rc

      type(ESMF_VM) :: gvm
      integer :: localPet
      integer :: snd(1), rcv(1)

!-----------------------------------------------------------------------
!     The value goes from the PET rootPet of the global VM to all the
!     PETs of the VM of the calling component. When the components run
!     on their own PETs (concurrent), a connector has only the PETs of
!     the two components: a broadcast on the global VM would wait for
!     PETs which never call it.
!-----------------------------------------------------------------------

      call ESMF_VMGetGlobal(gvm, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      call ESMF_VMGet(gvm, localPet=localPet, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      snd(1) = -huge(snd)
      if (localPet == rootPet) snd(1) = var

      call ESMF_VMAllReduce(vm, snd, rcv, 1, ESMF_REDUCE_MAX, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      var = rcv(1)

    end subroutine UTIL_VMBroadcastI4

end module mod_utils
