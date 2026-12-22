!=======================================================================
! Regional Earth System Model (RegESM)
! Copyright (c) 2013-2019 Ufuk Turuncoglu
! Licensed under the MIT License.
!=======================================================================
#define FILENAME "mod_esmf_ocn_mit.F90"

!-----------------------------------------------------------------------
! OCN gridded component code
!-----------------------------------------------------------------------

module mod_esmf_ocn

  use ESMF
  use NUOPC
  use NUOPC_Model,                                                  &
      NUOPC_SetServices          => SetServices,                    &
      NUOPC_Label_Advance        => label_Advance,                  &
      NUOPC_Label_DataInitialize => label_DataInitialize,           &
      NUOPC_Label_SetClock       => label_SetClock,                 &
      NUOPC_Label_CheckImport    => label_CheckImport

  use mod_types
  use mod_shared

  use mod_mit_gcm, only : sNx, sNy, nSx, nSy, OLx, OLy,          &
                          enea_fNx, enea_fNy, enea_nTiles,        &
                          enea_tBaseX, enea_tBaseY, enea_myTile

  implicit none

  private

  interface
    subroutine MIT_INIT(mpic, iloop, myTime, myIter, myThid)
      implicit none
      integer :: mpic, iloop, myIter, myThid
      real(8) :: myTime
    end subroutine MIT_INIT
    subroutine MIT_RUN(numIter,iloop,myTime,myIter,myThid)
      implicit none
      integer :: numIter, iloop, myIter, myThid
      real(8) :: myTime
    end subroutine MIT_RUN
    subroutine MIT_FINALIZE(myTime,myIter,myThid)
      implicit none
      integer :: myIter, myThid
      real(8) :: myTime
    end subroutine MIT_FINALIZE
  end interface

#ifdef CHYM_SUPPORT
  logical :: firstT = .true.
#endif
  real(ESMF_KIND_R8), allocatable :: rdisall(:), rdisloc(:)

!-----------------------------------------------------------------------
! Global module variables
!-----------------------------------------------------------------------

  real(ESMF_KIND_R8)  :: myTime = 0.0d0
  integer :: myThid = 1
  integer :: iLoop = 1
  integer :: myIter = 0

!-----------------------------------------------------------------------
! Decomposition of the ocean. Each tile of MITgcm is a DE of ESMF, with
! the same number (DE = tile-1). The blank tiles of pkg/exch2 (all land)
! are kept as DEs, fully masked, so that every cell has its corners for
! the conservative interpolation; they are given in turn to the PETs.
!
!   fNx, fNy     : size of the ocean domain
!   tileOwner(t) : PET of MITgcm tile t, -1 for a blank tile
!   deTile(j)    : tile of local DE j
!   deBi, deBj   : (bi,bj) of local DE j in MITgcm, 0 for a blank tile
!-----------------------------------------------------------------------

  integer :: fNx = 0, fNy = 0
  integer, allocatable :: tileOwner(:)
  integer, allocatable :: deTile(:), deBi(:), deBj(:)
  real(ESMF_KIND_R4), allocatable :: blankLonC(:,:), blankLatC(:,:)
  real(ESMF_KIND_R4), allocatable :: blankLonG(:,:), blankLatG(:,:)

  type(ESMF_RouteHandle) :: rh_halo

!-----------------------------------------------------------------------
! Public subroutines
!-----------------------------------------------------------------------

  public :: OCN_SetServices

  contains

    subroutine OCN_SetServices(gcomp, rc)
      implicit none

      type(ESMF_GridComp) :: gcomp
      integer, intent(out) :: rc

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Register NUOPC generic routines
!-----------------------------------------------------------------------

      call NUOPC_CompDerive(gcomp, NUOPC_SetServices, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Register initialize routine (P 1/2) for specific implementation
!-----------------------------------------------------------------------

      call NUOPC_CompSetEntryPoint(gcomp,                               &
                                   methodflag=ESMF_METHOD_INITIALIZE,   &
                                   phaseLabelList=(/"IPDv00p1"/),       &
                                   userRoutine=OCN_SetInitializeP1,     &
                                   rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call NUOPC_CompSetEntryPoint(gcomp,                               &
                                   methodflag=ESMF_METHOD_INITIALIZE,   &
                                   phaseLabelList=(/"IPDv00p2"/),       &
                                   userRoutine=OCN_SetInitializeP2,     &
                                   rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Attach phase independent specializing methods
!     Setting the slow and fast model clocks
!-----------------------------------------------------------------------

      call NUOPC_CompSpecialize(gcomp,                                  &
                                specLabel=NUOPC_Label_DataInitialize,   &
                                specRoutine=OCN_DataInit, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call NUOPC_CompSpecialize(gcomp, specLabel=NUOPC_Label_SetClock,  &
                                specRoutine=OCN_SetClock, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call NUOPC_CompSpecialize(gcomp,                                  &
                                specLabel=NUOPC_Label_CheckImport,      &
                                specPhaseLabel="RunPhase1",             &
                                specRoutine=OCN_CheckImport, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call NUOPC_CompSpecialize(gcomp, specLabel=NUOPC_Label_Advance,   &
                                specRoutine=OCN_ModelAdvance, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Register finalize routine
!-----------------------------------------------------------------------

      call ESMF_GridCompSetEntryPoint(gcomp,                            &
                                      methodflag=ESMF_METHOD_FINALIZE,  &
                                      userRoutine=OCN_SetFinalize,      &
                                      rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

    end subroutine OCN_SetServices

    subroutine OCN_SetInitializeP1(gcomp, importState, exportState,   &
                                   clock, rc)
      implicit none

      type(ESMF_GridComp) :: gcomp
      type(ESMF_State) :: importState
      type(ESMF_State) :: exportState
      type(ESMF_Clock) :: clock
      integer, intent(out) :: rc

      integer :: i

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Set import fields
!-----------------------------------------------------------------------

      do i = 1, ubound(models(Iocean)%importField, dim=1)
        call NUOPC_Advertise(importState,                               &
             StandardName=trim(models(Iocean)%importField(i)%long_name),&
             name=trim(models(Iocean)%importField(i)%short_name), rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
      end do

!-----------------------------------------------------------------------
!     Set export fields
!-----------------------------------------------------------------------

      do i = 1, ubound(models(Iocean)%exportField, dim=1)
        call NUOPC_Advertise(exportState,                               &
             StandardName=trim(models(Iocean)%exportField(i)%long_name),&
             name=trim(models(Iocean)%exportField(i)%short_name), rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
      end do

    end subroutine OCN_SetInitializeP1

    subroutine OCN_SetInitializeP2(gcomp, importState, exportState,   &
                                   clock, rc)
      implicit none

      type(ESMF_GridComp) :: gcomp
      type(ESMF_State) :: importState
      type(ESMF_State) :: exportState
      type(ESMF_Clock) :: clock
      integer, intent(out) :: rc

      integer :: comm, localPet, petCount
      character(ESMF_MAXSTR) :: gname

      type(ESMF_VM) :: vm

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Get gridded component
!-----------------------------------------------------------------------

      call ESMF_GridCompGet(gcomp, name=gname, vm=vm, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount,         &
                      mpiCommunicator=comm, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Initialize the gridded component
!-----------------------------------------------------------------------

      call MIT_INIT(comm, iLoop, myTime, myIter, myThid)

!-----------------------------------------------------------------------
!     Set-up grid and load coordinate data
!-----------------------------------------------------------------------

      call OCN_SetGridArrays(gcomp, petCount, localPet, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Set-up fields and register to import/export states
!-----------------------------------------------------------------------

      call OCN_SetStates(gcomp, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

    end subroutine OCN_SetInitializeP2

    subroutine OCN_DataInit(gcomp, rc)
      use mod_mit_gcm, only : what_is_in_esmf
      implicit none

      type(ESMF_GridComp) :: gcomp
      integer, intent(out) :: rc

      type(ESMF_Clock) :: clock
      type(ESMF_Time) :: currTime

!-----------------------------------------------------------------------
!     Get gridded component clock
!-----------------------------------------------------------------------

     ! First time in, assume all ok. Will be reset first time data
     ! are sent in and we will then test.

     what_is_in_esmf(:) = .true.

     call ESMF_GridCompGet(gcomp, clock=clock, rc=rc)
     if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                            line=__LINE__, file=FILENAME)) return

      call ESMF_ClockGet(clock, currTime=currTime, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Put export fields (only for restart run)
!-----------------------------------------------------------------------

      if (restarted .and. currTime == esmRestartTime) then
        call OCN_Put(gcomp, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
      end if
    end subroutine OCN_DataInit

    subroutine OCN_SetClock(gcomp, rc)
      use mod_mit_gcm, only : TheCalendar, startdate_1, startdate_2,    &
                              starttime
      implicit none

      type(ESMF_GridComp) :: gcomp
      integer , intent(out) :: rc

      integer :: localPet, petCount, fac1, fac2, maxdiv
      integer :: ref_year,   str_year,   end_year
      integer :: ref_month,  str_month,  end_month
      integer :: ref_day,    str_day,    end_day
      integer :: ref_hour,   str_hour,   end_hour
      integer :: ref_minute, str_minute, end_minute
      integer :: ref_second, str_second, end_second
      character (len=80) :: calendar

      type(ESMF_VM) :: vm
      type(ESMF_Clock) :: cmpClock
      type(ESMF_TimeInterval) :: timeStep, elapsedTime
      type(ESMF_Time) :: cmpRefTime, cmpStartTime, cmpStopTime
      type(ESMF_Time) :: dummTime, currTime
      type(ESMF_Calendar) :: cal

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Get gridded component
!-----------------------------------------------------------------------

      call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Create gridded component clock
!-----------------------------------------------------------------------

      if (trim(TheCalendar) == 'gregorian') then
        ref_year=1582
        ref_month=10
        ref_day=15
        ref_hour=0
        ref_minute=1
        ref_second=1
        calendar='gregorian'
        cal = ESMF_CalendarCreate(ESMF_CALKIND_GREGORIAN,               &
                                  name=trim(calendar), rc=rc)
      else if (trim(TheCalendar) == 'model') then
        ref_year=0
        ref_month=1
        ref_day=1
        ref_hour=0
        ref_minute=1
        ref_second=1
        calendar='360_day'
        cal = ESMF_CalendarCreate(ESMF_CALKIND_360DAY,                  &
                                  name=trim(calendar), rc=rc)
      end if

      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Set reference time
!-----------------------------------------------------------------------

      call ESMF_TimeSet(cmpRefTime,                                     &
                        yy=ref_year,                                    &
                        mm=ref_month,                                   &
                        dd=ref_day,                                     &
                        h=ref_hour,                                     &
                        m=ref_minute,                                   &
                        s=ref_second,                                   &
                        calendar=cal,                                   &
                        rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Set start time
!-----------------------------------------------------------------------

      str_year = startdate_1/10000
      str_month = mod(startdate_1/100,100)
      str_day = mod(startdate_1,100)
      str_hour = startdate_2/10000
      str_minute = mod(startdate_2/100,100)
      str_second = mod(startdate_2,100)

      call ESMF_TimeSet(cmpStartTime,                                   &
                        yy=str_year,                                    &
                        mm=str_month,                                   &
                        dd=str_day,                                     &
                        h=str_hour,                                     &
                        m=str_minute,                                   &
                        s=str_second,                                   &
                        calendar=cal,                                   &
                        rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_TimeIntervalSet(elapsedTime, s_r8=starttime, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      cmpStartTime = cmpStartTime+elapsedTime

      if (localPet == 0) then
        call ESMF_TimePrint(cmpStartTime, options="string isofrac", rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Set stop time
!-----------------------------------------------------------------------

      end_year = startdate_2/10000
      if (end_year == 0) then
        end_year = 2100
        end_month = 1
        end_day = 1
      else
        end_month = mod(startdate_2/100,100)
        end_day = mod(startdate_2,100)
      end if
      end_hour = 0
      end_minute = 0
      end_second = 0

      call ESMF_TimeSet(cmpStopTime,                                    &
                        yy=end_year,                                    &
                        mm=end_month,                                   &
                        dd=end_day,                                     &
                        h=end_hour,                                     &
                        m=end_minute,                                   &
                        s=end_second,                                   &
                        calendar=cal,                                   &
                        rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get component clock
!-----------------------------------------------------------------------

      call ESMF_GridCompGet(gcomp, clock=cmpClock, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_ClockGet(cmpClock, timeStep=timeStep,                   &
                         currTime=currTime, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Compare driver time vs. component time
!-----------------------------------------------------------------------

      if (restarted) then
        dummTime = esmRestartTime
      else
        dummTime = esmStartTime
      end if

      if (cmpStartTime /= dummTime) then
        if (localPet == 0) then
          call ESMF_TimePrint(cmpStartTime, options="string isofrac", rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                                 line=__LINE__, file=FILENAME)) return

          call ESMF_TimePrint(dummTime, options="string isofrac", rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                                 line=__LINE__, file=FILENAME)) return
        end if
!        call ESMF_LogSetError(ESMF_FAILURE, rcToReturn=rc,              &
!             msg='ESM and OCN start times do not match: '//             &
!             'please check the config files')
!        return
      end if

      if (cal /= esmCal) then
        if (localPet == 0) then
          call ESMF_CalendarPrint(cal, options="calkindflag", rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                                 line=__LINE__, file=FILENAME)) return

          call ESMF_CalendarPrint(esmCal, options="calkindflag", rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                                 line=__LINE__, file=FILENAME)) return
        end if

        call ESMF_LogSetError(ESMF_FAILURE, rcToReturn=rc,              &
             msg='ESM and OCN calendars do not match: '//               &
             'please check the config files')
        return
      end if

!-----------------------------------------------------------------------
!     Modify component clock time step
!-----------------------------------------------------------------------

      fac1 = maxval(connectors(Iocean,:)%divDT,mask=models(:)%modActive)
      fac2 = maxval(connectors(:,Iocean)%divDT,mask=models(:)%modActive)
      maxdiv = max(fac1, fac2)

      call ESMF_ClockSet(cmpClock, name='ocn_clock',                    &
                         refTime=cmpRefTime, timeStep=timeStep/maxdiv,  &
                         startTime=cmpStartTime, stopTime=cmpStopTime,  &
                         rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
    end subroutine OCN_SetClock

    subroutine OCN_CheckImport(gcomp, rc)
      implicit none

      type(ESMF_GridComp) :: gcomp
      integer, intent(out) :: rc

      integer :: itemCount, localPet
      logical :: atCorrectTime
      character(ESMF_MAXSTR), allocatable :: itemNameList(:)

      type(ESMF_VM) :: vm
      type(ESMF_Time) :: startTime, currTime
      type(ESMF_TimeInterval) :: timeStep
      type(ESMF_Clock) :: driverClock
      type(ESMF_Field) :: field
      type(ESMF_State) :: importState

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Query component for the driverClock
!-----------------------------------------------------------------------

      call NUOPC_ModelGet(gcomp, driverClock=driverClock, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_VMGet(vm, localPet=localPet, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get the start time and current time out of the clock
!-----------------------------------------------------------------------

      call ESMF_ClockGet(driverClock, startTime=startTime,              &
                         currTime=currTime, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Query component for its importState
!-----------------------------------------------------------------------

      call ESMF_GridCompGet(gcomp, importState=importState, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get list of import fields
!-----------------------------------------------------------------------

      call ESMF_StateGet(importState, itemCount=itemCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      if (.not. allocated(itemNameList)) then
        allocate(itemNameList(itemCount))
      end if

      call ESMF_StateGet(importState, itemNameList=itemNameList, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Check fields in the importState (fast time step)
!-----------------------------------------------------------------------

      if (itemCount > 0) then
      call ESMF_StateGet(importState, itemName=trim(itemNameList(1)),   &
                         field=field, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

      if (cplType == 1) then
        atCorrectTime = NUOPC_IsAtTime(field, currTime, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
            line=__LINE__, file=FILENAME)) return
      else
!        atCorrectTime = NUOPC_IsAtTime(field, currTime+timeStep, rc=rc)
!        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
!            line=__LINE__, file=FILENAME)) return
        atCorrectTime = .true.
      end if

      if (.not. atCorrectTime) then
        call ESMF_LogSetError(ESMF_RC_ARG_BAD,                          &
                              msg="NUOPC INCOMPATIBILITY DETECTED: "//  &
                              "Import Fields not at correct time",      &
                              line=__LINE__, file=FILENAME,             &
                              rcToReturn=rc)
        return
      end if
      end if

!-----------------------------------------------------------------------
!     Check fields in the importState (slow time step)
!-----------------------------------------------------------------------

      if (models(Iriver)%modActive) then
        call ESMF_StateGet(importState, itemName="rdis",                  &
                           field=field, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
            line=__LINE__, file=FILENAME)) return

        atCorrectTime = NUOPC_IsAtTime(field, startTime, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
            line=__LINE__, file=FILENAME)) return

        if (.not. atCorrectTime) then
          call ESMF_LogSetError(ESMF_RC_ARG_BAD,&
                                msg="NUOPC INCOMPATIBILITY DETECTED: "//  &
                                "Import Fields not at correct time",      &
                                line=__LINE__, file=FILENAME,             &
                                rcToReturn=rc)
          return
        end if
      end if
    end subroutine OCN_CheckImport

    subroutine OCN_SetGridArrays(gcomp, petCount, localPet, rc)
      use mod_mit_gcm, only : xC, yC, xG, yG, maskC, maskW, maskS, rA
      implicit none

      type(ESMF_GridComp), intent(inout) :: gcomp
      integer, intent(in) :: localPet
      integer, intent(in) :: petCount
      integer, intent(inout) :: rc

      integer :: i, j, k, m, n, p, nr, bi, bj, iG, jG
      integer :: localDECount, tile, nt, nl
      character(ESMF_MAXSTR) :: name
      integer, allocatable :: myList(:), allList(:), petMap(:), deMap(:)
      type(ESMF_DELayout) :: delayout

      integer(ESMF_KIND_I4), pointer :: ptrM(:,:)
      real(ESMF_KIND_R8), pointer :: ptrX(:,:), ptrY(:,:), ptrA(:,:)
      character(ESMF_MAXSTR) :: cname

      type(ESMF_VM) :: vm
      type(ESMF_Array) :: arrX, arrY, arrM, arrA
      type(ESMF_StaggerLoc) :: staggerLoc
      type(ESMF_DistGrid) :: distGrid
      integer, allocatable :: deBlockList(:,:,:)

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Get gridded component
!-----------------------------------------------------------------------

      call ESMF_GridCompGet(gcomp, vm=vm, name=cname, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Tiles of MITgcm: owner of each tile, blank tiles given in turn to
!     the PETs, one DE for each tile
!-----------------------------------------------------------------------

      fNx = enea_fNx
      fNy = enea_fNy
      nt = enea_nTiles
      nl = nSx*nSy

      allocate(myList(nl), allList(nl*petCount))
      k = 0
      do bj = 1, nSy
        do bi = 1, nSx
          k = k+1
          myList(k) = enea_myTile(bi,bj)
        end do
      end do
      call ESMF_VMAllGather(vm, sendData=myList, recvData=allList,      &
                            count=nl, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      if (allocated(tileOwner)) deallocate(tileOwner)
      allocate(tileOwner(nt), petMap(nt), deBlockList(2,2,nt))
      tileOwner = -1
      do k = 1, nl*petCount
        tileOwner(allList(k)) = (k-1)/nl
      end do
      n = 0
      do tile = 1, nt
        if (tileOwner(tile) < 0) then
          petMap(tile) = mod(n, petCount)
          n = n+1
        else
          petMap(tile) = tileOwner(tile)
        end if
        deBlockList(1,1,tile) = enea_tBaseX(tile)+1
        deBlockList(1,2,tile) = enea_tBaseX(tile)+sNx
        deBlockList(2,1,tile) = enea_tBaseY(tile)+1
        deBlockList(2,2,tile) = enea_tBaseY(tile)+sNy
      end do
      if (localPet == 0) then
        write(*,'(A,2I6,A,I6,A,I6,A)') ' OCN - domain ', fNx, fNy,      &
              ', ', nt, ' tiles, ', n, ' blank'
      end if

!-----------------------------------------------------------------------
!     Create ESMF DistGrid based on model domain decomposition
!-----------------------------------------------------------------------

      delayout = ESMF_DELayoutCreate(petMap=petMap, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      distGrid = ESMF_DistGridCreate(minIndex=(/ 1, 1 /),               &
                                     maxIndex=(/ fNx, fNy /),           &
                                     deBlockList=deBlockList,           &
                                     delayout=delayout,                 &
                                     rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Local DEs: their tile and its (bi,bj) in MITgcm
!-----------------------------------------------------------------------

      call ESMF_DELayoutGet(delayout, localDeCount=localDECount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      allocate(deMap(localDECount))
      call ESMF_DELayoutGet(delayout, localDeToDeMap=deMap, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      if (allocated(deTile)) deallocate(deTile, deBi, deBj)
      allocate(deTile(0:localDECount-1), deBi(0:localDECount-1),        &
               deBj(0:localDECount-1))
      deBi = 0
      deBj = 0
      do j = 0, localDECount-1
        deTile(j) = deMap(j+1)+1
        do bj = 1, nSy
          do bi = 1, nSx
            if (enea_myTile(bi,bj) == deTile(j)) then
              deBi(j) = bi
              deBj(j) = bj
            end if
          end do
        end do
      end do
      if (any(deBi == 0)) then
        call read_blank_grid(rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
      end if
      deallocate(myList, allList, petMap, deBlockList, deMap)

!-----------------------------------------------------------------------
!     Define data structure for component grid
!-----------------------------------------------------------------------

      if (.not. allocated(models(Iocean)%mesh)) then
        allocate(models(Iocean)%mesh(4))
        models(Iocean)%mesh(1)%gtype = Icross
        models(Iocean)%mesh(2)%gtype = Idot
        models(Iocean)%mesh(3)%gtype = Iupoint
        models(Iocean)%mesh(4)%gtype = Ivpoint
      end if

!-----------------------------------------------------------------------
!     Set staggering type
!-----------------------------------------------------------------------

      do p = 1, 4

      if (models(Iocean)%mesh(p)%gtype == Iupoint) then
        staggerLoc = ESMF_STAGGERLOC_EDGE1
      else if (models(Iocean)%mesh(p)%gtype == Ivpoint) then
        staggerLoc = ESMF_STAGGERLOC_EDGE2
      else if (models(Iocean)%mesh(p)%gtype == Icross) then
        staggerLoc = ESMF_STAGGERLOC_CENTER
      else if (models(Iocean)%mesh(p)%gtype == Idot) then
        staggerLoc = ESMF_STAGGERLOC_CORNER
      end if

!-----------------------------------------------------------------------
!     Create ESMF Grid
!-----------------------------------------------------------------------

      if (p == 1) then
      models(Iocean)%grid = ESMF_GridCreate(distgrid=distGrid,          &
                                            indexflag=ESMF_INDEX_GLOBAL,&
                                            name="ocn_grid2d",          &
                                            rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Allocate coordinates
!-----------------------------------------------------------------------

      call ESMF_GridAddCoord(models(Iocean)%grid,                       &
                             staggerLoc=staggerLoc,                     &
                             rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Allocate items for masking (not for cell corners)
!-----------------------------------------------------------------------

      if (models(Iocean)%mesh(p)%gtype /= Idot) then
      call ESMF_GridAddItem(models(Iocean)%grid,                        &
                            staggerLoc=staggerLoc,                      &
                            itemflag=ESMF_GRIDITEM_MASK,                &
                            rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Set mask value for land and ocean
!-----------------------------------------------------------------------

      models(Iocean)%isLand = 0
      models(Iocean)%isOcean = 1

!-----------------------------------------------------------------------
!     Allocate items for grid area (only for cell center)
!-----------------------------------------------------------------------

      if (models(Iocean)%mesh(p)%gtype == Icross) then
      call ESMF_GridAddItem(models(Iocean)%grid,                        &
                            staggerLoc=staggerLoc,                      &
                            itemflag=ESMF_GRIDITEM_AREA,                &
                            rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Get number of local DEs
!-----------------------------------------------------------------------

      call ESMF_GridGet(models(Iocean)%grid,                            &
                        localDECount=localDECount,                      &
                        rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get pointers and set coordinates for the grid
!-----------------------------------------------------------------------

      do j = 0, localDECount-1
      call ESMF_GridGetCoord(models(Iocean)%grid,                       &
                             localDE=j,                                 &
                             staggerLoc=staggerLoc,                     &
                             coordDim=1,                                &
                             farrayPtr=ptrX,                            &
                             rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_GridGetCoord(models(Iocean)%grid,                       &
                             localDE=j,                                 &
                             staggerLoc=staggerLoc,                     &
                             coordDim=2,                                &
                             farrayPtr=ptrY,                            &
                             rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      if (models(Iocean)%mesh(p)%gtype /= Idot) then
      call ESMF_GridGetItem (models(Iocean)%grid,                       &
                             localDE=j,                                 &
                             staggerLoc=staggerLoc,                     &
                             itemflag=ESMF_GRIDITEM_MASK,               &
                             farrayPtr=ptrM,                            &
                             rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end if

      if (models(Iocean)%mesh(p)%gtype == Icross) then
      call ESMF_GridGetItem (models(Iocean)%grid,                       &
                             localDE=j,                                 &
                             staggerLoc=staggerLoc,                     &
                             itemflag=ESMF_GRIDITEM_AREA,               &
                             farrayPtr=ptrA,                            &
                             rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Debug: write size of pointers
!-----------------------------------------------------------------------

      name = GRIDDES(models(Iocean)%mesh(p)%gtype)

      if (debugLevel > 0) then
        write(*,30) localPet, 0, adjustl("PTR/OCN/GRD/"//name),         &
                    lbound(ptrX, dim=1), ubound(ptrX, dim=1),           &
                    lbound(ptrX, dim=2), ubound(ptrX, dim=2)
      end if

!-----------------------------------------------------------------------
!     Fill the pointers
!-----------------------------------------------------------------------

      bi = deBi(j)
      bj = deBj(j)
      tile = deTile(j)
      if (bi == 0) then
        ! blank tile: all land, coordinates from the grid files
        do n = 1, sNy
          do m = 1, sNx
            iG = enea_tBaseX(tile)+m
            jG = enea_tBaseY(tile)+n
            select case (models(Iocean)%mesh(p)%gtype)
            case (Idot)
              ptrX(iG,jG) = blankLonG(iG,jG)
              ptrY(iG,jG) = blankLatG(iG,jG)
            case (Icross)
              ptrX(iG,jG) = blankLonC(iG,jG)
              ptrY(iG,jG) = blankLatC(iG,jG)
              ptrM(iG,jG) = models(Iocean)%isLand
              ptrA(iG,jG) = 1.0d0
            case (Iupoint)
              ptrX(iG,jG) = blankLonG(iG,jG)
              ptrY(iG,jG) = blankLatC(iG,jG)
              ptrM(iG,jG) = models(Iocean)%isLand
            case (Ivpoint)
              ptrX(iG,jG) = blankLonC(iG,jG)
              ptrY(iG,jG) = blankLatG(iG,jG)
              ptrM(iG,jG) = models(Iocean)%isLand
            end select
          end do
        end do
      else if (models(Iocean)%mesh(p)%gtype == Idot) then
        do n = 1, sNy
          do m = 1, sNx
            iG = enea_tBaseX(tile)+m
            jG = enea_tBaseY(tile)+n
            ptrX(iG,jG) = xG(m,n,bi,bj)
            ptrY(iG,jG) = yG(m,n,bi,bj)
          end do
        end do
      else if (models(Iocean)%mesh(p)%gtype == Icross) then
        do n = 1, sNy
          do m = 1, sNx
            iG = enea_tBaseX(tile)+m
            jG = enea_tBaseY(tile)+n
            ptrX(iG,jG) = xC(m,n,bi,bj)
            ptrY(iG,jG) = yC(m,n,bi,bj)
            ptrM(iG,jG) = int(maskC(m,n,1,bi,bj))
            ptrA(iG,jG) = rA(m,n,bi,bj)
          end do
        end do
      else if (models(Iocean)%mesh(p)%gtype == Iupoint) then
        do n = 1, sNy
          do m = 1, sNx
            iG = enea_tBaseX(tile)+m
            jG = enea_tBaseY(tile)+n
            ptrX(iG,jG) = xG(m,n,bi,bj)
            ptrY(iG,jG) = yC(m,n,bi,bj)
            ptrM(iG,jG) = int(maskW(m,n,1,bi,bj))
          end do
        end do
      else if (models(Iocean)%mesh(p)%gtype == Ivpoint) then
        do n = 1, sNy
          do m = 1, sNx
            iG = enea_tBaseX(tile)+m
            jG = enea_tBaseY(tile)+n
            ptrX(iG,jG) = xC(m,n,bi,bj)
            ptrY(iG,jG) = yG(m,n,bi,bj)
            ptrM(iG,jG) = int(maskS(m,n,1,bi,bj))
          end do
        end do
      end if

      ! The ESMF grid has also the corners on the right and top edges of
      ! the domain, needed by the conservative interpolation
      if (models(Iocean)%mesh(p)%gtype == Idot) then
        if (ubound(ptrX,1) > fNx) then
          ptrX(fNx+1,:) = 2.0d0*ptrX(fNx,:)-ptrX(fNx-1,:)
          ptrY(fNx+1,:) = 2.0d0*ptrY(fNx,:)-ptrY(fNx-1,:)
        end if
        if (ubound(ptrX,2) > fNy) then
          ptrX(:,fNy+1) = 2.0d0*ptrX(:,fNy)-ptrX(:,fNy-1)
          ptrY(:,fNy+1) = 2.0d0*ptrY(:,fNy)-ptrY(:,fNy-1)
        end if
      end if

      if (debugLevel > 0) then
        write(*,30) localPet, j, adjustl("DAT/OCN/GRD/"//name),         &
                    lbound(xG, dim=1), ubound(xG, dim=1),               &
                    lbound(xG, dim=2), ubound(xG, dim=2)
      end if

!-----------------------------------------------------------------------
!     Nullify pointers
!-----------------------------------------------------------------------

      if (associated(ptrY)) then
        nullify(ptrY)
      end if
      if (associated(ptrX)) then
        nullify(ptrX)
      end if
      if (associated(ptrM)) then
        nullify(ptrM)
      end if
      if (associated(ptrA)) then
        nullify(ptrA)
      end if
      end do

!-----------------------------------------------------------------------
!     Assign grid to gridded component
!-----------------------------------------------------------------------

      call ESMF_GridCompSet(gcomp, grid=models(Iocean)%grid, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Debug: write out component grid in VTK format
!-----------------------------------------------------------------------

      if (debugLevel > 1) then
      call ESMF_GridWriteVTK(models(Iocean)%grid,                       &
                         filename="ocean_"//                            &
                         trim(GRIDDES(models(Iocean)%mesh(p)%gtype))//  &
                         "point",                                       &
                         staggerLoc=staggerLoc,                         &
                         rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end if
      end do

!-----------------------------------------------------------------------
!     Collect data from arrays to first PET of the component
!-----------------------------------------------------------------------

      if (models(Iriver)%modActive) then

      i = minloc(models(Iocean)%mesh(:)%gtype, dim=1,                   &
                 mask=(models(Iocean)%mesh(:)%gtype == Icross))

      call ESMF_GridGetCoord(models(Iocean)%grid, coordDim=1,           &
                             staggerloc=ESMF_STAGGERLOC_CENTER,         &
                             array=arrX, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      call ESMF_GridGetCoord(models(Iocean)%grid, coordDim=2,           &
                             staggerloc=ESMF_STAGGERLOC_CENTER,         &
                             array=arrY, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      call ESMF_GridGetItem(models(Iocean)%grid,                        &
                            itemflag=ESMF_GRIDITEM_MASK,                &
                            staggerloc=ESMF_STAGGERLOC_CENTER,          &
                            array=arrM, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      call ESMF_GridGetItem(models(Iocean)%grid,                        &
                            itemflag=ESMF_GRIDITEM_AREA,                &
                            staggerloc=ESMF_STAGGERLOC_CENTER,          &
                            array=arrA, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      if (localPet == 0) then
        allocate(models(Iocean)%mesh(i)%glon(fNx,fNy))
        allocate(models(Iocean)%mesh(i)%glat(fNx,fNy))
        allocate(models(Iocean)%mesh(i)%gmsk(fNx,fNy))
        allocate(models(Iocean)%mesh(i)%gare(fNx,fNy))
      else
        allocate(models(Iocean)%mesh(i)%glon(0,0))
        allocate(models(Iocean)%mesh(i)%glat(0,0))
        allocate(models(Iocean)%mesh(i)%gmsk(0,0))
        allocate(models(Iocean)%mesh(i)%gare(0,0))
      end if

      call ESMF_ArrayGather(arrX, farray=models(Iocean)%mesh(i)%glon,   &
                            rootPet=0, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_ArrayGather(arrY, farray=models(Iocean)%mesh(i)%glat,   &
                            rootPet=0, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_ArrayGather(arrM, farray=models(Iocean)%mesh(i)%gmsk,   &
                            rootPet=0, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_ArrayGather(arrA, farray=models(Iocean)%mesh(i)%gare,   &
                            rootPet=0, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Find location of the rivers
!-----------------------------------------------------------------------

#ifdef HD_SUPPORT
      nr = size(rivers, dim=1)
      do i = 1, nr
        if (rivers(i)%isActive > 0) then
          if (.not. rivers(i)%asIndex) then
            call get_ij(vm, rivers(i)%lon, rivers(i)%lat,               &
                        rivers(i)%iindex, rivers(i)%jindex, rc)
          else
            call get_ll(vm, rivers(i)%iindex, rivers(i)%jindex,         &
                        rivers(i)%lon, rivers(i)%lat, rc)
          end if
          if (ESMF_LogFoundError(rcToCheck=rc,                          &
                                 msg=ESMF_LOGERR_PASSTHRU,              &
                                 line=__LINE__, file=FILENAME)) return

          rivers(i)%rootPet = findPet(vm, rivers(i)%iindex,             &
                                      rivers(i)%jindex, rc)

          if (localPet == 0) then
            write(*,20) i, rivers(i)%eRadius,                &
                        rivers(i)%lon, rivers(i)%lat,        &
                        rivers(i)%iindex, rivers(i)%jindex,  &
                        rivers(i)%rootPet, 'ACTIVE'
          end if
        else
          if (.not. rivers(i)%asIndex) then
            rivers(i)%iindex = ZERO_I4
            rivers(i)%jindex = ZERO_I4
            rivers(i)%rootPet = ZERO_I4
          else
            rivers(i)%lon = ZERO_R8
            rivers(i)%lat = ZERO_R8
            rivers(i)%rootPet = ZERO_I4
          end if

          if (localPet == 0) then
            write(*,20) i, rivers(i)%eRadius,                 &
                        rivers(i)%lon, rivers(i)%lat,         &
                        rivers(i)%iindex, rivers(i)%jindex,   &
                        rivers(i)%rootPet, 'NOT ACTIVE!'
          end if
        end if
      end do

!-----------------------------------------------------------------------
!     Map ocean grid points to rivers defined by RTM component
!-----------------------------------------------------------------------

      call map_rivers(vm, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

#endif
      end if

!-----------------------------------------------------------------------
!     Format definition
!-----------------------------------------------------------------------

 20   format(" RIVER(",I2.2,") - ",3F8.2," [",I3.3,":",I3.3,"] - ",I4," ",A)
 30   format(" PET(",I4.4,") - DE(",I2.2,") - ", A20, " : ", 4I8)

    end subroutine OCN_SetGridArrays

    subroutine OCN_SetStates(gcomp, rc)
      implicit none

      type(ESMF_GridComp), intent(in) :: gcomp
      integer, intent(out) :: rc

      integer :: i, j, k, itemCount, localDECount, localPet, petCount
      character(ESMF_MAXSTR), allocatable :: itemNameList(:)
      real(ESMF_KIND_R8), dimension(:,:), pointer :: ptr2d

      type(ESMF_VM) :: vm
      type(ESMF_Field) :: field
      type(ESMF_ArraySpec) :: arraySpec
      type(ESMF_StaggerLoc) :: staggerLoc
      type(ESMF_State) :: importState, exportState

!-----------------------------------------------------------------------
!     Get information about gridded component
!-----------------------------------------------------------------------

      call ESMF_GridCompGet(gcomp, importState=importState,             &
                            exportState=exportState, vm=vm, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
          line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Set array descriptor
!-----------------------------------------------------------------------

      call ESMF_ArraySpecSet(arraySpec, typekind=ESMF_TYPEKIND_R8,      &
                             rank=2, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get number of local DEs
!-----------------------------------------------------------------------

      call ESMF_GridGet(models(Iocean)%grid,                            &
                        localDECount=localDECount,                      &
                        rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get list of export fields
!-----------------------------------------------------------------------

      call ESMF_StateGet(exportState, itemCount=itemCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      if (.not. allocated(itemNameList)) then
        allocate(itemNameList(itemCount))
      end if
      call ESMF_StateGet(exportState, itemNameList=itemNameList, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Create export fields
!-----------------------------------------------------------------------

      do i = 1, itemCount
      k = get_varid(models(Iocean)%exportField, trim(itemNameList(i)))

!-----------------------------------------------------------------------
!     Set staggering type
!-----------------------------------------------------------------------

      if (models(Iocean)%exportField(k)%gtype == Iupoint) then
        staggerLoc = ESMF_STAGGERLOC_EDGE1
      else if (models(Iocean)%exportField(k)%gtype == Ivpoint) then
        staggerLoc = ESMF_STAGGERLOC_EDGE2
      else if (models(Iocean)%exportField(k)%gtype == Icross) then
        staggerLoc = ESMF_STAGGERLOC_CENTER
      else if (models(Iocean)%exportField(k)%gtype == Idot) then
        staggerLoc = ESMF_STAGGERLOC_CORNER
      end if

!-----------------------------------------------------------------------
!     Create field
!-----------------------------------------------------------------------

      field = ESMF_FieldCreate(models(Iocean)%grid,                     &
                               arraySpec,                               &
                               staggerloc=staggerLoc,                   &
                               indexflag=ESMF_INDEX_GLOBAL,             &
                               name=trim(itemNameList(i)),              &
                               rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Put initial data into state
!-----------------------------------------------------------------------

      do j = 0, localDECount-1

!-----------------------------------------------------------------------
!     Get pointer from field
!-----------------------------------------------------------------------

      call ESMF_FieldGet(field, localDe=j, farrayPtr=ptr2d, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Initialize pointer
!-----------------------------------------------------------------------

      ptr2d = MISSING_R8

!-----------------------------------------------------------------------
!     Nullify pointer to make sure that it does not point on a random
!     part in the memory
!-----------------------------------------------------------------------

      if (associated(ptr2d)) then
        nullify(ptr2d)
      end if

      end do

!-----------------------------------------------------------------------
!     Add field export state
!-----------------------------------------------------------------------

      call NUOPC_Realize(exportState, field=field, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end do

!-----------------------------------------------------------------------
!     Deallocate arrays
!-----------------------------------------------------------------------

      if (allocated(itemNameList)) deallocate(itemNameList)

!-----------------------------------------------------------------------
!     Get list of import fields
!-----------------------------------------------------------------------

      call ESMF_StateGet(importState, itemCount=itemCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      if (.not. allocated(itemNameList)) then
        allocate(itemNameList(itemCount))
      end if
      call ESMF_StateGet(importState, itemNameList=itemNameList, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Create import fields
!-----------------------------------------------------------------------

      do i = 1, itemCount
      k = get_varid(models(Iocean)%importField, trim(itemNameList(i)))

!-----------------------------------------------------------------------
!     Set staggering type
!-----------------------------------------------------------------------

      if (models(Iocean)%importField(k)%gtype == Iupoint) then
        staggerLoc = ESMF_STAGGERLOC_EDGE1
      else if (models(Iocean)%importField(k)%gtype == Ivpoint) then
        staggerLoc = ESMF_STAGGERLOC_EDGE2
      else if (models(Iocean)%importField(k)%gtype == Icross) then
        staggerLoc = ESMF_STAGGERLOC_CENTER
      else if (models(Iocean)%importField(k)%gtype == Idot) then
        staggerLoc = ESMF_STAGGERLOC_CORNER
      end if

!-----------------------------------------------------------------------
!     Create field
!-----------------------------------------------------------------------

      field = ESMF_FieldCreate(models(Iocean)%grid,                     &
                               arraySpec,                               &
                               totalLWidth=(/OLx,OLy/),                 &
                               totalUWidth=(/OLx,OLy/),                 &
                               staggerloc=staggerLoc,                   &
                               indexflag=ESMF_INDEX_GLOBAL,             &
                               name=trim(itemNameList(i)),              &
                               rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Store routehandle to exchage halo region data
!-----------------------------------------------------------------------

      if (i == 1) then
      call ESMF_FieldHaloStore(field, routehandle=rh_halo, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Put data into state
!-----------------------------------------------------------------------

      do j = 0, localDECount-1

!-----------------------------------------------------------------------
!     Get pointer from field
!-----------------------------------------------------------------------

      call ESMF_FieldGet(field, localDe=j, farrayPtr=ptr2d, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Initialize pointer
!-----------------------------------------------------------------------

      ptr2d = MISSING_R8

!-----------------------------------------------------------------------
!     Nullify pointer to make sure that it does not point on a random
!     part in the memory
!-----------------------------------------------------------------------

      if (associated(ptr2d)) then
        nullify(ptr2d)
      end if

      end do

!-----------------------------------------------------------------------
!     Add field import state
!-----------------------------------------------------------------------

      call NUOPC_Realize(importState, field=field, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end do

!-----------------------------------------------------------------------
!     Deallocate arrays
!-----------------------------------------------------------------------

      if (allocated(itemNameList)) deallocate(itemNameList)

    end subroutine OCN_SetStates

    subroutine OCN_ModelAdvance(gcomp, rc)
      use mod_mit_gcm, only : deltaT

      implicit none

      type(ESMF_GridComp) :: gcomp
      integer, intent(out) :: rc

      real(ESMF_KIND_R8) :: trun
      integer :: localPet, petCount, phase
      character(ESMF_MAXSTR) :: str1, str2
      integer :: iter

      type(ESMF_VM) :: vm
      type(ESMF_Clock) :: clock
      type(ESMF_TimeInterval) :: timeStep
      type(ESMF_Time) :: startTime, stopTime, currTime
      type(ESMF_State) :: importState, exportState

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Get gridded component
!-----------------------------------------------------------------------

      call ESMF_GridCompGet(gcomp, clock=clock, importState=importState,&
                            exportState=exportState, currentPhase=phase,&
                            vm=vm, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get start, stop and current time and time step
!-----------------------------------------------------------------------

      call ESMF_ClockGet(clock, timeStep=timeStep, startTime=startTime, &
                         stopTime=stopTime, currTime=currTime, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get time interval
!-----------------------------------------------------------------------

      call ESMF_TimeIntervalGet(timeStep, s_r8=trun, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Debug: write time information
!-----------------------------------------------------------------------

      iter = int(trun/deltaT,kind(iter))

      if (debugLevel >= 0 .and. localPet == 0) then
        call ESMF_TimeGet(currTime,                                     &
                          timeStringISOFrac=str1, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return

        call ESMF_TimeGet(currTime+timeStep,                            &
                          timeStringISOFrac=str2, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return

        if (debugLevel == 0) then
          write(*,40) trim(str1), trim(str2), phase
        else
          write(*,50) trim(str1), trim(str2), phase, dble(iter)
        end if
      end if

!-----------------------------------------------------------------------
!     Get import fields
!-----------------------------------------------------------------------

      if ((currTime /= startTime) .or. restarted) then
        call OCN_Get(gcomp, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Run OCN component
!-----------------------------------------------------------------------

      if ( iter > 0 ) then
        call MIT_RUN(iter, iLoop, myTime, myIter, myThid)

!-----------------------------------------------------------------------
!     Put export fields
!-----------------------------------------------------------------------

        call OCN_Put(gcomp, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                               line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Formats
!-----------------------------------------------------------------------

 40   format(' Running OCN Component: ',A,' --> ',A,' Phase: ',I1)
 50   format(' Running OCN Component: ',A,' --> ',A,' Phase: ',I1,      &
             ' [', E12.2, ']')

    end subroutine OCN_ModelAdvance

    subroutine OCN_SetFinalize(gcomp, importState, exportState,       &
                               clock, rc)
      implicit none

      type(ESMF_GridComp) :: gcomp
      type(ESMF_State) :: importState
      type(ESMF_State) :: exportState
      type(ESMF_Clock) :: clock
      integer, intent(out) :: rc

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Call model finalize routines
!-----------------------------------------------------------------------

      call MIT_FINALIZE(myTime, myIter, myThid)

    end subroutine OCN_SetFinalize

    subroutine OCN_Get(gcomp, rc)
      use mpi
      use mod_mit_gcm, only : ustress_ESMF, vstress_ESMF, hflux_ESMF,   &
                              sflux_ESMF, swflux_ESMF, atemp_ESMF,      &
                              aqh_ESMF, lwflux_ESMF, evap_ESMF,         &
                              wspeed_ESMF, precip_ESMF, runoff_ESMF,    &
                              swdown_ESMF, lwdown_ESMF, apressure_ESMF, &
                              snowprecip_ESMF, uwind_ESMF, vwind_ESMF,  &
                              hl_ESMF, hs_ESMF
      use mod_mit_gcm, only : what_is_in_ESMF
      use mod_mit_gcm, only : HAS_ESMF_USTRESS, HAS_ESMF_VSTRESS,   &
              HAS_ESMF_HFLUX, HAS_ESMF_SFLUX, HAS_ESMF_SWFLUX,      &
              HAS_ESMF_UWIND, HAS_ESMF_VWIND, HAS_ESMF_WSPEED,      &
              HAS_ESMF_ATEMP, HAS_ESMF_AQH, HAS_ESMF_LWFLUX,        &
              HAS_ESMF_EVAP, HAS_ESMF_PRECIP, HAS_ESMF_SNOWPRECIP,  &
              HAS_ESMF_SWDOWN, HAS_ESMF_LWDOWN, HAS_ESMF_APRESSURE, &
              HAS_ESMF_SHFX, HAS_ESMF_LHFX, HAS_ESMF_RUNOFF
      use mod_mit_gcm, only : xG, yG

      implicit none

      type(ESMF_GridComp) :: gcomp
      integer, intent(out) :: rc

      integer :: i, j, ii, jj, bi, bj, iG, jG, imax, jmax, nr
      integer :: id, iunit
      integer :: iyear, iday, imonth, ihour, iminute, isec
      integer :: localPet, petCount, itemCount, localDECount
      integer :: comm !, ierr, is_ok, all_ok
      character(ESMF_MAXSTR) :: cname, ofile
      character(ESMF_MAXSTR), allocatable :: itemNameList(:)
      real(ESMF_KIND_R8) :: sfac, addo
      real(ESMF_KIND_R8), pointer :: ptr(:,:)
#ifdef CHYM_SUPPORT
      real(ESMF_KIND_R8), allocatable :: farrayDst(:,:)
#endif

      type(ESMF_VM) :: vm
      type(ESMF_Clock) :: clock
      type(ESMF_Time) :: currTime
      type(ESMF_Field) :: field
      type(ESMF_State) :: importState
      type(ESMF_StateItem_Flag), allocatable :: itemTypeList(:)

      rc = ESMF_SUCCESS
      WHAT_IS_IN_ESMF(:) = .false.

!-----------------------------------------------------------------------
!     Get gridded component
!-----------------------------------------------------------------------

      call ESMF_GridCompGet(gcomp, name=cname, clock=clock,             &
                            importState=importState, vm=vm, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount,         &
                      mpiCommunicator=comm, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get current time
!-----------------------------------------------------------------------

      if (debugLevel > 2) then
      call ESMF_ClockGet(clock, currTime=currTime, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      call ESMF_TimeGet(currTime, yy=iyear, mm=imonth,                  &
                        dd=iday, h=ihour, m=iminute, s=isec, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Get number of local DEs
!-----------------------------------------------------------------------

      call ESMF_GridGet(models(Iocean)%grid,                            &
                        localDECount=localDECount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get list of import fields
!-----------------------------------------------------------------------

      call ESMF_StateGet(importState, itemCount=itemCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      if (.not. allocated(itemNameList)) then
        allocate(itemNameList(itemCount))
      end if
      if (.not. allocated(itemTypeList)) then
        allocate(itemTypeList(itemCount))
      end if
      call ESMF_StateGet(importState, itemNameList=itemNameList,        &
                         itemTypeList=itemTypeList, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

#ifdef CHYM_SUPPORT
!-----------------------------------------------------------------------
!     First time in: locate the rivers from the river mask and map them
!     to the ocean grid. This must come before the loop on the fields:
!     ESMF gives the names in alphabetical order, rdis before rmsk.
!-----------------------------------------------------------------------

      if (firstT .and. models(Iriver)%modActive) then
        if (riverOpt == 1) then
          call ESMF_LogSetError(ESMF_FAILURE, rcToReturn=rc,            &
               msg='riverOpt == 1 is not supported by MITgcm')
          return
        end if

        call ESMF_StateGet(importState, 'rmsk', field, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
        do j = 0, localDECount-1
          call ESMF_FieldGet(field, localDE=j, farrayPtr=ptr, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                                 line=__LINE__, file=FILENAME)) return
          where (isnan(ptr)) ptr = MISSING_R8
          nullify(ptr)
        end do
        if (localPet .eq. 0) then
          allocate (farrayDst(fNx,fNy))
        else
          allocate (farrayDst(1,1))
        end if
        call ESMF_FieldGather(field, farrayDst, rootPet=0, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
        call init_rivers(vm, farrayDst, fNx, fNy, rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                               line=__LINE__, file=FILENAME)) return
        call map_rivers(vm, rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,&
                               line=__LINE__, file=FILENAME)) return
        nr = size(rivers, dim=1)
        allocate(rdisall(nr), rdisloc(nr))
        do ii = 1, nr
          if (rivers(ii)%isActive > 0) then
            rivers(ii)%rootPet = findPet(vm, rivers(ii)%iindex, &
                                         rivers(ii)%jindex, rc)
            if ( localPet == 0 ) then
              write(*,20) ii, rivers(ii)%mapSize,           &
                      rivers(ii)%eRadius,                   &
                      rivers(ii)%lon, rivers(ii)%lat,       &
                      rivers(ii)%iindex, rivers(ii)%jindex, &
                      rivers(ii)%rootPet, 'ACTIVE'
            end if
          end if
        end do
        if (localPet == 0) then
          write(*,'(A,I6,A,F8.1,A,F8.1,A)') ' RIVERS - ',           &
            count(rivers(:)%isActive > 0), ' active, radius ',      &
            minval(rivers(:)%eRadius, mask=rivers(:)%isActive > 0), &
            ' - ',                                                  &
            maxval(rivers(:)%eRadius, mask=rivers(:)%isActive > 0), &
            ' km'
        end if
        deallocate(farrayDst)
        firstT = .false.
      end if
#endif

!-----------------------------------------------------------------------
!     Loop over excahange fields
!-----------------------------------------------------------------------

      do i = 1, itemCount

      id = get_varid(models(Iocean)%importField, itemNameList(i))

!-----------------------------------------------------------------------
!     Get field
!-----------------------------------------------------------------------

      call ESMF_StateGet(importState, trim(itemNameList(i)),            &
                         field, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Perform halo region update
!-----------------------------------------------------------------------

      call ESMF_FieldHalo(field, routehandle=rh_halo,                   &
                          checkflag=.false., rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Loop over decomposition elements (DEs)
!-----------------------------------------------------------------------

      do j = 0, localDECount-1

!-----------------------------------------------------------------------
!     Get pointer /from field
!-----------------------------------------------------------------------

      call ESMF_FieldGet(field, localDE=j, farrayPtr=ptr, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Debug: write size of pointers
!-----------------------------------------------------------------------

      if (debugLevel > 1) then
      write(*,60) localPet, j, adjustl("PTR/OCN/IMP/"//itemNameList(i)),&
                  lbound(ptr, dim=1), ubound(ptr, dim=1),               &
                  lbound(ptr, dim=2), ubound(ptr, dim=2)
      write(*,60) localPet, j, adjustl("IND/OCN/IMP/"//itemNameList(i)),&
                  lbound(ustress_ESMF, dim=1),                          &
                  ubound(ustress_ESMF, dim=1),                          &
                  lbound(ustress_ESMF, dim=2),                          &
                  ubound(ustress_ESMF, dim=2)
      end if

!-----------------------------------------------------------------------
!     Put data to OCN component variable
!-----------------------------------------------------------------------

      sfac = models(Iocean)%importField(id)%scale_factor
      addo = models(Iocean)%importField(id)%add_offset

      bi = deBi(j)
      bj = deBj(j)
      imax = fNx+1
      jmax = fNy+1
      if (bi == 0) cycle     ! blank tile: nothing in MITgcm

      where (isnan(ptr)) ptr = MISSING_R8

      !is_ok = 1
      !if ( all(ptr(:,:) > TOL_R8) ) then
      !  is_ok = 0
      !end if
      !call mpi_allreduce(is_ok, all_ok, 1, mpi_integer, mpi_sum, comm, ierr)
      !if ( is_ok == 0 ) then
      !  rc = ESMF_RC_PTR_BAD
      !  call ESMF_LogSetError(ESMF_RC_ARG_BAD,                          &
      !                        msg="COMMUNICATION PROBLEM: EMPTY FIELD: "&
      !                        //trim(adjustl(itemNameList(i))),         &
      !                        line=__LINE__, file=FILENAME,             &
      !                        rcToReturn=rc)
      !  return
      !end if

      select case (trim(adjustl(itemNameList(i))))
      case ('taux')
        WHAT_IS_IN_ESMF(HAS_ESMF_USTRESS) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              ustress_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('tauy')
        WHAT_IS_IN_ESMF(HAS_ESMF_VSTRESS) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              vstress_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('lhfx')
        WHAT_IS_IN_ESMF(HAS_ESMF_LHFX) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              hl_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('shfx')
        WHAT_IS_IN_ESMF(HAS_ESMF_SHFX) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              hs_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('nflx')
        WHAT_IS_IN_ESMF(HAS_ESMF_HFLUX) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              hflux_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('nflz')
        WHAT_IS_IN_ESMF(HAS_ESMF_HFLUX) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              hflux_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('sflx')
        WHAT_IS_IN_ESMF(HAS_ESMF_SFLUX) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              sflux_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('swrd')
        WHAT_IS_IN_ESMF(HAS_ESMF_SWFLUX) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              swflux_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('wndu')
        WHAT_IS_IN_ESMF(HAS_ESMF_UWIND) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              uwind_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('wndv')
        WHAT_IS_IN_ESMF(HAS_ESMF_VWIND) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              vwind_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('wspd')
        WHAT_IS_IN_ESMF(HAS_ESMF_WSPEED) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              wspeed_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('tsfc')
        WHAT_IS_IN_ESMF(HAS_ESMF_ATEMP) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              atemp_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('qsfc')
        WHAT_IS_IN_ESMF(HAS_ESMF_AQH) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              aqh_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('lwrd')
        WHAT_IS_IN_ESMF(HAS_ESMF_LWFLUX) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              lwflux_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('evap')
        WHAT_IS_IN_ESMF(HAS_ESMF_EVAP) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              evap_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('prec')
        WHAT_IS_IN_ESMF(HAS_ESMF_PRECIP) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              precip_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('snow')
        WHAT_IS_IN_ESMF(HAS_ESMF_SNOWPRECIP) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              snowprecip_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('dswr')
        WHAT_IS_IN_ESMF(HAS_ESMF_SWDOWN) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              swdown_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('dlwr')
        WHAT_IS_IN_ESMF(HAS_ESMF_LWDOWN) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              lwdown_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('psfc')
        WHAT_IS_IN_ESMF(HAS_ESMF_APRESSURE) = .true.
        do jj = 1-OLy, sNy+OLy
          do ii = 1-OLx, sNx+OLx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            if ((iG > 0 .and. iG < imax) .and.                          &
                (jG > 0 .and. jG < jmax) .and. ptr(iG,jG) < TOL_R8) then
              apressure_ESMF(ii,jj,bi,bj) = (ptr(iG,jG)*sfac)+addo
            end if
          end do
        end do
      case ('rdis')
        ! applied below, once for all the DEs
        WHAT_IS_IN_ESMF(HAS_ESMF_RUNOFF) = .true.
      end select

!-----------------------------------------------------------------------
!     Debug: write field in ASCII format
!-----------------------------------------------------------------------

      if (debugLevel == 4) then
        write(ofile,70) 'ocn_import', trim(itemNameList(i)),            &
                        iyear, imonth, iday, ihour, localPet, j
        iunit = localPet*10
        open(unit=iunit, file=trim(ofile)//'.txt')
        call print_matrix(uwind_ESMF(:,:,bi,bj), 1-OLx, sNx+OLx,          &
                          1-OLy, sNy+OLy, 1, 1,                         &
                          localPet, iunit, "PTR/OCN/IMP")
        close(unit=iunit)
      end if

!-----------------------------------------------------------------------
!     Nullify pointer to make sure that it does not point on a random
!     part in the memory
!-----------------------------------------------------------------------

      if (associated(ptr)) then
        nullify(ptr)
      end if

      end do

!-----------------------------------------------------------------------
!     River discharge: one call for all the DEs (it has collectives)
!-----------------------------------------------------------------------

      if (trim(adjustl(itemNameList(i))) == 'rdis') then
        call put_river(vm, clock, field, localDECount,                  &
                       models(Iocean)%importField(id)%scale_factor,     &
                       models(Iocean)%importField(id)%add_offset, rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Debug: write field in netCDF format
!-----------------------------------------------------------------------

      if (debugLevel == 3) then
        write(ofile,80) 'ocn_import', trim(itemNameList(i)),            &
                     iyear, imonth, iday, ihour, iminute, isec
        call ESMF_FieldWrite(field, trim(ofile)//'.nc',                 &
                             overwrite=.true., rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
      end if

      end do

!-----------------------------------------------------------------------
!     Deallocate arrays
!-----------------------------------------------------------------------

      if (allocated(itemNameList)) deallocate(itemNameList)
      if (allocated(itemTypeList)) deallocate(itemTypeList)

!-----------------------------------------------------------------------
!     Format definition
!-----------------------------------------------------------------------

#ifdef CHYM_SUPPORT
 20   format(" RIVER(",I4.4,") - ",I5.5,3F8.2, &
             " [",I3.3,":",I3.3,"] - ",I4," ",A)
#endif
 60   format(' PET(',I3,') - DE(',I2,') - ', A20, ' : ', 4I8)
 70   format(A10,'_',A,'_',I4,'-',I2.2,'-',I2.2,'_',I2.2,'_',I4.4,'_',I3.3)
 80   format(A10,'_',A,'_',                                             &
             I4,'-',I2.2,'-',I2.2,'_',I2.2,'_',I2.2,'_',I2.2)

    end subroutine OCN_Get

    subroutine OCN_Put(gcomp, rc)
      use mod_mit_gcm, only : theta, salt, uvel, vvel, etan, maskc
      use mod_mit_gcm, only : R_low, sflux, hflux
      implicit none

      type(ESMF_GridComp) :: gcomp
      integer, intent(out) :: rc

      integer :: bi, bj, iG, jG, imax, jmax
      integer :: i, j, ii, jj, iunit
      integer :: iyear, iday, imonth, ihour, iminute, isec
      integer :: petCount, localPet, itemCount, localDECount
      character(ESMF_MAXSTR) :: cname, ofile
      character(ESMF_MAXSTR), allocatable :: itemNameList(:)
      real(ESMF_KIND_R8), pointer :: ptr(:,:)

      type(ESMF_VM) :: vm
      type(ESMF_Clock) :: clock
      type(ESMF_Time) :: currTime
      type(ESMF_Field) :: field
      type(ESMF_State) :: exportState
      type(ESMF_StateItem_Flag), allocatable :: itemTypeList(:)

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Get gridded component
!-----------------------------------------------------------------------

      call ESMF_GridCompGet(gcomp, name=cname, clock=clock,             &
                            exportState=exportState, vm=vm, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get current time
!-----------------------------------------------------------------------

      if (debugLevel > 2) then
      call ESMF_ClockGet(clock, currTime=currTime, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_TimeGet(currTime, yy=iyear, mm=imonth,                  &
                        dd=iday, h=ihour, m=iminute, s=isec, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return
      end if

!-----------------------------------------------------------------------
!     Get number of local DEs
!-----------------------------------------------------------------------

      call ESMF_GridGet(models(Iocean)%grid,                            &
                        localDECount=localDECount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Get list of export fields
!-----------------------------------------------------------------------

      call ESMF_StateGet(exportState, itemCount=itemCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      if (.not. allocated(itemNameList)) then
        allocate(itemNameList(itemCount))
      end if
      if (.not. allocated(itemTypeList)) then
        allocate(itemTypeList(itemCount))
      end if
      call ESMF_StateGet(exportState, itemNameList=itemNameList,        &
                         itemTypeList=itemTypeList, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Loop over export fields
!-----------------------------------------------------------------------

      do i = 1, itemCount

!-----------------------------------------------------------------------
!     Get export field
!-----------------------------------------------------------------------

      call ESMF_StateGet(exportState, trim(itemNameList(i)),            &
                         field, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Perform halo region update
!-----------------------------------------------------------------------

!      call ESMF_FieldHalo(field, routehandle=rh_halo,                   &
!                          checkflag=.false., rc=rc)
!      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
!                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Loop over decomposition elements (DEs)
!-----------------------------------------------------------------------

      do j = 0, localDECount-1

!-----------------------------------------------------------------------
!     Get pointer
!-----------------------------------------------------------------------

      call ESMF_FieldGet(field, localDE=j, farrayPtr=ptr, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Set initial value to missing
!-----------------------------------------------------------------------

      ptr = MISSING_R8

!-----------------------------------------------------------------------
!     Put data to export field
!-----------------------------------------------------------------------

      bi = deBi(j)
      bj = deBj(j)
      imax = fNx+1
      jmax = fNy+1
      if (bi == 0) cycle     ! blank tile: nothing in MITgcm

      select case (trim(adjustl(itemNameList(i))))
      case ('mask2d')
        do jj = 1, sNy
          do ii = 1, sNx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            ptr(iG,jG) = maskc(ii,jj,1,bi,bj)
          end do
        end do
      case ('depth')
        do jj = 1, sNy
          do ii = 1, sNx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            ptr(iG,jG) = R_low(ii,jj,bi,bj)
          end do
        end do
      case ('sst')
        do jj = 1, sNy
          do ii = 1, sNx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            ptr(iG,jG) = theta(ii,jj,1,bi,bj)
          end do
        end do
      case ('ssfc')
        do jj = 1, sNy
          do ii = 1, sNx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            ptr(iG,jG) = salt(ii,jj,1,bi,bj)
          end do
        end do
      case ('ssh')
        do jj = 1, sNy
          do ii = 1, sNx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            ptr(iG,jG) = etan(ii,jj,bi,bj)
          end do
        end do
      case ('usfc')
        do jj = 1, sNy
          do ii = 1, sNx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            ptr(iG,jG) = uvel(ii,jj,1,bi,bj)
          end do
        end do
      case ('vsfc')
        do jj = 1, sNy
          do ii = 1, sNx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            ptr(iG,jG) = vvel(ii,jj,1,bi,bj)
          end do
        end do
      case ('empmr')
        do jj = 1, sNy
          do ii = 1, sNx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            ptr(iG,jG) = sflux(ii,jj,bi,bj)
          end do
        end do
      case ('lsls')
        do jj = 1, sNy
          do ii = 1, sNx
            iG = enea_tBaseX(deTile(j))+ii
            jG = enea_tBaseY(deTile(j))+jj
            ptr(iG,jG) = hflux(ii,jj,bi,bj)
          end do
        end do
      end select

!-----------------------------------------------------------------------
!     Debug: write field in ASCII format
!-----------------------------------------------------------------------

      if (debugLevel == 4) then
        iunit = localPet
        write(ofile,90) 'ocn_export', trim(itemNameList(i)),            &
                        iyear, imonth, iday, ihour, localPet, j
        open(unit=iunit, file=trim(ofile)//'.txt')
        call print_matrix(ptr, 1, sNx, 1, sNy, 1, 1,                    &
                          localPet, iunit, "PTR/OCN/EXP")
        close(unit=iunit)
      end if

!-----------------------------------------------------------------------
!     Nullify pointer to make sure that it does not point on a random
!     part in the memory
!-----------------------------------------------------------------------

      if (associated(ptr)) then
        nullify(ptr)
      end if

      end do

!-----------------------------------------------------------------------
!     Debug: write field in netCDF format
!-----------------------------------------------------------------------

      if (debugLevel == 3) then
        write(ofile,100) 'ocn_export', trim(itemNameList(i)),           &
                     iyear, imonth, iday, ihour, iminute, isec
        call ESMF_FieldWrite(field, trim(ofile)//'.nc',                 &
                             overwrite=.true., rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
      end if

      end do

!-----------------------------------------------------------------------
!     Deallocate arrays
!-----------------------------------------------------------------------

      if (allocated(itemNameList)) deallocate(itemNameList)
      if (allocated(itemTypeList)) deallocate(itemTypeList)

!-----------------------------------------------------------------------
!     Format definition
!-----------------------------------------------------------------------

 90   format(A10,'_',A,'_',I4,'-',I2.2,'-',I2.2,'_',I2.2,'_',I4.4,'_',I3.3)
 100  format(A10,'_',A,'_',                                             &
             I4,'-',I2.2,'-',I2.2,'_',I2.2,'_',I2.2,'_',I2.2)

    end subroutine OCN_Put

    subroutine put_river(vm, clock, field, localDECount, sfac, addo, rc)
      use mod_mit_gcm, only : runoff_ESMF

      implicit none

      type(ESMF_VM), intent(in) :: vm
      type(ESMF_Clock), intent(in) :: clock
      type(ESMF_Field), intent(in) :: field
      integer, intent(in) :: localDECount
      real(ESMF_KIND_R8), intent(in) :: sfac, addo
      integer, intent(inout) :: rc

      real(ESMF_KIND_R8), pointer :: ptr(:,:)
      real(ESMF_KIND_R8) :: rdis, total
      integer :: i, j, k, r, ii, jj, bi, bj, de, t
      integer :: mm, np, nr, localPet, petCount
      character(ESMF_MAXSTR) :: str

      type(ESMF_Time) :: currTime

      rc = ESMF_SUCCESS

!-----------------------------------------------------------------------
!     Query VM
!-----------------------------------------------------------------------

      call ESMF_VMGet(vm, localPet=localPet, petCount=petCount, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Query clock and time
!-----------------------------------------------------------------------

      call ESMF_ClockGet(clock, currTime=currTime, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      call ESMF_TimeGet(currTime, mm=mm, timeStringISOFrac=str, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

!-----------------------------------------------------------------------
!     Fill array with river discharge data
!-----------------------------------------------------------------------

      ! reinitialize temporary river discharge array
      runoff_ESMF(1-OLx:sNx+OLx,1-OLy:sNy+OLy,1:nSx,1:nSy) = ZERO_R8

      ! get number of rivers
      nr = size(rivers, dim=1)

      ! Each PET reads the discharge of the rivers it owns, from the DE
      ! (tile) of the mouth; a single reduction then gives every PET all
      ! discharges.
      rdisloc = ZERO_R8
      do de = 0, localDECount-1
        if (deBi(de) == 0) cycle
        t = deTile(de)
        call ESMF_FieldGet(field, localDE=de, farrayPtr=ptr, rc=rc)
        if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,  &
                               line=__LINE__, file=FILENAME)) return
        do r = 1, nr
          if (rivers(r)%isActive <= 0) cycle
          if (tileOf(rivers(r)%iindex, rivers(r)%jindex) /= t) cycle
          rdis = ptr(rivers(r)%iindex,rivers(r)%jindex)
          if (rdis < TOL_R8) then
            rdisloc(r) = (rdis*sfac)+addo
          end if
        end do
        nullify(ptr)
      end do
      call ESMF_VMAllReduce(vm, rdisloc, rdisall, nr,                  &
                            ESMF_REDUCE_SUM, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU,    &
                             line=__LINE__, file=FILENAME)) return

      total = ZERO_R8
      do r = 1, nr
        if (rivers(r)%isActive > 0) then
          rdis = rdisall(r)

#ifndef CHYM_SUPPORT
          ! if river data is provided as monthly values (m^3/s), then
          ! overwrite river discharge data
          if (rivers(r)%isActive == 2) then
            rdis = rivers(r)%monfac(mm)
          else
            ! apply monthly correction factor
            rdis = rdis*rivers(r)%monfac(mm)
          end if
#endif
          total = total + rdis
          ! apply as surface boundary condition: distribute the data to
          ! the mapped ocean grid points of each local tile (halo
          ! included); the global indices are converted to local ones
          np = rivers(r)%mapSize
          do bj = 1, nSy
            do bi = 1, nSx
              t = enea_myTile(bi,bj)
              do k = 1, np
                i = int(rivers(r)%mapTable(1,k))
                j = int(rivers(r)%mapTable(2,k))
                ii = i-enea_tBaseX(t)
                jj = j-enea_tBaseY(t)
                if (ii >= 1-OLx .and. ii <= sNx+OLx .and.              &
                    jj >= 1-OLy .and. jj <= sNy+OLy) then
                  runoff_ESMF(ii,jj,bi,bj) = runoff_ESMF(ii,jj,bi,bj)+ &
                                       rdis*rivers(r)%mapTable(3,k)
                end if
              end do
            end do
          end do

          ! print debug info
          if ( localPet == 0 .and. debugLevel > 1 ) then
            write(*,110) r, trim(str), rdis
          end if
        end if
      end do

      ! one summary line per call
      if (localPet == 0) then
        write(*,120) trim(str), count(rivers(:)%isActive > 0), total
      end if

!-----------------------------------------------------------------------
!     Formats
!-----------------------------------------------------------------------

 110  format(' River (',I5.5,') Discharge [',A,'] : ',F15.6)
 120  format(' Rivers Discharge [',A,'] : ',I6,' rivers, total ',F15.3,' m3/s')

    end subroutine put_river

    integer function tileOf(i, j)
      implicit none
      integer, intent(in) :: i, j
!     Tile of the point (i,j) of the domain: tiles are numbered by rows
!     from the south-west corner, also with exch2
      tileOf = ((j-1)/sNy)*(fNx/sNx)+(i-1)/sNx+1
    end function tileOf

    subroutine read_blank_grid(rc)
      implicit none
      integer, intent(inout) :: rc
!     Coordinates of the blank tiles, which MITgcm does not compute: from
!     the grid files of the curvilinear grid, big-endian 32-bit reals
      character(len=8), parameter :: fname(4) = (/ 'LONC.bin', 'LATC.bin', &
                                                   'LONG.bin', 'LATG.bin' /)
      integer :: k, iunit, ios
      rc = ESMF_SUCCESS
      if (allocated(blankLonC)) return
      allocate(blankLonC(fNx,fNy), blankLatC(fNx,fNy))
      allocate(blankLonG(fNx,fNy), blankLatG(fNx,fNy))
      do k = 1, 4
        open(newunit=iunit, file=trim(fname(k)), access='stream',       &
             form='unformatted', convert='big_endian', status='old',    &
             action='read', iostat=ios)
        if (ios == 0) then
          select case (k)
          case (1)
            read(iunit, iostat=ios) blankLonC
          case (2)
            read(iunit, iostat=ios) blankLatC
          case (3)
            read(iunit, iostat=ios) blankLonG
          case (4)
            read(iunit, iostat=ios) blankLatG
          end select
          close(iunit)
        end if
        if (ios /= 0) then
          call ESMF_LogSetError(ESMF_RC_FILE_OPEN, rcToReturn=rc,       &
               msg='blank tiles need the grid file '//trim(fname(k))//  &
                   ' (curvilinear grid, 32-bit big-endian)',            &
               line=__LINE__, file=FILENAME)
          return
        end if
      end do
    end subroutine read_blank_grid

    function findPet(vm, i, j, rc)
      implicit none
      integer :: findPet

      type(ESMF_VM), intent(in) :: vm
      integer, intent(in) :: i, j
      integer, intent(inout) :: rc

!     PET with the point (i,j): the owner of its tile
      rc = ESMF_SUCCESS
      findPet = tileOwner(tileOf(i, j))
    end function findPet

end module mod_esmf_ocn
