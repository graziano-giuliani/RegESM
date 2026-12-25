# Chapter 4: Usage

To run RegESM the user needs two configuration files of the driver, in addition to the ones of the model components:

* the exchange field table, `exfield.tbl`
* the driver configuration file, [namelist.rc](../namelist.rc)

Both must be in the directory where RegESM is run. The files of the RegCM-ES Mediterranean configuration are in the `coupled` directory of [MED12-ocean-mit](https://github.com/graziano-giuliani/MED12-ocean-mit): start from them.

## 4.1 Exchange Field Table (exfield.tbl)

The exchange field table is mainly designed to keep the definition of the exchange fields and attributes (description, units, grid location etc.) associated with them. The table of the RegCM-ES configuration follows.

**ATM-OCN-RTM, RegCM + MITgcm + CHyM:**

```
9 atm2ocn T
psfc:surface_air_pressure:2d:bilinear:cross:cross:Pa:Pa:1.0:0.0:F
taux:eastward_10m_wind_stress:2d:bilinear:cross:cross:N/m2:N/m2:1.0:0.0:F
tauy:northward_10m_wind_stress:2d:bilinear:cross:cross:N/m2:N/m2:1.0:0.0:F
evap:evaporation:2d:conserv2:cross:cross:kg/m^2s:m/s:0.001:0.0:F
prec:total_precipitation:2d:conserv:cross:cross:kg/m^2s:m/s:0.001:0.0:F
lhfx:latent_heat_flux:2d:conserv2:cross:cross:W/m^2:W/m^2:-1.0:0.0:F
shfx:sensible_heat_flux:2d:conserv2:cross:cross:W/m^2:W/m^2:-1.0:0.0:F
swrd:shortwave_radiation:2d:conserv:cross:cross:W/m^2:W/m^2:-1.0:0.0:F
lwrd:longwave_radiation:2d:conserv2:cross:cross:W/m^2:W/m^2:1.0:0.0:F
1 ocn2atm T
sst:sea_surface_temperature:2d:bilinear:cross:cross:C:K:1.0:273.16:F
1 atm2rtm T
rnof:total_runoff:2d:conserv:cross:cross:mm/s:m/s:0.001:0.0:F
2 rtm2ocn F
rmsk:river_mask:2d:neardtos:cross:cross:1:1:1.0:0.0:F
rdis:river_discharge:2d:neardtos:cross:cross:m^3:m^3:1.0:0.0:F
```

For **ATM-OCN** use only the first two sections, with an ocean model compiled to run without rivers. The signs are those of MITgcm: the latent, sensible and shortwave fluxes are positive upward, so their scale factor is -1.

**ATM-OCN-COP and ATM-OCN-RTM-COP:**

The table has the sections of the run without **COP**, as above, plus the fields to be plotted:

```
14 atm2cop T
topo:surface_topography:2d:bilinear:cross:cross:m:m:1.0:0.0:F
mask:land_sea_mask:2d:bilinear:cross:cross:fraction:fraction:1.0:0.0:F
tsfc:surface_air_temperature:2d:bilinear:cross:cross:K:C:1.0:-273.16:F
psfc:surface_air_pressure:2d:bilinear:cross:cross:Pa:mb:0.01:0.0:F
wndu:eastward_10m_wind:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
wndv:northward_10m_wind:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
prec:total_precipitation:2d:conserv:cross:cross:kg/m^2s:mm/day:86400.0:0.0:F
tlev:air_temperature:3d:bilinear:cross:cross:K:C:1.0:-273.16:F
qlev:air_relative_humidity:3d:bilinear:cross:cross:1:1:1.0:0.0:F
ulev:air_wind_u:3d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
vlev:air_wind_v:3d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
wlev:air_wind_w:3d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
cldfrc:cloud_fraction:3d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
cldlwc:cloud_liquid_water_content:3d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
4 ocn2cop T
sst:sea_surface_temperature:2d:bilinear:cross:cross:C:K:1.0:273.16:F
ssh:sea_surface_height:2d:bilinear:cross:cross:m:m:1.0:0.0:F
usfc:x_component_of_surface_current:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
vsfc:y_component_of_surface_current:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
```

To plot also the rivers:

```
1 rtm2cop F
rdis:river_discharge:2d:neardtos:cross:cross:m^3:m^3:1.0:0.0:F
```

**COP** gets the fields on the grid of the source component, without interpolation, but a field sent also to another component must have in the **COP** section the same interpolation type as in the other one. The ATM-OCN, ATM-COP and OCN-COP time step dividers must be the same, the ones with RTM are 1: the river fields are updated once in each driver time step.

### Tables for the untested models

> **Untested in this branch.** The following tables come from the original RegESM. They are for **ROMS**, **HD** and **WAM**, and use the units of the RegCM version of that time: the surface pressure exported by RegCM is now in Pa, not in mb. Other old examples are in [external](../external/README.txt).

**ATM-OCN, ROMS (untested):**

```
6 atm2ocn T
taux:eastward_10m_wind_stress:2d:bilinear:cross:u:N/m2:m2/s2:cf3:0.0:F
tauy:northward_10m_wind_stress:2d:bilinear:cross:v:N/m2:m2/s2:cf3:0.0:F
psfc:surface_air_pressure:2d:bilinear:cross:cross:mb:mb:1.0:0.0:F
swrd:shortwave_radiation:2d:bilinear:cross:cross:W/m^2:Cm/s:cf2:0.0:T
sflx:water_flux_into_sea_water:2d:bilinear:cross:cross:kg/m^2s:m/s:0.001:0.0:T
nflx:surface_heat_flux:2d:bilinear:cross:cross:W/m^2:Cm/s:cf2:0.0:T
1 ocn2atm T
sst:sea_surface_temperature:2d:bilinear:cross:cross:C:K:1.0:273.16:F
```

**ATM-OCN-RTM, ROMS + HD (untested):**

```
6 atm2ocn T
taux:eastward_10m_wind_stress:2d:bilinear:cross:u:N/m2:m2/s2:cf3:0.0:F
tauy:northward_10m_wind_stress:2d:bilinear:cross:v:N/m2:m2/s2:cf3:0.0:F
psfc:surface_air_pressure:2d:bilinear:cross:cross:mb:mb:1.0:0.0:F
swrd:shortwave_radiation:2d:bilinear:cross:cross:W/m^2:Cm/s:cf2:0.0:T
sflx:water_flux_into_sea_water:2d:bilinear:cross:cross:kg/m^2s:m/s:0.001:0.0:T
nflx:surface_heat_flux:2d:bilinear:cross:cross:W/m^2:Cm/s:cf2:0.0:T
1 ocn2atm T
sst:sea_surface_temperature:2d:bilinear:cross:cross:C:K:1.0:273.16:F
2 atm2rtm F
rnof:surface_runoff:2d:bilinear:cross:cross:mm/s:m/s:0.001:0.0:F
snof:subsurface_runoff:2d:bilinear:cross:cross:mm/s:m/s:0.001:0.0:F
1 rtm2ocn F
rdis:river_discharge:2d:nearstod:cross:cross:m^3:m^3:1.0:0.0:F
```

**ATM-WAV, WAM (untested):**

```
2 atm2wav T
wndu:eastward_10m_wind:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
wndv:northward_10m_wind:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
1 wav2atm T
zo:roughness_length:2d:bilinear:cross:cross:m:m:1.0:0.0:F
```

```
2 atm2wav T
wndu:eastward_10m_wind:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
wndv:northward_10m_wind:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
2 wav2atm T
zo:roughness_length:2d:bilinear:cross:cross:m:m:1.0:0.0:F
ustar:friction_velocity:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
```

```
2 atm2wav T
wdir:wind_direction:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
ustr:friction_velocity:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
2 wav2atm T
zo:roughness_length:2d:bilinear:cross:cross:m:m:1.0:0.0:F
```

**ATM-OCN-RTM-WAV, ROMS + HD + WAM (untested):**

```
6 atm2ocn T
taux:eastward_10m_wind_stress:2d:bilinear:cross:u:N/m2:m2/s2:cf3:0.0:F
tauy:northward_10m_wind_stress:2d:bilinear:cross:v:N/m2:m2/s2:cf3:0.0:F
psfc:surface_air_pressure:2d:bilinear:cross:cross:mb:mb:1.0:0.0:F
swrd:shortwave_radiation:2d:bilinear:cross:cross:W/m^2:Cm/s:cf2:0.0:T
sflx:water_flux_into_sea_water:2d:bilinear:cross:cross:kg/m^2s:m/s:0.001:0.0:T
nflx:surface_heat_flux:bilinear:2d:cross:cross:W/m^2:Cm/s:cf2:0.0:T
1 ocn2atm T
sst:sea_surface_temperature:2d:bilinear:cross:cross:C:K:1.0:273.16:F
2 atm2rtm F
rnof:surface_runoff:2d:bilinear:cross:cross:mm/s:m/s:0.001:0.0:F
snof:subsurface_runoff:2d:bilinear:cross:cross:mm/s:m/s:0.001:0.0:F
1 rtm2ocn F
rdis:river_discharge:2d:nearstod:cross:cross:m^3:m^3:1.0:0.0:F
2 atm2wav T
wdir:wind_direction:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
ustr:friction_velocity:2d:bilinear:cross:cross:m/s:m/s:1.0:0.0:F
2 wav2atm T
zo:roughness_length:2d:bilinear:cross:cross:m:m:1.0:0.0:F

```

### Format of the table

As it can be seen from examples, the files have a header section for each coupling direction. In this case the number of field defined in the header must be same with the number of field given after header. Currently, the following coupling directions are supported by **RegESM**.

* **atm2ocn** - sending fields from ATM to OCN (i.e. heat, momentum and fresh water fluxes)
* **atm2rtm** - sending fields from ATM to RTM (runoff)
* **atm2wav** - sending fields from ATM to WAV (i.e. surface wind components), untested
* **atm2cop** - sending fields from ATM to COP (all available 2d/3d fields)
* **ocn2atm** - sending fields from OCN to ATM (sea surface temperature, ice thickness, dynamic masking)
* **ocn2cop** - sending fields from OCN to COP (all available 2d fields)
* **rtm2ocn** - sending fields from RTM to OCN (river discharge and, with CHyM, position of the outlets)
* **rtm2cop** - sending fields from RTM to COP (all available fields)
* **wav2atm** - sending fields from WAV to ATM (surface roughness etc.), untested
* **wav2cop** - sending fields from WAV to COP (all available fields), untested

The next parameter in the header section enables (T) or disables (F) the support of extrapolation (two step interpolation: the type given in the table + nearest neighbour) for the unmapped grid points. In this case, activating the extrapolation support is suggested, except for **rtm2ocn** with the **neardtos** interpolation.

The detail information about the field definitions after the header section can be found in the following table.

| # | Column Name | Description |
|:---:|:---:|:---:|
| **1** | Short Name | The short name for exchange field. See the available exchange field names from following table. |
| **2** | Standard Name | The standard name for exchange field |
| **3** | Dimension of Variable | **2d** for two-dimensional and **3d** for three-dimensional fields |
| **4** | Interpolation Type | The type of interpolation that is used to transfer data form source to destination grid. It can be defined as **bilinear**, **conserv** (first order conservative), **conserv2** (second order conservative), **nearstod**, **neardtos** and **none**. For the heat and water fluxes between ATM and OCN use the conservative types: **conserv2** is smoother, **conserv** never goes outside the range of the source data and must be used for fields which cannot be negative (precipitation, shortwave radiation). Use **conserv** also for the runoff from ATM to **CHyM**. Use **bilinear** for the other fields. With **MITgcm** and **CHyM** use **neardtos** for the RTM fields: each river outlet goes to the nearest sea point of the ocean model, outlets on the same point are summed, and the two grids do not need to match. Outlets more than **RiverMaxDist** km (namelist.rc, default 50) from the ocean model sea are left out. It cannot be used with extrapolation. With **nearstod** an outlet is lost if it is not the nearest one to exactly one isolated ocean point|
| **5** | Source Grid Point | This field basically used to define the location of the source field in the computational grid definition (i.e. Arakawa types). It can be defined as **cross**, **dot**, **u** and **v**. |
| **6** | Destination Grid Point | Same with previous but for destination grid |
| **7** | Source Field Unit | It is just for information. The model does not use this field. The space character is not allowed! |
| **8** | Destination Field Unit | Same with previous but for output field. |
| **9** | Scale Factor | Used for the unit conversion of the exchange field. The source field is multiplied by this scale factor after interpolation. The user can define scale factor as a numerical value or can use following predefined values: **cf1** - rho0*cp (rho0 = 1025.0 kg/m^3 is water density, and cp = 3985.0 J/kg/K is heat capacity ), **cf2** - 1/cf1, **cf3** - 1/rho0. It is also possible to use negative symbol (-) along with the shortcuts such as **–cf1**. |
| **10** | Add Offset | It is used for unit conversion of the exchange filed. The value is added to the source field after applying scale factor. The combination of the **scale factor** and **add offset** can be used to convert the units. It is applied by the destination component, also by **COP** before plotting. |
| **11** | Conservation| It can be **T** or **F**. If it is defined as **True** (**T**), then driver applies the difference of source and destination field integral to the destination field. It can be applied in field basis. In general, it can be activated for heat and mass fluxes. Also note that the custom conservation code is uses global conservation: the same value is added to all the grid points. With the conservative interpolation types it is not needed, use **F**.|

The fields of the exchange, with the units of the source component. The rows are the source, the columns the destination. The ones of **WAV** are untested.

|  | ATM | OCN | RTM | WAV | COP | 
|:---:|:---:|:---:|:---:|:---:|:---:|
| **ATM** | - | **psfc** (Surface Pressure, Pa), **tsfc** (Air Temperature at 2 meter, K), **qsfc** (Specific Humidity at 2 meter, kg/kg), **lwrd** (Net Longwave Radiation, W/m^2), **dlwr** (Downward Longwave Radiation, W/m^2), **lhfx** (Latent Heat Flux, W/m^2), **shfx** (Sensible Heat Flux, W/m^2), **prec** (Total Precipitation, kg/m^2/s), **evap** (Evaporation, kg/m^2/s), **wndu** (Zonal Wind Component at 10 meter, m/s), **wndv** (Meridional Wind Component at 10 meter, m/s), **swrd** (Net Shortwave Radiation, W/m^2), **dswr** (Downward Shortwave Radiation, W/m^2), **taux** (Zonal Surface Wind Stress Component at 10 meter, N/m^2 or Pa), **tauy** (Meridional Surface Wind Stress Component at 10 meter, N/m^2 or Pa), **wspd** (Surface Wind Speed at 10 meter, m/s), **wdir** (Surface Wind Direction at 10 meter, Radian), **ustr** (Surface Frictional Velocity at 10 meter, m/s), **nflx** (Net Surface Heat Flux, W/m^2), **sflx** (Net Surface Freshwater Flux E-P, kg/m^2/s), **snow** (Liquid Water Equivalent of Snow Thickness, kg/m^2) | **rnof** (Total Runoff accumulated in the day and given as daily mean, mm/s) | **wndu** (Zonal Wind Component at 10 meter, m/s), **wndv** (Meridional Wind Component at 10 meter, m/s), **wspd** (Surface Wind Speed at 10 meter, m/s), **wdir** (Surface Wind Direction at 10 meter, Radian), **ustr** (Surface Frictional Velocity at 10 meter, m/s) | ALL + **topo** (Topography, m), **mask** (Lan-sea mask, unitless), **tlev** (Air Temperature in Height Levels, K), **qlev** (Relative Humidity in Height Levels, 0-1), **ulev** (Zonal Wind Component in Height Levels, m/s), **vlev** (Meridional Wind Component in Height Levels, m/s), **wlev** (Vertical Wind Component in Height Levels, m/s), **cldfrc** (Cloud Fraction, 0-1), **cldlwc** (Cloud Liquid Water Content, kg/kg) |
| **OCN** | **sst** (Sea Surface Temperature, degC), **sit** (Sea Ice Thickness, m), **msk** (Dynamic Land-Sea Mask, 0-1) | - | - | - | ALL + **depth** (Bathymetry, m), **mask**, (Land-Sea Mask, 0-1), **ssh** (Sea Surface Height, m), **usfc** (Zonal Component of Surface Current, m/s), **vsfc** (Meridional Component of Surface Current, m/s) |
| **RTM** | - | **rdis** (River Discharge, m^3/s), **rmsk** (Outlets, with their mean discharge, only CHyM) | - | - | ALL |
| **WAV** | **zo** (Surface Roughness Length, m), **ustar** (Surface Frictional Velocity at 10 meter, m/s), **tauw** (Unknown) | - | - | - | ALL |
| **COP** | - | - | - | - | - |

## 4.2 Driver Configuration File (namelist.rc)

The upper level configuration file ([namelist.rc](../namelist.rc)) is mainly responsible for:
 
* Definition of required computing resource (PETs in ESMF convention) for the model components 
	* Number of CPU or cores
	* PET Layout: **sequential** / **concurrent**
	* Coupling Type: **explicit** / **semi-implicit**
* Activating extrapolation support
* Changing debug level
* Enabling addtional performance metrics
* Definition of start, stop, restart time and calendar
* Definition of coupling time step both fast and slow time steps through the use of matrix of coupling time step multiplier to calculate fast and slow time steps for data exchange among the components
* Type of river boundary condition (used only when RTM is activated)
* List of active rivers (along with coordinates, number of source point and monthly correction factors) that is used for the RTM coupling (used only when RTM is activated)
* Name of co-processing Python script (used only when COP is activated) 
* Co-processor component 2d decomposition configuration (used only when COP is activated)
* Definition of height/depth levels for vertical interpolation of 3d fields (used only when COP is activated)  

The detailed explanation of each configuration option can be found in following table:

| # | Option | Description |
|:---:|:---:|:---:|
| **1** | **PETLayoutOption** | It is used to define the execution mode of the coupled model. It can be set as **sequential** or **concurrent**. If **sequential** is selected then model components are triggered by sequential fashion (one after another). In this case, the driver assigns same number of processor to all components using **PETs** options of the configuration file except RTM (sequential code and must be 1) component and physically same PETs will be used by the components with order. If **concurrent** option is selected, then model component run in parallel (each component uses own computing resource or PETs). In this case, PETs are not overlapped and it allows parallel execution of the components. The user also note that the informative output of the model components (basically standard output, stdout) can be mixed due to the race conditions among the independent PETs.|
| **2** | **CouplingType** | It is used to set coupling type: **explicit** and **semi-implicit**. The semi-implicit is only valid for **ATM-OCN** type of coupling. |
| **3** | **PETs** | It is used to define PET distribution of the model components. The number of PETs must be given in a specific order with a space between them. Currently, the order is **ATM**, **OCN**, **RTM**, **WAV** and **COP** respectively. If **sequential** PET layout selected then same number of PET must be given to all components. In contrast to **sequential** execution mode, user might select the **concurrent** type execution in case of running model components in the same time. The number of PETS is assigned to the components based on the given number of processor in the option. The total usage of the PETs will be the sum of PETs defined for components. The **RTM** component is sequential and uses only single processor. If the number of processor sets as -1, then coupler assigns the last PET to the RTM component. The total number of processor used by the job is the sum of **ATM+OCN+WAV+COP**. If the number of processor sets as 1, then coupler uses extra resource also for the RTM component. In this case, total number of processor used by the job is the sum of **ATM+OCN+WAV+COP+1** |
| **4** | **UnmappedFill** | It is used to activate extrapolation for unmapped grid points. It basically aims to handle unaligned land-sea mask among the model components automatically by performing nearest-neighbor type interpolation. It is strongly suggested to keep it activated. Otherwise, user must manually edit land-sea masks of the model components to handle unaligned land-sea masks|
| **5** | **DebugLevel** | It is used to increase level of diagnostic output created by driver. It basically helps to find the source of the possible errors (i.e. wrong grid representation, artifacts in the exchange fields, upper and lower limits of the decomposition elements etc.). Actually, there are five level of debug option and can be in the range of 0-4. **0)** no debug output, **1)** enables minimal debug output from driver component and model only prints informative messages related with the upper and lower bounds of the decomposition elements, name of running components etc., **2)** enables writing grid information of the model components in [VTK](http://www.vtk.org) format. The VTK files can be used to create visualization of the computational grids of the model components. In this case, [ParaView](http://www.paraview.org) and [VisIt](https://visit.llnl.gov) can be used, **3)** enables writing exchange fields to a netCDF file. In this case, files are written to disk in each coupling time step. This option must be use for short runs to check the correctness of the exchange fields. ESMF must be compiled with NetCDF and PIO. It must be used with caution because it creates lots of file (depends on coupling time step, number of active component and number of exchange field). The user also notes that the exchange fields might be in wrong dimension order (transposed) and this is not a bug or error. It is just related to way of storing arrays in ESMF side (ESMF uses right-hand coordinate system). Also note that in this stage, the unit conversion is not applied to the written files, **4)** it is same with the previous level but in this case the exchange fields are written in ASCII format. Due to the limitation of the keeping track of the unit numbers in Fortran, this level might produce corrupted files and it must be used with caution. The user also notes that all the levels also include the previous level of debug output |
| **6** | **EnablePerfCheck** | It enables extra information about driver performance and can be set as **0** (no performance information) and **1** (performance information) |
| **7** | **Calendar** | This configuration option defines the global calendar type used in the time synchronization among the components. The coupled model currently supports three different calendar option: **gregorian**, **noleap** and **360_day**. The driver component basically uses this information to check the components calendars to have a consistent view of the time among the model components. |
| **8** | **StartTime** | It is used to define start time of simulation. It must be consistent among the model components otherwise the driver component triggers an error message and kills all processes |
| **9** | **RestartTime** | It is used to define restart time for the simulation. If start time and restart time differs then driver tries to run the model components in restart mode. It must be consistent among the model components otherwise driver triggers an error message and kills all processes. In this case, [restart.sh](../tools/restart.sh) script of the original RegESM can be used to organize the configuration files of the model components: it does not know CHyM. Also note that this script does not modify the [namelist.rc](../namelist.rc) and user must need to modify it manually |
| **10** | **StopTime** | It is used to define stop time of simulation. It must be consistent among the model components otherwise the driver component triggers an error message and kills all processes |
| **11** | **TimeStep** | This configuration of option is used to set the coupling interval (the slowest one) for model coupling. The model components might interact with each other with different coupling interval (fast vs. slow time step – asynchronous coupling). In this case, **DividerForTStep** configuration option is used to calculate coupling interval among the components |
| **12** | **DividerForTStep** | It is used to calculate coupling interval among the model components. By using this option, user might define different coupling interval for each coupling direction. This is basically required for asynchronous coupling due to the different response time of the model components and their time resolution limitations. For example, **RTM** component runs in daily time scale and there is no reason to couple **RTM** component with **ATM** and **OCN** with time scale less than one day but **ATM** and **OCN** component might be coupled with 3-hour interval. The matrix is used to divide the time step (defined in **TimeStep** option) to calculate the coupling time step for specified directions. For example, if **Time Step** is defined as 1-day and divider matrix is set to 8 for **ATM-OCN** and **OCN-ATM** direction then the coupling step for **ATM-OCN** and **OCN-ATM** interactions will be 3-hours. Also not that **TimeStep** must be defied as slowest time interval in the configuration |
| **13** | **RiverOpt** | It is used to define the type of river discharge handling. The latest version of the code supports two different options: **1)** the rivers are defined as point sources. In this case, the required configuration must be done in the ocean model side, **2)** the rivers can be defined as surface boundary condition (SBC). In this case, the river discharge data coming from **RTM** component is distributed to the ocean surface using an effective radius. Use this option with **MITgcm** and **CHyM**: the radius of each river depends on its mean discharge, given by **CHyM** (R = 12 Q<sup>0.17</sup> − 10 km, Q in m³/s, enlarged when the coast leaves little sea within R, at most 200 km), so that it is about 2 km for 1 m³/s, 30 km for 1500 m³/s and 43 km for 6500 m³/s. With **MITgcm** the discharge is spread over the sea points within R with a weight decreasing with the distance from the mouth (a Gaussian of standard deviation R/2, 0.14 of the central value at R), the total being conserved; with **ROMS** (untested) the weight is uniform. The mean discharge is the variable `dis` of the CHyM static file (see the CHyM_cpl README); without it CHyM_cpl estimates it from the drained area With **HD** (untested) it is defined in the **RiverList** parameter |
| | **RiverMaxDist** | Largest distance in km from an outlet of **CHyM** to the ocean point which gets its water, with the **neardtos** interpolation (default 50). Farther outlets are left out, with a warning |
| **14** | **RiverList** | It is used only with **HD** (untested): with **CHyM** the list is ignored, because the outlets come from the river model, but it must be present in the file. The detailed description of each column in the table is given as follows respectively in the following table. |
| **15** | **CoProcessorScript** | It is used to define visualization pipeline defined by Python script, which is created by [ParaView](http://www.paraview.org) Co-processing plugin |
| **16** | **CoProcessorTile** | It is used to define 2d computational decomposition parameter for **COP**. The number of processor defined in this section must be consistent with the number of processor assgined to **COP** component using **PETs** configuration option |
| | **CoProcessorHaloWidth** | Width of the halo region of the fields sent to **COP** |
| **17** | **AtmLevs** | It defines the height levels, in m above the sea level, for the vertical interpolation of 3d exchange fields coming from **ATM** component. With **RegCM** it works with all the dynamical cores (hydrostatic, non-hydrostatic and MOLOCH) and needs **icopcpl = 1** in the RegCM namelist. Below the lowest model level the value of that level is used |
| **18** | **OcnLevs** | It defines the depth levels for vertical interpolation (from sigma to depth) of 3d exchange fields coming from **OCN** component. This option is not used currently and reserved for future use |

Columns of **RiverList** (only with **HD**, untested):

| Column | Description |
|:---:|:---:|
| **1** | The **river position** index (I,J) or geographic coordinate (LON,LAT) pair. The driver is able to calculate indexes from geographic coordinate |
| **2** | The **river type** can be assgined as **0)** not active, **1)** active via RTM and **2)** active but constant monthly values are used from the table | 
| **3** | The **effective radius** is used along with **RiverOpt = 2** and the unit is in kilometer. It controls the area of extent of the river discharge. |
| **4** | The **river coordinate** is used if **River Type = 0**, then I, J pair must be given. Otherwise LON, LAT is expected. The algorithm finds the closest ocean model grid and distributes the river discharge by using effective radius. |
| **5** | The **river direction** is used only in **ROMS** coupling and **RiverOpt = 1** |
| **6** | The **number of source point for specific river mouth** is used to distribute the river discharge along the source point for same river. The driver basically divides the river discharge to given number to find the discharge of the each individual source point. It is used only in **ROMS** coupling and **RiverOpt = 1** |
| **7** | The **monthly discharge data** is used if **River type = 1**, then these values are assumed as correction factors or weights (one for each river – total count is 12) for simplified bias correction. The weights must be between 0 and 1 to correct seasonal distribution of river discharge. The correction factors can be calculated by comparing river discharges calculated by **RTM** component and observations. If **River type = 2**, then these values are used as monthly river discharge for specified river. In this case, **RTM** component does not provide discharge for these rivers. This option is only for the **RegCM+ROMS+HD** configuration, untested in this branch. |

## 4.3 Running RegESM

The run directory must have the executable, the two files of the driver and all the files of the model components:

| Component | Files |
|---|---|
| Driver | `regesm.x`, `namelist.rc`, `exfield.tbl` |
| RegCM | its namelist, given as argument to `regesm.x`, and the directories defined there |
| MITgcm | `data`, `data.*` (`data.exch2` for blank tiles), `eedata`, and the grid, initial condition and boundary files |
| CHyM | `chym.namelist` (the name is fixed), the static file and, if used, the table of the reservoirs |

Before the run check that:

* start, stop and restart dates, and the calendar, are the same in `namelist.rc` and in the namelists of the models
* the number of processes of OCN in **PETs** is the one of `SIZE.h` of MITgcm (nPx*nPy); with blank tiles `data.exch2` is in the run directory and its `blankList` was made from the bathymetry of the run
* the total number of processes is the one required by **PETLayoutOption**: with **concurrent** and `PETs: 560 480 -1 0 0` they are 560+480 = 1040, with **sequential** they are the largest of the two

Example for SLURM. Partition, account and modules depend on the system:

```
#!/bin/bash
#SBATCH --job-name=regesm
#SBATCH --ntasks=1040
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

# Load here the same compiler, MPI and NetCDF modules of the compilation

export OMP_NUM_THREADS=1
ulimit -s unlimited

srun ./regesm.x MED-12_extended.in > regesmout.txt 2>&1
```

The first time, make a short run with **DebugLevel: 1**: the driver writes the exchanges of each time step with their time. The errors of ESMF are in the files `PET*.ESMF_LogFile`.

### Restart

Set **RestartTime** in `namelist.rc` to the date of the restart, with **StartTime** unchanged, and activate the restart in the namelists of all the models. The restart files of the models must be at the same date.
