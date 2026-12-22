# Chapter 3: Installation

This chapter describes the installation of the configuration for which this branch is developed: **RegCM**, **MITgcm** and **CHyM**, with ESMF 9.0.0. The interfaces to the other models are **untested**, their notes are in [Section 3.4](#34-models-untested-in-this-branch).

The steps are:

1. Install the external libraries: MPI, NetCDF, ESMF
2. Compile the model components with coupling support
3. Compile RegESM, which links them into a single executable, and test it with `make check`

All the parts must be compiled with the same compiler and MPI library.

The [MED12-ocean-mit](https://github.com/graziano-giuliani/MED12-ocean-mit) repository has the complete set-up of the Mediterranean configuration. The script `coupled/compile_coupled.sh` downloads and compiles all the components: it is written for the Leonardo system of CINECA, but shows the order and the options to be used on any other one.

## 3.1 Libraries

### 3.1.1 NetCDF and MPI

Use the packages or modules of your system. The NetCDF library is needed for C and Fortran: the commands `nc-config` and `nf-config` must be in the path.

### 3.1.2 Earth System Modeling Framework (ESMF)

This branch needs ESMF version [9.0.0](https://github.com/esmf-org/esmf/releases/tag/v9.0.0): the older versions are not supported. The installation is described in the [ESMF User's Guide](https://earthsystemmodeling.org/docs/release/latest/ESMF_usrdoc/). This is an example for gfortran and Open MPI:

```
wget https://github.com/esmf-org/esmf/archive/refs/tags/v9.0.0.tar.gz
tar -zxvf v9.0.0.tar.gz
cd esmf-9.0.0
export ESMF_DIR=$PWD
export ESMF_COMPILER=gfortran
export ESMF_COMM=openmpi
export ESMF_BOPT=O
export ESMF_NETCDF=nc-config
export ESMF_PIO=internal
export ESMF_INSTALL_PREFIX=$PROGS/ESMF
make
make install
```

**PROGS** is the directory where you install the libraries. **ESMF_COMPILER** and **ESMF_COMM** select your compiler and MPI library: the values are in the ESMF User's Guide. With **ESMF_NETCDF** and **ESMF_PIO** the exchanged fields can be written in netCDF files (**DebugLevel: 3**, see [Section 4](04_Usage.md)).

The RegESM configure script finds the library from the **ESMFMKFILE** variable, with the full name of the `esmf.mk` file:

```
export ESMFMKFILE=$ESMF_INSTALL_PREFIX/lib/libO/Linux.gfortran.64.openmpi.default/esmf.mk
```

The directory of the file can also be given with the `--with-esmf` option or, as in the past, with the **ESMF_LIB** variable.

A second installation with **ESMF_BOPT=g** helps to find the source of an error. Use the optimized one for the production runs. For bit-to-bit reproducible results see [Section 7](07_Known_Issues.md).

## 3.2 Model Components

By design the model components have no ESMF code: all of it is in RegESM. They are compiled as in the stand-alone version, with an option for the coupling, and RegESM uses their object files. In the following **BASE** is the directory `coupled` of MED12-ocean-mit.

### 3.2.1 RegCM

```
cd $BASE
git clone https://github.com/ICTP/RegCM.git
cd RegCM
autoreconf -f -i
./configure --enable-cpl --enable-clm45
make version
make install
```

The option **--enable-cpl** activates the coupling. No patch is needed. With **--enable-clm45** RegCM uses the CLM 4.5 land model, as in RegCM-ES.

In the RegCM namelist the coupling with the ocean is activated by:

```
&physicsparam
 iocncpl = 1,
/

&cplparam
 cpldt = 3600.,
/
```

**cpldt** is the coupling interval in seconds (default 3600; 21600 in older versions of RegCM): give the ATM-OCN one of the driver, that is **TimeStep** divided by the ATM-OCN value of **DividerForTStep** in `namelist.rc`. The driver does not check it. RegCM uses it only to choose when it sets the mask of the points coupled with the ocean: at the end of the first interval. To plot 3D fields with the co-processing component set also **icopcpl = 1**. The diurnal cycle SST scheme (**idcsst**) is switched off by RegCM when **iocncpl = 1**.

### 3.2.2 MITgcm

The source is the [fork of MITgcm](https://github.com/graziano-giuliani/MITgcm). The coupling code and the configuration are in `coupled/MITgcm` of MED12-ocean-mit:

| Path | Content |
|---|---|
| `code` | modified routines. `SIZE.h` has the domain decomposition: the number of processes of OCN in `namelist.rc` must be the same |
| `opt` | compiler options for genmake2 |
| `data` | namelists for the run |
| `leonardo_install_intelifx.sh` | compilation on Leonardo |
| `desktop_install_gfortran.sh` | compilation with gfortran |

```
cd $BASE/..
git clone https://github.com/graziano-giuliani/MITgcm.git
cd $BASE/MITgcm
bash desktop_install_gfortran.sh
```

To use another system copy one of the scripts, its options file and its `SIZE.h`. The compiled files are in `build`, which is the directory to give to RegESM. `SIZEFILE=SIZE_mine.h` chooses another `SIZE.h` from `code`, and `EXCH2=1` compiles pkg/exch2, needed for the blank tiles: the tiles with no sea point are left out (`blankList` in `data.exch2`, made by `tools/blank_tiles.py` of MED12-ocean-mit), so no process computes only land. RegESM gives the blank tiles to the ocean processes without computing them, and reads their coordinates from `LONC.bin`, `LATC.bin`, `LONG.bin` and `LATG.bin` in the run directory. The grid and the input files are described in the README of MED12-ocean-mit.

### 3.2.3 CHyM

```
cd $BASE
git clone https://github.com/graziano-giuliani/CHyM_cpl.git
cd CHyM_cpl
make
```

Set compiler and options in the `Makefile`: **-DCPL** is needed for the coupling, and the line **PRESCRIBED** selects the rivers with prescribed discharge (**-DNILE**). `Makefile.desktop` is the version for gfortran. The static file and the namelist are prepared with the tools of the stand-alone version, [CHyM-roff](https://github.com/graziano-giuliani/CHyM-roff).

## 3.3 Installation of RegESM

```
cd $BASE
git clone https://github.com/graziano-giuliani/RegESM.git
cd RegESM
./bootstrap.sh
./configure --with-atm=$BASE/RegCM --with-ocn=$BASE/MITgcm/build --with-rtm=$BASE/CHyM_cpl
make
make install
```

The compiled objects of the models become the static libraries libatm.a, libocn.a and librtm.a, linked in the executable `regesm.x`. If a model is compiled again, compile again also RegESM (`make clean`, `make`).

| Option | Description |
|---|---|
| **--with-esmf** | directory of the `esmf.mk` file, if **ESMFMKFILE** is not defined |
| **--with-atm** | directory of RegCM (or WRF, untested) |
| **--with-ocn** | `build` directory of MITgcm (or `Build` of ROMS, untested) |
| **--with-rtm** | directory of CHyM (or HD, untested) |
| **--with-wav** | `obj` directory of WAM, untested |
| **--with-paraview** | directory of ParaView, for the co-processing component: see [Section 5](05_Co_Processing.md) |
| **--enable-debug** | no optimization, run time checks and a log file for each processor |

The options of the models which are not used can be omitted: the script recognizes the model from the files in the directory. The compiler is given with **FC** and **MPIFC**, for example `FC=ifx MPIFC=mpiifx`.

The Fortran compiler is recognized from its own version message, so MPI wrappers, versioned names and full paths also get the right flags. **MPIFC** must be the same compiler as **FC**: the configure script warns if it is not. Flags given with **FCFLAGS** are added after them.

### 3.3.1 Test of the installation

The data exchange among ATM, OCN and RTM can be tested with:

```
make check
```

The test runs the driver with small stand-ins for RegCM, MITgcm and CHyM, which send analytic fields and control what they receive (value, unit, sign, time, land-sea mask, halo region, rotation of the wind stress and river discharge). It needs the ESMF library, but neither input data nor the model components: it can also be used after a **configure** without any **--with-** option. If the MPI programs are not launched with **mpirun**, use for example **make check MPIRUN="srun --mpi=pmix"**. See [test/README.md](../test/README.md) for the list of the controls and of what is not tested.

## 3.4 Models untested in this branch

The notes of this section come from the original RegESM. The interfaces to these models have not been compiled or run with the models in this branch, and may not work.

### 3.4.1 Weather Research and Forecasting Model (WRF)

> **Untested in this branch.**

The interface to WRF 3.8.1 is in [mod\_esmf\_atm\_wrf.F90](../mod_esmf_atm_wrf.F90). It was under development in the original RegESM, and there are no installation notes.

### 3.4.2 Regional Ocean Model (ROMS)

> **Untested in this branch.** The patches are those of the original RegESM.

To install ROMS with coupling support, the user need to patch the original version of the model. The patch includes set of minor modifications to prepare ROMS ocean model for the coupling. The reader also notes that there is no any generic patch for the all versions ROMS due to the existence of the different versions and branches (i.e. [Rutgers University’s ROMS](https://www.myroms.org), [CROCCO (or AGRIF ROMS)](https://www.croco-ocean.org), [UCLA ROMS](http://research.atmos.ucla.edu/cesr/ROMS_page.html), [ROMS with sea-ice](https://github.com/kshedstrom/roms)) of the model.

The current version of the RegESM comes with patches that are created by using a snapshot of the [ROMS external branch with sea-ice support](https://github.com/kshedstrom/roms) and [Rutgers University’s ROMS (revision 809)](https://www.myroms.org). The user also note that the sea-ice branch has cpability of coupled with CICE model but this version is not tested with RegESM modeling system yet. All patches can be found under [here](../tools/ocn). Applying the selected patch is simple and the given version of the patch can be used as a reference to modify the any possible future ROMS versions and revisions.

To get specific revision and to apply patch:

```
svn checkout -r 809 --username [USER NAME] https://www.myroms.org/svn/src/trunk roms-r809
cd roms-r809
wget https://raw.githubusercontent.com/uturuncoglu/RegESM/master/tools/ocn/roms-r809.patch
patch -p 3 < roms-r809.patch
```

**Do not forget to replace [USER NAME] in the commands**

To activate coupling in ROMS, user could add following CPP flags in the header file (*.h) created for specific application.

| CPP Flag | Description |
|:---:| :---:|
| REGCM_COUPLING | Activates coupling with atmospheric model component |
| MODIFIED_CALDATE | Fix bug in ROMS caldate subroutine |
| HD_COUPLING | Activates coupling with river routing model component |
| PERFECT_RESTART | It requires to restart the coupled modeling system (do not forgot to set the LcycleRST == F and NRST for daily restart output)|

Also note that **ATM_PRESS** and **SHORTWAVE** CPP options are suggested for realistic applications.

For installation of ROMS model and create a realistic application, please refer to ROMS [documentation](https://www.myroms.org/wiki/Documentation_Portal).

### 3.4.3 HD

> **Untested in this branch.** In this branch the river routing model is CHyM.

The HD river routing model is the property of Max Planck Institute, Germany and it is distributed via a user agreement. So, it is not possible to distribute it freely along with the driver. In this case, our main philosophy is to create a specific patch for individual model components rather than distributing them along with the modeling system or tightly integrating them into RegESM to create a monolitic model. In RegESM design, we heavily modified the original HD model to allow coupling with RegESM easily. The following list summarizes the modification done by ITU (thanks to [Stefan Hagemann](http://www.mpimet.mpg.de/en/staff/stefan-hagemann/) from Max Plack Institue for his valuable comments, help and sharing the code).

* The file format of the model output and restart files are changed from binary (SRV format) to more generic data format (NetCDF).
* The model main code is splitted into three parts (initialization, run and finalize) to make available model coupling with ESMF library.
* The necessary modifications are done for the coupling to allow data exchange between model components. In this case, new preprocessor flag is added to model to activate coupling.
* A set of NCL functions is created to drive the standalone model using RegCM output and to create SRV formatted input files.

Because of the license restriction that is mentioned previously, the HD model and the modifications for the coupling are not distributed publicly via GitHub repository. If there is plan to use the three component modeling system, then user should get the license from the Max Planck Institute for the standalone version of the HD model and contact the developer of the original RegESM to get the modified version of the HD model to use in the coupled modeling system. The user also port his/her own RTM component to the coupled modeling system by following same methodology given the list and the help of the RegESM source code ([mod\_esmf\_rtm\_hd.F90](../mod_esmf_rtm_hd.F90) and [mod\_esmf\_rtm\_chym.F90](../mod_esmf_rtm_chym.F90)).

To install modified version of HD model with coupling support, user should edit the Makefile (basically add **-DCPL** preprocessor flag for model coupling) and issue following commands:

```
mkdir $RTM_SRC
tar –zxvf hd_online.tar.gz 
cd hd_online
make
make install
```

### 3.4.4 A Third Generation Ocean Wave Prediction Model (WAM)

> **Untested in this branch.**

The ECMWF’s [WAM](http://www.ecmwf.int/en/research/modelling-and-prediction/marine) version used in the coupled model is **Cycle\_4.5.3\_MPI**. The original version of WAM model is modified to add it as a component in the coupled modeling system. Again, due to the license restriction of the modeling system user need to contact the developer of the original RegESM to get the modified version of the WAM model.

To install modified version of WAM model with coupling support, user should issue following commands:

```
mkdir $WAM_SRC
tar -zxvf wav.tar.gz
cd mk
./create_binaries
```

**Note that user need to edit hidden .dirset file to change the installation path (PRODADMDIR) and FCFLAGS. In this case, the FCFLAGS must include -DCPL to activate coupling support. You might also need to modify the make_netcdf and pnetcdf.mk to point correct path for NetCDF library installation.**

The coupling with the waves is activated in RegCM with **iwavcpl = 1** in **&physicsparam**, and has two thresholds in **&cplparam**. Parameter **zomax** is the threshold for surface roughness. In addition to **zomax**, parameter **ustarmax** is the threshold for frictional velocity. In this case, both parameters are only valid for wave coupling. The threshold values for surface roughness (**zomax**) and frictional velocity (**ustarmax**) are used to keep atmospheric model stable and user might need to play with those number to find the reasonable values as large as possible.
