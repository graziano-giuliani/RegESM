RegESM: **Reg**ional **E**arth **S**ystem **M**odel
======

[![DOI](https://zenodo.org/badge/7665906.svg)](https://zenodo.org/badge/latestdoi/7665906)

This is the branch of RegESM maintained at ICTP for the Regional Earth System Model RegCM-ES. It derives from the [original RegESM](https://github.com/uturuncoglu/RegESM) by Ufuk Utku Turuncoglu, and is developed and tested only for the coupling of **RegCM**, **MITgcm** and **CHyM**.

Model Components
================

| Component | Model | Status in this branch |
|---|---|---|
| Atmosphere (ATM) | [RegCM](https://github.com/ICTP/RegCM) version 5 | Supported |
| | [WRF](https://github.com/wrf-model/WRF) version 3.8.1 | **Untested** |
| Ocean (OCN) | [MITgcm](https://github.com/graziano-giuliani/MITgcm) (fork, with the coupling code in [MED12-ocean-mit](https://github.com/graziano-giuliani/MED12-ocean-mit)) | Supported |
| | [ROMS](https://www.myroms.org) revision 809, [ROMS-Ice](https://github.com/kshedstrom/roms) | **Untested** |
| River routing (RTM) | [CHyM](https://github.com/graziano-giuliani/CHyM_cpl) | Supported |
| | HD version 1.0.2 | **Untested** |
| Wave (WAV) | WAM Cycle 4.5.3 MPI | **Untested** |
| Co-processing (COP) | [ParaView](https://www.paraview.org) Catalyst, version 5.4.1 | Not tested with a real ParaView in this branch |

**Supported** is the configuration for which this branch is developed. **Untested** means that the interface written for the original RegESM is still in the code, but it has not been compiled or run with the model after the changes made here (ESMF 9, NUOPC, interpolation, run sequence). It may not work: who needs WRF, ROMS, HD or WAM must verify it, or start from the [original RegESM](https://github.com/uturuncoglu/RegESM).

Prerequisites
=============

* RegESM itself (as a driver)
* Earth System Modeling Framework (ESMF) Library: version [9.0.0](https://github.com/esmf-org/esmf/releases/tag/v9.0.0). The configure script finds it from the `ESMFMKFILE` environment variable
* Model components, compiled with coupling support: see [Installation](docs/03_Installation.md)
* NetCDF (C and Fortran) and MPI libraries, GNU autotools

After the installation `make check` tests the data exchange with small stand-ins for the models, see [test/README.md](test/README.md).

Documentation
=============
**Table of Contents:**

1. [Model Design](docs/01_Model_Design.md)
2. [Benchmark](docs/02_Benchmark.md)
3. [Installation](docs/03_Installation.md)
4. [Usage](docs/04_Usage.md)
5. [Co-processing](docs/05_Co_Processing.md)
6. [Limitations](docs/06_Limitations.md)
7. [Known Issues](docs/07_Known_Issues.md)

Tutorial
========

The original RegESM has a tutorial, not updated for this branch, where ROMS is untested. A tutorial for two component coupling (RegCM+ROMS) over Black Sea can be found in [here](https://github.com/uturuncoglu/summer_school-resm_2016). This repository is the same one that is used in First Regional Earth Sistem Modeling Summer School 2016 held in ITU, Turkey.

Talks
=====

* Turuncoglu, U.U. and Mahendra Roppa, 2018. A New Modeling Framework for In-Situ Visualization Integrated in Earth System Models, [GTC2018 GPU Technology Conference](https://2018gputechconf.smarteventscloud.com/connect/search.ww#loadSearch-searchPhrase=&searchType=session&tc=0&sortBy=abbreviationSort&p=), March 26-29, 2018, San Jose, CA,
USA. [pdf](https://drive.google.com/file/d/1b1jJodf-FB9GkjKNaZzqvHYe9_FcLJFm/view?usp=sharing)

* Turuncoglu, U.U., 2017. Towards in situ visualization integrated model coupling framework for earth system science, [Fourth Workshop on Coupling Technologies for Earth System Models](https://www.earthsystemcog.org/projects/cw2017/), Princeton, NJ, USA. [pdf](https://drive.google.com/open?id=0B9HveJUZae21MHhkMjB0al93SDQ)

Co-processing Component Generated Movies
========================================

* [Vimeo Site](https://vimeo.com/user63897523)

References
=============

Please cite following publications in case of using RegESM coupled modeling system or any variants of it:

* Turuncoglu, U.U., Onol, B., and Ilicak, M., 2019. A new approach for in situ analysis in fully coupled earth system models. In Proceedings of the Workshop on In Situ Infrastructures for Enabling Extreme-Scale Analysis and Visualization (ISAV '19). ACM, New York, NY, USA, 6-11, https://doi.org/10.1145/3364228.3364231. [link](https://dl.acm.org/citation.cfm?id=3364231)

* Turuncoglu, U.U., 2019. Toward modular in situ visualization in Earth system models: the regional modeling system RegESM 1.1, Geosci. Model Dev., 12, 233-259, https://doi.org/10.5194/gmd-12-233-2019. [link](https://www.geosci-model-dev.net/12/233/2019/)

* Turuncoglu, U.U., 2017. Integration of ParaView Catalyst with Regional Earth System Model, Kitware Source (Software Developer's Quarterly), 42, 7-10. [link](https://blog.kitware.com/integration-of-paraview-catalyst-with-regional-earth-system-model/) 

* Turuncoglu, U.U., Sannino, G., 2016. Validation of newly designed regional earth system model (RegESM) for Mediterranean Basin, Climate Dynamics, 48(9), 2919–2947, doi:10.1007/s00382-016-3241-1 [link](http://link.springer.com/article/10.1007/s00382-016-3241-1)

* Turuncoglu, U.U., 2017. Integration of ParaView Catalyst with Regional Earth System Model, Kitware Source (Software Developer's Quarterly), 42, 7-10. [link](https://blog.kitware.com/integration-of-paraview-catalyst-with-regional-earth-system-model/) 

Previous publications with early version of the two-component (atmosphere-ocean) coupled model:

* Turuncoglu, U. U., Giuliani, G., Elguindi, N., and Giorgi, F., 2013. Modelling the Caspian Sea and its catchment area using a coupled regional atmosphere-ocean model (RegCM4-ROMS): model design and preliminary results, Geosci. Model Dev., 6, 283-299, doi:10.5194/gmd-6-283-2013 [link](http://www.geosci-model-dev.net/6/283/2013/)

Release Notes
=============
## Updates

### ICTP branch, after Version 1.3
* ESMF 9.0.0 is required, found from `ESMFMKFILE`
* Conservative interpolation of the fluxes and of the runoff; each river outlet goes to the nearest sea point
* RTM runs at the end of the day with the runoff of the same day
* Run sequence ATM-OCN-RTM-COP
* Configure recognizes the compiler from its version message
* `make check`: test of the ATM-OCN-RTM data exchange
* WRF, ROMS, HD and WAM are untested

### New in Version 1.3
* Updated for ESMF 8.0, added CHyM hydrological model as RTM component

### New in Version 1.2
* The COP component is optimized for very-high resolution applications

### New in Version 1.1
* New co-processing component is introduced to allow in situ visualization applications for multi-component earth system model configurations
* Updated and revisited model documentation (under doc/ directory)
