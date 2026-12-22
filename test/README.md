# Test of the data exchange

`make check` runs the driver with ATM, OCN and RTM active and controls that each model receives what the others have sent. It takes one or two minutes, mostly to compile, and needs no input data and no compiled model: **RegCM**, **MITgcm** and **CHyM** are replaced by small stand-ins (`fake_*.F90`), linked to the real `mod_esmf_*.F90` files of RegESM.

```
make check
make check MPIRUN="srun --mpi=pmix"      # if mpirun is not the right command
```

The stand-ins send analytic fields (`check_fields.F90`) which change every hour, and each one computes on its own grid what it must receive. The run is two days long, with hourly ATM-OCN and daily RTM exchanges, and is done four times: `sequential` on 4 processors, `concurrent` on 6 with `DebugLevel: 1`, `debug`, as the first one but with `DebugLevel: 3`, which writes all the fields on netCDF files (skipped if ESMF has no PIO), and `blank`, concurrent on 4 with the ocean in 16 tiles of 4 x 11 points: 7 tiles with sea on each of the 2 ocean processors and 2 tiles of land without a processor, as the blank tiles of MITgcm with pkg/exch2 (the layout is set by `FAKE_OCN_TILE` in `exchange_blank.sh`).

| Direction | Fields | Control |
|---|---|---|
| ATM to OCN | psfc, taux, tauy, evap, prec, lhfx, shfx, swrd, lwrd | value, unit, sign and hour at the sea points and in the halo; no value from the land; rotation of the wind stress |
| OCN to ATM | sst | value and hour, missing value on the land |
| ATM to RTM | rnof | daily mean on the land, no value from the sea |
| RTM to OCN | rdis | discharge of each river at its mouth, total, nothing on the land |

Each line of the report gives the number of exchanges and the largest error with its limit. If a test fails see `exchange_sequential.sh.log`, and `run_sequential/out.log` and the ESMF log files there (the same for the other three).

What is **not** tested: the models, the restart, WAV and COP, the other drivers (WRF, ROMS, HD), the 3d fields and the interpolation on the real grids, including the conservation of the runoff. `exfield.tbl` and `namelist.rc` here belong to the test: they do not check those of your simulation.
