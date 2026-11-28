# In-memory UrQMD through iSS

## Scope and findings

- iEBE-MUSIC baseline `e4c72e1`. The package downloader pins iSS to `63d4569c53467bd608d597e89549e5838f45479d`. The build enables `ISS_ENABLE_URQMD` and passes the selected Fortran compiler to CMake. In the default build, iSS fetched UrQMD `09eeac28b5861d68d166c1f89b2e97e0a0ebfe8f` from Bitbucket. The build also worked with the prior local UrQMD source supplied through `ISS_URQMD_SOURCE_DIR`. [Package pins](../codes/get_code_packages.sh) · [Build](../codes/compile_code_packages.sh)
- The master dictionary contains all 67 keys in the pinned iSS sample input. The framework defaults to running the linked cascade and writing binary output. The `decay` control option uses iSS resonance decays, and the dedicated polarization worker disables both transport and sampling. The default MUSIC binary surface width is declared as 36 base floats because the pinned producer includes `nQ` and `nS`. iSS adds the vorticity fields to the expected record width when requested. [Master parameters](../config/parameters_dict_master.py) · [Worker generation](../generate_jobs.py)
- iSS writes an integer particle count per event, followed by an integer PDG ID and nine floats per particle in the order `mass, t, x, y, z, E, px, py, pz`. The analysis toolkit's mode 9 reads this layout in both flow and HBT analysis. Generated workers append complete iSS streams directly. After all workers succeed, the driver publishes the combined binary under the same `particle_list_<event>.bin` name. It records the format and afterburner in the completion marker so an older particle cache gets regenerated when passed to the new driver. [Worker scripts](../generate_jobs.py) · [Event driver](../codes/hydro_plus_UrQMD_driver.py)
- A fixed `randomSeed` retains the existing worker iteration offset. With `urqmd_seed = -1`, iSS passes its resolved seed to UrQMD, which advances it per transported sample. For the inherited UrQMD seed, a requested sampler seed of zero starts at one to satisfy the transport seed range. The framework's `-1` seed continues to use the clock. Under a fixed base seed, workers with the same iteration index receive the same sampler seed, as before. The executable check below used one worker and one sampling invocation for one hydrodynamic event.

## Validation and provenance

- The UrQMD-enabled iSS build used CMake 4.2.3 and GNU C++ and Fortran 15.2.0. Both upstream CTest cases passed, covering transport and streaming through the CLI. All 26 repository regressions passed with `PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover -s tests -v`. They cover generated UrQMD and polarization settings, mode 9 in flow and HBT workers, worker failure, and cache reuse. The package scripts were checked with `bash -n`.
- The local executable check used the repository's installed 3DMCGlauber, MUSIC and toolkit builds. Their download pins are `6cf5ea61ca5ffe2e51bff6365da18e179a9454be`, `e60244a39e5a984802a6dc81a2fea26a84bfe06b` and `bd15f0283bcc835a89271bfa2b8ab0d1c6382234`, respectively. The job used a single on-the-fly p+p event at 200 GeV with `b_min = 0` fm, `b_max = 1` fm and the generated `self` centrality cut of 0–1%. This was a file handoff check using a deliberately coarse hydro grid and 20 oversamples of one hydro event. It did not test agreement with measurements or compare observable distributions against the legacy pipeline.
- The generated job exited successfully. iSS reported 20 transported samples and 333 collision attempts. The combined binary parsed as 20 records with 1,818 particles, each with a nonzero PDG ID and finite values. It matched the preceding fixed-seed run byte for byte. The toolkit reported reading 20 events in mode 9. The final HDF5 contained 144 datasets, including the four required nonempty and finite analysis datasets. There were no OSCAR or file 14 intermediates. Live scheduler, container, and optional real HBT and polarization runs were outside the executable check.

Use the following overrides in a temporary `parameters.py` to reproduce the smoke test. Generate with `generate_jobs.py --nocopy -w campaign -par parameters.py -seed 1234 -n_th 2` from the temporary directory, then invoke `bash submit_job.script` from `campaign/event_0`.

```python
control_dict = {
    'afterburner_nIter': 0,
    'save_hydro_surfaces': True,
    'save_UrQMD_files': True,
    'debugFlag': True,
}
mcglauber_dict = {
    'Projectile': 'p', 'Target': 'p', 'roots': 200.,
    'b_min': 0., 'b_max': 1.,
}
music_dict = {
    'gpu_backend': 0, 'boost_invariant': 0,
    'Grid_size_in_x': 24, 'Grid_size_in_y': 24, 'Grid_size_in_eta': 12,
    'X_grid_size_in_fm': 12., 'Y_grid_size_in_fm': 12., 'Eta_grid_size': 12.,
    'Delta_Tau': 0.02, 'Total_evolution_time_tau': 6.,
    'average_surface_over_this_many_time_steps': 5,
    'eps_switch': 0.4, 'eps_freeze_min': 0.4, 'eps_freeze_max': 0.4,
}
iss_dict = {'number_of_repeated_sampling': 20}
hadronic_afterburner_toolkit_dict = {'analyze_HBT': 0}
```
