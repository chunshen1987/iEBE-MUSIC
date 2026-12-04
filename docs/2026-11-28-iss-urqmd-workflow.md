# In-memory UrQMD through iSS

## Scope and findings

- iEBE-MUSIC baseline `e4c72e1`. The package downloader pins iSS to `63d4569c53467bd608d597e89549e5838f45479d`. The build enables `ISS_ENABLE_URQMD` and passes the selected Fortran compiler to CMake. In the default build, iSS fetched UrQMD `09eeac28b5861d68d166c1f89b2e97e0a0ebfe8f` from Bitbucket. The build also worked with the prior local UrQMD source supplied through `ISS_URQMD_SOURCE_DIR`. [Package pins](../codes/get_code_packages.sh) · [Build](../codes/compile_code_packages.sh)
- The master dictionary contains all 67 keys in the pinned iSS sample input. The framework defaults to running the linked cascade and writing binary output. The `decay` control option uses iSS resonance decays, and the dedicated polarization worker disables both transport and sampling. The default MUSIC binary surface width is declared as 36 base floats because the pinned producer includes `nQ` and `nS`. iSS adds the vorticity fields to the expected record width when requested. [Master parameters](../config/parameters_dict_master.py) · [Worker generation](../generate_jobs.py)
- iSS writes an integer particle count per event, followed by an integer PDG ID and nine floats per particle in the order `mass, t, x, y, z, E, px, py, pz`. The analysis toolkit's mode 9 reads this layout in both flow and HBT analysis. Generated workers append complete iSS streams directly. After all workers succeed, the driver publishes the combined binary under the same `particle_list_<event>.bin` name. It records the format and afterburner in the completion marker so an older particle cache gets regenerated when passed to the new driver. [Worker scripts](../generate_jobs.py) · [Event driver](../codes/hydro_plus_transport_driver.py)
- A fixed `randomSeed` retains the existing worker iteration offset. With `urqmd_seed = -1`, iSS passes its resolved seed to UrQMD, which advances it per transported sample. For the inherited UrQMD seed, a requested sampler seed of zero starts at one to satisfy the transport seed range. The framework's `-1` seed continues to use the clock. Under a fixed base seed, workers with the same iteration index received the same sampler seed at this revision. This was [fixed later](2026-12-01-job-generation-and-driver-audit.md#fixes). The executable check below used one worker and one sampling invocation for one hydrodynamic event.

## Validation and provenance

- The UrQMD-enabled iSS build used CMake 4.2.3 and GNU C++ and Fortran 15.2.0. Both upstream CTest cases passed, covering transport and streaming through the CLI. All 26 repository regressions passed with `PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover -s tests -v`. They cover generated UrQMD and polarization settings, mode 9 in flow and HBT workers, worker failure, and cache reuse. The package scripts were checked with `bash -n`.
- The local executable check used the repository's installed 3DMCGlauber, MUSIC and toolkit builds. Their download pins are `6cf5ea61ca5ffe2e51bff6365da18e179a9454be`, `e60244a39e5a984802a6dc81a2fea26a84bfe06b` and `bd15f0283bcc835a89271bfa2b8ab0d1c6382234`, respectively. The job used a single on-the-fly p+p event at 200 GeV with `b_min = 0` fm, `b_max = 1` fm and the generated `self` centrality cut of 0–1%. This was a file handoff check using a deliberately coarse hydro grid and 20 oversamples of one hydro event. It did not test agreement with measurements or compare observable distributions against the legacy pipeline.
- The generated job exited successfully. iSS reported 20 transported samples and 333 collision attempts. The combined binary parsed as 20 records with 1,818 particles, each with a nonzero PDG ID and finite values. It matched the preceding fixed-seed run byte for byte. The toolkit reported reading 20 events in mode 9. The final HDF5 contained 144 datasets, including the four required nonempty and finite analysis datasets. There were no OSCAR or file 14 intermediates. Live scheduler, container, and optional real HBT and polarization runs were outside the executable check.

Use the following overrides in a temporary `parameters.py` to reproduce the smoke test with the current generator. The original run used `afterburner_nIter = 0` under the old inclusive loop. Generate with `generate_jobs.py --nocopy -w campaign -par parameters.py -seed 1234 -n_th 2` from the temporary directory, then invoke `bash submit_job.script` from `campaign/event_0`.

```python
control_dict = {
    'afterburner_nIter': 1,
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

## Afterburner and output format selection

- On baseline `1f42373`, the generator hard-coded binary output and could keep iSS's UrQMD particle-table selector in decay jobs. Parameter generation now resolves the framework afterburner after applying user and Bayesian inputs. `UrQMD` writes iSS `afterburner_type = 1`, `run_urqmd_in_memory = 1`, and `perform_decays = 0`. `decay` writes `0`, `0`, and `1`, respectively. The pinned iSS retains its internal particle-table selection for special MUSIC EOS values, including EOS 9. [Parameter resolution](../config/parameters_dict_master.py)
- Binary output selects toolkit mode 9. Gzip output selects mode 10, whose reader expects `particle_samples.gz`. The generated worker and final analysis use the corresponding filenames, and the event archive saves `particle_list_<event>.bin` or `particle_list_<event>.gz`. Gzip streams can be concatenated in event order and read as a single stream. Completion markers retain the selected format and control afterburner. [Job generator](../generate_jobs.py) · [Event driver](../codes/hydro_plus_transport_driver.py)
- The default remains binary. For gzip, explicitly disable `use_binary_format` and enable `use_gzip_format`. Either generator rejects multiple enabled output flags, including conflicts involving OSCAR or UrQMD file 14. A generated job requires one supported disk format for analysis, so a disabled or unsupported sole format also fails generation. Existing inputs that explicitly disable binary without enabling gzip need an explicit supported setting. [Container preflight](../generate_singularity_jobs.py) · [Usage](SphinxDoc/usage.rst)
- For the gzip executable checks, apply `iss_dict.update(use_binary_format=0, use_gzip_format=1, number_of_repeated_sampling=5)` and `control_dict['afterburner_nIter'] = 2` to the smoke settings above. The original runs used `afterburner_nIter = 1` under the old inclusive loop. Generate with the same fixed seed and add `-n_urqmd 2`. Run once with the default `UrQMD` and once with `control_dict['afterburner_type'] = 'decay'`. Both native 200 GeV p+p jobs completed. Each produced 20 gzip event records from two workers with two iSS invocations each. The streams contained 2,010 UrQMD particles and 1,950 decay particles, respectively. Records contained a nonzero PDG ID and nine finite values. The toolkit reported 20 events in each run, and each final archive contained the four required nonempty, finite datasets. These were workflow checks with oversamples from a single hydro event in each run.
- All 28 repository tests passed. The regressions check the generated values, effective Bayesian output settings, conflicts in native and container job generation, gzip flow and HBT handoffs with stubs, and container collection of both formats. The standalone parameter CLI was also checked. A temporary native collection and centrality-splitting fixture verified both filename extensions using an `h5copy` stand-in because the HDF5 CLI was unavailable. Real HBT and cluster execution were outside this follow-up check.

## Sampling invocation count and first output move

- On baseline `9e7d736`, the generated loop used inclusive bounds `{0..n}`. The corrected loop uses iteration indices `0` through `afterburner_nIter - 1`, so the default value produces one invocation. The first invocation still uses the configured seed, and fixed-seed retries retain the same iteration offsets. Native and container generation require a positive count because analysis needs at least one sample file. [Worker script](../generate_jobs.py) · [Validation](../utilities/job_generation.py)
- Each worker moves the first nonempty iSS output into its result folder and appends subsequent samples in invocation order. The binary and gzip output names and the event-level worker merge stay compatible with the analysis readers. A gzip workflow regression checks that the worker result has the same inode as the first sample, then verifies the decompressed member order. The binary workflow tests exercise the one-invocation default and a failed second invocation. [Workflow regressions](../tests/test_hydro_workflow.py)
- All 28 repository tests passed. Generated worker scripts were also run with the installed iSS and UrQMD builds using the archived 200 GeV p+p surface above, `-seed 1234`, one worker, and three oversamples per invocation. Counts of one and two produced three and six complete binary event records, respectively. This check reused the surface and did not rerun MUSIC or the toolkit.
