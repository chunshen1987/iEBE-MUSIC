# MUSIC in-memory photon emission

## Scope

MUSIC is now pinned at
[`478ca98`](https://github.com/MUSIC-fluid/MUSIC/commit/478ca98a14199eacefc3c2d76625c86b02c4b143),
up from `3925d49`. This revision can link `photonEmission_hydroInterface` and
compute thermal photons and dileptons during the hydrodynamic evolution. This
note covers the framework changes:

- the package download and build
- the Docker builds
- the event driver and the job generator
- the MUSIC and photon parameter dictionaries

**Update: MUSIC `00e9a6b`.** MUSIC is now pinned at
[`00e9a6b`](https://github.com/MUSIC-fluid/MUSIC/commit/00e9a6b884c75f666a0e3f04df4d738b6b8d33f3).
That revision makes the build and parameter changes below; the rest of
this note describes the `478ca98` update.

- MUSIC's CMake now downloads the pinned photon commit `9ee6fd5` as a GitHub
  archive and checks its SHA-256 hash. Two things were therefore removed:
  the photon clone in `get_code_packages.sh`, and the
  `PHOTON_EMISSION_SOURCE_DIR` option, with its `MUSIC_PHOTON_EMISSION_SOURCE_DIR`
  override, in `compile_code_packages.sh`. The Docker files no longer pass
  that option or delete the clone. A photon build now needs network access
  at configure time, but no longer needs Git.
- The new input `emission_emin` (GeV/fm³, default 0) is in `music_dict`.
  Only cells with e above it emit. A positive value keeps the hydro running
  after freeze-out until every cell is below it.
- Checks: MUSIC `00e9a6b` configured with `-Dphoton_emission=ON`, downloaded
  the photon package and built on macOS. The workflow check below was
  repeated with the new binary and `emission_emin 0`. All 132 photon and
  dilepton spectrum files were byte-identical to the `478ca98` run. With
  `emission_emin 0.3` the run continued past freeze-out until
  e < 0.3 GeV/fm³, and the integrated photon yield dropped by 0.4 %.

**Update: MUSIC `e1542f8` (2026-12-10).** MUSIC is now pinned at
[`e1542f8`](https://github.com/MUSIC-fluid/MUSIC/commit/e1542f812e62883912088b99501a8fcefe4d2000),
the tip of `gpu`, one commit after `7fbf23c`. It does not touch the photon
code. Upstream change (from the MUSIC diff, commit message and
`doc/vacuum_skip.md`, not rerun here):

- With vacuum skipping on, a viscous cell that stayed frozen kept τW^μν and
  τΠ without the `QuestRevert` regulators that a normally updated cell gets.
  In a Pb-Pb event with `Initial_profile 9` (Π ≈ 0.2 e in the dilute tail),
  Π/(e + P) grew past 1, u^τ ran away, and the cell later turned into matter
  above the freeze-out energy density: 10,000 spurious surface cells with
  u^μ ~ 1e4 and no message. Frozen cells now get `QuestRevert`,
  `QuestRevert_qmu` and `QuestRevertResummedTransCoeff` after the first RK
  stage, on the CPU and in the device kernel.
- **This reaches default iEBE-MUSIC runs.** `music_dict` sets
  `vacuumSkipEnergy -1`, so MUSIC uses its beastMode default (1e-8 GeV/fm³
  at `beastMode 0`, 1e-4 at `beastMode` ≥ 2) and skipping is on. Viscous
  runs are not bit-identical to `7fbf23c`. Upstream reports that the
  affected event then matches the run without skipping to 7 digits, and
  that six other Pb-Pb events change v3 by less than 0.03 %, at no cost in
  time. Ideal runs (`Viscosity_Flag_Yes_1_No_0 0`) are unchanged.
- **Checks.** No MUSIC input names or output files changed, so `music_dict`
  and `photon_dict` are unchanged apart from the revision in the
  `music_dict` header. The commit was fetched by hash from
  `MUSIC-fluid/MUSIC` and is on `gpu`. The full suite
  (`python3 -m pytest tests`) passed. MUSIC `e1542f8` was not built or run
  here. Events from earlier pins that show surface cells with very large
  u^μ should be regenerated.

**Update: MUSIC `7fbf23c` (2026-12-08).** MUSIC is now pinned at
[`7fbf23c`](https://github.com/MUSIC-fluid/MUSIC/commit/7fbf23cd66736220213ba0724b8ac98fbe8be425),
the tip of `gpu`, three commits after `6cfa020`. Upstream changes (from the
MUSIC diff and commit messages, not rerun here):

- `ae632cc` moves the photon package from `d5800d5` to
  [`3f79b2b`](https://github.com/chunshen1987/photonEmission_hydroInterface/commit/3f79b2bfbb24f79924681be57515c155027bac2f)
  and updates the archive hash. The NLO QGP dilepton rate is about 5 times
  faster per cell (618 → 125 µs). Upstream reports that only the NLO Bose
  factor changes results, by at most 9.3e-16 of a bin yield.
- `7fbf23c` cuts the peak memory of a CPU run by about a third (2767 →
  1933 MB for the 3D dynamical example on 120×120×107 cells). Upstream
  reports all integration-suite outputs byte-identical.
- `c33e081` adds a report only (`doc/emission_gpu_port_assessment.md`).
- **Checks.** No MUSIC or photon input names and no output files changed, so
  `music_dict` and `photon_dict` are unchanged apart from the revision in
  the `music_dict` header. The commit was fetched by hash from
  `MUSIC-fluid/MUSIC`. The full suite (`python3 -m pytest tests`, 76 tests) passed. MUSIC
  `7fbf23c` was not built or run here.

**Update: MUSIC `cde110b`.** MUSIC is now pinned at
[`cde110b`](https://github.com/MUSIC-fluid/MUSIC/commit/cde110b03c512b92137062a044f7d9e180c58a65),
one commit after `28103ba`. It only moves the photon package from `2dad007`
to
[`d5800d5`](https://github.com/chunshen1987/photonEmission_hydroInterface/commit/d5800d55515d11ce21bdf74aded9a17885d36ba8)
and updates the archive hash. Upstream changes (from the diffs, not rerun
here):

- **Conformal cells.** The QGP bulk input is Π/(e + P) divided by
  15(1/3 − cₛ²), which is singular when cₛ² = 1/3. A cell with nonzero Π and
  |1/3 − cₛ²| at or below the float epsilon used to stop the run
  (`EXIT_FAILURE` in `mode12_qgp_bulk_input`); since `d5800d5` such a cell
  gets no QGP bulk viscous correction. Runs that finished before are
  unchanged; runs with a conformal EoS and bulk viscosity no longer abort.
- **Checks.** No MUSIC or photon input names changed, so `music_dict` and
  `photon_dict` are unchanged apart from the pinned revision in the comment.
  The full suite (`python3 -m pytest tests`, 76 tests) passed. MUSIC
  `cde110b` was not built or run here.

**Update: MUSIC `28103ba`.** MUSIC is now pinned at
[`28103ba`](https://github.com/MUSIC-fluid/MUSIC/commit/28103baf0b4e2e718225e302dfa539a804b64fb4),
two commits after `39fd871`; the photon package stays at `2dad007`.
Upstream changes (from the MUSIC diff, not rerun here):

- **Emission strides follow beastMode.** With `beastMode` 2 and 3, each
  doubling of Δτ halves `emission_every_N_timesteps`, and each coarsening of
  the transverse grid halves `emission_every_N_x` and `emission_every_N_y`
  (integer division, minimum 1; an axis with one cell is left alone). An
  emission frame thus keeps its time and transverse extent, exactly for even
  strides. The beastMode log message prints the new strides. The master
  `music_dict` strides are 1, so default runs are unchanged; a user file with
  larger strides and `beastMode` 2 or 3 now samples finer after a
  coarsening than with `39fd871`. A comment in `music_dict` records this.
- **Metal build.** The macOS Metal backend silences the `fastMathEnabled`
  deprecation warning; no change in results.
- **Checks.** No input names were added or removed, so `music_dict` is
  unchanged apart from the comments. The full suite (`python3 -m pytest
  tests`, 76 tests) passed. MUSIC `28103ba` was not built or run here.

**Update: MUSIC `39fd871`.** MUSIC is now pinned at
[`39fd871`](https://github.com/MUSIC-fluid/MUSIC/commit/39fd8715027421eb1e162f6dfbd13f68d9ca00ec),
which moves the photon package from `719c532` to
[`2dad007`](https://github.com/chunshen1987/photonEmission_hydroInterface/commit/2dad007e4093d3170e5135ceef90f0c85abd9524).
Upstream changes (from the MUSIC commit messages and diff, not rerun here):
OpenMP threads add the sampled cells to the photon package (reproducible for
a fixed `OMP_NUM_THREADS`), the shear stress is passed in the cell's Cartesian
frame (outputs change by at most 4.5 × 10⁻¹⁰ of each file's maximum), and a
rapidity cut `delta_y_max` skips emission far from a cell's flow rapidity.

- **Parameter file name.** The photon package renamed `parameters.dat` to
  `photonParameters.input`, which is also MUSIC's new default
  `emission_parameter_file`. `photon_dict` is now written to
  `model_parameters/photonEmission_hydroInterface/photonParameters.input`,
  and `generate_jobs.py` copies it to `MUSIC/photonParameters.input`.
  The master `emission_parameter_file` is now `photonParameters.input`
  (was `photon_emission/parameters.dat`). The `photon_emission/` subfolder
  is no longer needed: `sweeper.sh` moves only `*.dat`, `*.err` and `*.log`
  files. A user file that still sets `emission_parameter_file` gets the
  `photon_dict` file at that path, as before.
- **Rate folder.** MUSIC now passes the rate directory to the package
  (`ParameterReader::setRatePath`). It uses `ph_rates/` in the run folder if
  present, and otherwise the copy CMake extracted to
  `MUSIC_code/build/photon_emission_upstream/` (compiled-in absolute path,
  `MUSIC_PHOTON_DATA_DIR`). The same fallback applies to the parameter file.
  The container images delete the build folder, so the framework keeps
  staging `MUSIC_code/ph_rates` in `compile_code_packages.sh` and linking it
  into each event's `MUSIC/` folder, where it takes precedence. The comments
  in both scripts now describe this order. MUSIC prints the parameter file
  and rate path it uses in the hydro log.
- **New input** `EM_delta_y_max` = 3 in `music_dict` (MUSIC and package
  default; ≤ 0 disables the cut). The package documents a change in photon
  yields below 3 × 10⁻⁴ at q ≥ 0.2 GeV with the cut at 3. `photon_dict`
  gains `delta_y_max` = 3, which maps to `EM_delta_y_max` like the other
  `photon_dict` settings. Earlier runs had no cut, so default photon results
  can differ from the `355d0b1` pin at that level.
- **Checks.** Every `music_dict` key appears as an input name in MUSIC
  `39fd871`'s `src/read_in_parameters.cpp`. The photon job-generation test
  now sets `photon_dict['delta_y_max'] = 2.5` and checks
  `EM_delta_y_max  2.5` and `emission_parameter_file  photonParameters.input`
  in `music_input_mode_2`, `delta_y_max = 2.5` in
  `MUSIC/photonParameters.input`, and the `ph_rates` link. The full suite
  (`python3 -m pytest tests`, 76 tests) passed. MUSIC `39fd871` was not built
  or run here; a photon build and a fixed-seed event remain to be checked.

**Update: MUSIC `355d0b1`.** MUSIC is now pinned at
[`355d0b1`](https://github.com/MUSIC-fluid/MUSIC/commit/355d0b1a393447858b41bdf02fc3d01d8f2099a4),
which moves the photon package from `9ee6fd5` to
[`719c532`](https://github.com/chunshen1987/photonEmission_hydroInterface/commit/719c5329e4397d5c5b9d6551eccbb93ef00aab47).

- **Renamed input.** `EM_norder` is now `EM_vnOrder`. A user `music_dict`
  that still sets `EM_norder` gets a warning, and the value is passed to
  `EM_vnOrder` unless the file sets `EM_vnOrder` too.
- **New inputs** in `music_dict`, with MUSIC's defaults:
  - `EMRate_alphaS` = 0.2
  - `EM_turn_on_dilepton` = 1
  - `EM_dilepton_rate_order` = 1 (NLO)

  The `photon_dict` names `alpha_s`, `turn_on_dilepton` and
  `dilepton_rate_order` map to these EM_ inputs, as `norder` maps to
  `EM_vnOrder`.
- **New defaults**, which follow the package:

  | Setting | Old | New |
  | --- | --- | --- |
  | `EM_np` / `np` | 20 | 12 |
  | `EM_nphi` / `nphi` | 40 | 24 |
  | `EM_vnOrder` / `norder` | 10 | 5 (harmonics up to v₄) |

  The package now uses Gauss–Legendre nodes in ln p_T and uniform
  azimuthal nodes.
- **Harmonic check.** MUSIC stops unless `EM_nphi ≥ 2 EM_vnOrder − 1`.
  Job generation now raises the same error before it writes any jobs. The
  `arXiv_2410.22160` configs set `norder: 6`, which passes with
  `EM_nphi` 24.
- **LO dileptons are off by default.** The package writes only the
  dilepton rate that `dilepton_rate_order` selects. With the default (NLO),
  the six `Dilepton_QGPLO_*` files are no longer written. The HDF5
  packaging and `analysisKit/fetch_Qnch_from_hdf5.py` read only NLO
  files.
- **QGP photon coupling (changes results).** The QGP photon rates used a
  hard-coded g_s = 2 (α_s = 1/π ≈ 0.318), while the dilepton rates read
  `alpha_s`. Since `719c532`, both use `alpha_s`; the master default is
  0.2, as before. With 0.2, the QGP photon yields fall: the 2→2 channel to
  0.72–0.82 of before, the collinear channel to 0.63. Hadron-gas channels
  are unchanged. To reproduce photon results from before this update, set
  `photon_dict['alpha_s']` (or `music_dict['EMRate_alphaS']`) to
  `0.3183098861837907`. This also changes the NLO dilepton rate, which
  used 0.2 before, so no single value reproduces both. Upstream
  explanation: [QGP photon coupling](https://github.com/chunshen1987/photonEmission_hydroInterface/blob/719c5329e4397d5c5b9d6551eccbb93ef00aab47/docs/2026-12-04-qgp-photon-coupling.md).
- **Checks.**
  - **Build:** MUSIC `355d0b1` configured with `-Dphoton_emission=ON`,
    downloaded `719c532` and built on macOS.
  - **Inputs:** `music_dict` covers every input `read_in_parameters.cpp`
    reads, apart from the eight commented-out inputs listed below.
  - **Workflow:** the check below was repeated with the new inputs and
    exited 0. It wrote 118 spectrum files, the 132 from before less the six
    LO dilepton files.
  - **Momentum grid:** the integrated photon yield was 0.15028 with
    `EM_np` 12, 20 and 40, agreeing to 2 × 10⁻⁶ relative.
  - **Coupling:** against the `00e9a6b` run, the QGP photon channels
    differed as described above. With α_s = 1/π, every channel matched to
    within the 2 % interpolation error of the old 20-point grid. The
    integrated photon yield matched to 4 × 10⁻⁶ (0.194023 vs 0.194023).

## Changes

### Packages and build

- `codes/get_code_packages.sh` pins MUSIC `478ca98`. It no longer downloads
  `photonEmission_hydroInterface` as a separate package, so there is no
  `photonEmission_hydroInterface_code/` and no `hydro_photonEmission.e`.
- MUSIC's CMake still needs the photon sources at its own pinned revision
  (`9ee6fd5841d2f1e442988fe486546ab4b3f7d8ae`, in
  `MUSIC_code/cmake/PhotonEmission.cmake`). It runs `git archive` on them, so
  they must be a Git repository. The download script reads that revision from
  the MUSIC sources and clones that one commit into
  `MUSIC_code/photonEmission_hydroInterface`, keeping `.git`. The photon
  revision therefore follows the MUSIC pin, and iEBE-MUSIC keeps no separate
  pin for it.
- `codes/compile_code_packages.sh` builds MUSIC with `-Dphoton_emission=ON`
  and `-DPHOTON_EMISSION_SOURCE_DIR=...` by default. Setting
  `MUSIC_PHOTON_EMISSION=OFF` turns it off, and
  `MUSIC_PHOTON_EMISSION_SOURCE_DIR` selects another photon repository. The
  photon build needs GSL, HDF5, Git and `patch`, the same dependencies as the
  standalone photon code before it. The script copies the rate tables from
  `build/photon_emission_upstream/ph_rates` to `MUSIC_code/ph_rates`, because
  the images delete the build folders.
- The Docker files take `ARG MUSIC_PHOTON_EMISSION=ON`. Both publish workflows
  pass `MUSIC_PHOTON_EMISSION=ON`. The OSG file declares the argument before
  the first stage and again in `builder` and `cuda_builder`, because a build
  argument does not carry over from one stage to the next. Its CUDA rebuild of
  MUSIC passes the same photon options. Both runtime images drop the photon
  Git clone after the build, keep `MUSIC_code/ph_rates`, and no longer check
  `hydro_photonEmission.e`.

### Workflow

- `run_hydro.sh` removes any old `MUSIC/results/` before each run. After
  `sweeper.sh`, it moves MUSIC's `results/` contents (the photon and dilepton
  `*_Spvn*.dat` files) into `hydro_results`. The photon spectra now travel
  with the hydro results to `EVENT_RESULTS_<id>/hydro_results_<id>/`.
- `run_photon.sh`, the event-folder `photonEmission_hydroInterface/` and
  `run_photon()` in the driver are gone. With `compute_photons`, the driver
  accepts a MUSIC result only if it holds `*_Spvn*.dat` files, whether the
  result is fresh or reused. A hydro result from a checkpoint without the
  spectra is therefore run again, together with the stages that depend on it.
  HDF5 packaging and `analysis_is_ready` read the spectra from
  `hydro_results_<id>`. They also accept `photon_results_<id>` from
  checkpoints written by the earlier separate photon stage. The packaged
  dataset names are unchanged. `analysisKit/fetch_Qnch_from_hdf5.py` reads
  `<channel>_Spvn_tot_ypTdiff.dat` and `Dilepton_QGPNLO_Spvn_eq_MInv.dat`,
  and the new run writes both names.
- With `--pipeline_hydro`, the photons now run with MUSIC on the
  look-ahead (producer) threads, not on the consumer threads.
- For photon jobs, `generate_jobs.py` links `MUSIC_code/ph_rates` into the
  event's `MUSIC/` folder. It copies the `photon_dict` parameter file to
  `MUSIC/photonParameters.input` (since MUSIC `39fd871`; before,
  `MUSIC/photon_emission/parameters.dat`), the master value of
  `emission_parameter_file`. A top-level `*.dat` file in `MUSIC/` would be
  moved away by `sweeper.sh` after the first event of a job. Generation stops
  with a clear message if MUSIC was built without the photon emission.

### Parameters

- `music_dict` lists every input of MUSIC `478ca98`, 189 entries. The 194
  names MUSIC reads were taken from `read_in_parameters.cpp`, and the defaults
  from MUSIC's own default-input writer (`MUSIChydro <missing file>`). Each
  added entry has MUSIC's default value. Entries that already existed keep
  their iEBE-MUSIC values. `output_evolution_every_N_y` was removed because
  MUSIC no longer reads it (it uses the `x` step for `y`).
- Eight inputs are comments rather than entries, because writing MUSIC's
  default for them would change some runs:
  - `Eta_grid_min` and `Eta_grid_max`: an explicit value replaces
    `Eta_grid_size`.
  - `face_reconstruction`: its default depends on `beastMode`.
  - `bulk_viscosity_10_max_muB0p4` and `bulk_viscosity_10_max_muB0p2`: their
    defaults follow from `bulk_viscosity_10_max`.
  - `use_BQ_ratios`, `T_dependent_Bulk_to_S_ratio` and `epsilon_freeze`:
    aliases of other inputs.
- `compute_photon_emission` now sets `turn_on_EM_emission = 1` instead of
  `output_evolution_data = 2`. A user `music_dict` with
  `turn_on_EM_emission: 1` also switches `compute_photon_emission` on, as
  `calculate_polarization` already does for spin
  (`configure_photon_emission()`, called after `configure_polarization()`).
- MUSIC's `EM_` inputs override the photon parameter file for the momentum
  and mass grids, `norder`, `dileptonType`, `turn_on_muB`, viscosity, and the
  switching temperatures. If a user file or a Bayesian parameter file sets one
  of the old `photon_dict` names (`norder`, `np`, `T_sw_low`, ...), its value
  is copied to the matching `EM_` setting. An `EM_` setting that the user's
  `music_dict` sets itself takes precedence, with a warning.

## Changes in results and defaults

- Photons now come from MUSIC's grid rather than the evolution file. The
  sampling strides are `emission_every_N_timesteps`, `_x`, `_y` and `_eta`,
  default 1. The standalone integrator used the evolution file with its own
  `dx`, `dy` and `dTau`. The published configs in `config/arXiv_2410.22160`
  sampled the evolution every 2 cells in x and y and every 40 time steps.
  Spectra from those configs will not match their published numbers bit for
  bit. The upstream validation compares the two integrators on the same
  samples: [MUSIC emission report](https://github.com/MUSIC-fluid/MUSIC/blob/478ca98a14199eacefc3c2d76625c86b02c4b143/doc/emission_streaming.md).
  Those configs still set `output_evolution_data: 2`, which photons no longer
  need. They were left unchanged.
- For users who set nothing, the photon defaults change from the old master
  `photon_dict` values to MUSIC's `EM_` defaults:

  | Setting | Old master `photon_dict` | MUSIC `EM_` default |
  | --- | --- | --- |
  | Switching temperature | linear window, `T_sw_low` 0.1795 to `T_sw_high` 0.180 GeV | sharp switch, `EM_Rate_T_sw` 0.180 GeV |
  | Dilepton rapidity window | [-0.5, 0.5] | [0, 1] |

  The other shared defaults are equal. In boost-invariant runs a dilepton
  window of unit width gives the same yield. In 3+1D runs the window
  matters.
- MUSIC writes the spectra only when the evolution completes. A run that
  stops at `Total_evolution_time_tau` before freeze-out writes none, exits
  with status 1, and the event fails.

## Checks

| Check | Result |
| --- | --- |
| `python3 -m pytest tests/` | 76 passed, 78 subtests |
| New tests | Missing photon output fails the hydro stage. MUSIC's `results/` is collected into `hydro_results`. A checkpointed hydro result without spectra is run again. Legacy `photon_results_<id>` spectra are packaged. Job generation writes the `EM_` mapping, the `ph_rates` link and the parameter file, and `turn_on_EM_emission` switches the photons on. The compile script forwards `photon_emission` ON/OFF and stages `ph_rates`. The Docker files and workflows set the argument. |
| Parameter equivalence | For all 68 user configs under `config/`, `music_input_mode_2` from the old and new master was parsed by MUSIC `478ca98`'s `read_in_parameters`. Its `[run]` section was the same apart from `emission_parameter_file`, which MUSIC does not use while the emission is off. `arXiv_2203.04685` (2 files) fails in both masters with the existing iSS output-format error. For the two `arXiv_2410.22160` photon configs, the new input adds `turn_on_EM_emission 1`, `EM_norder 6` and the 0.1795 to 0.180 GeV switch window from their `photon_dict`. |
| Real-code workflow (macOS, Apple clang) | MUSIC `478ca98` built with `-Dphoton_emission=ON`. A generated `run_hydro.sh` ran it twice in one folder, as two events in one job. Inputs: master-generated input, 2D Gaussian IP-Glasma-format initial condition (41 × 41, 12 fm, peak 30 GeV/fm³), ideal-gas EoS, τ₀ = 0.4 fm/c. Both runs exited 0, and the photon and dilepton `*_Spvn*.dat` files landed in `hydro_results` next to the surface. `MUSIC/results` was removed, and the parameter file survived the second run. `photon_total_Spvn.dat` was byte-identical between the runs. `EM_norder 4` gave the expected 11 columns. |
| Download and build | The photon-clone step of `get_code_packages.sh` fetched `9ee6fd5` from GitHub. MUSIC then configured (`Photon emission revision: 9ee6fd5...`), built and installed with the compile script's options. |

## Not verified

- No Docker image was built, and the CUDA build with the photon emission
  was not compiled.
- The full `compile_code_packages.sh` and the GitHub `BuildTest` workflow
  were not run end to end. Only their MUSIC part and the stub tests ran.
- No physics comparison of photon spectra between the old standalone path
  and the in-memory path was made within iEBE-MUSIC. The upstream report
  covers that.

## Reproduction

```bash
cd codes && ./get_code_packages.sh && ./compile_code_packages.sh
# without photons: MUSIC_PHOTON_EMISSION=OFF ./compile_code_packages.sh
python3 -m pytest tests/
```

Docker: `--build-arg MUSIC_PHOTON_EMISSION=OFF` builds MUSIC without photons.
