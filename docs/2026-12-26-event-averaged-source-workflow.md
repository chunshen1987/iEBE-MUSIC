# Event-averaged string sources (MUSIC Initial_profile 132) in the workflow

Date: 2026-12-26 (updated 2026-12-29: user-defined centrality classes)

## Scope

- Pin 3dMCGlauber at
  [`10b9883`](https://github.com/chunshen1987/3dMCGlauber/commit/10b98830fbc88b828fc7dd5e5c3bbc1bbd0bc561)
  (from `a8e03f6`) and MUSIC at
  [`11f1d44`](https://github.com/MUSIC-fluid/MUSIC/commit/11f1d44d78f823833f68ba934f1d2ac847293301)
  (from `e1542f8`, branch `gpu`).
- Add the new 3dMCGlauber parameters to `mcglauber_dict`, with a new
  `averaged_source_nev` for the number of averaged events.
- Run `Initial_profile 132` from the driver.
- Loop the jobs of a campaign through ten centrality classes.
- Record the centrality of each event in the event's HDF5 group.

## Upstream changes

3dMCGlauber (`e3d9df4`, `10b9883`; upstream report
`doc/2026-12-17-event-averaged-source.md`):

- `event_averaged_source = 1` makes `3dMCGlb.e nev ...` average the string
  source terms of the `nev` accepted events in `cenMin`–`cenMax`, and write one
  float32 table (`averaged_source_file`). The sources are MUSIC's string
  sources (`HydroSourceStrings`), integrated over the deposition time. Each
  event is shifted to the centroid of its mid-rapidity strings and rotated so
  that their Ψ₂ lies on +x (`averaged_source_align`, `averaged_source_eta_window`).
- The grid is set by size and point count per axis (`averaged_source_{eta,x,y}_size`,
  `averaged_source_n{eta,x,y}`), centred at 0.
- The mode writes no strings, spectators, binary collisions, or density
  files. It writes `events_summary.dat`, which in this mode adds Ψ₂, ε₂, the
  centroid and the string count of each event, and `rapidity_shift.dat`.
- The minimum-bias table key excludes all of the new parameters.

MUSIC (`5e2d68e`, `4c4bbda`, `11f1d44`):

- `11f1d44` adds `Initial_profile 132`. It reads the table from
  `Initial_Distribution_input_filename`, replaces the hydro grid with the grid
  of the file, and deposits the whole source at `Initial_time_tau_0`. It adds
  no input parameters.
- `5e2d68e` changes two physics paths:
  - The viscosity tables `EOS/shear_1DGen.bin` and `bulk_1DGen.bin` are read
    as floats. Before, those viscosity options ran with zero viscosity
    (MUSIC PR 39).
  - In boost-invariant runs, the cells frozen out at τ₀ are written per unit
    rapidity (PR 40).
  Runs that use either path change.
- `4c4bbda` updates only the reference sums of a test.

## Changes in iEBE-MUSIC

`codes/get_code_packages.sh`: new pins.

`config/parameters_dict_master.py`:

- New `mcglauber_dict` entries: `event_averaged_source` (0),
  `averaged_source_nev` (1000), `averaged_source_file`, the six grid
  parameters (upstream defaults: η_s 16/161, x and y 30 fm/151), and
  `averaged_source_align` and `averaged_source_eta_window`. The
  `Initial_profile` comment in `music_dict` lists 132.
- `configure_event_averaged_source()` runs from `set_derived_settings()`, so
  in both the native and the container generator. With `Initial_profile 132`
  it does the following:
  - It needs `3DMCGlauber_dynamical`, with `database_name` set to `self` or
    `fixCentrality`, and a positive integer `averaged_source_nev`.
  - It sets `event_averaged_source = 1`.
  - It copies MUSIC's string source settings into 3dMCGlauber:
    `string_source_sigma_x`, `string_source_sigma_eta`,
    `stringTransverseShiftFrac`, `string_tilt_update` and
    `stringPreEqFlowFactor`. It also sets `baryon_rest_mass` from
    `string_baryon_rest_mass` and `electric_charge_rest_mass` from
    `string_charge_rest_mass`.
  - A value that the user file or the parameter file sets in
    `mcglauber_dict` and that differs from MUSIC's stops job generation. A
    parameter file that changes a MUSIC setting moves the 3dMCGlauber value
    with it.
  - MUSIC's `Initial_Distribution_input_filename` defaults to
    `initial/event_averaged_source.dat`. Any other value stops job
    generation, because the driver stages the source at that path.
  - `event_averaged_source = 1` without `Initial_profile 132` also stops job
    generation.

`codes/hydro_plus_transport_driver.py`:

- The driver reads `event_averaged_source`, `averaged_source_nev` and
  `averaged_source_file` from `3dMCGlauber/input`. Its only new
  command-line option is `--centrality_bins` (2026-12-29, below).
- In averaged mode it runs `./3dMCGlb.e <averaged_source_nev> input <seed> cenMin=.. cenMax=..`.
  - The seed is `glauber_seed(event_id)`, as for single events, so each
    event of a job averages a different, independent set of collisions.
  - The source goes to `EVENT_RESULTS_<id>/event_averaged_source_<id>.dat`
    and is copied to `MUSIC/initial/event_averaged_source.dat`.
  - `events_summary.dat` becomes `averaged_events_summary_<id>.dat` and is
    archived in the event's HDF5 group.
  - A restart reuses the source when the source and the summary are both
    present, as it does for the strings of single events.
- **Centrality classes.** With `database_name = self`, the averaged sources
  of job k use class `k mod 10` of
  `[0-5, 5-10, 10-20, 20-30, 30-40, 40-50, 50-60, 60-70, 70-80, 80-90]`.
  - The job index is `hydro_id0 // n_hydro`. Every generator gives job k the
    first event `first_event + k*n_hydro`, and on OSG `$(first_event)` is that
    value. With `-id 0`, job k is the HTCondor `$(Process)`, so the existing
    OSG scripts need no change.
  - With `first_event` not a multiple of `n_hydro`, consecutive jobs still
    take consecutive classes, starting from another class.
  - **User-defined classes (2026-12-29).** The list above is the default.
    `averaged_source_centrality_bins` in `control_dict`, a nested list of
    `[cenMin, cenMax]` bins, e.g. `[[0, 20], [20, 40], [0, 5], [5, 10]]`,
    replaces it. The generator passes it to the driver as
    `--centrality_bins=0:20,20:40,0:5,5:10`, and job k uses bin
    `k mod (number of bins)`. The bins may overlap or leave gaps, and their
    limits may be fractional.
    - Every bin needs `0 <= cenMin < cenMax <= 100`. A bad bin or an empty
      list stops job generation, and the driver exits with status 2.
    - The same happens if the list is set without `Initial_profile 132` or
      with `database_name` other than `self`, where it would have no effect.
    - This replaces the list of boundaries `averaged_source_centrality_edges`
      (`--centrality_edges`) of commit `eabfac0`. A user file that still sets
      it stops job generation as an unknown `control_dict` parameter.
    - A container campaign needs an image with this version of the code.
    - An event that restarts with its archived source keeps the class the
      source was made with.
  - With `fixCentrality`, the class is `cenMin`–`cenMax` of the input.
  - Single events (`Initial_profile 13`/`131`) keep the 1% bins of
    `mapEventIdToCentrality`.
- **Centrality in the HDF5 file.** `stage_local_glauber_event` writes
  `centrality_<id>.dat` for every 3dMCGlauber event generated in the job
  (self or fixCentrality, averaged or not). `zip_results_into_hdf5` sets the
  following attributes on group `spvn_results_<id>`:
  - `centrality_min` and `centrality_max` (%);
  - `centrality`, a string such as `b"10-20"`;
  - `n_averaged_events`, for averaged sources only.

  `collect_job_results.py` (`Group.copy`) and the OSG
  `combine_multiple_hdf5.py` (`h5o.copy`) keep group attributes, so the
  values reach `RESULTS_*.h5` and the merged databases. Events packaged
  before this change, or fetched from a database, have no such attributes.
- **Disk.** The averaged source is binary and too large for the event
  archive (132 MB on the default grid). It is deleted from `EVENT_RESULTS_<id>`
  after packaging. A copy is kept in `hydro_results_<id>` only when the hydro
  results are saved. The file is still in the OSG checkpoint archive while an
  event is in progress.

## Running a campaign

```python
control_dict = {'initial_state_type': '3DMCGlauber_dynamical', ...}
mcglauber_dict = {'database_name': 'self', 'averaged_source_nev': 1000, ...}
music_dict = {'Initial_profile': 132, 'Initial_time_tau_0': ..., ...}
```

On OSG, run `generate_singularity_jobs.py -c OSG -n 10 -n_hydro 10 -id 0 ...`
(or `Cluster_supports/OSG/generate_submission_script.py -n 10 -nev 10 -id 0`).
This gives 10 events in each of the 10 classes. `-n 20` gives 20 events per
class.

## Checks

Demonstrated:

- `python3 -m pytest -q tests`: 79 passed (76 before, plus 3 new tests).
  - `test_event_averaged_source_follows_music_string_settings`
    (`tests/test_job_generation.py`) checks the following:
    - The generated `3dMCGlauber/input` has `event_averaged_source 1`, the
      user's `averaged_source_nev`, and MUSIC's settings, including one that
      a parameter file changes.
    - MUSIC reads `initial/event_averaged_source.dat`.
    - These settings stop job generation and leave no job folder: a
      conflicting `baryon_rest_mass`, a database file, `averaged_source_nev = 0`,
      and `event_averaged_source = 1` without 132.
  - `test_event_averaged_sources_loop_through_centrality_classes`
    (`tests/test_hydro_workflow.py`) checks job 2 of a campaign with two
    events per job, through the generated `submit_job.script` and stub
    executables:
    - Both events call `3dMCGlb.e 25 input <seed> cenMin=10 cenMax=20`, with
      different seeds.
    - MUSIC reads the staged source.
    - The HDF5 groups have `centrality = 10-20`, `n_averaged_events = 25`, and
      the summary dataset.
    - The source and the centrality file are removed after packaging, and the
      source is kept with the saved hydro results.
    - The class sequence for jobs 0–11 is the list above, repeating.
  - `test_single_glauber_events_record_their_centrality`: a single event
    (event 1, bin 90–91%) gets the `centrality` attribute and no
    `n_averaged_events`.
- User-defined classes (2026-12-29): all 80 tests pass, with stub executables.
  `test_centrality_bins_replace_the_default_classes` checks that job 3 with
  `[[0, 2.5], [2.5, 40]]` runs `cenMin=2.5 cenMax=40`, with and without
  `--pipeline_hydro`, and records `2.5-40` in the HDF5 group. It also checks
  that jobs 0–4 with `[[0, 20], [20, 40], [0, 5], [5, 10]]` use these bins in
  order and then 0–20 again, and that job 2 runs `cenMin=0 cenMax=5`. Bad
  bins (`cenMin >= cenMax` among them), and lists that the run would not use,
  stop the driver and job generation.
- **Real 3dMCGlauber.** 3dMCGlauber `10b9883` was built locally (macOS,
  Homebrew g++-15; Apple clang lacks `std::cyl_bessel_k`). It was run through
  the driver's `stage_local_glauber_event`, with the input that
  `config/parameters_dict_master.py` wrote. The settings were Au+Au at 200
  GeV, `Initial_profile 132`, `string_source_sigma_x 0.4`,
  `averaged_source_nev 20`, a 57 × 81 × 81 grid and seed 777. The event was
  hydro_id0 = 20 with n_hydro = 10, which is job 2 and class 10–20%.
  - 3dMCGlauber averaged 20 events. ⟨Npart⟩ = 238 and b ≈ 5 fm, as expected
    for Au+Au at 10–20%.
  - ⟨E⟩ = 23890 GeV and ⟨Pz⟩ = 140 GeV, all of it inside the grid.
  - The file header reads version 1, 9 columns, 57 × 81 × 81 cells,
    η_min −7, dη 0.25, x_min −12 fm, dx 0.3 fm, and nev 20. The file is
    13 463 236 bytes, the size of that grid.
  - The centrality file reads `10 20 20`.

Not run:

- MUSIC `11f1d44` was not built or run here, with 132 or any other profile.
  The upstream commit reports an end-to-end check: for an Au+Au 20–30%
  average, E, Pz, N_B and N_Q after the deposit equal the file header.
- No full event (iSS, transport, analysis) was run with real codes.
- The CI build (`.github/workflows/BuildTest.yml`) was not run with the new
  pins.

## Remaining points

- `averaged_source_nev` is written to `3dMCGlauber/input` so that the driver
  can read it. 3dMCGlauber ignores it, but it is not in 3dMCGlauber's
  excluded set, so it enters the minimum-bias table key. Changing it
  regenerates the table (50,000 calibration events) instead of reusing a
  saved one.
- The averaged source has no event-by-event fluctuations. The events of a
  job differ only by their independent sets of averaged collisions, and the
  iSS and transport seeds. Observables from these runs are averages over
  sources, not over events.
- In averaged mode, the class comes from the job, not from the event ID. A
  campaign needs 10 jobs, or a multiple of 10, to cover the default classes
  evenly (with user-defined classes, a multiple of their number).
- The analysis kit still bins events in centrality by multiplicity. It does
  not read the new attributes.
