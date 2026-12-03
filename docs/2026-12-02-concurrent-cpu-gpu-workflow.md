# Overlapping GPU hydro with CPU sampling and transport

## Scope

On a GPU node, a job runs its events one after another. The GPU runs MUSIC
and then sits idle while iSS samples, the afterburner runs, and the toolkit
analyzes and packages the event on the CPU. While MUSIC runs, the CPU cores
reserved for transport are mostly idle.

This note records an investigation of running the initial state and MUSIC of
event k+1 while event k is in iSS and transport. It also records the
implementation that followed on branch `concurrentCPUGPU`. The workflow is
opt-in through `--pipeline_hydro`.

Sources read:

- `codes/hydro_plus_UrQMD_driver.py`, `generate_jobs.py`,
  `generate_singularity_jobs.py`,
  `Cluster_supports/OSG/generate_submission_script.py`, the WSU and Roihu
  container launchers, and `tests/`, at repository `ac6fa10`
- MUSIC at the pinned revision `c95a313866cad8e42178bfde368319e1da1c0fcf`:
  `src/evolve.cpp` and `src/device/device_hydro.cpp`

## Sequential workflow

Without the option, `main()` runs each event's stages in this order:

| Stage | Hardware | Shared job folders it writes |
| --- | --- | --- |
| Checkpoint restore, packaged or analysis-ready shortcuts | CPU, short | `EVENT_RESULTS_<id>` only |
| Initial state: 3D-Glauber, IPGlasma, or database fetch | CPU | `3dMCGlauber/`, `ipglasma/`, `MUSIC/initial/`; before this change also `hadronic_afterburner_toolkit/rapidity_shift.dat` |
| KoMPoST (IPGlasma+KoMPoST) | CPU, OpenMP | `kompost/`, `MUSIC/initial/` |
| MUSIC | GPU, plus CPU OpenMP (finding 4) | `MUSIC/` |
| Photons (optional) | CPU, OpenMP | `photonEmission_hydroInterface/` |
| Spin (optional), iSS with the afterburner | CPU, `n_transport` workers | `Trasport_ev_*` |
| Analysis and HDF5 packaging | CPU | `hadronic_afterburner_toolkit/results` |

All GPU entry points use this order. The Wayne State, NERSC and OSG container
jobs run the native driver inside the container with one GPU and `n_threads`
CPUs.

## Pipelined workflow

The driver splits each event into two parts:

- **Producer:** `prepare_event`. It covers the checkpoint restore, the
  initial state, KoMPoST, and MUSIC.
- **Consumer:** `finish_event`. It covers photons, spin, iSS with the
  afterburner, the analysis, and packaging.

With `--pipeline_hydro`, a single background thread runs `prepare_event` for
event k+1 while the main thread runs `finish_event` for event k. At most one
event runs ahead. This bounds the extra disk use to one hydro output, and it
keeps the GPU busy whenever MUSIC is shorter than the CPU half. Without the
option, the same two functions run in turn.

For a job with N events, producer time P and consumer time C per event:

- serial: `N (P + C)`
- pipelined: `P + (N - 1) max(P, C) + C`

For large N the speedup approaches `(P + C) / max(P, C)`, which is at most
2 when P = C. A job with one event gains nothing. Pipelined campaigns should
therefore run several hydro events per job (`-n_hydro`, or `-nev` for the
standalone OSG generator).

## Findings

### 1. Each event's random seeds do not depend on execution order (code reading, demonstrated with stubs)

Each event derives its seeds from its event ID and the base seed:

- 3D-Glauber: `glauber_seed` → `stage_seed(..., event_id)`
- IPGlasma: `seed*1000000 + evid` in `run_ipglasma.sh`
- iSS: `stage_seed(..., f"iSS:{event_id}")`

Every event writes to its own `EVENT_RESULTS_<id>`. Running event k+1's hydro
early therefore changes neither its seeds nor its outputs. With a fixed seed,
serial and pipelined stub runs gave byte-identical per-event samples. Runs
with random seeds (`-1`) stay unreproducible, as before.

The pipelined mode does change one input: the centrality bin that a
3D-Glauber event generated in the job receives for a given ID
(finding 6).

### 2. One shared file moved to the consumer (demonstrated)

`stage_local_glauber_event` used to copy the event's `rapidity_shift.dat`
into `hadronic_afterburner_toolkit/` while staging the initial state. Two
consumer stages read that file:

- the toolkit analysis, through `readRapidityShiftFromFile`
- the HBT workers, through a link to
  `../../hadronic_afterburner_toolkit/rapidity_shift.dat`

In a pipeline, event k would then be analyzed with event k+1's shift. A
prototype that kept the copy in the initial-state stage failed this way:
`shift 912229986 vs samples 405277873405277873`, exit 73.

The new `stage_toolkit_rapidity_shift` stages the shift from
`EVENT_RESULTS_<id>/rapidity_shift.dat` at the start of the consumer. It
applies under the same conditions as before:

- **3D-Glauber participants:** the shift file is removed.
- **3D-Glauber dynamical, generated in the job (`self` or `fixCentrality`):**
  the event's shift is copied.
- **Database inputs:** the file is untouched.

In sequential runs, the only difference is when the copy happens.

No other producer stage writes a file that the consumer reads. Each producer
stage publishes to `EVENT_RESULTS_<id>` by `shutil.move` within one file
system, which is a rename.

### 3. Checkpoints and SIGTERM must stop the look-ahead hydro (demonstrated)

`checkPoint` calls `sys.exit(85)` after 12 hours. Python waits for
`ThreadPoolExecutor` threads at exit, so a running look-ahead MUSIC would
delay that exit until it finished. The driver now handles this in three
ways:

- **Separate process groups:** each producer command runs in its own
  process group, and the groups are tracked. Any exception in the
  pipelined loop, including `SystemExit(85)`, terminates those groups before
  the exception propagates.
- **Checkpoint placement:** the checkpoint check that used to follow MUSIC
  now runs at the start of the consumer, for the same event.
- **SIGTERM:** while pipelining, the driver turns SIGTERM into exit code 143.
  The handler stops the producer commands *before* unwinding. A test found
  this ordering necessary. SIGTERM often arrives while the main thread waits
  on the iSS worker pool. Unwinding waits for those workers first, and in
  that run the look-ahead MUSIC finished in the meantime.

Stopping a stage loses nothing, because its outputs are published by
rename. The OSG wrapper already moves every `EVENT_RESULTS_*` folder into
`checkpoint/` on exit 85, so a finished look-ahead hydro also survives a
restart.

A separate process group does not receive a terminal's SIGINT directly.
Ctrl-C still raises `KeyboardInterrupt` in the driver, which stops the
groups. Slurm and HTCondor stop jobs by cgroup or process family, which
covers these processes.

### 4. MUSIC on the GPU still uses CPU threads (code reading)

At the pinned MUSIC, `Evolve::AdvanceRK` calls `deviceHydro_->advanceStep`
when a GPU backend is active. Other work remains as OpenMP loops on the
host:

- the Cornelius freeze-out surface search (`FindFreezeOutSurface_Cornelius`,
  `evolve.cpp:1213`)
- host–device field transfers (`uploadT` and `downloadT`,
  `device_hydro.cpp:955` and `994`)
- edge and regrid checks

In sequential jobs, `run_hydro.sh` gives MUSIC all `n_threads`. Pipelined
jobs therefore split the job's threads:

- **Producer:** `--hydro_threads` OpenMP threads (default 1) for MUSIC,
  KoMPoST, and IPGlasma.
- **Consumer:** the remaining threads run the transport workers, photons,
  and spin.

The best value of `--hydro_threads` depends on how much of MUSIC's time the
freeze-out search takes. It has not been profiled.

Producer stages that run entirely on the CPU, such as IPGlasma generated in
the job and KoMPoST, share the CPU budget with transport. The pipeline
still helps when they are short compared with transport.

### 5. Other effects

- **Disk:** up to two events' hydro outputs exist at once, including
  `evolution_all_xyeta.dat` when photons are on.
- **Logs:** stage messages now carry the event ID, because the two halves
  interleave.
- **GPU memory:** only one MUSIC process runs at a time, so GPU memory needs
  are unchanged.
- **Exit codes:** 71 still takes precedence over 73. Per-event outcomes
  replace the two shared flags.

### 6. Alternating centralities defeat the overlap (code reading, demonstrated with stubs)

With database `self`, 3D-Glauber receives the 1% centrality cut
`cenMin=c cenMax=c+1`. The cut comes from `mapEventIdToCentrality`. The last
digit of the ID selects the decile in the order 0, 90, 10, 80, …, 40, 50%,
and the tens digit selects the 1% bin. Consecutive IDs therefore alternate
between central and peripheral collisions: IDs 0, 1, 2, 3 give 0, 90, 10,
80%. This balances MPI jobs that each run a few consecutive events.

In the pipeline, each step lasts `max(P_{k+1}, C_k)`, which pairs the next
hydro with the current transport. With alternating events, every step pairs
a central stage with a peripheral one. The step lasts as long as the central
stage, and the other resource idles for most of it.

Take P = C = w for each event:

- Total time: `w_0 + Σ_k max(w_k, w_{k+1}) + w_{N-1}`.
- Monotone or single-peaked orderings: `Σ w + w_max`, the minimum up to the
  unavoidable fill and drain.
- Alternating heavy (10) and light (1) events, four events: 41 units,
  against 44 serial and 32 with the two heavy events first.

**Change.** With `--pipeline_hydro`, `mapEventIdToCentrality(event_id,
pack_neighbors=True)` swaps the two digits:

- The tens digit selects the decile, still in the order 0, 90, 10, 80, ….
- The last digit selects the 1% bin.

Ten consecutive IDs then fill one decile in adjacent bins: IDs 0–9 give
0–9%, 10–19 give 90–99%, and 20–29 give 10–19%.

Properties:

- **Jobs:** a job of up to ten events, aligned to a block of ten, is packed
  into one decile. Longer jobs hold one or more such runs with one jump
  between consecutive blocks.
- **MPI balance:** successive blocks of ten still alternate central and
  peripheral deciles, so jobs of ten events keep the coarse central and
  peripheral balance.
- **Coverage:** both mappings cover every 1% bin exactly once per 100
  consecutive IDs. A campaign of whole 100-ID blocks has the same bins in
  both modes. Smaller pipelined campaigns are concentrated in a few deciles;
  for example, IDs 0–19 give 0–9% and 90–99%.
- **Event identity:** for a given ID and base seed, the 3D-Glauber seed is
  unchanged, but the centrality bin differs between modes. The same event ID
  is therefore a different collision in sequential and pipelined campaigns.
  Initial states from databases, IPGlasma, and `fixCentrality` are not
  affected.
- **Sequential runs:** they use the original mapping and keep the same
  command line, including float values such as `cenMin=90.0`.
- **Provenance:** the driver logs the cut of each event as
  `Event <id>: 3D-Glauber centrality <c>-<c+1>%`.

## Implementation

### Driver

`codes/hydro_plus_UrQMD_driver.py` changes as follows:

- `main` is split into `prepare_event` and `finish_event`.
- An optional trailing `--pipeline_hydro` argument enables the pipeline.
  The positional arguments are unchanged.
- The look-ahead commands run through a tracked `call`, and the driver adds
  `terminate_producer_commands`, `stop_producer`, and the SIGTERM handler.
- `stage_toolkit_rapidity_shift` stages the rapidity shift in the consumer.
- With `--pipeline_hydro`, `mapEventIdToCentrality` gives consecutive
  3D-Glauber events adjacent centrality bins (finding 6).

### Native jobs

`generate_jobs.py` has two new options, `--pipeline_hydro` and
`--hydro_threads N` (default 1). With them:

- The job's thread count rises to at least `n_transport + hydro_threads`.
- `run_hydro.sh`, `run_kompost.sh`, and `run_ipglasma.sh` use
  `hydro_threads`. Photons and spin use the remaining threads.
- `submit_job.script` passes `--pipeline_hydro` to the driver.
- `.job_inputs.json` records the two settings only when the pipeline is on,
  so existing campaigns are still reused by `--continueFlag`.

### Container jobs

`generate_singularity_jobs.py` takes the same two options and checks that
`-n_th` exceeds `--hydro_threads`:

- **Wayne State, Roihu, and NERSC:** the jobs use `n_threads - hydro_threads`
  transport workers. `submit_job.script` exports `IEBE_HYDRO_THREADS`, which
  Apptainer, Singularity, and Shifter pass into the container.
  `run_singularity.sh` and `run_apptainer.sh` forward the setting to the
  image's `generate_jobs.py` if its `--help` lists `--pipeline_hydro`.
- **OSG GPU jobs:** the setting goes to `write_campaign`.

The standalone OSG generator takes the same options. Its generated launcher
reserves `hydro_threads` of the slot's CPUs and gives the rest to transport.

Every launcher falls back to sequential events for images that predate the
option. It prints a warning and gives all threads to transport.

Example:

```bash
python3 generate_singularity_jobs.py -c osg --gpu --pipeline_hydro \
    --hydro_threads 1 -par parameters.py -n 100 -n_hydro 5 -n_th 8 \
    -singularity osdf:///ospool/ap40/data/USERNAME/images/iebe-music-cuda.sif
```

User documentation is in `docs/SphinxDoc/usage.rst`.

## Checks performed

All checks used stub executables. No physics codes ran, and nothing ran on
a GPU. Platform: macOS, Python 3.14, pytest.

**Full suite.** `TMPDIR=/private/tmp python3 -m pytest -q tests/` passed:
71 tests and 72 subtests. Seven of the tests are new.

**`tests/test_hydro_workflow.py`:**

- **`test_pipelined_hydro_overlaps_transport_with_serial_results`:** a
  three-event 3D-Glauber dynamical job through the generated
  `submit_job.script` with fixed base seed 5. MUSIC and each iSS worker
  sleep 0.5 s.
  - The Glauber seed flows into strings, surface, and samples, and into the
    rapidity shift. The analysis stub fails unless the staged shift belongs
    to the event it analyzes.
  - The hydro of events 1 and 2 overlapped iSS in pipelined mode and not in
    serial mode.
  - The samples were byte-identical between modes and distinct across
    events. The Glauber stand-in ignores the centrality cut, so the samples
    follow the seeds only.
  - 3D-Glauber received `cenMin=0.0, 90.0, 10.0` in serial mode and
    `cenMin=0.0, 1.0, 2.0` in pipelined mode.
- **`test_centrality_mappings_cover_every_bin_once_per_hundred_events`:**
  checked IDs 0–299.
  - The default mapping equals the previous implementation.
  - Both mappings cover each 1% bin once per 100 IDs.
  - In pipelined mode, every block of ten IDs steps through adjacent bins,
    and the blocks alternate deciles 0, 90, 10, 80, ….
- **`test_checkpoint_stops_the_lookahead_hydro`:** the walltime trigger is
  forced 0.5 s into event 1's 2 s hydro.
  - The driver exited 85 within 3.5 s.
  - The second MUSIC never finished, and no `hydro_results_1` was published.
  - Event 1 kept its Glauber outputs.
  - A restart packaged both events.
- **`test_sigterm_stops_the_lookahead_hydro`:** SIGTERM was sent to the
  generated job while event 1's MUSIC ran alongside 3 s of event 0
  transport.
  - The job exited 143, and the second MUSIC never finished.
  - Before the handler stopped the producer, this test failed: MUSIC ran to
    completion.

**`tests/test_job_generation.py`:**

- **Native thread budgets:** with `-n_th 4 -n_transport 4 --pipeline_hydro
  --hydro_threads 2`, the job got 6 threads.
  - MUSIC got 2 OpenMP threads, and spin got 4.
  - The driver received `--pipeline_hydro`.
  - The metadata records the settings. `--continueFlag` reuse works, and a
    different setting is rejected.
  - Sequential campaigns keep the earlier metadata and driver arguments.
- **Container hand-off:**
  - A Wayne State GPU campaign exported `IEBE_HYDRO_THREADS=2` and launched
    4 transport workers of 6 threads.
  - Both container launchers forwarded the flags to a stand-in image
    generator. They fell back to 6 workers with a warning for an image
    without the option, and ran sequentially without the variable.
  - The OSG GPU launcher used 3 transport workers out of 4 threads, or 4
    with an older image.
- **Validation:** too few threads and `--hydro_threads 0` are rejected
  before any campaign is published.

**Other checks:**

- The timing-sensitive driver tests passed four repeated runs.
- **Earlier prototype run:** in a four-event stub campaign with 1 s for
  MUSIC and 1 s for iSS, wall time fell from 10.2 s serial to 5.8 s
  pipelined. The model above predicts 8 s and 5 s plus about 0.5 s of
  overhead per event.
- Python edits were formatted with the repository's YAPF style, restricted
  to the changed lines.

## Remaining uncertainties

- The real speedup has not been measured. It depends on P and C for the
  collision system and grid, on `n_transport`, the afterburner, and
  `--hydro_threads`. Measure it on a GPU node with fixed-seed runs in both
  modes, recording wall time, GPU utilization (`nvidia-smi dmon`), and
  per-stage times.
- The CPU cost of MUSIC's host-side freeze-out is inferred from the source,
  not profiled. The default `--hydro_threads 1` may slow MUSIC compared with
  sequential runs.
- Container images must be rebuilt from this branch before the pipelined
  workflow is used. Older images run the events in sequence.
- Live scheduler behavior has not been exercised: Slurm and HTCondor signal
  delivery, and OSG checkpoint transfer with a look-ahead event folder.
- The gain from packing centralities rests on the timing model and on the
  workload growing with centrality. It has not been measured with real
  3D-Glauber events.
- Jobs of more than ten events, or jobs that do not start at a multiple of
  ten, include a jump between deciles. A mapping tied to the job layout could
  avoid this, but the centrality of an ID would then depend on the campaign
  layout.

## Provenance

- Repository: branch `concurrentCPUGPU`, based on `ac6fa10`.
- MUSIC `c95a313866cad8e42178bfde368319e1da1c0fcf`, read only.
- No physics parameters, seeds, file formats, or HDF5 contents changed.
  Sequential runs produce the same outputs as before.
- With a fixed seed, pipelined runs produce the same per-event outputs as
  sequential runs, except for 3D-Glauber events generated in the job
  (database `self`). Those get a different 1% centrality bin for the same
  ID, and the same set of bins over whole 100-ID blocks.
