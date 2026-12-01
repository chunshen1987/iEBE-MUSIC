# Job generation and driver audit

- **Date** 2026-12-01
- **Repository revision** `fce2703` (branch `devGPU`)
- **Scope** `generate_jobs.py`, `generate_singularity_jobs.py`, `utilities/job_generation.py`, the scripts in `codes/`, and the `Cluster_supports/` and collection scripts they generate or launch. Pinned external sources were read for 3dMCGlauber `7ad59b4`, iSS `50c7335`, MUSIC `c95a313`, IP-Glasma `8b3b201`, and the hadronic afterburner toolkit `bd15f02`.
- **Outcome** Findings 1, 4, 5, 7, and 8 are fixed in the working tree, as described in [Fixes](#fixes). The others remain open. Finding text and line numbers describe the baseline revision.

"Reproduced" means shown with generated scripts and stub executables. "Code reading" means not executed. No physics executable, container, or scheduler was run.

## P1 findings

1. **Fixed seeds give every transport worker the same iSS seed (reproduced).** `generate_jobs.py:488` computes `randomSeed + iev`, where `iev` is the iteration within a worker. The worker index is absent. Two workers both received `randomSeed=10` on the same surface. iSS uses the argument directly and derives the transport seed from it, so the workers are expected to write identical samples that are merged as independent oversamples. This affects any `-seed >= 0` run with more than one worker, and OSG jobs always have a nonnegative seed. OSG launchers set workers equal to threads. The [iSS UrQMD note](2026-11-28-iss-urqmd-workflow.md) recorded the shared seed but not this consequence. The same base seed is also reused for every hydro event in a job. *Proposed:* derive a distinct seed from base seed, event ID, worker, and iteration.
2. **HBT analysis always fails (reproduced).** `generate_jobs.py:565` runs the pinned toolkit's `average_event_HBT_correlation_function.py`, which globs `UrQMD*/UrQMD_results`. Jobs now use `Trasport_ev_*/transport_results`. The script raises `IndexError`, and the event exits 73. The toolkit's `dev` branch has the same paths. Repository tests replace this script with a stub. *Proposed:* average from a script kept here or update the toolkit and pin.
3. **Reused particle samples can be paired with another event's HBT files (reproduced after patching the paths in finding 2).** `codes/hydro_plus_UrQMD_driver.py:438` skips transport if `particle_list_<id>` is complete. Worker HBT files live outside `EVENT_RESULTS_<id>` and are overwritten by each event. A planted value of 777 in the worker folders was archived as event 0. This needs a later event to run in the folder before an earlier event's analysis is retried. *Proposed:* store HBT files under `EVENT_RESULTS_<id>` before writing the completion marker.
4. **A stale node-local directory can be published as a new campaign (path collision and reuse reproduced separately).** On WSU Grid the work folder is `/tmp/playground_<campaign basename>_<job>` (`generate_singularity_jobs.py:325`). CSD3 uses the same pattern under `/local`. Two campaigns named `playground` in different parents got the same path. The launcher passes `--continueFlag`, successful jobs do not remove the folder, and identical options with seed -1 match, so a new campaign on the same node can return old events. Concurrent jobs would share one directory. Differing inputs instead fail with "Job inputs differ". *Proposed:* add a hash of the absolute campaign path or a campaign UUID, and remove the folder after collection.
5. **Native collection can delete results when merging fails (reproduced).** `utilities/collect_events.sh:80-82` moves the event HDF5 files, ignores the merge status, then deletes the folder. With a failing `h5copy`, no `.h5` file remained and the exit status was 0. The generated Anvil and Stampede2 scripts call it. `collect_events_singularity.sh` already handles this case. *Proposed:* use the same status checks.
6. **One failed event withholds a whole container job (failed collection reproduced; launcher behavior by code reading).** The launcher uses `set -e`, so a driver exit of 71 or 73 skips collection. Calling the collector with 9 of 10 events also fails and writes nothing. On node-local storage the finished events are then at risk. On OSG, only exit 85 transfers the checkpoint, and exit 73 is removed by policy, so they are lost. With a fixed seed, a deterministic failure repeats. *Proposed:* publish valid events plus a list of missing ones, or preserve partial work before exiting.

## P2 findings

7. **3D-Glauber seeds do not follow `-seed` (reproduced arguments).** `codes/hydro_plus_UrQMD_driver.py:149-150` passes `seed_add + iev*ran`, with `ran` drawn from entropy. Generated launchers normally leave `seed_add` at 0.
   - The first event passes 0, which 3dMCGlauber interprets as "use the input-file seed". Jobs with a common fixed seed outside OSG therefore start from the same seed. With `fixCentrality` the first event is expected to be identical in every job. With `self`, event IDs 100 apart share a centrality bin and can also coincide.
   - Later events are not reproducible, even with a fixed seed.
   - *Proposed:* derive a nonzero seed from base seed and event ID.
8. **OSG `-seed -1` is not random (reproduced).** `generate_jobs.py:993` maps it to `0 + job_process_id`. Two generations gave the same iSS and Glauber seeds (4), contrary to the help text. IP-Glasma also repeats for the same event ID. Repeating a campaign without changing `-id` or the base seed duplicates events. *Proposed:* reject -1 on OSG or draw and record a base seed at submission.
9. **IP-Glasma minimum bias repeats inputs across containers (reproduced plan; known limitation).** Each container plans `n_jobs=1`, so `generate_jobs.py:829` resets the first event. IDs 0 and 40 both selected three 0–5% events starting at 0, with 10 requested. Native mode also ignores `-id`. See [job generation](2026-11-27-job-generation.md).
10. **MPI collection is skipped if any event fails (code reading).** Rank status propagates into a batch script with `set -e`, so Anvil, Stampede2, and container NERSC scripts stop before collecting completed events.
11. **NERSC `srun` may not inherit CPUs per task (code reading, not run).** `generate_jobs.py:217` and `generate_singularity_jobs.py:302` omit `-c`. Slurm 22.05 stopped reading `SLURM_CPUS_PER_TASK` in `srun`; one site reports this reverted in 24.05. Explicit `--cpus-per-task="$SLURM_CPUS_PER_TASK"` is safe either way. The Perlmutter Slurm version was not checked. [Slurm list thread](https://groups.google.com/g/slurm-users/c/JQRgrKaKCcw) · [MSU note](https://docs.icer.msu.edu/2023-05-04_LabNotebook_srun_threading_changes)
12. **A failed toolkit build reports success (reproduced).** The toolkit block in `codes/compile_code_packages.sh` lacks `set -e`; later commands succeed after `make` fails. A stub failure exited 0. An old executable could be used. The 3dMCGlauber, IP-Glasma, and photon blocks also lack it, but end with `make install`.
13. **WSU restart helper can resubmit the wrong jobs (code reading).** In `check_and_restart_running_jobs.sh`, the quoted glob at line 28 never matches, and `job_status` carries between iterations. Completed or running jobs can be resubmitted.

## P3 findings (code reading)

- `nQ_etas_distribution_*.dat` from the pinned Glauber revision is neither archived nor cleared (`codes/hydro_plus_UrQMD_driver.py:130,560`).
- Native NERSC selects `haswell` or KNL nodes from the former Cori system (`generate_jobs.py:196`).
- With EOS type 42, tables are first written under fixed names in the current directory, so concurrent generation can race.
- Native parameter validation runs before Bayesian overrides; the container generator validates after them.
- A corrupt checkpoint archive raises an uncaught `tarfile.ReadError`.

## Fixes

- **Transport seeds (1).** The driver derives a start value from SHA-256 of the base `randomSeed` and event ID and passes it to `run_afterburner.sh`. The script adds `(worker*nIter + iteration)*0x9E3779B1` modulo 2^30. The odd stride makes all samplers of one event distinct, in [1, 2^30]. A manual `run_afterburner.sh <worker>` without the event seed starts from `randomSeed` in the parameter file and keeps that value for worker 0, iteration 0. Base seed -1 still uses the clock. [Driver](../codes/hydro_plus_UrQMD_driver.py) · [Job generator](../generate_jobs.py)
- **3D-Glauber seeds (7).** Each event's seed follows the base seed and event ID, with the same stride, so events of one base seed differ and do not depend on their position in a job. A positive `seed_add` argument to `submit_job.script` is added to the base seed. Base seed -1 passes -1. With a centrality cut, the event still depends on the minimum-bias table, which is built by the job's first event.
- **OSG seeds (8).** The native generator rejects a negative seed for `-c osg`. `generate_singularity_jobs.py -c osg --gpu` draws a base seed when none is given, prints it, and records it in `singularity.submit`. The standalone OSG script keeps its default base seed of 0, so separate campaigns need different `-seed` or event IDs.
- **Node-local work folders (4).** Each generated campaign includes a random ID in its work folder name, so regenerating at the same path also starts fresh. Resubmission of the same campaign still resumes. On WSU Grid, CSD3, Stampede2, and Roihu, the folder is removed after results are published. It is kept if `save_ipglasma_results` or `save_kompost_results` is set, because the collector does not copy those folders. [Container generator](../generate_singularity_jobs.py)
- **Native collection (5).** A failed merge keeps `SPVN_RESULTS`, exits nonzero, and can be retried. While testing this, a second loss was found: jobs that reuse an event ID, as native IP-Glasma minimum-bias bins do, overwrote each other's `spvn_results_<id>.h5` and particle files. Colliding files now get a job-labelled name, and the combiner renames colliding groups as before. [Collector](../utilities/collect_events.sh)

**Compatibility.** Fixed-seed Glauber and iSS results differ from earlier revisions. IP-Glasma seeds and random (-1) runs outside OSG are unchanged. Existing job folders keep their old scripts, and containers need an image with the updated repository for the seed changes. Distinct seeds across different base seeds or event IDs of the transport stage rely on the hash, as in clock-seeded runs, and are not guaranteed. In-memory transport still maps base seed 0 to 1 when writing iSS parameters, so those two bases share transport seeds. An explicit `urqmd_seed`, `smash_seed`, or `jam_seed` still applies to every worker.

**Regression checks.** Six new tests cover these fixes. They pass on the updated code and fail on the baseline. All 45 tests were run, with only the macOS path failure described below. No physics executable or scheduler was run. [Workflow tests](../tests/test_hydro_workflow.py) · [Generation tests](../tests/test_job_generation.py)

## Baseline checks

- `python3 -m unittest discover -s tests`: 39 run, 1 failure, on macOS with Python 3.14.4. `test_jam_selects_transport_and_disables_eos_regulation` compares resolved `/private/var` with unresolved `/var`. This is a test portability issue.
- Findings were reproduced in temporary folders using the repository test fixtures. The collection check used a failing `h5copy` stub and a GNU `ls` shim.
- Empty gzip-compressed datasets were checked with h5py 3.16.0 and work. The pinned Glauber code writes every input the driver requires when `batch_density_output` is 0, the repository default. The toolkit pin already contains the upstream binary-reader event-index fix.

## Remaining uncertainties

Identical iSS samples and Glauber events are inferred from identical seeds and source reading; the executables were not run. Actual Slurm, HTCondor, MPI abort, and Apptainer bind behavior was not tested, including whether `/local` is visible in CSD3 containers. Most checks cover control flow; physics outputs were not compared.
