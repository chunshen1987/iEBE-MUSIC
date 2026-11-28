# Native and container job generation

- **Date** 2026-11-27
- **Baseline revision** `ca112b98f320cd4101ca1875eda3ddfc6f5e0472`
- **Scope** Native and container CLI validation, parameter resolution, job-directory publication, batch launch, and per-job HDF5 collection. [Native generator](../generate_jobs.py) · [Container generator](../generate_singularity_jobs.py)

## Findings and changes

- **Failed generation exposed incomplete campaigns.** Both CLIs now build their job trees in a staging directory on the destination filesystem. An existing campaign stays in place until the replacement is ready. Native `--continueFlag` checks the generated launch files and runtime layout. New campaigns also record argument values and hashes of the user and Bayesian parameter files so a changed request cannot silently reuse a different run. [Staged publication](../utilities/job_generation.py) · [Native continuation](../generate_jobs.py)
- **Native launch options could disagree with the effective model inputs.** The native generator uses the parameter master after defaults and Bayesian overrides to select HBT and polarization and to write the solver inputs. Parameter files are loaded by exact path. Polarization worker settings are written inside their worker directories, eliminating the shared `temp.dat`. The generator validates requested constant-proper-time TA/TB pairs and records the initial-condition source and event range for each job in `event_plan.tsv`. [Parameter master](../config/parameters_dict_master.py) · [Native generator](../generate_jobs.py)
- **Container launch and collection could hide failures.** The launchers pass image, work, and parameter paths as quoted arguments and propagate a failed launch. The per-job collector checks the planned event products or the expected count for older images. It writes the exact `RESULTS_<job>.h5` archive through a temporary file, preserves the source event archives for retries, and copies optional hydro and particle outputs to the existing campaign-collection layout. The collector runs inside the selected container. [Container generator](../generate_singularity_jobs.py) · [Job collector](../utilities/collect_job_results.py) · [Roihu launcher](../Cluster_supports/Roihu/run_apptainer.sh) · [WSU launcher](../Cluster_supports/WSUgrid/run_singularity.sh)
- **MPI task counts and failures could be hidden.** Batch scripts request one task per job using the repository's configured node capacities. Native NERSC launches a single MPI step so the ranks index distinct job directories. MPI wrappers return the underlying job status. The generated batch scripts retain campaign directories after collection. [Native batch templates](../generate_jobs.py) · [Container batch templates](../generate_singularity_jobs.py)

## Verification and limits

Run `python3 -m unittest discover -s tests -v` from the repository root. The 10 generator regressions use temporary package fixtures, stub executables and a stub Singularity runtime. They cover input validation, replacement rollback, native continuation, effective Bayesian HBT and polarization settings, event ranges, symlink resolution, argument boundaries, result retry, and generated batch-script syntax. The existing 15 hydro workflow regressions also pass. [Generator regressions](../tests/test_job_generation.py) · [Hydro workflow regressions](../tests/test_hydro_workflow.py)

Live scheduler allocation, external physics binaries, and real container execution were outside this run. Previously generated folders receive updated launchers when regenerated. Full native improvements inside a prebuilt container require an image with the updated repository.

Campaign-wide IPGlasma minimum-bias allocation across independently launched containers remains a separate issue. The existing inner invocation plans each container as a single native job, which can select the same centrality bin and database event range in multiple containers. The new per-job collector consumes the plan without changing that allocation.

## Parameter output path shown during native generation

For a destination named `test2`, `staged_job_directory()` gives Python's `TemporaryDirectory` the prefix `.test2-` and uses the destination's parent directory. Python appends a random suffix, such as `trplpaqn`, and the helper creates a `test2` subdirectory inside it. The parameter writer previously printed that temporary path, for example `.test2-trplpaqn/test2`. The generator now reports that it is staging inputs for the requested destination. Once generation succeeds, the helper renames the staged tree to the requested destination, removes the temporary parent, and the generator reports the published path. [Staging helper](../utilities/job_generation.py#L49) · [Native call site](../generate_jobs.py#L1063) · [Parameter writer](../config/parameters_dict_master.py#L1184)

A temporary-directory check verified publication and cleanup on success, and cleanup when an exception interrupted generation before publication. The existing workspace campaign had files under `test2/model_parameters/` and no `.test2-*` sibling when inspected. This check did not rerun the campaign or execute the physics binaries.

After the message change, all 26 tests passed with `python3 -m unittest discover -s tests -v`. The native CLI regression checks that the staging message names the requested destination, the randomized path stays out of standard output, and the completion message names the published directory. [CLI regression](../tests/test_job_generation.py#L106)
