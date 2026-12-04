# Hydro and UrQMD workflow review

- **Date** 2026-11-27
- **Repository revision** `0e546c5d64c64466e142c743185723de3f089631`
- **Scope** The [per-event driver](../codes/hydro_plus_transport_driver.py), its [generated launch and stage scripts](../generate_jobs.py), and the [OSG output and checkpoint contract](../Cluster_supports/OSG/generate_submission_script.py).
- **Outcome** The review identified seven issues affecting event identity on resume, stage completion, input staging, or result packaging. The follow-up fixes and regression checks are recorded below.

## Findings

### P1 · Checkpoint resume can mix Glauber events

The checkpoint archives `EVENT_RESULTS_<id>`, but the self-generated Glauber branch checks for cached initial conditions in the job directory. A fresh worker can regenerate those inputs, overwrite restored strings and spectators, and reuse the stored MUSIC result. If regeneration produces a different collision, the resumed UrQMD stage can use mismatched spectators and hydro surfaces. Resume from the restored initial-state artifacts when reusing hydro. Include stage inputs needed downstream, such as the rapidity-shift file for the dynamical branch. [Glauber cache and staging](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L94-L144) · [Checkpoint and restore](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L691-L734)

### P1 · Failed simulation stages can be accepted and cached

The afterburner worker discards its shell status, and the merge accepts any available particle list, including partial output. The photon and KoMPoST stages also mark success after an unchecked shell call and accept existing stage directories on resume. Propagate executable failures through the generated scripts and check required artifacts before merging or caching outputs. [Afterburner workers and merge](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L411-L462) · [Photon stage](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L350-L379) · [KoMPoST stage](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L301-L331) · [Generated afterburner](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/generate_jobs.py#L469-L560)

### P1 · Restart can skip required HDF5 packaging

When all four required analysis filenames exist, the restart path skips the event even if `spvn_results_<id>.h5` is absent. An interruption after analysis and before packaging can therefore lead to a successful rerun with no transferable artifact. Resume at packaging when the raw analysis is complete. [Restart logic](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L736-L752) · [OSG output contract](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/Cluster_supports/OSG/generate_submission_script.py#L55-L59)

### P1 · Database-backed dynamical Glauber inputs are left unstaged

The database fetch writes `strings_event_<id>.dat` in the job directory. The driver returns that filename, but `main()` never stages it for MUSIC. Its default configuration reads `MUSIC/initial/strings.dat` from the job directory. Stage the fetched file through the same input handoff used for generated strings. [Database branch](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L146-L148) · [Fetch utility](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/utilities/3DMCGlauber_database/fetch_3DMCGlauber_event_from_hdf5_database.py#L16-L25) · [MUSIC default](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/config/parameters_dict_master.py#L901-L905)

### P1 · Custom KoMPoST output tags are ignored

The generator passes `OutputFileTag` as `sys.argv[16]`. The driver reads `sys.argv[17]` and uses its default tag. A different configured tag leaves the link for MUSIC pointing at the wrong filename. Align the argument parser with the generated invocation. [Generated invocation](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/generate_jobs.py#L245-L265) · [Driver parser](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L881-L892) · [MUSIC input link](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L775-L787)

### P2 · Failed analysis validation can produce exit status zero

If HDF5 packaging returns `False` because required analysis files are missing, `main()` skips cleanup and leaves the job failure flag unset. The unsuccessful UrQMD branch also omits the flag. Propagate both failures into the existing event error handling. [Event failure handling](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L839-L865)

### P2 · Incomplete hydro artifacts can abort the entire job

An empty or short final hydro log line raises `IndexError` during the completion check. A missing surface also raises `IndexError` before the event-level failure handler runs. Validate log contents and surface presence before indexing. [Hydro completion checks](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L261-L296) · [Surface preparation](https://github.com/chunshen1987/iEBE-MUSIC/blob/0e546c5d64c64466e142c743185723de3f089631/codes/hydro_plus_UrQMD_driver.py#L382-L408)

## Baseline verification

- A synthetic checkpoint on a fresh job directory reused the cached hydro log while a stub Glauber executable replaced the restored strings and spectators. This verifies the mismatch path when regenerated inputs differ.
- An afterburner stub wrote a partial particle list and exited with status 9. The driver accepted the file. A photon stub exited with status 9, and its empty output directory was accepted and reused. The equivalent KoMPoST status handling was identified by source inspection.
- A temporary event directory with the four required analysis filenames was skipped without producing HDF5. A separate run with missing analysis outputs returned normally. The unsuccessful UrQMD flag omission was identified by source inspection.
- A minimal one-row, 21-column HDF5 Glauber fixture produced `strings_event_0.dat` and left the MUSIC input absent. A generated-style command line carrying `custom_tag` selected the fallback KoMPoST tag.
- An empty cached MUSIC log and an absent surface each raised `IndexError` in temporary directories.
- No full physics simulation, cluster job, or numerical comparison against experimental data was run.

## Fixes

- The driver stages local Glauber inputs from the event archive, including spectators, binary collisions, and any per-event rapidity shift. If an older archive lacks a shift required by `readRapidityShiftFromFile`, the driver regenerates the entire event and discards the old hydro and its dependent results. HBT workers use the same archived shift. The OSG wrapper moves the transferred checkpoint into the job directory before launching the driver. [Driver](../codes/hydro_plus_transport_driver.py) · [OSG wrapper](../Cluster_supports/OSG/generate_submission_script.py) · [HTCondor checkpoint transfer settings](https://htcondor.readthedocs.io/en/lts/man-pages/htcondor-jdl.html#preserve-relative-paths)
- The generated stage scripts propagate subprocess failures. The driver checks required files before publishing stage caches and combines particle lists only after every worker has succeeded. It launches the existing parallel shell jobs through a thread pool, which removes the dependency on Python's multiprocessing forkserver. For legacy stage caches without completion markers, the affected stages rerun. An old MUSIC result can still be reused if the newly verified KoMPoST input matches the archived one byte for byte. [Job generator](../generate_jobs.py) · [Driver](../codes/hydro_plus_transport_driver.py)
- The driver stages database-backed dynamical Glauber strings for MUSIC and reads the custom KoMPoST tag from the generated command line. If `save_kompost_results` is set, the tagged output is included in HDF5 for both generated and database-backed initial conditions. An empty or incomplete hydro log, missing surface, failed stage, or failed analysis now follows the event failure path. [Driver](../codes/hydro_plus_transport_driver.py)
- A restart with complete raw analysis resumes at HDF5 packaging. The driver writes and closes a temporary HDF5 file before replacing the final path. A failed package leaves the raw analysis and source diagnostics available for retry. [Driver](../codes/hydro_plus_transport_driver.py)

## Regression verification

Run `python3 -m unittest discover -s tests -v` from the repository root. The 15 cases use temporary job folders, generated shell scripts, stub executables, and synthetic HDF5 inputs. They cover checkpoint restore with the original inputs, regeneration when a required shift is missing, database staging, custom KoMPoST tags, afterburner failures in decay and UrQMD modes, photon and polarization failure, HBT shift staging, hydro failure and missing surfaces, raw analysis resume, and transactional HDF5 retry. The OSG test exercises the generated wrapper with a simulated checkpoint transfer. [Regression tests](../tests/test_hydro_workflow.py)

The real physics executables and a live HTCondor job were outside the verification run. Existing generated job directories contain copies of the driver and shell scripts from the time they were generated. Regenerating them against the updated repository applies the fixes.
