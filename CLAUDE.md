# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

@AGENTS.md

AGENTS.md (imported above) holds the repository map and the rules on scientific correctness, validation, investigation reports in `docs/`, and commit messages. This file adds commands and the cross-file architecture.

## Commands

- Run the tests: `python3 -m pytest -q tests`. This takes about 90 s and needs `h5py` and `numpy`. To run a single test: `python3 -m pytest -q tests -k <test_name>`.
  - `tests/test_hydro_workflow.py` generates real job folders. Stub executables stand in for the physics codes, so no compiled packages are needed.
- Format with YAPF using `.style.yapf` (Google based): `yapf -i <file>.py`. Format only the files you changed. `formatCode.sh` reformats the whole tree.
- Fetch and build the physics codes, from inside `codes/`: `./get_code_packages.sh` then `./compile_code_packages.sh`.
  - Both replace existing package and build directories.
  - CI runs only this build (`.github/workflows/BuildTest.yml`), on Ubuntu with gfortran, FFTW3, HDF5, GSL and Eigen3.
  - The Docker workflows build the `docker/Dockerfile_*_cuda` images on every push.
- Generate jobs: `./generate_jobs.py -w <folder> -c <cluster> -par <user_dict.py> [-b <design_point_file>] -n <jobs> -n_hydro <events/job> -n_transport <workers> -n_th <threads> [--pipeline_hydro]`. Cluster names come from `Cluster_supports/` or `local`.
  - Container campaigns use `generate_singularity_jobs.py` with the wrappers in `Cluster_supports/*/`.

## Architecture

**Parameters.**
- `config/parameters_dict_master.py` defines one dictionary per stage: `control_dict`, `ipglasma_dict`, `mcglauber_dict`, `kompost_dict`, `music_dict`, `photon_dict`, `iss_dict` and `hadronic_afterburner_toolkit_dict`.
- A user dictionary file (`-par`) updates the master dictionaries. A parameter file (`-b`, `name value` per line) can change only keys the user dictionary already sets.
- `set_derived_settings()` derives the KoMPoST grid and `tIn`, and MUSIC's `Initial_time_tau_0`, from IPGlasma or KoMPoST settings. Setting a derived value to anything else stops job generation (see the README's Parameters section).
- `output_parameters_to_files()` writes each code's input files into `model_parameters/`.

**Job generation** (`generate_jobs.py`).
- Builds `<working_folder>/event_<id>/` folders.
- Each folder gets a copy of `codes/hydro_plus_transport_driver.py`, the two database fetch utilities from `utilities/*_database/`, the stage input files, and links to the compiled packages under `codes/`.
- It writes cluster submit scripts (`write_script_header`, the `generate_*_mpi_job_script` functions) and per-stage scripts (`generate_script_*`).

**Per-event driver** (`codes/hydro_plus_transport_driver.py`).
- Takes positional arguments (see `print_usage`).
- Per event, in order:
  1. The initial state: IPGlasma, or 3DMCGlauber, either generated in the job or fetched from an HDF5 database.
  2. Optionally KoMPoST.
  3. MUSIC, which also computes the photons when enabled.
  4. iSS sampling, with the afterburner run in memory: UrQMD, SMASH or JAM, set by `afterburner_type`.
  5. The hadronic_afterburner_toolkit analysis.
  6. `zip_results_into_hdf5` packs everything into one HDF5 archive per event.
- `--pipeline_hydro` runs the next event's initial state and MUSIC in a producer thread (`prepare_event`) while the current event goes through `finish_event`.
- Exit codes:
  - 71: an initial state failed.
  - 73: an event failed.
  - 85: checkpoint.
- Checkpoint restore (`restore_checkpoint`) and the `discard_hydro_dependents` logic decide which stage outputs to reuse. Read these before you change any stage's outputs.
- Seeds come from `stage_seed`, `glauber_seed` and `input_seed`. They keep each transport worker and each stage independent.

**Collecting results.** `utilities/` merges the per-event HDF5 archives into databases (`collect_results_into_hdf5.py`, `combine_multiple_hdf5.py`, and others).

**Observable analysis** (`analysisKit/`).
1. `fetch_Qnch_from_hdf5.py` reads a collected database and writes a pickle of per-event Q-vectors and multiplicities. Its experiment flag and kinematic-cut dictionaries are set at the top of the file.
2. The `analyze_*.py` scripts, and the experiment folders such as `ALICE_run2_*/` and `PHOBOS_*/`, read that pickle.
3. Each experiment folder has a `Notes.md` that names the paper and HEPData tables and records the model conventions. `expDataDistill/` turns the experimental tables into comparison files.

Things to know in the analysis inputs:
- **Oversampling.** Each hydro event is sampled into a variable number of oversampled events (N_ev).
  - In the η-differential arrays, the first row is the count per oversampled event and the last row is pooled over all oversamples.
  - Event weights must be per oversampled event: pair counts per oversample, not pooled counts. Otherwise events with large N_ev dominate the average.
  - The `docs/2026-12-08-alice-*` reports describe the fixed scripts. Several other scripts still use pooled weights; they are listed in `docs/2026-12-08-alice-ch-vn-consistency.md`.
- **p–Pb direction.** The default p–Pb run uses toolkit `rapidity_shift = +0.465`, with p as the projectile at +y and Pb as the target. ALICE puts the Pb-going side at +η, so p–Pb results need η → −η. The `ALICE_pPb5TeV_*` scripts already apply this flip; don't flip their output again.
- **Toolkit rapidity distribution.** The dN/dη yield has no pT cut. The pT window applies only to vn, ⟨pT⟩ and the counts.
