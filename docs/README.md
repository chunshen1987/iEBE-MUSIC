# iEBE-MUSIC notes

Each note records the changes, checks, and limitations for a specific investigation. Add or refresh its entry here whenever you add or update a note.

## Initial conditions and hadronic transport

- The analysis toolkit writes rapidity covariance matrices only on request. The note covers the new `output_rapidity_covariance` parameter, the smaller default event archives, and an output comparison with the previous revision. [Optional rapidity covariance output](2026-12-01-toolkit-rapidity-covariance.md)
- JAM2 is enabled in the default iSS build. The note covers runtime settings, analysis tables, and the generated-event smoke test. [JAM2 transport in iEBE-MUSIC](2026-11-29-iss-jam-transport.md)

- iSS now rejects sampling mode 1 on 3+1D surfaces. The note covers the surface check, related sampler review fixes, and validation. [iSS sampler review update](2026-11-29-iss-sampling-review-update.md)
- iSS writes last interaction points in in-memory transport output and fetches its pinned UrQMD sources from GitHub. The note records the reader compatibility and transport checks. [iSS last interaction points](2026-11-29-iss-last-interaction-points.md)
- The default iSS build enables microcanonical Cooper–Frye sampling alongside UrQMD and SMASH. The note covers the job parameters, the warning and switch to fixed repetitions, and conservation and transport checks. [iSS microcanonical sampling revision](2026-11-29-iss-microcanonical-revision.md)
- 3D-Glauber reselects parton pairs to keep string endpoints ordered, and iSS raises the transport batch target to 50,000 particles. The note records fixed-seed string checks and the updated workflow handoff. [3D-Glauber endpoint ordering and iSS batch size](2026-11-28-glauber-endpoints-and-iss-batch-size.md)
- The 3D-Glauber update saves and reloads the minimum-bias `Nstrings` calibration. A fixed-seed p+p check verified cold-run agreement with the previous build and reproducibility when reusing the table. [3D-Glauber minimum-bias table update](2026-11-28-3d-glauber-cache-update.md)
- MUSIC supports asymmetric transverse bounds and keeps point counts fixed during BeastMode edge growth. The note records resize checks and the freeze-out handoff to iSS. [MUSIC transverse grid update](2026-11-28-music-transverse-grid-update.md)
- iSS uses double precision for in-memory four-momentum to reduce mass-shell rounding errors while preserving the binary layout consumed by the toolkit. The note records transport and decay checks. [iSS four-momentum precision update](2026-11-28-iss-momentum-precision-update.md)
- iSS batches samples before running UrQMD or SMASH and uses an event-local random stream. This can change individual fixed-seed events across iSS revisions. Generated workers verified the binary record layout for both backends. [iSS batched transport update](2026-11-28-iss-batched-transport-update.md)
- The default iSS build links both SMASH and UrQMD. The note records dependencies, SMASH selection through `control_dict`, the warning and switch from MUSIC EOS 9 to EOS 91, and a binary-output p+p smoke test. [iSS build with SMASH and UrQMD](2026-11-28-iss-smash-build.md)
- In-memory UrQMD sends iSS particle output directly to the analysis toolkit. The note covers binary and gzip reader modes, per-worker iteration counts, first-sample moves, fixed-seed executable checks, and a link to the later worker seed fix. [In-memory UrQMD through iSS](2026-11-28-iss-urqmd-workflow.md)

## Job generation and event execution

- With `--pipeline_hydro`, GPU jobs run the initial state and MUSIC of the next event while the current event is in iSS and transport. The note covers the timing model, moving the rapidity-shift staging to the CPU side, stopping the look-ahead MUSIC on checkpoint or SIGTERM, and the thread split for MUSIC's CPU work. It also covers generator and container-launcher support, including fallback for older images, and stub tests. [Overlapping GPU hydro with CPU transport](2026-12-02-concurrent-cpu-gpu-workflow.md)
- An audit of the generators and driver found shared transport seeds, broken HBT averaging, stale node-local reuse, and lossy collection. The note records the fixes for seeds, HBT averaging, node-local folders, native collection, partly failed container and MPI jobs, minimum-bias container campaigns, NERSC CPU allocation, build failures, the WSU restart helper, checkpoints, minor findings, and the removal of three obsolete cluster scripts. [Job generation and driver audit](2026-12-01-job-generation-and-driver-audit.md)
- Container jobs can request GPUs on Wayne State Grid, NERSC, and OSG. The note covers MUSIC settings, OSDF image staging, OSG base seeds, and the standalone OSG workflow with a shared Medium duration category. [GPU container job submission](2026-11-30-container-gpu-jobs.md)
- Job generation stages complete native and container campaigns before publishing them. The note covers effective parameter validation, scheduler task counts, launcher failures, HDF5 collection, the minimum-bias allocation limit (fixed later), and why progress output refers to staging. [Native and container job generation](2026-11-27-job-generation.md)
- The event-driver review traces fixes for checkpoint event identity, initial-condition staging, failed-stage detection, and HDF5 packaging on restart. It records the baseline reproductions and stub-based workflow regressions. [Hydro and UrQMD workflow review](2026-11-27-hydro-urqmd-driver-review.md)

## Container builds

- iSS stopped with `Illegal instruction` on an OSG GPU node because SMASH, which iSS builds, compiles with `-march=native` by default. The note covers the cause, the `SMASH_ARCH_FLAG` fix pinned at iSS `963a26e`, and the remaining checks. [iSS illegal instruction on OSG](2026-12-02-iss-illegal-instruction.md)
- The CUDA Ubuntu runtime uses the host NVIDIA driver, and generated CUDA jobs request Apptainer or Singularity GPU passthrough. [CUDA host driver passthrough](2026-11-30-cuda-host-driver.md)
- The Ubuntu publish failures came from Zenodo HTTP 403 responses. The Ubuntu build can verify and use the chains from a pinned OSG image. [Ubuntu Docker builds and Zenodo HTTP 403](2026-11-29-ubuntu-docker-zenodo-failure.md)
- The slim OSG EL9 images include Open MPI and measured 827 MB for CPU, removed on 2026-12-01, and 846 MB for CUDA. The report covers layer sizes, runtime packaging, and generated-event checks. [Slim OSG EL9 containers](2026-11-29-osg-image-size.md)
- The former Ubuntu CPU build, removed on 2026-12-01, measured 514 MB compressed, down from 954 MB, and retained both iSS afterburners. [Slim Ubuntu CPU Docker image](2026-11-29-ubuntu-cpu-image-size.md)
- The standard Ubuntu CUDA build measures 533 MB compressed, down from 5.94 GB for the published development image. The note records the build and runtime checks. [CUDA Docker image size](2026-11-29-cuda-image-size.md)
- Docker publish workflows pass the triggering branch or tag through `IEBE_MUSIC_REF`. Each Dockerfile declares the argument, and local builds supply an explicit value. [Docker build argument scope](2026-11-28-docker-build-argument-scope.md)
- The CUDA images for Ubuntu and OSG EL9 now serve CPU and GPU runs. The note covers the original rollout, the removal of the CPU-only images with a size comparison, MUSIC GPU architecture selection, the default list for one executable on Volta to Blackwell, and checks for build and runtime support. [CUDA support in the iEBE-MUSIC Docker images](2026-11-27-cuda-container.md)
