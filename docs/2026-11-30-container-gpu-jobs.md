# GPU container job submission

Use `--gpu` with `generate_singularity_jobs.py` or the standalone OSG
generator to request one GPU per simulation. The generated campaign sets
`music_dict['gpu_backend'] = 3` and `music_dict['gpu_float'] = 1` (FP32).
An explicit `gpu_backend = 2` in the Python parameter file keeps backend 2
and also gets FP32. Use an image built for the selected backend.

The generators record these settings in their staged Python parameter
files and omit the two GPU keys from any staged Bayesian file so that
the settings reach MUSIC unchanged. The original input files stay intact.

| Site | Request | Submission |
| --- | --- | --- |
| Wayne State Grid (`-c wsugrid`) | GPU QoS and one GPU of any type. The job loads Apptainer and launches the simulation with `--nv`. | Submit each `event_*/submit_job.script` with `sbatch` or use `submit_all_jobs.sh <campaign>`. |
| NERSC (`-c nersc`) | Perlmutter GPU nodes, one A100 per Slurm task and up to four tasks per node, subject to CPU capacity. Shifter loads its `gpu` module. | Submit `submit_MPI_jobs.script` with `sbatch`. Pass the GPU project with `--account`. |
| OSG (`-c osg`) | HTCondor container universe with one GPU, minimum compute capability 7.0, and no NVIDIA RTX A5000. HTCondor starts the container and exposes the assigned GPU. | From the campaign directory, run `condor_submit singularity.submit`. |

[Wayne State GPU container guide](https://services.wayne.edu/TDClient/277/Portal/KB/Article/20378/How-to-use-CUDA-containers) · [NERSC Perlmutter GPU requests](https://docs.nersc.gov/systems/perlmutter/running-jobs/) · [NERSC Shifter modules](https://docs.nersc.gov/development/containers/shifter/how-to-use/) · [OSPool GPU jobs](https://portal.osg-htc.org/documentation/htc_workloads/specific_resource/gpu-jobs/)

Wayne State jobs no longer carry `--constraint=v100` (changed 2026-12-05),
so Slurm can place them on any node in the `gpu` QoS. The CUDA images and
`codes/compile_code_packages.sh` build MUSIC natively for compute
capabilities 7.0 through 12.0 (Volta to Blackwell) and embed PTX for the
newest target, so one executable runs on every architecture in that range.
Check that the Wayne State GPU inventory stays within it and that each node's
driver supports the image's CUDA release; see
[CUDA host driver passthrough](2026-11-30-cuda-host-driver.md). The
generator test now asserts that the GPU submit script has no constraint
line. Jobs on the newer GPUs have not yet been run.

```bash
python3 generate_singularity_jobs.py -c wsugrid --gpu \
    -par parameters.py -singularity /path/to/iebe-music-cuda.sif -w wsu_gpu

python3 generate_singularity_jobs.py -c osg --gpu \
    -par parameters.py -singularity osdf:///ospool/ap40/data/USERNAME/images/iebe-music-cuda-v1.sif \
    -n 4 -w osg_gpu
```

The OSG launcher uses the existing native OSG workflow inside the container.
Each slot receives its starting event ID and hydro event count. The built-in
wrapper stages event artifacts for HTCondor's exit-85 checkpoint transfer,
restores them before simulation on restart, and returns a combined
`RESULTS_<process>.h5` on success. [HTCondor submit-file reference](https://htcondor.readthedocs.io/en/25.0/man-pages/condor_submit.html)

## Generate Perlmutter GPU jobs

From the checkout on Perlmutter, set the image to your published CUDA tag
and supply your project's GPU allocation account.
[NERSC job requirements](https://docs.nersc.gov/systems/perlmutter/running-jobs/) · [NERSC Shifter](https://docs.nersc.gov/development/containers/shifter/how-to-use/)

```bash
image=docker:chunshen1987/iebe-music:ubuntu-cuda-devGPU-COMMIT
shifterimg pull "$image"
python3 generate_singularity_jobs.py -c nersc --gpu --account YOUR_GPU_PROJECT \
    -par parameters.py -singularity "$image" \
    -n 4 -n_hydro 10 -n_th 16 -seed 17 -w nersc_gpu
sbatch nersc_gpu/submit_MPI_jobs.script
```

The generator assigns one simulation to each Slurm task. It packs up to
four tasks and 128 logical CPUs per node. It uses `shared` for one- or
two-task jobs that fit 32 logical CPUs per GPU, and otherwise uses
`regular`. Pass `--node_type regular` to request a whole node for a small
job, or `--node_type shared` to check the shared limits explicitly. Set
the Slurm time request with `control_dict['walltime']` in the parameter
file. [Perlmutter architecture](https://docs.nersc.gov/systems/perlmutter/architecture/) · [NERSC queue limits](https://docs.nersc.gov/jobs/policy/#perlmutter-gpu)

The `srun` step binds each task to one GPU and uses its logical CPU
allocation for threaded work. Each task enters its generated event
directory by Slurm task ID. The tasks run independently, so a failed
simulation leaves the other tasks running. The batch script uses the
image's Python environment to save finished results under
`$SCRATCH/RESULTS`. Resubmitting the batch uses the existing event outputs.
[Slurm step options](https://slurm.schedmd.com/srun.html) · [NERSC affinity](https://docs.nersc.gov/jobs/affinity/)

## Stage a container in OSDF

On your OSPool Access Point, replace `ap40` with your assigned Access Point
and use the CUDA image tag you want to run. Give each build a new SIF
filename because OSDF caches images by path. For a project origin, use the
URL listed for that origin in the access-point map.
[OSPool OSDF storage paths and URLs](https://portal.osg-htc.org/documentation/htc_workloads/managing_data/osdf/)

```bash
ap=ap40
image_dir="/ospool/${ap}/data/${USER}/images"
image_name=iebe-music-cuda-v1.sif
mkdir -p "$image_dir" "$HOME/tmp"

cuda_tag=osg-cuda-devGPU-<commit>  # Set this to your published CUDA tag.
TMPDIR="$HOME/tmp" APPTAINER_TMPDIR="$HOME/tmp" APPTAINER_CACHEDIR="$HOME/tmp" \
    apptainer pull "$image_dir/$image_name" "docker://chunshen1987/iebe-music:$cuda_tag"
```

If you already have a Linux x86-64 SIF on your workstation, create the
destination directory on the Access Point as above, then upload the file
from your workstation.
[OSPool file upload guide](https://portal.osg-htc.org/documentation/htc_workloads/managing_data/scp/)

```bash
scp /path/to/iebe-music-cuda-v1.sif \
    USERNAME@ap40.uw.osg-htc.org:/ospool/ap40/data/USERNAME/images/
```

## Generate and submit OSG jobs

On the Access Point, run from an iEBE-MUSIC checkout under your home
directory. Reuse `image_dir` and `image_name` from the staging commands.

```bash
python3 Cluster_supports/OSG/generate_submission_script.py --gpu \
    -param parameters.py -singularity "osdf://$image_dir/$image_name" \
    -n 1 -nev 2 -nth 2 -jobid hydro_gpu -id 0 -seed 17 -w osg_gpu_osdf
cd osg_gpu_osdf && condor_submit singularity.submit
```

The OSG script writes the submit file, launcher, staged input files, and
log directory under `-w` (default `osg_gpu`). Both OSG GPU entry points and
the standalone CPU generator write `universe = container` and
`container_image = osdf:///...` for OSDF images. You can pass the equivalent
`/ospool/...` path when it matches the URL's path. An explicit OSDF URL
also works for other namespaces. A pre-staged `/cvmfs/...` image uses
`transfer_container = False`. Local SIF paths and registry references
are rejected with staging instructions. HTCondor still transfers the
small job inputs, checkpoints, and results.
[OSPool container guide](https://portal.osg-htc.org/documentation/htc_workloads/using_software/containers/)

Since 2026-12-05, OSG GPU jobs also set
`require_gpus = DeviceName =!= "NVIDIA RTX A5000"`. When MUSIC ran in the
container on RTX A5000 slots, it did not find the GPU device. The cause is
unknown, so the generator excludes these devices instead of fixing it. List
more devices in `EXCLUDED_GPU_DEVICES` in
`Cluster_supports/OSG/generate_submission_script.py`. HTCondor documents that
`require_gpus` is combined with the constraint from `gpus_minimum_capability`.
The per-GPU property name `DeviceName` and the exact string
`NVIDIA RTX A5000` follow HTCondor's GPU discovery output. They are not
confirmed against a live OSPool slot ad. Run `condor_status -l` on such a slot
or `condor_q -better-analyze` on an idle job to check them.
[HTCondor submit commands](https://htcondor.readthedocs.io/en/latest/man-pages/htcondor-jdl.html)

The standalone CPU and GPU modes share a submit template, launcher, and
collector. Each worker receives the user parameter and Bayesian files
under their original basenames. For the same inputs, `--gpu` adds three
submit directives, `request_gpus`, `gpus_minimum_capability`, and
`require_gpus`, and applies the MUSIC overrides described above to the staged inputs.
Both modes declare `+JobDurationCategory = "Medium"` and use `max_idle = 1000`,
remove jobs with exit code 73, auto-release holds with reason code 13 or
26 after 1,200 seconds, and hold signal exits or nonzero exits other than
73. Exits 71 and 73 return the finished events, if any, in the result file
([details](2026-12-01-job-generation-and-driver-audit.md#fixes)).
Exit 85 triggers HTCondor's checkpoint transfer. Job logs use the
same `.log`, `.output`, and `.error` suffixes in both modes.
[HTCondor submit-file reference](https://htcondor.readthedocs.io/en/25.0/man-pages/condor_submit.html)

Both modes request the specified number of CPUs and default to 4 GB of
host RAM per CPU and 4 GB of disk per slot. Use `-mem` to set the total
host RAM per slot and, in the standalone generator, `-disk` to set the
disk request per slot in GB. Each
slot uses the same checkpoint directory and returns a combined
`RESULTS_<process>.h5`. The standalone generator defaults to event ID
0 and base seed 0. With `-n 4` and `-nev 2`, the submit file queues event
starts 0, 2, 4, and 6 as `$(first_event)`. The native OSG generator
adds each slot's starting event ID to the base seed. Use `-seed` to
choose a different base seed and `-w` to generate both versions in
separate campaign directories.
Without `-seed`, the top-level OSG generator draws and records a base
seed. [Seed handling](2026-12-01-job-generation-and-driver-audit.md#fixes)

## Verification

- Generated and syntax-checked Wayne State and NERSC GPU submission scripts.
  A stub `sbatch` verified that the Wayne State bulk submit tool honors the
  GPU QoS in the script. A five-job NERSC campaign requested two nodes,
  five tasks, and one GPU per task. Tests checked the shared QoS CPU and
  GPU boundaries and the explicit whole-node override. A two-task run
  with stand-ins for Slurm and Shifter propagated exit 73, saved the
  completed task's HDF5 data, and collected both tasks' data on retry.
  The local suite passed 72 tests and 58 subtests. The compile-script
  test hit the sandbox restriction on the macOS CPU-count query and
  passed separately with a stub for `sysctl -n hw.ncpu`.
- Replaced the Perlmutter generator's two Python 3.9-only
  `str.removeprefix` calls with a shared prefix check and slice. Local
  generator tests verified `docker://`, `docker:`, and bare image
  references. Python 3.8 was unavailable for a live interpreter check.
- Generated a three-slot OSG submit description with two hydro events per
  slot. A stub simulation exercised exit 85, restoration of a completed
  event and the active checkpoint, and collection of both HDF5 event groups.
- Exercised the standalone OSG CLI from a temporary directory. The check
  covered CPU submit directives, OSDF and CVMFS image directives, resource
  requests, Bayesian input staging, event ID ranges, and launcher shell syntax.
- Verified that Wayne State and NERSC stage backend 2 with FP32 when
  requested in the Python file. The top-level OSG generator staged backend
  3 with FP32 when neither setting was present. With conflicting Bayesian
  values, the standalone OSG path passed backend 3 and FP32 to the native
  generator's `MUSIC/music_input_mode_2`. The check used seed 17, event
  start 7, and the test suite's stub package tree.
- Verified that both GPU entry points reject local and Docker image paths
  before publishing the campaign. Generated submit files from an OSDF URL,
  an `/ospool/` path, and a pre-staged CVMFS path using test fixtures.
- Compared CPU and GPU submit directives, including all four job policies
  and the log paths. Both submit files used the original parameter
  basename with spaces. A stub job propagated exit 73 through the GPU
  launcher, and the exit-85 checkpoint recovery test still passed.
- Verified both GPU entry points preserve a Bayesian filename with spaces
  through staging and argument generation. With `-w`, `-id`, and
  `-seed` present, omitting `--gpu` generated a CPU campaign. A trailing
  `--gpu` generated a GPU campaign.
- Compared the complete submit files from both standalone modes using the
  same inputs. The two GPU directives were the only differences. The
  launchers and collectors matched byte for byte. Both submit files set
  the duration category to `Medium`.
- The framework suite passed 39 tests and 36 subtests with
  `TMPDIR=/private/tmp python3 -m pytest -q` on macOS. The explicit
  temporary directory avoids the alternate path spelling that affected
  the JAM table symlink assertion in the default environment.
- Live OSDF access, scheduler submission, and GPU binding remain unverified.
