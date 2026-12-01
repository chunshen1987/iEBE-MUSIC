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
| Wayne State Grid (`-c wsugrid`) | GPU QoS, one GPU, and the `v100` constraint. The job loads Apptainer and launches the simulation with `--nv`. | Submit each `event_*/submit_job.script` with `sbatch` or use `submit_all_jobs.sh <campaign>`. |
| NERSC (`-c nersc`) | Perlmutter GPU nodes, one A100 per MPI task and up to four tasks per node, subject to CPU capacity. Shifter loads its `gpu` module. | Submit `submit_MPI_jobs.script` with `sbatch`. Pass the project with `--account`. |
| OSG (`-c osg`) | HTCondor container universe with one GPU and minimum compute capability 7.0. HTCondor starts the container and exposes the assigned GPU. | From the campaign directory, run `condor_submit singularity.submit`. |

[Wayne State GPU container guide](https://services.wayne.edu/TDClient/277/Portal/KB/Article/20378/How-to-use-CUDA-containers) · [NERSC Perlmutter GPU requests](https://docs.nersc.gov/systems/perlmutter/running-jobs/) · [NERSC Shifter modules](https://docs.nersc.gov/development/containers/shifter/how-to-use/) · [OSPool GPU jobs](https://portal.osg-htc.org/documentation/htc_workloads/specific_resource/gpu-jobs/)

```bash
python3 generate_singularity_jobs.py -c wsugrid --gpu \
    -par parameters.py -singularity /path/to/iebe-music-cuda.sif -w wsu_gpu

python3 generate_singularity_jobs.py -c nersc --gpu --account YOUR_GPU_PROJECT \
    -par parameters.py -singularity chunshen1987/iebe-music:ubuntu-cuda-devGPU \
    -n 4 -n_th 16 -w nersc_gpu

python3 generate_singularity_jobs.py -c osg --gpu \
    -par parameters.py -singularity docker://chunshen1987/iebe-music:osg-cuda-devGPU \
    -n 4 -w osg_gpu
```

The OSG launcher uses the existing native OSG workflow inside the container.
Each slot receives its starting event ID and hydro event count. The built-in
wrapper stages event artifacts for HTCondor's exit-85 checkpoint transfer,
restores them before simulation on restart, and returns a combined
`RESULTS_<process>.h5` on success. [HTCondor submit-file reference](https://htcondor.readthedocs.io/en/25.0/man-pages/condor_submit.html)

## Generate GPU jobs with the OSG script

From the repository root, generate a campaign for a CUDA-enabled SIF staged in OSDF.
Replace the example URL with the URL for your image.

```bash
python3 Cluster_supports/OSG/generate_submission_script.py --gpu \
    -param parameters.py -singularity osdf:///ospool/your-path/iebe-music-cuda.sif \
    -n 4 -nev 2 -nth 2 -jobid hydro_gpu -id 0 -seed 17 -w osg_gpu
cd osg_gpu
condor_submit singularity.submit
```

The OSG script writes the submit file, launcher, staged input files, and
log directory under `-w` (default `osg_gpu`). GPU mode accepts an OSDF
URL, an existing local SIF, a CVMFS image path, or a `docker://` image
reference. For a CVMFS path, it tells HTCondor to use the pre-staged image.
[OSPool container guide](https://portal.osg-htc.org/documentation/htc_workloads/using_software/containers/)

Each slot requests one GPU, the specified number of CPUs, and 4 GB of
host RAM per CPU by default. Use `-mem` to set the total host RAM per
slot and `-bayes` to stage a Bayesian parameter file. The example queues
event starts 0, 2, 4, and 6. The native OSG generator adds each slot's
starting event ID to the base seed. If `-seed` is omitted, the script
generates a base seed and records it in the submit file.

## Verification

- Generated and syntax-checked Wayne State and NERSC GPU submission scripts.
  A stub `sbatch` verified that the Wayne State bulk submit tool honors the
  GPU QoS in the script. A five-job NERSC campaign requested two nodes,
  five tasks, and one GPU per task.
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
- The framework suite passed 38 tests and 34 subtests with
  `TMPDIR=/private/tmp python3 -m pytest -q` on macOS. The explicit
  temporary directory avoids the alternate path spelling that affected
  the JAM table symlink assertion in the default environment.
- Actual scheduler submission and GPU binding on the three sites remain
  unverified.
