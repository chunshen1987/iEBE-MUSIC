# GPU container job submission

Set `music_dict['gpu_backend'] = 3` in the parameter file and use `--gpu`
with `generate_singularity_jobs.py`. Use a CUDA-enabled iEBE-MUSIC image.
The option requests one GPU per simulation and checks the effective MUSIC
backend after parameter and Bayesian overrides.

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

## Verification

- Generated and syntax-checked Wayne State and NERSC GPU submission scripts.
  A stub `sbatch` verified that the Wayne State bulk submit tool honors the
  GPU QoS in the script. A five-job NERSC campaign requested two nodes,
  five tasks, and one GPU per task.
- Generated a three-slot OSG submit description with two hydro events per
  slot. A stub simulation exercised exit 85, restoration of a completed
  event and the active checkpoint, and collection of both HDF5 event groups.
- The framework suite passed 37 tests and 34 subtests. Actual scheduler
  submission and GPU binding on the three sites remain unverified.
