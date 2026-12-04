## Using iEBE-MUSIC via Docker

Docker is a software tool that allows one to deploy an application in a portable environment. A docker "image" can be created for the application, allowing any user to run a docker "container" from this image.

The OSG EL9 and Ubuntu images are built with CUDA and serve both CPU and GPU
runs. MUSIC runs on the CPU by default and uses the GPU only when
`gpu_backend` is set to 3.

### Build the images

Run these commands from the repository root. Replace `devGPU` with the branch
or tag to build.

```bash
docker build --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_osg_cuda -t iebe-music:osg-cuda-local docker
docker build --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_ubuntu_cuda -t iebe-music:ubuntu-cuda-local docker
```

Both builds compile the framework in builder stages and copy the
executables, Python environment, and data into a runtime stage. Both include
the iSS afterburners and their runtime data.

MUSIC is built with its in-memory thermal photon and dilepton emission
(`MUSIC_PHOTON_EMISSION=ON`, the default and what GitHub Actions passes).
Add `--build-arg MUSIC_PHOTON_EMISSION=OFF` to build MUSIC without it. Jobs
with `compute_photon_emission` need the photon build.

To supply a cached posterior-chain archive to any build, place
`posterior_chains.tar.gz` at the root of a directory and add
`--build-context source_cache=/path/to/cache`. Without a cached archive,
the builder tries the Zenodo API and then the record download URL. It
verifies the published checksum in either case. If both downloads fail,
the Ubuntu builds use the three SHA-256-verified chain files from a pinned
OSG image. That image is a build-time data source. The OSG build also
accepts Git mirrors under `github/` in the named context. Mirror the GitHub
URL paths, including the `.git` suffix where used. [Docker named contexts](https://docs.docker.com/build/concepts/context/#named-contexts)

The OSG EL9 build compiles all packages and then recompiles MUSIC
with CUDA 12.8 from NVIDIA's RHEL 9 repository. Its runtime includes Open MPI
and the matching `cuda-cudart` package. The tested Linux/amd64 image had 846 MB
of compressed OCI layers. [OSG size measurements](../docs/2026-11-29-osg-image-size.md)

The slim Ubuntu CUDA build compiles MUSIC with NVIDIA CUDA 12.8.2 and copies
`libcudart` into a plain Ubuntu 22.04 runtime. Both CUDA images use the host's
NVIDIA driver libraries. [NVIDIA driver compatibility matrix](https://docs.nvidia.com/datacenter/tesla/drivers/latest/cuda-toolkit-driver-and-architecture-matrix.html) · [Driver passthrough verification](../docs/2026-11-30-cuda-host-driver.md)

The EL9 CUDA file accepts `CUDA_TOOLKIT_VERSION` to select a CUDA package series,
such as `12-8`. The Ubuntu CUDA file accepts `CUDA_VERSION` for both stages.
Both accept `CUDAARCHS` for the MUSIC architectures. The default has native
code for NVIDIA GPUs from Volta to Blackwell and PTX for newer ones. It needs
CUDA 12.8 or 12.9, so set `CUDAARCHS` when selecting another CUDA release. A
shorter list, such as `80;90`, builds faster. If you override
`CUDA_BASE_IMAGE` with a custom Ubuntu 22.04 development image, set
`CUDA_VERSION` to its matching release. To check `nvcc`, build with
`--target cuda_builder` on OSG or `--target builder` on Ubuntu.

### Run on the CPU

No GPU or NVIDIA driver is needed to run MUSIC on the CPU.

```bash
docker run --rm -it chunshen1987/iebe-music:osg-cuda-devGPU-<commit>
```

Replace `<commit>` with the first seven digits of a pushed commit; see
[Published tags](#published-tags).

### Run on a GPU

The host needs a CUDA-capable NVIDIA GPU, a compatible NVIDIA driver, and
Docker configured with the NVIDIA Container Toolkit. Verify that Docker
can expose the GPU to either runtime. [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/sample-workload.html)

```bash
docker run --rm --gpus all iebe-music:osg-cuda-local nvidia-smi
docker run --rm --gpus all iebe-music:ubuntu-cuda-local nvidia-smi
```

On a cluster, run inside a GPU allocation. Generated Apptainer and
Singularity jobs add `--nv` when you pass `--gpu` or select MUSIC backend 3.
For a manual launch, use the same option to bind the GPU devices and the host
driver libraries. [Apptainer GPU support](https://apptainer.org/docs/user/main/gpu.html)

```bash
apptainer exec --nv iebe-music.sif nvidia-smi
```

Launch a shell with GPU access and the current directory mounted as `/work`
to run MUSIC.
Use `generate_singularity_jobs.py --gpu` to request GPU resources on
Wayne State Grid, NERSC, or OSG and set the MUSIC backend to 3 with FP32.
An explicit backend 2 in your Python parameter file is preserved.
[GPU submission examples](../docs/2026-11-30-container-gpu-jobs.md)
See the [investigation report](../docs/2026-11-27-cuda-container.md) for
architecture selection and a kernel smoke test.

```bash
docker run --rm -it --gpus all \
    --mount type=bind,src="$PWD",dst=/work -w /work iebe-music:ubuntu-cuda-local bash
```

### Source branch

Local builds require
`--build-arg IEBE_MUSIC_REF=<branch-or-tag>`.
GitHub Actions builds the branch or tag that triggered the run. Branch builds
also pass the full commit SHA as `IEBE_MUSIC_COMMIT`, so the image holds the
pushed commit even if the branch has moved on. Set it locally to build a
specific commit of the branch.

### Published tags

Each published branch or release ref has two variant tags. Branch builds are
tagged with the branch name followed by the first seven digits of the pushed
commit, as in `osg-cuda-devGPU-<commit>`. Tags on Docker Hub are immutable,
so every push publishes new tags. The `<variant>-<branch>` tags from builds
before 2026-12-03 remain but are no longer updated. The release OSG image also
gets the unprefixed release tag for existing workflows. The earlier
CPU-only tags on Docker Hub (`osg-CPU-*`, `ubuntu-CPU-*`, and release tags
`osg-<tag>` and `ubuntu-<tag>`) are no longer updated.

| Dockerfile | Branch tag | Release tag |
| --- | --- | --- |
| `Dockerfile_osg_cuda` | `osg-cuda-<branch>-<commit>` | `osg-cuda-<tag>`, `<tag>` |
| `Dockerfile_ubuntu_cuda` | `ubuntu-cuda-<branch>-<commit>` | `ubuntu-cuda-<tag>` |

### Delete unused Docker images

	docker system prune -a

## Using iEBE-MUSIC via Singularity

Use the following command to create a singularity image (sif) from the
docker image,

    singularity pull docker://chunshen1987/iebe-music:osg-cuda-devGPU-<commit>

To run the singularity image, `singularity run iebe-music_osg-cuda-devGPU-<commit>.sif`
