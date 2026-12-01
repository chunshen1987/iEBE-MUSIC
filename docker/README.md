## Using iEBE-MUSIC via Docker

Docker is a software tool that allows one to deploy an application in a portable environment. A docker "image" can be created for the application, allowing any user to run a docker "container" from this image.

### Build the CPU images

Run these commands from the repository root. Replace `devGPU` with the branch
or tag to build.

```bash
docker build --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_osg -t iebe-music:osg-local docker
docker build --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_ubuntu -t iebe-music:ubuntu-local docker
```

Run a published CPU image with `docker run --rm -it chunshen1987/iebe-music:osg-CPU-devGPU`.

The CPU builds compile the framework in a builder stage and copy the
executables, Python environment, and data into a runtime stage. Both include
the iSS afterburners and their runtime data. The OSG runtime uses the OSG EL9
base and includes Open MPI. The tested Linux/amd64 image had 827 MB of
compressed OCI layers. [OSG size measurements](../docs/2026-11-29-osg-image-size.md)

The Ubuntu runtime uses Ubuntu 22.04.
The tested Linux/amd64 image had 514 MB of compressed OCI layers. [Size measurements and runtime checks](../docs/2026-11-29-ubuntu-cpu-image-size.md)

To supply a cached posterior-chain archive to any build, place
`posterior_chains.tar.gz` at the root of a directory and add
`--build-context source_cache=/path/to/cache`. Without a cached archive,
the builder tries the Zenodo API and then the record download URL. It
verifies the published checksum in either case. If both downloads fail,
the Ubuntu builds use the three SHA-256-verified chain files from a pinned
OSG image. That image is a build-time data source. The Ubuntu CPU and OSG
builds also accept Git mirrors under `github/` in the named context. Mirror
the GitHub URL paths, including the `.git` suffix where used. [Docker named contexts](https://docs.docker.com/build/concepts/context/#named-contexts)

### Build and run the CUDA images

The OSG EL9 CUDA build reuses the CPU build stage and recompiles MUSIC
with CUDA 12.8 from NVIDIA's RHEL 9 repository. Its runtime includes Open MPI
and the matching `cuda-cudart` package. The tested Linux/amd64 image had 846 MB
of compressed OCI layers. [OSG size measurements](../docs/2026-11-29-osg-image-size.md)

The slim Ubuntu CUDA build compiles MUSIC with NVIDIA CUDA 12.8.2 and copies
`libcudart` into a plain Ubuntu 22.04 runtime. Both CUDA images use the host's
NVIDIA driver libraries. [NVIDIA driver compatibility matrix](https://docs.nvidia.com/datacenter/tesla/drivers/latest/cuda-toolkit-driver-and-architecture-matrix.html) · [Driver passthrough verification](../docs/2026-11-30-cuda-host-driver.md)

```bash
docker build --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_osg_cuda -t iebe-music:osg-cuda-local docker
docker build --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_ubuntu_cuda -t iebe-music:ubuntu-cuda-local docker
```

The EL9 CUDA file accepts `CUDA_TOOLKIT_VERSION` to select a CUDA package series,
such as `12-8`. The Ubuntu CUDA file accepts `CUDA_VERSION` for both stages.
Both accept `CUDAARCHS` for the MUSIC architectures. The default has native
code for NVIDIA GPUs from Volta to Blackwell and PTX for newer ones. It needs
CUDA 12.8 or 12.9, so set `CUDAARCHS` when selecting another CUDA release. A
shorter list, such as `80;90`, builds faster. If you override
`CUDA_BASE_IMAGE` with a custom Ubuntu 22.04 development image, set
`CUDA_VERSION` to its matching release. To check `nvcc`, build with
`--target cuda_builder` on OSG or `--target builder` on Ubuntu.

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
to run MUSIC. The CUDA images build MUSIC for NVIDIA V100
(compute capability 7.0) and A100 (8.0) by default.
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
GitHub Actions builds the branch or tag that triggered the run.

### Published tags

Each published branch or release ref has four variant tags. The release OSG
CPU image also gets the unprefixed release tag for existing workflows.

| Dockerfile | Branch tag | Release tag |
| --- | --- | --- |
| `Dockerfile_osg` | `osg-CPU-<branch>` | `osg-<tag>` |
| `Dockerfile_ubuntu` | `ubuntu-CPU-<branch>` | `ubuntu-<tag>` |
| `Dockerfile_osg_cuda` | `osg-cuda-<branch>` | `osg-cuda-<tag>` |
| `Dockerfile_ubuntu_cuda` | `ubuntu-cuda-<branch>` | `ubuntu-cuda-<tag>` |

### Delete unused Docker images

	docker system prune -a

## Using iEBE-MUSIC via Singularity

Use the following command to create a singularity image (sif) from the
docker image,

    singularity pull docker://chunshen1987/iebe-music:osg-dev

To run the singularity image, `singularity run iebe-music_osg-dev.sif`
