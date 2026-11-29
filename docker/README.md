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

The slim build compiles the framework in an Ubuntu 22.04 builder stage and
copies the executables, Python environment, and data into an Ubuntu 22.04
runtime stage. It includes both iSS afterburners and their runtime data.
The tested Linux/amd64 image had 514 MB of compressed OCI layers. [Size measurements and runtime checks](../docs/2026-11-29-ubuntu-cpu-image-size.md)

For cached downloads, add `--build-context source_cache=/path/to/cache`.
The optional context accepts Git mirrors under `github/` that match the
GitHub URL paths, including the `.git` suffix where used. Place
`posterior_chains.tar.gz` at the root of that context. The builder checks the
pinned revisions and the published archive checksum. [Docker named contexts](https://docs.docker.com/build/concepts/context/#named-contexts)

### Build and run the CUDA images

The OSG EL9 CUDA build uses NVIDIA's RHEL 9 repository for CUDA 12.8.
The slim Ubuntu CUDA build compiles MUSIC in NVIDIA's CUDA 12.8.2 development
image and ships it in the matching Ubuntu 22.04 `base` image. The tested
Linux/amd64 runtime image had 533 MB of compressed OCI layers. [NVIDIA RHEL 9 packages](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/x86_64/) · [Size measurements and runtime checks](../docs/2026-11-29-cuda-image-size.md)

```bash
docker build --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_osg_cuda -t iebe-music:osg-cuda-local docker
docker build --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_ubuntu_cuda -t iebe-music:ubuntu-cuda-local docker
```

The EL9 CUDA file accepts `CUDA_TOOLKIT_VERSION` to select a CUDA package series,
such as `12-8`. The Ubuntu CUDA file accepts `CUDA_VERSION` for both stages and
`CUDAARCHS` for the MUSIC architectures. If you override `CUDA_BASE_IMAGE` with a
custom Ubuntu 22.04 development image, set `CUDA_VERSION` to its matching release.
Use `--target builder` to check `nvcc` in the Ubuntu build stage.

The host needs a CUDA-capable NVIDIA GPU, a compatible NVIDIA driver, and
Docker configured with the NVIDIA Container Toolkit. Check the OSG compiler
and verify that Docker can expose the GPU to the Ubuntu runtime. [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/sample-workload.html)

```bash
docker run --rm iebe-music:osg-cuda-local nvcc --version
docker run --rm --gpus all iebe-music:ubuntu-cuda-local nvidia-smi
```

Launch a shell with GPU access and the current directory mounted as `/work`
to run MUSIC. The CUDA images build MUSIC for NVIDIA V100
(compute capability 7.0) and A100 (8.0) by default.
Set `music_dict["gpu_backend"] = 3` in your parameter file to use it.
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
