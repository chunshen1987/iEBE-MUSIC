## Using iEBE-MUSIC via Docker

Docker is a software tool that allows one to deploy an application in a portable environment. A docker "image" can be created for the application, allowing any user to run a docker "container" from this image.

### Build the CPU images

Run these commands from the repository root. Replace `dev` with the branch or
tag to build.

```bash
docker build --build-arg IEBE_MUSIC_REF=dev \
    -f docker/Dockerfile_osg -t iebe-music:osg-local docker
docker build --build-arg IEBE_MUSIC_REF=dev \
    -f docker/Dockerfile_ubuntu -t iebe-music:ubuntu-local docker
```

Run a published CPU image with `docker run --rm -it chunshen1987/iebe-music:osg-dev`.

### Build and run the CUDA images

The OSG EL9 CUDA build uses NVIDIA's RHEL 9 repository for CUDA 12.8.
The Ubuntu CUDA build uses NVIDIA's CUDA 12.8.2 development base.
Both include `nvcc`, CUDA headers, and libraries such as cuBLAS and cuFFT.
[NVIDIA RHEL 9 packages](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/x86_64/) · [NVIDIA CUDA images](https://gitlab.com/nvidia/container-images/cuda/blob/master/doc/supported-tags.md)

```bash
docker build --build-arg IEBE_MUSIC_REF=dev \
    -f docker/Dockerfile_osg_cuda -t iebe-music:osg-cuda-local docker
docker build --build-arg IEBE_MUSIC_REF=dev \
    -f docker/Dockerfile_ubuntu_cuda -t iebe-music:ubuntu-cuda-local docker
```

The EL9 CUDA file accepts `CUDA_TOOLKIT_VERSION` to select a CUDA package series,
such as `12-8`. The Ubuntu CUDA file accepts `CUDA_BASE_IMAGE` to select a CUDA
development image based on Ubuntu 22.04.

The host needs a CUDA-capable NVIDIA GPU, a compatible NVIDIA driver, and
Docker configured with the NVIDIA Container Toolkit. Check that the image
has the compiler and that Docker can expose the GPU. [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/sample-workload.html)

```bash
docker run --rm iebe-music:osg-cuda-local nvcc --version
docker run --rm --gpus all iebe-music:osg-cuda-local nvidia-smi
```

Launch a shell with GPU access and the current directory mounted as `/work`
to build or run your CUDA code. The CUDA images build MUSIC for NVIDIA V100
(compute capability 7.0) and A100 (8.0) by default.
Set `music_dict["gpu_backend"] = 3` in your parameter file to use it.
See the [investigation report](../docs/2026-11-27-cuda-container.md) for
architecture selection and a kernel smoke test.

```bash
docker run --rm -it --gpus all \
    --mount type=bind,src="$PWD",dst=/work -w /work iebe-music:osg-cuda-local bash
```

### Build the slim Ubuntu CUDA image

The multi-stage build uses CUDA 12.8.2 to compile MUSIC and ships it on
NVIDIA's Ubuntu 22.04 `base` image with the shared CUDA runtime. The final
image includes the generated-job runtime files and both iSS afterburners.
`CUDA_VERSION` selects the version for both stages. `CUDAARCHS` selects the
MUSIC architectures and defaults to `70;80`.

```bash
docker build --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_ubuntu_cuda_slim -t iebe-music:ubuntu-cuda-slim docker
docker image inspect iebe-music:ubuntu-cuda-slim --format '{{.Size}}'
```

The inspect command reports Docker's local image size. The tested
Linux/amd64 image had 533 MB of compressed OCI layers. To exercise the
CUDA backend, run a generated MUSIC job inside the final image with
`--gpus all` and `music_dict['gpu_backend'] = 3`. The `nvcc` smoke test
uses the `builder` stage. [Size measurements and runtime checks](../docs/2026-11-29-cuda-image-size.md)

### Source branch

Local builds require
`--build-arg IEBE_MUSIC_REF=<branch-or-tag>`.
GitHub Actions builds the branch or tag that triggered the run.

### Published tags

Each published branch or release ref has four variant tags. The OSG CPU
image also gets the original unprefixed tag for existing workflows.

| Dockerfile | Tag format | Example for `dev` |
| --- | --- | --- |
| `Dockerfile_osg` | `osg-<ref>` | `osg-dev` |
| `Dockerfile_ubuntu` | `ubuntu-<ref>` | `ubuntu-dev` |
| `Dockerfile_osg_cuda` | `osg-cuda-<ref>` | `osg-cuda-dev` |
| `Dockerfile_ubuntu_cuda` | `ubuntu-cuda-<ref>` | `ubuntu-cuda-dev` |

### Delete unused Docker images

	docker system prune -a

## Using iEBE-MUSIC via Singularity

Use the following command to create a singularity image (sif) from the
docker image,

    singularity pull docker://chunshen1987/iebe-music:osg-dev

To run the singularity image, `singularity run iebe-music_osg-dev.sif`
