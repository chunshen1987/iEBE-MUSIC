## Using iEBE-MUSIC via Docker

Docker is a software tool that allows one to deploy an application in a portable environment. A docker "image" can be created for the application, allowing any user to run a docker "container" from this image.

### 1. Build a new Docker image
We can build a docker image for the iEBE-MUSIC package using the following command,

    docker build -t iebe-music .

### 2. Run iEBE-MUSIC
The docker container has ready compiled all the software packages for iEBE-MUSIC.

	docker run -it --name myiEBE chunshen1987/iebe-music:latest

### Build and run with CUDA

From the repository root, build the Open Science Grid EL9 image with the
CUDA 12.8 compiler, headers, and libraries, including cuBLAS and cuFFT.
Omit `CUDA_TOOLKIT_VERSION` for the standard EL9 build. [NVIDIA RHEL 9 packages](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/x86_64/)

```bash
docker build -f docker/Dockerfile \
    --build-arg CUDA_TOOLKIT_VERSION=12-8 \
    -t iebe-music:osg-cuda12.8 docker
```

For the Ubuntu image, select NVIDIA's CUDA 12.8.2 development base. [NVIDIA CUDA image tags](https://gitlab.com/nvidia/container-images/cuda/blob/master/doc/supported-tags.md)

```bash
docker build -f docker/Dockerfile_ubuntu \
    --build-arg UBUNTU_BASE_IMAGE=nvidia/cuda:12.8.2-devel-ubuntu22.04 \
    -t iebe-music:cuda12.8 docker
```

The host needs a CUDA-capable NVIDIA GPU, a compatible NVIDIA driver, and
Docker configured with the NVIDIA Container Toolkit. Check that the image
has the compiler and that Docker can expose the GPU. [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/sample-workload.html)

```bash
docker run --rm iebe-music:osg-cuda12.8 nvcc --version
docker run --rm --gpus all iebe-music:osg-cuda12.8 nvidia-smi
```

Launch a shell with GPU access and the current directory mounted as `/work`
to build or run your CUDA code. The iEBE-MUSIC packages retain their existing
build options. See the [investigation report](../docs/2026-11-27-cuda-container.md)
for a kernel smoke test.

```bash
docker run --rm -it --gpus all \
    --mount type=bind,src="$PWD",dst=/work -w /work iebe-music:osg-cuda12.8 bash
```

### 3. To delete all the Docker images in your laptop

	docker system prune -a

## Using iEBE-MUSIC via Singularity

Use the following command to create a singularity image (sif) from the
docker image,

    singularity pull  docker://chunshen1987/iebe-music:dev

To run the singularity image, `singularity run iebe-music_dev.sif`
