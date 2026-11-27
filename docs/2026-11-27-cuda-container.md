# CUDA support in the iEBE-MUSIC Docker images

- **Date** 2026-11-27
- **Baseline revision** `160c513`
- **Scope** Make the Open Science Grid EL9 and Ubuntu iEBE-MUSIC images usable for CUDA development and execution on NVIDIA GPU hosts. [EL9 Dockerfile](../docker/Dockerfile) · [Ubuntu Dockerfile](../docker/Dockerfile_ubuntu) · [Build and run instructions](../docker/README.md)

The main Dockerfile accepts `CUDA_TOOLKIT_VERSION` as a package series such as `12-8`. It uses NVIDIA's RHEL 9 repository for the build architecture to install the compiler and the development and runtime libraries. It adds the toolkit's shared libraries to the loader cache and checks `nvcc` during the CUDA build. The GPU driver comes from the host. [NVIDIA RHEL 9 x86-64 repository](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/x86_64/) · [NVIDIA RHEL 9 ARM server repository](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/sbsa/)

The Ubuntu Dockerfile accepts `UBUNTU_BASE_IMAGE`, which defaults to `ubuntu:22.04`. The documented CUDA build uses `nvidia/cuda:12.8.2-devel-ubuntu22.04` to keep the same Ubuntu release and provide the toolkit, compiler, headers, and common CUDA libraries. The CUDA version is specified at build time so it can be matched to the target cluster's GPU and driver. The NVIDIA driver and Docker GPU integration are supplied by the host. CUDA availability in the image leaves the simulation packages using their existing build options. [NVIDIA CUDA image tags](https://gitlab.com/nvidia/container-images/cuda/blob/master/doc/supported-tags.md) · [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/sample-workload.html)

## GPU smoke test

After building `iebe-music:osg-cuda12.8` or `iebe-music:cuda12.8`, run the following on an NVIDIA GPU host with the corresponding image tag. The test uses the shared CUDA runtime, compiles for the visible GPU, launches a kernel, and verifies the value it writes. [CUDA compiler options](https://docs.nvidia.com/cuda/archive/12.8.1/cuda-compiler-driver-nvcc/index.html#gpu-architecture-arch)

```bash
docker run --rm --gpus all -i iebe-music:osg-cuda12.8 bash -se <<'BASH'
cd "$(mktemp -d)"
cat > smoke.cu <<'CUDA'
#include <cuda_runtime.h>
#include <cstdio>

__global__ void write_value(int *result) {
    *result = 42;
}

int main() {
    int *result = nullptr;
    cudaError_t status = cudaMallocManaged(&result, sizeof(*result));
    if (status == cudaSuccess) {
        *result = 0;
        write_value<<<1, 1>>>(result);
        status = cudaGetLastError();
        if (status == cudaSuccess) status = cudaDeviceSynchronize();
    }
    if (status != cudaSuccess) {
        std::fprintf(stderr, "%s\n", cudaGetErrorString(status));
        if (result) cudaFree(result);
        return 1;
    }
    const int value = *result;
    if (cudaFree(result) != cudaSuccess) return 1;
    std::printf("CUDA kernel returned %d\n", value);
    return value == 42 ? 0 : 1;
}
CUDA
nvcc -arch=native --cudart shared smoke.cu -o smoke
./smoke
BASH
```

## Verification and limits

Confirmed the Ubuntu base tag and the EL9 CUDA package series in NVIDIA's listings. Stub commands exercised the default EL9 build, both architecture selections, and failure propagation when downloading the repository file. The documented shell commands passed syntax checks. The workspace has no container engine or `nvcc`, and `nvidia-smi` could not communicate with the driver. Both image builds and GPU kernel execution remain unverified. [NVIDIA CUDA registry listing](https://hub.docker.com/r/nvidia/cuda/tags?name=ubuntu22.04&page=1&page_size=100)
