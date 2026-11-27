# CUDA support in the iEBE-MUSIC Docker images

- **Date** 2026-11-27
- **Baseline revision** `160c513`
- **Scope** Provide separate CPU and CUDA images for Open Science Grid EL9 and Ubuntu. [Build and run instructions](../docker/README.md)

The CPU definitions use the original bases and install steps. The original EL9 file is now `Dockerfile_osg`. Each dedicated CUDA Dockerfile builds with CUDA enabled by default.

| Build | Dockerfile | Published tag |
| --- | --- | --- |
| Open Science Grid EL9 CPU | [Dockerfile_osg](../docker/Dockerfile_osg) | `osg-<ref>` |
| Ubuntu CPU | [Dockerfile_ubuntu](../docker/Dockerfile_ubuntu) | `ubuntu-<ref>` |
| Open Science Grid EL9 CUDA | [Dockerfile_osg_cuda](../docker/Dockerfile_osg_cuda) | `osg-cuda-<ref>` |
| Ubuntu CUDA | [Dockerfile_ubuntu_cuda](../docker/Dockerfile_ubuntu_cuda) | `ubuntu-cuda-<ref>` |

Both publish workflows use the four variants. The EL9 CPU image retains the plain `<ref>` tag for compatibility. Branch pushes to `main`, `dev`, and `devGPU` use the branch workflow, and tag pushes use the tag workflow. All four Dockerfiles default to `devGPU` for local builds. Both workflows pass the triggering ref as `IEBE_MUSIC_REF`. [Branch workflow](../.github/workflows/docker-publish.yml) · [Tag workflow](../.github/workflows/docker-publish-tags.yml)

The EL9 CUDA Dockerfile defaults to the `12-8` package series and selects NVIDIA's RHEL 9 repository for the build architecture. It installs the compiler and development and runtime libraries, adds the toolkit libraries to the loader cache, and checks `nvcc`. The Ubuntu CUDA Dockerfile defaults to `nvidia/cuda:12.8.2-devel-ubuntu22.04` and checks `nvcc` before building the framework. NVIDIA drivers and Docker GPU integration come from the host. The simulation packages use their existing build options. [NVIDIA RHEL 9 x86-64 repository](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/x86_64/) · [NVIDIA RHEL 9 ARM server repository](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/sbsa/) · [NVIDIA CUDA image tags](https://gitlab.com/nvidia/container-images/cuda/blob/master/doc/supported-tags.md) · [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/sample-workload.html)

## GPU smoke test

After building `iebe-music:osg-cuda-local` or `iebe-music:ubuntu-cuda-local`, run the following on an NVIDIA GPU host with the corresponding image tag. The test uses the shared CUDA runtime, compiles for the visible GPU, launches a kernel, and verifies the value it writes. [CUDA compiler options](https://docs.nvidia.com/cuda/archive/12.8.1/cuda-compiler-driver-nvcc/index.html#gpu-architecture-arch)

```bash
docker run --rm --gpus all -i iebe-music:osg-cuda-local bash -se <<'BASH'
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

The CPU definitions match their pre-CUDA versions. Local checks cover CUDA installer syntax, repository selection and error propagation with stub commands, and the workflow-to-Dockerfile and tag mappings. NVIDIA's listings confirm the Ubuntu base tag and EL9 package series. Docker builds, image publication, and GPU kernel execution remain unverified in this workspace. [NVIDIA CUDA registry listing](https://hub.docker.com/r/nvidia/cuda/tags?name=ubuntu22.04&page=1&page_size=100)
