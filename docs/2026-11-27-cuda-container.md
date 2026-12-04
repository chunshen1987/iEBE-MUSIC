# CUDA support in the iEBE-MUSIC Docker images

- **Date** 2026-11-27
- **Baseline revision** `160c513`
- **Scope** Provide separate CPU and CUDA images for Open Science Grid EL9 and Ubuntu. [Build and run instructions](../docker/README.md)

This note records the original container rollout. The CPU-only builds were removed on 2026-12-01 (see [below](#removal-of-the-cpu-only-images)). The Ubuntu CUDA Dockerfile now builds a slim runtime image. For Ubuntu CUDA, run the `nvcc` checks below in the `builder` stage. [Slim Ubuntu CPU build](2026-11-29-ubuntu-cpu-image-size.md) · [Current Ubuntu CUDA build](2026-11-29-cuda-image-size.md)

The CPU definitions used the original bases and install steps at the time of the rollout. The original EL9 file is now `Dockerfile_osg`. Each dedicated CUDA Dockerfile builds with CUDA enabled by default.

| Build | Dockerfile | Published tag |
| --- | --- | --- |
| Open Science Grid EL9 CPU | `Dockerfile_osg` (removed) | `osg-<ref>` |
| Ubuntu CPU | `Dockerfile_ubuntu` (removed) | `ubuntu-<ref>` |
| Open Science Grid EL9 CUDA | [Dockerfile_osg_cuda](../docker/Dockerfile_osg_cuda) | `osg-cuda-<ref>` |
| Ubuntu CUDA | [Dockerfile_ubuntu_cuda](../docker/Dockerfile_ubuntu_cuda) | `ubuntu-cuda-<ref>` |

Both publish workflows use the four variants. The EL9 CPU image retains the plain `<ref>` tag for compatibility. Pushes to any branch use the branch workflow, and tag pushes use the tag workflow. Before 2026-12-02, only `main`, `dev`, and `devGPU` were built. All four Dockerfiles default to `devGPU` for local builds. Both workflows pass the triggering ref as `IEBE_MUSIC_REF`. [Branch workflow](../.github/workflows/docker-publish.yml) · [Tag workflow](../.github/workflows/docker-publish-tags.yml)

The EL9 CUDA Dockerfile defaults to the `12-8` package series and selects NVIDIA's RHEL 9 repository for the build architecture. It installs the compiler and development and runtime libraries, adds the toolkit libraries to the loader cache, and checks `nvcc`. The Ubuntu CUDA Dockerfile defaults to `nvidia/cuda:12.8.2-devel-ubuntu22.04` and checks `nvcc` before building the framework. NVIDIA drivers and Docker GPU integration come from the host. [NVIDIA RHEL 9 x86-64 repository](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/x86_64/) · [NVIDIA RHEL 9 ARM server repository](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/sbsa/) · [NVIDIA CUDA image tags](https://gitlab.com/nvidia/container-images/cuda/blob/master/doc/supported-tags.md) · [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/sample-workload.html)

## Building MUSIC with CUDA

The compile script uses the pinned MUSIC checkout's `-Dcuda=ON` option when `nvcc` is on `PATH`. By default it passes native targets from Volta to Blackwell to CMake (see [below](#one-executable-for-many-gpu-architectures)), so image builds can compile without a visible GPU. A plain CMake architecture number emits both native code and PTX, and `-real` emits only native code. Set `CUDAARCHS` to a semicolon-separated architecture list for a particular deployment, such as `80;90` for A100 and H100. Compiling for V100 requires a toolkit with Volta support, such as CUDA 12.8 used by the default images. The compile script leaves out default architectures that its `nvcc` does not list, so native CUDA 13.x builds and older toolkits need no setting. The Dockerfiles pass their list unchanged and need `CUDAARCHS` for a CUDA release other than 12.8 or 12.9. MUSIC uses CUDA at runtime when `music_dict["gpu_backend"] = 3`. [MUSIC CUDA build notes](https://github.com/MUSIC-fluid/MUSIC/blob/e60244a39e5a984802a6dc81a2fea26a84bfe06b/doc/gpu_porting_phase7_cuda.md) · [CMake CUDA architecture options](https://cmake.org/cmake/help/v3.22/prop_tgt/CUDA_ARCHITECTURES.html) · [NVIDIA V100 compute capability](https://developer.nvidia.com/cuda/gpus/legacy) · [NVIDIA A100 compute capability](https://developer.nvidia.com/cuda/gpus) · [CUDA 13.0 release notes](https://docs.nvidia.com/cuda/archive/13.0.0/cuda-toolkit-release-notes/index.html)

## Removal of the CPU-only images

The CPU-only Dockerfiles and their publish jobs were removed on 2026-12-01. The OSG EL9 and Ubuntu CUDA images now serve CPU and GPU runs. [Branch workflow](../.github/workflows/docker-publish.yml) · [Tag workflow](../.github/workflows/docker-publish-tags.yml)

Docker Hub reported these Linux/amd64 compressed sizes on 2026-12-01 for the `devGPU` tags built from `b5dc8e8` with the eight-architecture default. The CUDA images are 4% and 6% larger. [Publish run](https://github.com/chunshen1987/iEBE-MUSIC/actions/runs/46684775541)

| Image | CPU bytes | CUDA bytes | Difference |
| --- | ---: | ---: | ---: |
| OSG EL9 | 844,990,498 | 881,298,876 | 36 MB |
| Ubuntu | 532,233,425 | 562,556,338 | 30 MB |

- Tags: branches publish `osg-cuda-<branch>-<commit>` and `ubuntu-cuda-<branch>-<commit>`, where `<commit>` is the first seven digits of the pushed commit. Characters other than letters, digits, `_`, `.`, and `-` in a branch name become `-` in the tag, so `user/topic` publishes `osg-cuda-user-topic-<commit>`. The build still checks out the branch by its original name, then the exact commit through `IEBE_MUSIC_COMMIT`, so the tag stays correct when a later push moves the branch first. Builds before 2026-12-03 published `<variant>-<branch>`. The Docker Hub repository makes tags immutable, so run [47114530080](https://github.com/chunshen1987/iEBE-MUSIC/actions/runs/47114530080), which also pushed the branch tag, failed with `tag ubuntu-cuda-devGPU is already assigned to an image in this repository and cannot be updated due to immutability settings`, and neither of its tags was published. Branch builds now push only the commit tag. Release tags are new names, but re-pushing a release tag would fail the same way. Releases publish `osg-cuda-<tag>` and `ubuntu-cuda-<tag>`, and the unprefixed `<tag>` now points to the OSG CUDA image. Existing CPU-only tags on Docker Hub are kept but no longer updated.
- From reading pinned MUSIC `c95a313`: `gpu_backend` defaults to 0, and the device backend is created only for a nonzero value. `-Dcuda=ON` adds the CUDA source, a `MUSIC_WITH_CUDA` define read only by `device_hydro.cpp`, and `libcudart`. It does not change the host compiler flags. `libcudart` is in the image, so a CPU run should need no NVIDIA driver.
- Earlier fixed-seed CPU MUSIC runs in the Ubuntu CUDA image gave the same particle counts as the CPU image, 1,773 with UrQMD and 1,968 with SMASH. That host had an NVIDIA GPU and the images used the older `70;80` list. [CUDA image checks](2026-11-29-cuda-image-size.md) · [CPU image checks](2026-11-29-ubuntu-cpu-image-size.md)
- Checks for this change: both workflow files parse and name existing Dockerfiles, `osg_build.sh` passes a Bash syntax check, and the framework tests pass. No image was built, and a CPU run on a host with no NVIDIA driver is untested.

The native build without `nvcc` is unchanged and is still tested by the [build workflow](../.github/workflows/BuildTest.yml).

## One executable for many GPU architectures

Reviewed and made the default on 2026-12-01, from the build files, pinned MUSIC `c95a313`, and NVIDIA and CMake documentation. No GPU timing was done.

- An executable can hold native code for several architectures, and the driver loads the best match. Native code runs on the same major version with an equal or higher minor version. PTX is compiled by the driver for any newer GPU. [CUDA 12.8 compiler documentation](https://docs.nvidia.com/cuda/archive/12.8.0/cuda-compiler-driver-nvcc/index.html) · [Blackwell compatibility guide](https://docs.nvidia.com/cuda/blackwell-compatibility-guide/)
- The earlier default `70;80` covered discrete GPUs from Volta on. Volta and Turing used the 7.0 code, and Ampere and Ada the 8.0 code. Hopper and Blackwell had no native code and used the PTX.
- Native code for the GPU's exact architecture is the same as in a special build, so equal speed is expected. Code for an older minor version, such as 8.0 on Ada, is not tuned for that GPU. PTX adds compilation at startup, which the driver caches. NVIDIA's compatibility notes say applications that depend on PTX do not work on drivers older than the toolkit's. [Minor version compatibility](https://docs.nvidia.com/deploy/cuda-compatibility/latest/minor-version-compatibility.html)
- Inference: `ptxas` crashed on these kernels at the default stack size ([build record](2026-11-29-cuda-image-size.md)), so compiling the PTX in the driver may also need a larger stack. Job scripts do not change the stack limit. Cached results may also be lost on OSG workers.
- Default in both CUDA Dockerfiles and the compile script: `CUDAARCHS="70-real;75-real;80-real;86-real;89-real;90-real;100-real;120"`. It has native code for Volta to Blackwell and one PTX version for later GPUs. `all-major` and `all` include older architectures than the jobs request. Build time and device code grow with each architecture. CUDA 13 drops Volta, so `70-real` needs CUDA 12.x. The list has no PTX older than 12.0, so GPUs without a listed native target, such as Jetson 7.2 and 8.7, need `CUDAARCHS`. [CMake architecture options](https://cmake.org/cmake/help/v4.0/prop_tgt/CUDA_ARCHITECTURES.html)

Checks: a stub build confirmed the list passed to CMake for CUDA 12.8-, older, and 13-like `nvcc` listings, for an `nvcc` without the listing option, and for an explicit `CUDAARCHS`. The CUDA 12.8.1 compiler documentation names `--list-gpu-code` and all eight targets. All 64 framework tests pass on macOS. The publish workflow later built both images with the new list ([sizes](#removal-of-the-cpu-only-images)). Build time, executable size, and GPU timing are unmeasured.

## Running MUSIC in CUDA single precision

Set `music_dict["gpu_backend"] = 3` and `music_dict["gpu_float"] = 1` in
the job's Python parameter file. For direct MUSIC runs, use `gpu_backend 3`
and `gpu_float 1` in the MUSIC input. The precision setting selects FP32
for MUSIC's device computation. A temporary parameter-generation check
confirmed that both settings reached the generated MUSIC input. [MUSIC CUDA build and validation notes](https://github.com/MUSIC-fluid/MUSIC/blob/e60244a39e5a984802a6dc81a2fea26a84bfe06b/doc/gpu_porting_phase7_cuda.md)

## Checking MUSIC completion

The driver now uses the exit status returned by the MUSIC launcher. A zero
status with a nonempty hydro surface and MUSIC input produces a `.complete`
marker in the collected hydro directory. A restart checks that marker and
the required outputs. Legacy hydro directories without a marker are rerun
when a saved hydro result is needed. [Hydro driver](../codes/hydro_plus_transport_driver.py)

MUSIC is pinned to `e60244a39e5a984802a6dc81a2fea26a84bfe06b` from its `gpu` branch.
The upstream revision returns a failure status when evolution reaches the
time limit with freeze-out enabled. Intentional fixed-duration runs with
freeze-out disabled still return success. Source inspection confirmed
that the upstream evolution and main program include the changes tested
locally. The CPU verification returned exit 1 for truncated freeze-out and
exit 0 for both a completed freeze-out run and a fixed-duration run.
Workflow tests cover successful exits with arbitrary diagnostics, failed
exits with success-like logs, missing outputs, and marker-based checkpoint
reuse. [Upstream evolution code](https://github.com/MUSIC-fluid/MUSIC/blob/e60244a39e5a984802a6dc81a2fea26a84bfe06b/src/evolve.cpp) · [Upstream exit status propagation](https://github.com/MUSIC-fluid/MUSIC/blob/e60244a39e5a984802a6dc81a2fea26a84bfe06b/src/main.cpp) · [Workflow tests](../tests/test_hydro_workflow.py)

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

The CPU definitions match their pre-CUDA versions. Local checks cover CUDA installer syntax, repository selection and error propagation with stub commands, and the workflow-to-Dockerfile and tag mappings. NVIDIA's listings confirm the Ubuntu base tag and EL9 package series. Stub checks for the MUSIC build cover CPU selection, the new `70;80` default, an explicit `CUDAARCHS` list, and CMake failure propagation. Before the default changed, a headless build of the downloaded MUSIC sources completed with CUDA 13.5, GNU 13.4, and architecture 75. CMake generated both `sm_75` and `compute_75` code, and `readelf` confirmed CUDA runtime linkage. The test host had multiple CUDA installations, so a second link explicitly selected the CUDA 13.5 libraries and verified the dependency on `libcudart.so.13`. Compilation for V100 and A100 with CUDA 12.8, Docker builds, and GPU kernel execution remain unverified in this workspace. [NVIDIA CUDA registry listing](https://hub.docker.com/r/nvidia/cuda/tags?name=ubuntu22.04&page=1&page_size=100)
