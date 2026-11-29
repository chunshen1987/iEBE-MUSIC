# CUDA Docker image size

On the `devGPU` tags, Docker Hub's Linux/amd64 compressed size is 5.94 GB for Ubuntu CUDA and 5.08 GB for OSG CUDA. The matching CPU tags are 0.95 GB and 1.21 GB. These figures describe registry transfer sizes in decimal units. Local Docker storage uses unpacked layers and can share layers between tags. [Ubuntu CPU tag](https://hub.docker.com/v2/repositories/chunshen1987/iebe-music/tags/ubuntu-CPU-devGPU) · [Ubuntu CUDA tag](https://hub.docker.com/v2/repositories/chunshen1987/iebe-music/tags/ubuntu-cuda-devGPU) · [OSG CPU tag](https://hub.docker.com/v2/repositories/chunshen1987/iebe-music/tags/osg-CPU-devGPU) · [OSG CUDA tag](https://hub.docker.com/v2/repositories/chunshen1987/iebe-music/tags/osg-cuda-devGPU) · [Docker size definitions](https://docs.docker.com/learn/content/shrink-your-image-with-multi-stage-builds/)

Both CUDA builds originally used a single stage. Ubuntu inherited NVIDIA's CUDA 12.8.2 `devel` image, which accounts for 5.07 GB compressed on its own. OSG installs the CUDA compiler and the full runtime and development library metapackages into the published image. The Ubuntu `runtime` base is 2.09 GB compressed and still includes the CUDA math libraries. The `base` image is 35 MB and includes the CUDA runtime library. [OSG Dockerfile](../docker/Dockerfile_osg_cuda) · [NVIDIA image variants](https://catalog.ngc.nvidia.com/orgs/nvidia/-/containers/cuda/-) · [12.8.2 devel tag](https://hub.docker.com/v2/repositories/nvidia/cuda/tags/12.8.2-devel-ubuntu22.04) · [12.8.2 runtime tag](https://hub.docker.com/v2/repositories/nvidia/cuda/tags/12.8.2-runtime-ubuntu22.04) · [12.8.2 base tag](https://hub.docker.com/v2/repositories/nvidia/cuda/tags/12.8.2-base-ubuntu22.04)

## Slim Ubuntu build

`Dockerfile_ubuntu_cuda` compiles against CUDA 12.8.2 in the `builder` stage and uses the matching Ubuntu 22.04 `base` image in the `runtime` stage. It keeps the iEBE-MUSIC layout and required data, copies a separate Python runtime environment, and removes the CMake build trees from the staged application. It restores `libsmash` and Pythia's XML files, tunes, and PDF tables at their original paths so the embedded library and data lookups still resolve. The final stage checks executable linkage and imports the three Python packages. Both publishing workflows use this Dockerfile for Ubuntu CUDA tags. [Ubuntu CUDA Dockerfile](../docker/Dockerfile_ubuntu_cuda) · [Build instructions](../docker/README.md)

| Component | Compressed size | Method |
| --- | ---: | --- |
| NVIDIA Ubuntu CUDA base | 34.9 MB | Linux/amd64 OCI layers |
| Retained application | 350.0 MB | Repacked the published application layer using the slim build's pruning rules |
| NumPy, SciPy, and h5py | 67.1 MB | Repacked the installed Python modules from the published image |
| Slim image estimate | **0.45–0.55 GB** | Measured components plus allowance for the runtime apt layer and virtual environment bookkeeping |

The retained application measurement used gzip level 6 on the published `ubuntu-cuda-devGPU` application blob `sha256:8f646b11df804377ba6a904667802f700faa6e5abfc477407753c55e4f3aba74`. The Python measurement used blob `sha256:de4e92a92cfbed3c84880b33813453ec838c9150f0f19da427418b32ce146c92`. The published image's larger apt layer was 81.1 MB compressed and serves as a comparison for the runtime package allowance. This puts the estimated slim image at around one-tenth of the published 5.94 GB image. [Published Ubuntu CUDA tag](https://hub.docker.com/v2/repositories/chunshen1987/iebe-music/tags/ubuntu-cuda-devGPU)

## Runtime packaging choices

- Build on `nvidia/cuda:12.8.2-devel-ubuntu22.04`, then copy the application payload into a final `nvidia/cuda:12.8.2-base-ubuntu22.04` stage. The pinned MUSIC CMake links `CUDA::cudart`, and `readelf -d` on the local CUDA 13 build confirmed `libcudart` as its only direct CUDA library dependency. Confirm that the CUDA 12.8 container build has the expected linkage before publishing. The host GPU driver is exposed when launching with NVIDIA Container Toolkit or the cluster's Apptainer GPU integration. [MUSIC CUDA linkage](https://github.com/MUSIC-fluid/MUSIC/blob/c95a313866cad8e42178bfde368319e1da1c0fcf/src/CMakeLists.txt) · [Docker multi-stage builds](https://docs.docker.com/build/building/multi-stage/) · [NVIDIA GPU container example](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/sample-workload.html)
- The same approach could use OSG EL9 in both OSG stages to preserve the platform environment, with the version-matched `cuda-cudart-12-8` package in the final image. [RHEL 9 CUDA repository](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/x86_64/)
- Copy runtime scripts, installed executables, shared libraries, Python packages, and the tables and databases used by generated jobs. Preserve the SMASH shared library and Pythia XML data. The current installed iSS has a RUNPATH into `codes/iSS_code/build/_deps`, so pruning that directory requires first staging these dependencies at a stable location and making the loader and Pythia find them. Keep package caches and intermediate objects in the builder. [Compile script](../codes/compile_code_packages.sh) · [Worker generation](../generate_jobs.py)

## Measured image and runtime checks

Built `iebe-music:ubuntu-cuda-slim` with Docker 29.10.1 and BuildKit 0.35.1 for Linux/amd64 from `devGPU` at `53776d8acf04597f6103cf9f56001b4ce30ece72`. The build used CUDA 12.8.2 for architectures 7.0 and 8.0. The OCI manifest is `sha256:382e0f1c8c39b6376d02b0088c75ad09390928dfc3ddb58ee7ac02c64fe50c15`.

| Metric | Bytes | Decimal size |
| --- | ---: | ---: |
| Compressed OCI layers | 532,848,785 | **533 MB** |
| Uncompressed layer archives | 1,206,153,216 | 1.21 GB |
| Docker Engine image inspect | 1,771,234,679 | 1.77 GB |

The compressed size is 91% smaller than the published 5.94 GB Ubuntu CUDA image. The compressed and uncompressed figures are sums across the 12 Linux/amd64 layer blobs exported with `docker image save`. The Docker Engine figure is the local value from `docker image inspect`.

- The build used a read-only cache of the exact pinned Git objects after the container-side downloads stalled. CUDA 12.8's `ptxas` crashed while compiling the MUSIC library at the default stack limit. An isolated library build and the full build passed with an unlimited compiler stack and default optimization.
- Docker BuildKit checks passed after promotion to the standard `Dockerfile_ubuntu_cuda` filename, with the default builder image and with `CUDA_BASE_IMAGE` passed explicitly. The runtime stage and the default CUDA release match the measured image. Both publish matrices already select this filename for Ubuntu CUDA.
- The builder installed all three `arXiv:2507.11394` posterior chains from the Zenodo archive after checking the published MD5. Zenodo denied the download inside Docker during verification, so the rebuild used the identical archive downloaded on the host. The image contained all three chain files. [Zenodo dataset](https://zenodo.org/records/15920131)
- The first SMASH run showed that Pythia needs `tunes/Monash2013-ee.cmnd` through a path relative to `xmldoc`. The rebuilt image retains the `tunes`, `pdfdata`, and `xmldoc` directories. Both afterburners then ran successfully inside the final image.
- Three generated 200 GeV p+p jobs used seed `1234` and 20 oversamples of one hydro event per job. CPU MUSIC with UrQMD produced 1,773 particle records across the 20 samples, CPU MUSIC with SMASH produced 1,968, and single-precision CUDA MUSIC with UrQMD produced 1,790. Each job wrote four nonempty, finite required HDF5 analysis datasets. MUSIC confirmed it used the GTX 1650 for the CUDA run. This host passed the GPU devices and matching driver libraries to the container with read-only library mounts. The runs checked the workflow through analysis with HBT disabled. [Smoke-test settings](2026-11-28-iss-urqmd-workflow.md)
