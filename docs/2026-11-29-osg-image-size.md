# Slim OSG EL9 containers with Open MPI

> The CPU-only images were [removed](2026-11-27-cuda-container.md#removal-of-the-cpu-only-images) on 2026-12-01. The CPU build steps and measurements below are kept as a record.

The published `osg-CPU-devGPU` and `osg-cuda-devGPU` Linux/amd64 manifests share the 169.3 MB compressed `opensciencegrid/software-base:23-el9-release` layers. Both images retain their build dependencies and intermediate package outputs. The CUDA image also ships the full toolkit. Sizes in this report are decimal and refer to compressed OCI layers. [OSG CPU tag](https://hub.docker.com/v2/repositories/chunshen1987/iebe-music/tags/osg-CPU-devGPU) · [OSG CUDA tag](https://hub.docker.com/v2/repositories/chunshen1987/iebe-music/tags/osg-cuda-devGPU) · [OSG base image](https://hub.docker.com/v2/repositories/opensciencegrid/software-base/tags/23-el9-release)

| Published layers | CPU | CUDA |
| --- | ---: | ---: |
| OSG EL9 base | 169.3 MB | 169.3 MB |
| System package install | 257.5 MB | 257.5 MB |
| CUDA toolchain and libraries | | 3,831.3 MB |
| Python install | 192.8 MB | 192.8 MB |
| iEBE-MUSIC, data, and compiled packages | 585.6 MB | 626.6 MB |
| Total | **1,205.3 MB** | **5,077.5 MB** |

The CPU manifest is `sha256:3d67e048e5301d256e1c6fc345aef091bcd4cf257a95a041ab3141b954cf26d4`, the CUDA manifest is `sha256:20ca4fd8709776d3851d7ecfdde03c5735049a8483b677997955590f5f75151d`, and their inherited base is `sha256:33818595382f1647739bdf2bf677356dac822a6cffa8c84790125e71401dc972`. The build histories tie the large layers to the Dockerfiles' RPM install, pip install, and package compile commands. `Dockerfile_osg` (removed) · [OSG CUDA Dockerfile](../docker/Dockerfile_osg_cuda)

## Runtime packaging

- Both standard Dockerfiles use the OSG EL9 base in the builder and runtime stages. They copy the built application to `/opt/iEBE-MUSIC` and its Python environment to `/opt/iebe-python`. They keep the tables, databases, all three checksum-verified `arXiv:2507.11394` posterior chains, and the SMASH library and Pythia data at their embedded paths. [Shared build script](../docker/osg_build.sh) · [OSG base-image guide](https://osg-htc.org/technology/software/container-development-guide/)
- The runtimes install FFTW in double, single, and long-double precision. The EL9 IP-Glasma executable links all three, including its threaded and OpenMP libraries. The final stages check the libraries for the seven package executables and import NumPy, SciPy, and h5py. [Package build script](../codes/compile_code_packages.sh)
- The CUDA build reuses the CPU build stage. It installs `nvcc` and CUDA 12.8 development packages in a separate builder stage and recompiles only MUSIC. The runtime installs `cuda-cudart-12-8` and registers its library directory with the dynamic loader. CUDA MUSIC links `libcudart.so.12`, and GPU jobs use the host driver. [NVIDIA EL9 package repository](https://developer.download.nvidia.com/compute/cuda/repos/rhel9/x86_64/) · [Apptainer GPU support](https://apptainer.org/docs/user/main/gpu.html)
- Both runtimes install Open MPI and expose `mpirun` on `PATH`. The OSG and WSU Grid launchers also add `/usr/lib64/openmpi/bin` and expect the application under `/opt/iEBE-MUSIC`. [OSG submission generator](../Cluster_supports/OSG/generate_submission_script.py) · [WSU Grid launcher](../Cluster_supports/WSUgrid/run_singularity.sh)

## Runtime probes and size estimates

The runtime-only probes used the exact published OSG base and installed `curl`, `git-core`, `fftw-libs-double`, `fftw-libs-single`, `fftw-libs-long`, `gsl`, `hdf5`, `libgfortran`, `libgomp`, `libstdc++`, `python3`, `time`, `wget`, and `zlib`, with weak RPM dependencies disabled. The MPI probe added `openmpi`, and the corresponding CUDA probes installed `cuda-cudart-12-8` version `12.8.90-1` in a final layer. Exported probe manifests gave the runtime measurements. The CUDA runtime increment was 5.5–6.2 MB compressed, including the RPM transaction metadata.

The retained application estimate repacked each published application layer with gzip level 6 after excluding the CMake build trees and restoring the embedded SMASH and Pythia paths. The resulting sizes were 372.6 MB for CPU and 386.1 MB for CUDA. Repacking NumPy, SciPy, and h5py without package caches or CMake yielded 69.6 MB per variant. The table adds the measured pieces, so a fresh build can vary with dependency versions, compression, and virtual environment metadata.

| Runtime configuration | CPU runtime only | CPU assembled estimate | CUDA runtime only | CUDA assembled estimate |
| --- | ---: | ---: | ---: | ---: |
| Open MPI included | 380.1 MB | **822.3 MB** (32% smaller) | 386.3 MB | **842.0 MB** (83% smaller) |
| Single-process | 209.4 MB | **651.6 MB** (46% smaller) | 214.9 MB | **670.6 MB** (87% smaller) |

At this RPM repository snapshot, adding Open MPI increased the compressed runtime by about 171 MB. Its dependency transaction also installed GCC and GFortran. Both compilers were absent in the single-process probe. The seven published executables had no MPI library dependencies in the loader checks, including IP-Glasma, which the framework builds with `-DdisableMPI=ON`. This supports evaluating the single-process layout separately from site and launcher MPI requirements.

## Reproducing the builds

Run these commands from the repository root. The optional `source_cache` context accepts the public Git mirrors and Zenodo archive documented in the Docker README. Both the branch and release workflows already select these Dockerfiles for their OSG tags. [Docker build instructions](../docker/README.md) · [Branch images](../.github/workflows/docker-publish.yml) · [Release images](../.github/workflows/docker-publish-tags.yml)

```sh
docker buildx build --load --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_osg -t iebe-music:osg-cpu-slim docker
docker buildx build --load --build-arg IEBE_MUSIC_REF=devGPU \
    -f docker/Dockerfile_osg_cuda -t iebe-music:osg-cuda-slim docker
```

The local Linux/amd64 builds used Docker 29.10.1 and BuildKit 0.35.1. The read-only `source_cache` context supplied the cached `devGPU` revision `53776d8acf04597f6103cf9f56001b4ce30ece72`, the pinned third-party Git objects, and the checksum-verified Zenodo archive. The framework changes from that revision through `d2f1efa` are limited to Docker and documentation files. [Zenodo archive](https://zenodo.org/records/15920131)

## Measured images

Sizes come from the Linux/amd64 manifests and gzip layer blobs in `docker image save`. The comparison uses the published manifests above.

| Variant | Compressed layer bytes | Uncompressed layer bytes | Compressed reduction |
| --- | ---: | ---: | ---: |
| CPU | 826,982,097 (827 MB) | 1,991,764,992 | 31.4% |
| CUDA | 846,423,970 (846 MB) | 2,051,362,816 | 83.3% |

The CPU platform manifest is `sha256:ec782efec3bc160bb6a367a82ec3279b150164a8da98133ca1e64de89fb2cb42`. The CUDA platform manifest is `sha256:78f0bd4c09a943b37aaf9abd718f177246293a3d75851397dddf576d712f63d6`.

## Verification

- Verified the published layer digests while repacking the application and Python blobs. The published CPU and CUDA variants inherit identical base layer digests. The four runtime probes resolved the libraries for 3D-Glauber, IP-Glasma, KoMPoST, MUSIC, the photon interface, iSS, and the analysis toolkit. `readelf -d` identified `libcudart.so.12` as published CUDA MUSIC's sole direct CUDA library dependency.
- BuildKit's `--check` passed for both standard Dockerfiles with the default download configuration. The host framework suite passed 31 tests and 32 subtests with `python3 -m pytest -q`.
- Both images passed the runtime dependency and Python import checks. An unprivileged user found all three posterior chains and started two ranks in each image with Open MPI 4.1.1. `cmake` and `nvcc` were absent from `PATH`.
- Two CPU MUSIC jobs generated with `generate_jobs.py -c OSG` ran through their generated `submit_job.script` as an unprivileged user. Each simulated one 200 GeV p+p event with seed `1234`, two threads, and 20 iSS oversamples, with HBT disabled. UrQMD produced 1,773 particles and SMASH produced 1,968. Both wrote 20 binary samples and four nonempty, finite HDF5 analysis datasets. [Smoke-test settings](2026-11-28-iss-urqmd-workflow.md)
- The CUDA image ran the same UrQMD job with `gpu_backend=3` and `gpu_float=1`. The MUSIC log confirmed device hydrodynamics on an NVIDIA GeForce GTX 1650 with host driver 620.70.10. Docker passed through the GPU devices and mounted the matching driver libraries. The job produced 1,790 particles across 20 binary samples and four nonempty, finite HDF5 analysis datasets.

Apptainer SIF sizes and site-specific OSG, WSU Grid, and multi-node MPI launch paths still need verification. [OSPool Docker and Apptainer guidance](https://portal.osg-htc.org/documentation/htc_workloads/using_software/containers-docker/)
