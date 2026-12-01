# Slim Ubuntu CPU Docker image

> The CPU-only images were [removed](2026-11-27-cuda-container.md#removal-of-the-cpu-only-images) on 2026-12-01. This note records the former `Dockerfile_ubuntu` build.

`Dockerfile_ubuntu` builds iEBE-MUSIC on Ubuntu 22.04 and copies the installed payload to a separate Ubuntu 22.04 runtime stage. It retains the executables, Python environment, tables, databases, and posterior chains. It removes CMake build trees while preserving `libsmash` and Pythia's XML files, tunes, and PDF tables at their embedded paths. The final stage checks the native libraries, confirms that MUSIC has no CUDA linkage, and imports NumPy, SciPy, and h5py. Both publishing workflows use this Dockerfile for Ubuntu CPU tags. [Build instructions](../docker/README.md) · [CUDA runtime investigation](2026-11-29-cuda-image-size.md)

The comparison baseline is the published Ubuntu CPU Linux/amd64 image with manifest `sha256:cbf15a2aa988afc2898d630ec2af2f560ee0d9ce87d4146f0369763824721393`, whose compressed layers total 954,167,867 bytes. [Published Ubuntu CPU tag](https://hub.docker.com/v2/repositories/chunshen1987/iebe-music/tags/ubuntu-CPU-devGPU)

## Measured image

Built and tagged `iebe-music:ubuntu-cpu-slim` locally for Linux/amd64 with Docker 29.10.1 and BuildKit 0.35.1. The build used the cached `devGPU` revision `53776d8acf04597f6103cf9f56001b4ce30ece72`, also used for the slim CUDA check. The subsequent framework commit `5e61aad` changed only Docker and documentation files. The read-only `source_cache` context supplied the same pinned public Git objects and the Zenodo posterior-chain archive, which passed its published checksum. [Docker named contexts](https://docs.docker.com/build/concepts/context/#named-contexts) · [Zenodo archive](https://zenodo.org/records/15920131)

| Metric | Bytes | Decimal size |
| --- | ---: | ---: |
| Compressed OCI layers | 514,087,328 | **514 MB** |
| Uncompressed layer archives | 1,149,862,912 | 1.15 GB |
| Docker Engine image inspect | 1,693,388,100 | 1.69 GB |

The compressed layers are **46% smaller** than those of the published 954 MB CPU image. The compressed and uncompressed counts come from the six layer blobs exported by `docker image save`. The platform manifest is `sha256:25d41b68a8623f4c4b570bac4ba12351fe8d8195758a3529cb564fce29360bb8`.

## Validation

- Docker's build checks passed with the default download settings. The finished image passed the loader and Python import checks. The host framework suite passed 31 tests and 32 subtests with `python3 -m pytest -q`.
- Rebuilt from the standard `Dockerfile_ubuntu` filename using the verified cache. The Linux/amd64 manifest matched the measured slim image. Both branch and release matrices already select this filename for Ubuntu CPU.
- The runtime check found all three posterior chains and confirmed that MUSIC had no CUDA linkage. `gcc`, `gfortran`, `cmake`, and `nvcc` were absent from the runtime image.
- Two generated 200 GeV p+p jobs ran inside the final image with seed `1234`, CPU MUSIC, and 20 oversamples of one hydro event per job. UrQMD produced 1,773 particles across the 20 binary samples and SMASH produced 1,968. Each HDF5 archive contained all four required nonempty, finite analysis datasets. These jobs checked the handoff through analysis with HBT disabled. [Smoke-test settings](2026-11-28-iss-urqmd-workflow.md)
