# Ubuntu Docker builds and Zenodo HTTP 403

> The CPU-only images were [removed](2026-11-27-cuda-container.md#removal-of-the-cpu-only-images) on 2026-12-01. The pinned OSG CPU image remains the data source for the Ubuntu CUDA build.

Both Ubuntu variants in the Docker publish workflow completed native compilation and then failed when downloading the `arXiv:2507.11394` posterior-chain archive. The record download URL returned HTTP 403 and curl exited with code 22. The OSG CPU and CUDA jobs succeeded in the same run. A local Ubuntu 22.04 Docker probe reproduced 403 responses from both the record and API endpoints. Zenodo's response described a network restriction. [GitHub Actions run](https://github.com/chunshen1987/iEBE-MUSIC/actions/runs/46308409725) · [Ubuntu CPU job](https://github.com/chunshen1987/iEBE-MUSIC/actions/runs/46308409725/job/141488974960) · [Ubuntu CUDA job](https://github.com/chunshen1987/iEBE-MUSIC/actions/runs/46308409725/job/141488975175)

All four Dockerfiles use a shared installer. It prefers a supplied `source_cache` archive. Otherwise it tries the Zenodo API and the record download in that order. The installer checks the published MD5 before extraction. When both downloads fail, the Ubuntu builds read the three chains from the OSG CPU image published by the successful job. The build pins its Linux/amd64 manifest at `sha256:9ca34809d755eeecfa89f0169b40779ddc106eb008d246f37876e092b8496711` and verifies the SHA-256 of each file against hashes computed from the authentic Zenodo archive. The OSG image serves as a build-time data source. [Docker installer](../docker/install_posterior_chains.sh) · [Zenodo dataset](https://zenodo.org/records/15920131) · [OSG CPU job](https://github.com/chunshen1987/iEBE-MUSIC/actions/runs/46308409725/job/141488975180)

## Checks

- The host retrieved the archive through the Zenodo API. Its MD5 matched the published `b1f8efca2f73cb7a0b5233fe69dedc79`.
- A simulated HTTP 403 on the API verified the record URL fallback. A corrupted archive failed checksum validation before any chain files were installed.
- An Ubuntu Docker probe with networking disabled installed all three chains from the optional `source_cache` build context.
- Separate Docker probes ran the archive step from each Ubuntu Dockerfile. Both reproduced HTTP 403 at both Zenodo endpoints, verified the three SHA-256 hashes against the pinned image, and installed all three nonempty chain files.
- BuildKit `--check` passed for all four Dockerfiles.

The full GitHub Actions publish workflow remains to be verified with the updated Dockerfiles.
