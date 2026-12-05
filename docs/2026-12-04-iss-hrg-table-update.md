# iSS update to 2e8fa7e: regenerated HRG tables and JAM regulation

## Scope

`codes/get_code_packages.sh` now pins iSS at
[`2e8fa7e`](https://github.com/chunshen1987/iSS/commit/2e8fa7edad691392501b50dd950b809d39ed64f2),
up from `963a26e`. This note lists the upstream changes that reach
iEBE-MUSIC jobs and the framework change that follows from them.

## Upstream changes (`963a26e..2e8fa7e`, 9 commits)

- **HRG EoS tables regenerated.** `regulateEOS` uses the `HRGEOS_PST`,
  `HRGNEOS_B` and `HRGNEOS_BQS` tables for UrQMD, SMASH and s95pv1. The
  HadronResonanceGas inverter now writes them directly. Above
  e ≈ 1.46 GeV/fm³, the old tables were stuck at T = 0.19 GeV. The SMASH
  tables now use the SMASH 3.4.2 list that iSS samples. The NEoS-BQS δf
  coefficient files were regenerated the same way. Below 1.4 GeV/fm³ they
  agree with the old UrQMD files to 5 × 10⁻⁵ and with the old SMASH files to
  about 4 × 10⁻³.
- **JAM HRG tables and δf coefficients.** `HRG*-JAM.dat` and
  `deltaf_tables/jam/` were added. iSS no longer forces `regulateEOS = 0` for
  JAM; it treats JAM like the other afterburners. MUSIC EOS 9 and 91 turn
  the regulation on. For EOS 12 and 14, the supplied setting is honored with
  the JAM table.
- **Quantum statistics.** Particle yields sum 20 terms of the Bose/Fermi
  series for every species. Before, iSS used 10 terms below 0.7 GeV and
  Boltzmann statistics above. The old rule overstated baryon yields at large
  μB and low T by up to 14 % in nB. This applies to all afterburners.
- **MUSIC EOS 20 (4D NEoS).** It now reads per-afterburner HRG4D tables of
  format version 3, with cubic interpolation. These tables are not in git;
  `iSS_tables/download_HRG4D_tables.sh` fetches them from Zenodo
  (~170 MB). The old `download_HRG4D.sh`, `download_NEoS4D_deltafCoeffs.sh`
  and the unused `NEOS3D_StrangNeutral-urqmd_v3.3+.bin` were removed.
- No change to the CMake options, the parameter file, the surface reader
  inputs, or the particle output formats.

## Framework changes

- Pin update in `codes/get_code_packages.sh`.
- `configure_afterburner()` in `config/parameters_dict_master.py` no
  longer sets `regulateEOS = 0` for JAM. That was a workaround for the
  missing JAM tables. JAM jobs now carry the master default
  `regulateEOS = 1` or the user's value, and iSS applies the same rules as
  for UrQMD and SMASH. The JAM job-generation test and the Sphinx usage
  page were updated.
- `codes/compile_code_packages.sh` runs
  `iSS_code/iSS_tables/download_HRG4D_tables.sh` right after the iSS build.
  The script downloads 161 MB from Zenodo, checks the MD5 sum, and installs
  12 tables (181 MB) under `iSS_tables/`. These are the 4D EoS for
  UrQMD, SMASH, JAM and s95pv1, plus the CE and 22-moment δf coefficients
  for each. Only MUSIC `EOS_to_use = 20` runs with `regulateEOS = 1` read
  them, and no config under `config/` uses EOS 20. A failed download
  therefore prints a warning and the build continues, as for
  `get_LHAPDF.sh`. The Ubuntu builds have hit Zenodo HTTP 403 responses
  before. The Docker images keep `iSS_tables/`, so they grow by roughly the
  download size.
- `codes/get_code_packages.sh` also runs MUSIC's
  `EOS/download_Neos4D.sh`. This is MUSIC's own 4D NEoS table for
  `EOS_to_use = 20`, with the default UrQMD hadron gas, which matches the
  default afterburner. It downloads six 70 MB float tables from Bitbucket
  into `MUSIC_code/EOS/neos4D/` (483 MB, about 60 s in a test download):
  T, P, μB, μQ, μS, and the sound speed `cs`. MUSIC reads all but `cs`.
  Like the other MUSIC EoS downloads in that script, a failure stops it.
  Each file compresses to about 11 to 24 MB with gzip, so the Docker images
  will grow by roughly 100 to 150 MB. Event folders link `MUSIC_code/EOS`,
  so the tables are not copied per job.

## Effect on results

- All runs with `regulateEOS = 1` (the master default) look up T and μ in
  the regenerated tables. The change is largest for cells above
  e ≈ 1.46 GeV/fm³ and for SMASH. Runs with δf from the NEoS-BQS coefficient
  files change at the 10⁻⁵ (UrQMD) to 10⁻³ (SMASH) level below
  1.4 GeV/fm³.
- Heavy-species yields change at finite μB through the quantum-statistics
  series. Expect the largest effect at low collision energies.
- JAM runs now regulate T and μ. Results differ from JAM runs made with the
  previous framework revision.

## Checks

- `python3 -m pytest tests/`: 76 passed, 78 subtests. The JAM test now
  expects `regulateEOS = 1` in the worker parameter files.
- iSS `2e8fa7e` built on macOS (Apple clang) with the transports off
  (`-DISS_ENABLE_URQMD=OFF -DISS_ENABLE_SMASH=OFF -DISS_ENABLE_JAM=OFF
  -DISS_ENABLE_MICROCANONICAL=OFF`). These upstream tests passed:
  `TestMusicTextSurface.py`, including the JAM-table cases for EOS 9 and 14,
  `TestMusicBinarySurface.py`, `TestFSSWBulkYields.py`,
  `Test22MomentChargeConjugation.py` and
  `TestBaryonDiffusionChargeConjugation.py`. After the tables were
  installed with `download_HRG4D_tables.sh` (18 s, checksum OK),
  `TestMusicTextSurface.py` ran its EOS 20 regulation case with
  `HRG4D-JAM.bin`, which it had skipped without the tables, and
  `Test4DEOSTables.py` passed.
- The compile-script stub test checks that the download runs right after
  the iSS install, and that a failed download only warns.

## Not verified

- The full iSS build with UrQMD, SMASH, JAM and the microcanonical sampler,
  as `compile_code_packages.sh` runs it, and the Docker images.
- A generated event with in-memory JAM and `regulateEOS = 1`.
- Ensemble comparisons of observables against the previous iSS pin.
