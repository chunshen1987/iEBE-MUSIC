# MUSIC pin update to 3925d49 (MUSIC4GPU performance items)

## Scope

`codes/get_code_packages.sh` now pins MUSIC at `3925d49519b94ad78712492622073d62e8df299b` instead of `c95a313866cad8e42178bfde368319e1da1c0fcf`. The new commit is a fast-forward of two commits on top of the previous pin. [Upstream comparison](https://github.com/MUSIC-fluid/MUSIC/compare/c95a313866cad8e42178bfde368319e1da1c0fcf...3925d49519b94ad78712492622073d62e8df299b)

## Upstream changes

- `571a769` (MUSIC4GPU items 1–3): Cornelius no longer allocates memory per surface element and one instance is kept per OpenMP thread. The in-memory evolution store is filled in parallel, in the same cell order as before. On 3+1D device runs without vorticity, freeze-out checks copy only the energy density of the checked slice and the other fields at the corners of cubes that the surface crosses.
- `3925d49` (MUSIC4GPU item 7): the device string source kernel visits only the strings that can reach each transverse tile, keeping the order of the summed terms. Upstream reports the Metal string kernel going from 9.5 s to 5.8 s on a 400-string event.
- Both commits report byte-identical outputs to the previous revision on CPU, the device backend 1 path, and Metal, including BeastMode regrids during freeze-out. The CUDA path was only type-checked upstream. Upstream reports: `doc/music4gpu_comparison.md`, `doc/music4gpu_items_1_3.md`, `doc/music4gpu_items_6_7.md` in MUSIC.

## Framework impact (from code reading)

- No new or renamed input parameters, and no changes to the freeze-out surface, evolution output headers, or EOS download scripts. `HydroinfoMUSIC` gains `begin_frame` and `set_ideal_cell`; existing methods are unchanged. No change is needed in `config/parameters_dict_master.py`, `codes/compile_code_packages.sh`, or `codes/hydro_plus_UrQMD_driver.py`.
- Published parameter sets under `config/arXiv_*` should reproduce as before, given the byte-identical claim. This was not checked here.
- The photon-interface header mismatch noted in [MUSIC transverse grid update](2026-11-28-music-transverse-grid-update.md) is not affected.

## Checks performed

- Fetched the pinned commit with the same `git fetch --depth=1 <repo> <hash>` sequence as `get_pinned`, and confirmed the EOS download scripts that `get_code_packages.sh` calls are present.
- Not done: building MUSIC, running a fixed-seed event, or comparing outputs with the previous pin. The CUDA build and run on a GPU node remain unverified, both upstream and here.

## Remaining uncertainties

- The CUDA code path changed in `src/device/cuda_backend.cu` and has not been compiled or run. Build the CUDA container and run one fixed-seed 3+1D event against the `c95a313` build before relying on GPU results.
