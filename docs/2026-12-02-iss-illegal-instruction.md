# iSS "Illegal instruction" on OSG GPU nodes

## Scope

OSG job `13119664.0` ran on `slot1_9@UA-LR-ITS-EP.1b788dd40853`, which has an NVIDIA GeForce RTX 3060. The image was `iebe-music_ubuntu-cuda-devGPU_561e521_01Dec2026.sif`. MUSIC completed, and then iSS stopped with

```
./run_afterburner.sh: line 55: ... Illegal instruction (core dumped) ./iSS.e randomSeed=$RANDOMSEED
```

The job then wrote no `RESULTS.h5`. The same image runs iSS normally on OSG CPU nodes.

## Findings

- `Illegal instruction` (SIGILL) means the binary used a CPU instruction that the node's processor does not support. This happens when the code is tuned for the CPU of the build machine.
- iSS (`50c7335`, pinned in `codes/get_code_packages.sh`) builds SMASH 3.4.2 through `cmake/bootstrap_smash.cmake`. SMASH 3.4.2 (`d5713070`) sets `SMASH_ARCH_FLAG` to `native` by default and compiles with `-march=${SMASH_ARCH_FLAG}`. The bootstrap did not override it. The image therefore ships a `libsmash.so` tuned for the CPU of the image build machine, which may use AVX2 or AVX-512 instructions. iSS loads this library even when UrQMD is the selected afterburner. The CPU nodes that worked have CPUs with those instruction sets. The GPU node, a consumer-class machine, does not. This is inferred from the code and the symptom: the node's CPU flags and the image's `libsmash.so` were not inspected.
- None of the other pinned packages tunes for the build CPU. The `-march=knl` in ipglasma applies only to Intel compiler builds with `KNL` on. PYTHIA is configured with `-O3 -fPIC` only.

## Change

iSS commit `963a26e` ("Build SMASH without -march=native") passes `-DSMASH_ARCH_FLAG=` to SMASH's configure step in `cmake/bootstrap_smash.cmake`. This turns off SMASH's architecture tuning, so the compiler's generic default for the target (x86-64 or aarch64) applies. The report for that change is iSS `doc/smash_portable_build.md`. `codes/get_code_packages.sh` now pins iSS at `963a26e7df387b5b89c8f20f9709a06fc814e8d4`. The other changes in iSS between `50c7335` and `963a26e` are only this fix and its report. For the fix to reach OSG jobs, the image must be rebuilt after the iSS commit is pushed to GitHub.

Impact on results: SMASH loses its host-specific vectorization, so SMASH-based transport may run somewhat slower. The compiled code changes too, including floating-point contraction, so fixed-seed SMASH output may differ at round-off level from the previous image. UrQMD and JAM2 outputs are unchanged by this flag.

## Checks performed

- A minimal CMake project with SMASH's cache pattern showed the effect of `-DSMASH_ARCH_FLAG=`. It turns off the tuning in a fresh configure and replaces `native` in an existing build cache.
- Not yet done: rebuild the image and check that `objdump -d libsmash.so` contains no `zmm` (AVX-512) or `ymm` (AVX) instructions. Also not done: rerun the failing job on an OSG GPU node.

## Remaining uncertainties

- The GPU node's CPU model and flags are unknown. To confirm them, run `grep -m1 'model name' /proc/cpuinfo` and `grep -o 'avx[0-9a-z_]*' /proc/cpuinfo | sort -u` in a job on that node.
- Until a rebuilt image is available, adding `requirements = (has_avx2 == True)` (or `has_avx512f`) to the submit file can avoid such nodes. That only works if the instruction set of the build machine is known.
