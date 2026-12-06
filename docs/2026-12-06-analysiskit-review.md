# analysisKit Python review

## Scope

All 41 Python scripts under `analysisKit/` (about 14,900 lines), at
repository commit `fc53231`. The same day, the producer bugs and the formula
bugs A.1–A.5 were fixed and validated; see
[Fixes applied](#fixes-applied-2026-12-06). The scripts are standalone. No generated job
calls them; `expDataDistill/genExpData_LHC.py` reads only the experimental
tables in the `ALICE_*` folders.

How the review was done:

- `pyflakes` and `py_compile` on every file.
- A cross-check of every key the analysis scripts read against the keys the
  database producer `fetch_Qnch_from_hdf5.py` writes.
- A line-by-line read of the producer, the top-level analysis scripts,
  `average_event_spvn_h5_minimumbias_LHC.py`, and the key parts of the spin
  script.
- Diffs of the near-copies against their originals: the `ALICE_*/` copies,
  RHIC vs LHC, and `analyze_dNdy_meanpT.py` vs `analyze_vnch_inte.py`.
- Small synthetic fixtures to confirm the crashes.

The flow-analysis formulas were checked algebraically against the standard
Q-cumulant expressions (Bilandzic et al.). Nothing was run on simulated
events, and no numerical result was compared with experimental data.

Labels used below:
- **Demonstrated**: reproduced with a fixture or interpreter.
- **Code reading**: found by inspection only.

## Findings

### A. Wrong results without an error

1. **`fetch_Qnch_from_hdf5.py:607` stores the trigger vector as the
   associate vector** (code reading). The associate result goes into
   `vn_vector` (lower case), but line 612 appends `Vn_vector`, which still
   holds the trigger window (-0.8 < eta < -0.6). So
   `rn_ch_vnpT_asso` equals `rn_ch_vnpT_trig`. `analyze_pTFlowDecorrelation.py`
   then computes r_n(pT^a, pT^b) inside one eta window with no gap, instead
   of between -0.8..-0.6 and 0.6..0.8. Every existing `QnVectors*.pickle` has
   the same problem, so the database must be regenerated after the fix.
2. **`analyze_pTFlowDecorrelation.py:52`, `:63`: highest pT bin dropped, and a
   biased denominator** (code reading).
   - `range(npTbins - 1)` loops over bins, not edges, so the 2.5–3 GeV
     trigger bin never appears in the output.
   - The denominator uses `<|Q_n|^2>` within one window. That includes
     self-correlations and has no gap. The usual definition uses
     `<Q_n^trig(p_T) Q_n^asso*(p_T)>` at equal pT.
3. **`ALICE_pPb5TeV_ch_vneta/analyze_vneta_3sub.py:95-110`: the 3×2PC
   numerator averages the wrong quantity** (code reading). The docstring
   defines v_n² = <Q(eta) Q_a*><Q(eta) Q_b*>/<Q_a Q_b*>. The code instead
   averages the product within each event, `<(Q(eta) Q_a*)(Q(eta) Q_b*)>`.
   This yields roughly sqrt(<v⁴>/<v²>), which lies above v_n{2} when flow
   fluctuates. The same Q(eta) also appears twice, unconjugated.
4. **`analyze_vnpTCorr.py:67-72`: wrong four-particle term in var(v_n²)**
   (code reading). The leading term is `Re(Q_a Q_b*)**2`. The 2-subevent
   estimator of <|V_n|⁴> needs `Re[(Q_a Q_b*)**2]`, which is the form used
   in `analyze_vnch_inte.py:752`. The difference, `Im(Q_a Q_b*)**2`,
   inflates var(v_n²) and so lowers rho_n.
5. **`ALICE_run2_dNdy_and_pTSpectra/analyze_pTSpectra.py:29`: wrong
   spectrum errors** (code reading). The code uses
   `err = sqrt(mean)/sqrt(nev)`, which treats an invariant yield density as
   a Poisson count. The error should be `std/sqrt(nev)`.
6. **`average_event_spvn_h5_minimumbias_{LHC,RHIC}.py`: the "with rapidity
   gap" vn{2} of identified particles is a charged-hadron quantity** (code
   reading). The gapped vn{2} always comes from the charged-hadron
   reference files: 2.8 < |eta| < 5.1 for LHC, 0.5 < |eta| < 1 or 2.5 for
   RHIC. It is still written into every particle's
   `*_integrated_observables_with_rapidity_gap.dat`. The pion, kaon, and
   proton files therefore show forward charged-hadron vn{2}.
7. **`average_event_spvn_h5_minimumbias_*.py` `calculate_vn_eta`: biased
   reference normalization** (code reading). The denominator
   `<|Q_ref|^2>` keeps the self-correlation term N_ref. For the
   mid-rapidity references (-0.5..0.5 and -1..1), the particles of interest
   also overlap the reference window. Both effects bias vn(eta). The bias is
   small when the oversampled multiplicity is large, but it is larger in
   peripheral bins.
8. **Output files are appended, not replaced** (code reading). Most
   `analyze_*.py` scripts open their outputs with `'a'` whenever the file
   already exists. Running a script twice in the same folder duplicates the
   centrality rows. Mixing configurations in one folder mixes their results.
9. **Smaller numerical issues** (code reading):
   - *Retracted:* the first version of this note said dN/deta/dpT in
     `calcualte_inte_VnpT_pTeta` is about 1 % low, because it divides by the
     window width after the ±0.001 edge offsets. That is wrong. The offsets
     give each edge bin a weight of 0.51, not 0.5, so the summed weights of
     a 0.2-wide window are 2.02 bins, and the width 0.202 matches them. A
     fixture with unit density gives exactly 1/(0.1 × 0.1) = 100.
   - `fetch_Qnch_from_hdf5.py:385`, `calcualte_inte_Vneta_pTeta`
     (`weightType == 1`): the pT-weighted Vn is divided by N instead of
     sum(pT·N). Its only use, the STAR reference in
     `analyze_vnRapidityDistribution.py`, cancels the factor to first order.
   - `analyze_vnch_inte.py:870` and `:901` (and their copies): the slice
     `[:, 2:-1]` includes the ET column. The vn{2} files therefore get an
     extra tenth "harmonic" that is really ET, while the header says n = 1–9.
   - `calcualte_vn_2_with_gap` sets `dN2 = dN1` in six files
     (`analyze_vnch_inte.py:900` and copies, and the three `average_event_*`
     scripts). The result is unchanged only because each event's term is a
     ratio.
   - `average_event_spvn_*` `calculate_vn4_diff`: the differential 4-particle
     weight is `m_p (M-1)(M-2)(M-3)`. Without overlap it should be
     `m_p M (M-1)(M-2)`, an error of about 3/M. Raising d_n{4} to the fourth
     power also loses its sign.
   - `average_event_spvn_*` `calculate_rn_eta` drops the last eta point when
     writing.
   - In several jackknife loops, events that fail the `C_n{4} < 0` test add
     0, not NaN, to r2, F2, and the other ratios. This pulls their means
     toward 0.
   - Some output headers do not match their columns: the en{4} error is
     labeled en{2}_err in `analyze_eccn.py`, error columns are missing in
     `analyze_pTfluct.py`, and the first column of the dilepton v2(M) file is
     labeled pT.

### B. Crashes (scripts that cannot run)

1. **The producer fails if the first event is skipped** (demonstrated). The
   global `etaArr` and `pTArr` are set only when `ievent == 0`
   (`fetch_Qnch_from_hdf5.py:530`). If that event has bad vn data, it is
   skipped at line 498, and every later event raises `KeyError: 'etaArr'`.
   Reproduced with a two-event HDF5 file.
2. **`average_event_spvn_h5_minimumbias_RHIC.py:124`** (demonstrated). The
   annotation `-> Bool` names an object that does not exist in numpy. Python
   ≤ 3.13 evaluates it when the function is defined, so the script stops
   with `NameError`. This happens after the arguments are parsed and the
   output folder is created; without arguments, the usage message comes
   first. Python 3.14 defers annotations, so the script runs there. Checked
   with Python 3.9.6 and 3.14.4.
3. **`analyze_NchpTCorr.py` and `analyze_eccn.py` do not skip the
   `'global'` entry** (demonstrated). Both raise `KeyError: 'Nch'` on any
   database the current producer writes.
4. **`analyze_thermal_dileptons.py:162` reads `etaArr` from an event**
   (demonstrated). The producer stores it only under `data['global']`, so
   the script raises `KeyError: 'etaArr'`.
5. **Scripts that read keys the producer never writes** (code reading of the
   key cross-check). These fail with `KeyError` whatever the producer flags:

   | Script | Missing keys |
   | --- | --- |
   | `analyze_eccn.py` | `ALICE_eta_-0p8_-0p4_pT_0p2_3`, `ALICE_eta_0p4_0p8_pT_0p2_3` |
   | `analyze_vnch_inte.py` (top level) | the same two keys |
   | `analyze_vnpTCorr.py` | `ALICE_eta_-0p4_0p4`, `ALICE_eta_±0p4…0p8` (no pT suffix) |
   | `analyze_nonlinear_coef_v2.py` … `v9.py` | `ALICE_eta_-0p4_0p4`, `ALICE_eta_±0p4…3p2`, `STAR_eta_…` (no pT suffix) |
   | `analyze_vnpT_3sub.py` | `allParticles_Vneta`, `chVnpT_eta_-0p5_0p5`, `STAR_eta_±…1p5_pT_0p2_2` |

   Some keys exist only with certain producer settings:
   - `expFlag = "STAR"`: `chVneta_pT_0p15_2`, `chVneta_pTw_pT_0p15_2`, and the
     `STAR_*` keys, used by `analyze_pTfluct.py`,
     `analyze_vnRapidityDistribution.py`, and the photon and dilepton
     scripts.
   - `initialFlag = True`: `ecc_n`.
   - `photonFlag = True`: `photon_*`, `dilepton_*`, and `Ncoll`.
6. **`combine_pickle_files.py`** (code reading). When the key sets overlap, it
   renames every key of the second file, including `'global'`, which
   becomes `'global_a'`. Scripts that filter with `event_name != 'global'`
   then treat `'global_a'` as an event and raise `KeyError`; scripts that
   filter with `'global' not in event_name` are unaffected. The suffix is
   `letters[i]`, so merging more than 26 files raises `IndexError`.

### C. Robustness and reproducibility

- `average_event_spin_h5_minimumbias.py:535` picks the Ψ_n branch with an
  unseeded `random.randrange`, so the S^μ(φ) outputs differ from run to run.
- These scripts hard-code a grid instead of reading it from the database:
  - `analyze_vnRapidityDistribution.py`, `analyze_thermal_photons.py`:
    `etaArr = linspace(-7, 7, nEta)`.
  - `average_event_spvn_*`: a 0.1 GeV pT bin width in `calcualte_inte_vn`.
  - `analyze_HBTcorrelation*.py`: a 31-point q grid.

  They match the current toolkit defaults (`rapidity_dis_min/max` = ±7 and
  `npT` 41 from 0.05 to 4.05 GeV), but they break silently if those change.
- The producer builds `etaArr` and `pTArr` from rounded end points of two
  other files. It then uses them as the grid of
  `particle_*_pTeta_distribution.dat`. Reading the grid from that file
  itself would remove the cross-file assumption.
- The LHC, RHIC, and spin averaging scripts call `input()` when the output
  folder exists, so they block or fail in batch jobs.
- A missing dataset in an event (`eventGroup.get` returns `None`) shows up
  as an indexing error, not as a message naming the file.
- `analyze_HBTcorrelation.py` fits `lambda·exp(-R²q²)` with no `1 +`
  offset. This is right only if the toolkit's num/denorm ratio is C − 1;
  that was not checked against the toolkit. The cross terms are written as
  `R_os²` and `R_ol²`, so they cannot be negative. A failed `curve_fit`
  stops the whole analysis.
- Unused code: `computeJKMeanandErr` is defined but unused in several
  files, and `analyze_eccn.py` loads two unused Q-vector arrays (which are
  also missing keys).

### Checked and found correct (code reading)

- Q-cumulant expressions:
  - 2-, 4-, and 6-particle cumulants: `calculate_vn4_vn6`.
  - 2-subevent 4-particle cumulant: `calculate_vn4_2sub`.
  - 2-subevent symmetric cumulants SC(3,2) and SC(4,2), and the
    χ_211 three-particle correlator, including their self-correlation
    terms.
  - c_n{6}, v_n{6}, and γ₁, in `analyze_vnch_inte.py` and its copies.
- The jackknife error formula `sqrt((n-1)/n · Σ(x_i - x̄)²)`.
- vn{SP}(pT) in `analyze_vnpT.py` and `calculate_vn_diff_SP`: the POI and
  reference windows sit on opposite sides, and the pair weights are right.
- The CMS-style r_n(eta) in `analyze_longitudinalFlowDecorrelation.py`,
  which assumes a symmetric eta grid.
- Yield-weighted merging of the photon channels in the producer. The photon
  and dilepton dataset names match the current MUSIC output, as checked in
  [2026-12-04-music-in-memory-photon-emission.md](2026-12-04-music-in-memory-photon-emission.md).

## Checks performed

- `pyflakes` 3.x (scratch venv, Python 3.9) on all files. Apart from
  `Bool`, every name flagged as possibly undefined exists in numpy 2.4.4.
  `py_compile` reported only invalid-escape warnings, in the docstrings at
  `average_event_spvn_*:1169/1187` and `analyze_vnpTCorr.py:35`.
- A synthetic pickle shaped like the producer output: `analyze_NchpTCorr.py`
  and `analyze_eccn.py` raise `KeyError: 'Nch'`, and
  `analyze_thermal_dileptons.py` raises `KeyError: 'etaArr'`.
- A two-event HDF5 fixture whose first event has 1D vn data:
  `fetch_Qnch_from_hdf5.py` raises `KeyError: 'etaArr'`.
- `-> Bool` with `from numpy import *`: `NameError` on Python 3.9.6, runs on
  Python 3.14.4.

Fixtures were kept in the session scratch folder, not in the repository.

## Not checked and open questions

- Nothing was run on real event databases, so the size of the biases in A.2,
  A.3, A.4, A.6, and A.7 is not quantified.
- *Updated:* the toolkit source pinned at `fc4a1c6` has since been checked
  for the `*_dNdeta_*` layout (last column = particle count), the
  `*_pTeta_distribution` layout and header, and the HBT files (num/denorm =
  C − 1, columns, and q grid); see the sections below. The other
  `*_vndata_*` layouts are still inferred from how the scripts index them.
- *Updated:* the nonlinear-response scripts, `analyze_vnpT_3sub.py`, and
  both HBT scripts now run on fixtures; see the sections below.
- In the p–Pb scripts, the centrality detector sign (V0A at -5.1..-2.8)
  depends on which beam the model treats as the projectile. This was not
  checked against the event generator.

## Fixes applied (2026-12-06)

| Finding | Change |
| --- | --- |
| A.1 | `fetch_Qnch_from_hdf5.py`: the associate window result is now stored in `Vn_vector`, so `rn_ch_vnpT_asso` holds 0.6 < eta < 0.8. |
| B.1 | `fetch_Qnch_from_hdf5.py`: `etaArr` and `pTArr` are set from the first good event (`"etaArr" not in outdata["global"]`), not from `ievent == 0`. |
| A.2 | `analyze_pTFlowDecorrelation.py`: all pT bins are used. r_n = V_nΔ(a,b)/sqrt(V_nΔ(a,a) V_nΔ(b,b)), where V_nΔ(a,b) = Re<Q^trig(a) Q^asso*(b)>/<N^trig(a) N^asso(b)> between the gapped windows. Each correlator is averaged over events before the ratio. |
| A.3 | `ALICE_pPb5TeV_ch_vneta/analyze_vneta_3sub.py`: v_n² = <<2>>_{eta,A} <<2>>_{eta,B}/<<2>>_{A,B}, with each correlator pair-weighted and averaged over events. The reference windows are the same as before. |
| A.4 | `analyze_vnpTCorr.py`: the leading four-particle term is now `Re[(Q_a Q_b*)²]` for n = 2, 3, 4. |
| A.5 | `analyze_pTSpectra.py`: error = std/sqrt(nev). |
| A.9 (`dN2 = dN1`) | `dN2 = dN2.reshape(...)` in the six copies of `calcualte_vn_2_with_gap`. The result is unchanged. |

**Effect on results.** A.1 changes the stored associate vectors, so
`QnVectors*.pickle` files written before this fix still have the wrong data
for r_n(pT) and must be regenerated. A.2, A.3, and A.4 change the values of
r_n(pT^a, pT^b), the p–Pb v_n(eta), and rho_n. A.5 changes only the
spectrum error bars. Other observables are unchanged.

**Validation** (synthetic fixtures in the session scratch folder):

- **Producer.** The HDF5 fixture has a bad first event and two good events,
  with v2 = 0.10 for eta > 0 and 0.05 for eta < 0. The bad event is skipped,
  and the grids come from the next event (eta -7…7, pT 0.1…4.0).
  `rn_ch_vnpT_trig` gives v2 = 0.05 and `rn_ch_vnpT_asso` gives 0.10 in all
  six pT bins. dN/deta/dpT for unit density is exactly 100.
- **r_n(pT^a, pT^b).** 4000 events, with a Gaussian flow-angle jitter
  σ = 0.15 for each pT bin. The expected r_2 is exp(-4σ²) = 0.9139 off the
  diagonal and 1 on it. The output has all 21 pairs, including the
  2.5–3 GeV bin. The diagonal is 1.00000. The off-diagonal mean is 0.9118,
  with a largest deviation of 0.0083 and a mean jackknife error of 0.0042.
  That is within 2σ, which is the expected spread for 15 values.
- **3×2PC v_n(eta).** 2000 events with factorized flow c(eta)·ε and
  Rayleigh-distributed ε. The expected value is c(eta)·sqrt(<ε²>). At eta =
  0 and ±1, ±4, the output agrees to 1 × 10⁻⁶; the residual comes from
  interpolating the reference windows. The old estimator gives
  c·sqrt(<ε⁴>/<ε²>), which is 36 % higher.
- **Four-particle term (A.4).** 50 events with 7 + 6 particles, compared
  with a brute-force average of cos n(φ1 + φ2 − φ3 − φ4) over all distinct
  quadruples (1, 2 in A; 3, 4 in B). The fixed expression agrees to 10
  digits (0.0101013635). The old expression gives 0.0447.
- **Spectrum errors.** The relative error at pT = 0.1 GeV equals
  std/sqrt(n) (0.0394). The old value was 0.0344.
- **vn{2} gap function.** `ALICE_run2_ch_vn/analyze_vnch_inte.py` returns
  the input v2{2} = 0.0700 for the gapped subevents.
- `py_compile`, `pyflakes` (no new warnings), and YAPF (no diff) pass on
  all edited files.

### Crash fixes (2026-12-06)

| Finding | Change |
| --- | --- |
| B.2 | `average_event_spvn_h5_minimumbias_RHIC.py`: `-> Bool` → `-> bool`. |
| B.3 | `analyze_NchpTCorr.py`, `analyze_eccn.py`: build `dNdyDict` without `'global'` and select events from it, as the other scripts do. |
| B.4 | `analyze_thermal_dileptons.py`: `etaArr` is read from `data['global']`. |
| B.5 (part) | `fetch_Qnch_from_hdf5.py`: added the ALICE subevent windows `ALICE_eta_-0p8_-0p4_pT_0p2_3` and `ALICE_eta_0p4_0p8_pT_0p2_3`, next to the existing `ALICE_eta_-0p4_0p4_pT_0p2_3`. They are read by `analyze_vnch_inte.py` and `analyze_eccn.py`. `analyze_vnpTCorr.py` now reads the `_pT_0p2_3` keys of its three windows; 0.2 < pT < 3 GeV is the ALICE cut for rho(v_n², [pT]). |
| B.6 | `combine_pickle_files.py`: keeps one `'global'` entry, taken from the first file that has one, and warns if a later file's grids differ. Only event keys are checked for overlap and renamed. The suffix falls back to the file index after 26 files, and a rename that would overwrite an existing event stops with an error. |

New producer outputs: the two added windows add two keys per event.
Existing keys and values are unchanged.

Crash-fix validation:

- **Producer.** A 60-event HDF5 fixture with random event planes and
  Rayleigh-fluctuating v2 and v3 runs through the producer.
- **Analysis scripts.** On that database, with the keys of other producer
  flags added (`ecc_n`, `Ncoll`, `dilepton_MInv`, `chVneta_pT_0p15_2`),
  `analyze_vnch_inte.py`, `analyze_eccn.py`, `analyze_NchpTCorr.py`,
  `analyze_vnpTCorr.py`, and `analyze_thermal_dileptons.py` all exit with
  status 0 and no traceback.
- **Gapped vn{2}.** The 0–5 % v2{2} with a gap from the new windows is
  0.098742. The expected sqrt(<v2²>) of the selected events is 0.09874.
- **Degenerate toy outputs.** `analyze_vnpTCorr.py` gives rho_2 = NaN,
  because <pT> is the same in every toy event, and
  `analyze_NchpTCorr.py` gives empty bins, because each bin needs at least
  two events. Both follow from the toy data, not from the code.
- **Merging.** Merging three databases (two overlapping, one with a shifted
  `etaArr`) gives 111 entries = 1 `global` + 30 + 40 + 40 events and prints
  the grid warning. `analyze_NchpTCorr.py` and
  `analyze_rapiditydistributions.py` run on the merged file.
- **RHIC script.** With arguments, the previous version raises
  `NameError: Bool` on Python 3.9.6, and the fixed version gets past the
  definition. The fixture lacks the RHIC-specific files, so no event passes
  `check_an_event_is_good`. The script then fails inside numpy instead of
  reporting that no event is usable; this behavior is unchanged.

### Stale-key scripts (2026-12-06)

Changes:

- **Nonlinear-response windows.** `analyze_nonlinear_coef_v2.py` …
  `v9.py` now use the ALICE windows 0.4 < |eta| < 0.8 with
  0.2 < pT < 3 GeV (`ALICE_eta_-0p8_-0p4_pT_0p2_3`,
  `ALICE_eta_0p4_0p8_pT_0p2_3`) and `ALICE_eta_-0p4_0p4_pT_0p2_3`. The
  earlier 0.4 < |eta| < 3.2 windows were a device to gain statistics in
  boost-invariant simulations, per the author. Results from the new windows
  have lower statistics. They are not comparable with earlier 3.2-window
  results.
- **STAR fields in the producer.** With `expFlag = "STAR"`,
  `fetch_Qnch_from_hdf5.py` now also writes the fields that
  `analyze_vnpT_3sub.py` needs for the STAR vn(pT) analysis:
  - `STAR_eta_-1p5_-0p5_pT_0p2_2` and `STAR_eta_0p5_1p5_pT_0p2_2`: TPC
    subevents, in the STAR kinematic-cut table.
  - `chVnpT_eta_-0p5_0p5`: charged-hadron vn(pT) in |eta| < 0.5, built like
    `chVnpT_eta_±0p6_0p8`.
  - `allParticles_Vneta`: vn(eta) of charged hadrons
    (`particle_9999_pTeta_distribution`), with no pT cut (0–4 GeV). It is
    the EPD reference for −5.1 < eta < −2.13. Charged hadrons were chosen
    because the STAR EPD detects charged particles; the field name is kept
    for `analyze_vnpT_3sub.py`.
  - `chVneta_pT_0p2_2`: already written in STAR mode.

  ALICE-mode output is unchanged by these additions.
- **3-subevent resolution.** `analyze_vnpT_3sub.py` now uses the real parts
  of the resolution terms, <cos n(Ψ_a − Ψ_b)>, before the square root.
  Before, they stayed complex and only the real part of the final result was
  kept, with a `ComplexWarning`.

Checks:

- **STAR producer.** A scratch copy of the producer with `expFlag = "STAR"`
  was run on a 200-event HDF5 fixture with factorized flow
  vn(pT) = 0.03·pT·ε·e^{inΨ} and Rayleigh-distributed ε. All five fields
  are written, with shapes (7, 40), (13, 141), (13, 141), (13,), and (13,).
- **STAR vn(pT) in 0–10 %.**
  - Event-plane method (`method = 1`): equals c(pT)·<ε> to 6 digits.
  - Scalar-product method with the EPD and TPC 3-subevent resolution:
    equals c(pT)·sqrt(<ε²>) within 2·10⁻⁴ relative. That is the size of the
    jackknife bias from averaging sqrt over 20 leave-one-out samples.
  - No warnings after the real-part change.
  - With the flow in `particle_99999` set to zero in the fixture, the
    result is unchanged (v2 = 0.038833 at pT = 1 GeV). This confirms that
    `allParticles_Vneta` comes from the charged hadrons.
- **Nonlinear response.** A 6000-event database in the producer's vector
  format has V4 = 0.8·V2² + L4, V5 = 1.5·V2·V3 + L5, and quadratic couplings
  up to V9. `analyze_nonlinear_coef_v2.py` … `v9.py` all run.
  - In 0–5 %, χ₄₂₂ = 0.785 ± 0.057 and χ₅₂₃ = 1.39 ± 0.15.
  - The linear rms values are 0.0097 and 0.0077, against inputs of 0.010 and
    0.008.
  - χ₄₁₃ = 0.4 ± 1.6, against a true value of 0.
  - An earlier fixture with V4…V9 = 0 gives `LinAlgError: Singular matrix`
    in v4–v9. That comes from the fixture, not the code.
- All 24 edited scripts pass YAPF with no diff and `pyflakes` with no new
  warnings.

### Output files on reruns (A.8, 2026-12-06)

The 26 `analyze_*.py` scripts (top level and `ALICE_*/`) now track the
files they write in a module-level `written_files` set. The first write of
a file in a run opens it with `'w'` and writes the header. Later
centrality bins of the same run append to it. This replaces the
`path.isfile` test (74 sites), which also appended to files left by an
earlier run. The `Ncoll.dat` writers in the photon and dilepton scripts
used `icen == 0` and now use the same rule; before, they lost the header
when the first bin was empty. The `os.path` imports this left unused were
removed. The `average_event_*` scripts were already safe and are
unchanged: the spin script writes into a fresh folder, and the LHC and
RHIC scripts write each centrality folder with `'w'` and skip existing
folders.

Check:

- Five scripts were each run twice in the same folder:
  `analyze_vnch_inte.py`, `analyze_thermal_dileptons.py`,
  `analyze_rapiditydistributions.py`, and `analyze_eccn.py` on the 60-event
  database, and `analyze_nonlinear_coef_v4.py` on the 6000-event database.
- Every output file is byte-identical after the second run, with one header
  and one row per centrality bin (11 rows in `vn2_sub.dat`, `Ncoll.dat`,
  and `nonLinearV4_2sub_diag.dat`).
- The previous `analyze_vnch_inte.py` gives 22 rows in `vn2_sub.dat` after
  two runs.
- All edited files pass YAPF with no diff and `pyflakes` with no new
  warnings.

### Identified-particle gapped vn and min/max crash (A.6, 2026-12-06)

The author notes that `average_event_spvn_h5_minimumbias_{LHC,RHIC}.py`
are outdated scripts. A.6 was fixed anyway.

Changes:

- **Gapped vn.** The new `calcualte_vn_SP_with_gap` computes the
  pT-integrated scalar-product vn of the particles of interest (POI) at
  mid-rapidity, with the two charged-hadron reference windows A and B:

      v_n{SP} = (Re<Q^POI Q^A*> + Re<Q^POI Q^B*>) / (<N^POI N^A> + <N^POI N^B>)
                / sqrt(Re<Q^A Q^B*> / <N^A N^B>)

  Errors use the jackknife. It replaces `calcualte_vn_2_with_gap`, which
  correlated A with B only. Each species' `*_with_rapidity_gap.dat` now
  holds that species' own vn, labeled `v_n{SP}(<cut>)` instead of
  `v_n{2}`. This includes `charged_hadron`, which before held the
  forward–backward correlation of the two reference windows.
  - At the LHC, A and B are 2.8 < |eta| < 5.1, at least 2.3 units from
    the POI.
  - At RHIC they are 0.5 < |eta| < 1. They touch the POI window
    |eta| < 0.5, so there is no rapidity gap, only no overlap, which
    still removes self-correlations.
  - Results in these files are not comparable with earlier output.
- **Crash fix.** These scripts use `from numpy import *`, so `min` and
  `max` are NumPy's.
  - `min(len(dNdyList) - 1, int(...))`, the centrality cut, read the second
    argument as an axis. It raised `AxisError` in the first centrality bin
    with a nonzero cut index. This affected all three `average_event_*`
    scripts.
  - The ⟨pT⟩ error `max(a, b)` in the LHC and RHIC scripts had the same
    problem.
  - These calls now use `builtins.min` and `builtins.max`.
  - The lines date from 2024 (`d68e557`). Reproduced with NumPy on Python
    3.14.

Checks:

- **Fixture.** A 330-event HDF5 fixture shares one event plane per event.
  Identified species have vn(pT) = 0.02·pT·ε, and charged hadrons have
  0.03·pT·ε in every window, with v3 = v2/2. The LHC and RHIC scripts
  (with the `_weakFD` inputs RHIC reads by default) both exit 0.
- **Expected ratios.** In 10–20 %, identified/charged v2{SP} = 0.66667
  (pion, LHC ALICE cut: 0.030157/0.045236; proton, RHIC PHENIX cut:
  0.026756/0.040134). v3/v2 = 0.50000. Before the fix, every species
  would carry the charged-hadron value.
- **Function alone.** On 20,000 events with Rayleigh ε and independent
  multiplicity noise in each window (N = 300, 500, 500), it gives
  v2{SP} = 0.05672 ± 0.00037, against 0.04·sqrt(<ε²>) = 0.05652.
- YAPF shows no diff for the three scripts. `py_compile` reports only the
  existing docstring escape warnings.

### vn(eta) reference normalization (A.7, 2026-12-06)

`calculate_vn_eta` in `average_event_spvn_h5_minimumbias_{LHC,RHIC}.py`
(identical in both) computed
<Re Q(η)Q_ref*> / (<N(η)> sqrt(<|Q_ref|²>)). Two self-correlation terms
stayed in: N_ref in |Q_ref|², and N(η) in the numerator for η bins inside
the reference window.

From the toolkit source (`output_rapidity_density` and
`calculate_rapidity_distribution` in `single_particleSpectra.cpp`), the
last column of `particle_*_dNdeta_pT_0.2_3.dat` adds 1 per particle,
summed over the hadronic oversamples. So the reconstructed
Q_n(η) = Σ_j e^{inφ_j} and N(η) are exact counts, and both terms can be
removed exactly. The function now computes

    v_n(η) = <Re Q_n(η)Q_ref*  − N(η)δ_ref(η)> / <N(η)N_ref − N(η)δ_ref(η)>
             / sqrt(<|Q_ref|² − N_ref> / <N_ref(N_ref − 1)>)

δ_ref(η) = 1 for bins inside the reference window. The pair weighting
matches the gapped v_n{SP} above. Jackknife errors now come from
leave-one-out sums instead of a loop. Pairs from different oversamples of
the same hydro event stay in: they are flow correlations, not
self-correlations. The callers, output files, and columns are unchanged,
but the values change.

Checks:

- **Sampled particles.** 6000 events, Poisson N = 6 per 0.1-wide η bin,
  angles drawn from 1 + 2v cos 2(φ − Ψ) with v(η) = 0.06·ε·e^{−η²/20} and
  Rayleigh ε. The truth is v(η)/ε·sqrt(<ε²>). Over the 61 bins with
  |η| < 3:

  | Reference window | new χ²/ndf | new <v2>/truth | old χ²/ndf | old <v2>/truth | v3 (truth 0), new / old |
  |---|---|---|---|---|---|
  | −0.5 < η < 0.5 | 1.13 | 1.005 | 134.6 | 0.744 | 0.0000 / +0.0202 |
  | −1 < η < 1 | 0.93 | 0.993 | 66.9 | 0.955 | −0.0059 / +0.0290 |
  | −5.1 < η < −2.8 | 0.68 | 0.968 | 137.1 | 0.440 | 0.0000 / +0.0025 |

  The old function is too high inside the reference window, for example
  0.176 against 0.070 at η = 0 with the |η| < 0.5 reference, and too low
  outside it. Neighboring bins share the reference, so their errors are
  correlated, and χ²/ndf is only a rough measure.
- **End to end.** The LHC and RHIC scripts run to completion on the
  330-event fixture. YAPF shows no diff.

The bias shrinks as the multiplicity per event grows, so results with
heavy oversampling change less than this test does.
`average_event_spin_h5_minimumbias.py` has its own `calculate_vn_eta`. It
works from per-bin vn and dN/dη without counts, so it cannot remove the
self-correlations the same way. It is not changed.

### Differential vn{4}, failed jackknife samples, ET column (A.9, 2026-12-06)

Fixes for three of the A.9 items:

- **Differential vn{4}(pT).** This is `calculate_vn4_diff` in
  `average_event_spvn_h5_minimumbias_{LHC,RHIC}.py`. The POI and reference
  windows do not overlap, so the 4-particle weight is now
  m_p M (M − 1)(M − 2), not m_p (M − 1)(M − 2)(M − 3). The numerator
  Re[p Q Q* Q* − 2(M − 1) p Q* − p Q Q₂ₙ*] was already right. Each
  jackknife sample now holds v_n{4}(pT) = −d_n{4}/(−c_n{4})^{3/4},
  replacing (−d_n{4})⁴/(−c_n{4})³ followed by a fourth root, so the sign
  of d_n{4} is kept. The result is written only if c_n{4} < 0 in every
  jackknife sample; otherwise it is 0 ± 0, as before when the mean failed.
- **Ratios with failed C_n{4} or C_n{6} samples.** The affected ratios are
  r_n = v_n{4}/v_n{2}, F_n, v2{6}/v2{4}, and γ1, in the LHC and RHIC
  scripts, `analyze_vnch_inte.py`, `ALICE_run2_ch_vn/analyze_vnch_inte.py`,
  and `ALICE_run2_dNdy_and_pTSpectra/analyze_dNdy_meanpT.py`. Their
  jackknife arrays now start as NaN instead of 0. A new helper,
  `jackknife_mean_err`, gives the mean and error only if every sample is
  defined, and otherwise 0 ± 0. Before, failed samples counted as 0 and
  pulled the mean toward 0. A NaN that slipped through, such as F_n with
  v_n{4} > v_n{2}, also used to reach the output as `nan`.
- **ET column in vn{2}.** `calcualte_vn_2_no_rap_gap` and
  `calcualte_vn_2_with_gap` in the three `analyze_vnch_inte.py`-type
  scripts now slice `[:, 2:-2]`. That is V1…V9 of the producer layout
  `[N, <pT>, V1…V9, ET, N_total]`, without ET. The vn{2} files have 9
  harmonics, as their header says (21 columns, not 23).
  `analyze_dNdy_meanpT.py` has these functions but does not call them.

Checks:

- **vn{4}(pT) with sampled particles.** 8000 events, about 30 reference
  particles with v2 = 0.20, and three non-overlapping POI bins of about 60
  particles with v2 = 0.10, 0.05, and −0.04. Flow does not fluctuate, so
  v2{4}(pT) equals the input.
  - New: +0.1003 ± 0.0034, +0.0503 ± 0.0028, −0.0394 ± 0.0027.
  - Old: +0.0903 ± 0.0033, +0.0451 ± 0.0029, +0.0351 ± 0.0029. That is
    about 10 % low, close to (M − 3)/M, and the sign of the last bin is lost.
- **`analyze_vnch_inte.py`, old against new, on the 60-event database.**
  - Every output file outside these fixes is byte-identical.
  - The first 21 columns of `vn2_sub.dat` are identical; the ET pair is
    gone.
  - In `vn4_over_vn2.dat`, `vn4_2sub_over_vn2.dat`, and `vn6_over_vn4.dat`,
    rows where all samples pass are unchanged. In rows with failed samples,
    the new code writes 0 ± 0 where the old code wrote, for example,
    r3 = 0.54 ± 0.63 or `nan`. This fixture has 5–6 events per bin, so
    failures are frequent.
- The LHC and RHIC scripts and both `ALICE_run2_*` copies run to the end.
  YAPF shows no diff, and `pyflakes` reports no new warnings.

### Remaining items and section C (2026-12-06)

The rest of the earlier "Remaining suggestions" and the robustness items in
section C:

- **Leftover A.9 items.**
  - *`dN2 = dN1`:* no copy is left. The first commit fixed the reshape
    typo, the gap function was removed from the LHC and RHIC scripts, and
    every remaining gap function reads dN2 from the second subevent.
  - *pT-weighted Vn in the producer (`weightType == 1`):* reclassified as
    correct for its use. N·Vn = Σ_j pT_j e^{inφ_j} is exactly the STAR
    pT-weighted flow vector (nucl-ex/0409033) that
    `analyze_vnRapidityDistribution.py` rebuilds. Normalizing by Σ pT dN
    would instead give Σ pT e^{inφ}/<pT>_event and reweight events. A comment
    now says the stored vector is a pT-weighted flow vector in GeV, not a
    vn. No values change.
  - *`calculate_rn_eta`:* now writes all η points, adding the last one
    (η = 7) to `*_rn_eta.dat`.
  - *Headers:*
    - `analyze_eccn.py` labels the ε_n{4} error `en{4}_err`.
    - The dilepton v2(M) file's first column is `M (GeV)`.
    - `analyze_vnpT_3sub.py` labels its spectrum column `dN/(detadpT)`;
      it is the producer's dN/(dη dpT).
    - 46 headers in the vn, nonlinear-response, ⟨pT⟩-fluctuation, and
      vn–pT scripts left out the `Nch_err` column, which shifted every label
      by one. Most also left out the error columns. They now name every
      column. Headers marked `(n = …)` describe a block repeated per
      harmonic, and the ratio files now say `(n = 2-3)`. The identified
      yield and ⟨pT⟩ files name each species' error.
- **`analyze_NchpTCorr.py`:** writes one block per centrality bin, after a
  `# centrality lo-hi%` line, with the header once. Reruns replace the file.
- **Spin `calculate_vn_eta`:** the spin script now builds Q_n(η) from the
  counts in the last column, as the LHC and RHIC scripts do, and uses the
  same self-correlation-free `calculate_vn_eta`.
- **Ψ_n branch in the spin script:** still one of the n branches, chosen
  per event, but seeded from CRC32 of the event name and order. Reruns now
  give the same S^μ(φ).
- **Averaging scripts (LHC, RHIC, spin):**
  - The folder-exists prompt only asks on a terminal. In batch jobs the
    existing folder is kept, as for the "N" answer.
  - A missing dataset stops the run with the event and file named
    (`read_event_data`).
  - Events without the centrality-trigger file are skipped with a message.
  - With no usable event, the script stops with an error.
- **Hard-coded grids:**
  - `analyze_vnRapidityDistribution.py` and `analyze_thermal_photons.py`
    now take η from `data['global']['etaArr']` and check its length.
  - `calcualte_inte_vn` in the LHC and RHIC scripts keeps the 0.1 GeV
    width, which is exact for the toolkit; column 0 is the mean pT in each
    bin, so the width cannot be rebuilt from it. It stops if the bins are
    not about 0.1 GeV apart.
  - The producer checks its η–pT grid against the pT-η file: the row count
    must be nη·npT, and the `deta`/`dy` and `dpT` in the stored header must
    match the grid spacing.
- **HBT scripts** (checked against `src/HBT_correlation.cpp`):
  - *Fit form:* the toolkit writes num = Σ cos(q·Δx) over same-event pairs
    and denorm = the normalized mixed-pair count, so num/denorm = C − 1. The
    fit λ exp(−…) without `1 +` is right.
  - *Cross terms:* the 3D fit had used 2 q_o q_s R_os² and 2 q_o q_l R_ol²,
    which cannot be negative. It now fits signed R²_os and R²_ol in fm², as
    in arXiv:1403.4972. The output labels say `R_os^2[fm^2]`, and the
    starting values are 0.
  - *Columns:* numerator and denominator are read from the last two
    columns. That is correct with `ecoOutput = 1` (2 columns) and with full
    output (q columns first); the old code read q values as the
    correlation with full output.
  - *q grid:* it comes from the job parameters `qnpts`, `q_min`, and
    `q_max`. The scripts now stop if the row count does not match `Nq`.
  - *Fit failures:* a failed `curve_fit` records NaN for that KT and q cut
    and prints a message, so the run continues.
- **Unused code:** the four unused `computeJKMeanandErr` helpers are
  removed. `analyze_eccn.py` no longer loads two Q-vector arrays it never
  uses.

Checks:

- **Regression sweep.** Every `analyze_*.py` that runs on the test
  databases (32 scripts, top level and `ALICE_*/`) was run in its committed
  and its new version. All data rows are identical. Only the header lines
  above differ, plus the comment line in `Nch_pT.dat`.
  `analyze_pTfluct.py` is STAR-only and was compared on the STAR database.
- **Headers.** In 40 output files, the header now names exactly as many
  columns as the data has, counting repeated `(n = …)` blocks.
- **Averaging scripts on the 330-event fixture.**
  - LHC and RHIC, old and new: all 704 files are identical, except the 77
    `*_rn_eta.dat` files, which keep their rows and add the η = 7 row.
  - Rerun into an existing folder with stdin not a terminal: the old LHC
    script stops with `EOFError`; the new one skips the 11 finished bins.
  - With the trigger file removed from 5 events: 5 skip messages and 325
    events used.
  - With it removed from all events: "no event … passed the checks",
    exit 1.
  - With one identified-particle file removed: "event /event_100 has no
    dataset particle_211_vndata_diff_y_-0.5_0.5.dat", exit 1.
- **Spin script.**
  - Its `calculate_vn_eta` is identical to the tested LHC version.
  - The seeded branch gives the same choice on a second pass and splits
    3000 events 1009/953/1038 over n = 3.
  - On a database without spin data, it stops with the no-event error.
- **Producer.**
  - The ALICE database is identical to the one before these edits.
  - STAR mode runs.
  - A stored header with `dpT = 0.2` stops it with a message and exit
    status 1.
- **HBT.** 40 events, 4 KT bins, with C − 1 = λ exp(−…), λ = 0.6,
  R_out = 5, R_side = 4.5, R_long = 6 fm, R²_os = 0, R²_ol = −4 fm²,
  R_inv = 6 fm, and 1 % noise. Results for 0–5 %, q < 0.1 GeV:
  - The previous script stops with `RuntimeError: Optimal parameters not
    found`.
  - New, 2-column files: λ 0.606, R_out 4.999, R_side 4.499,
    R_long 6.005, R²_os +0.05, R²_ol −3.96, and 1D λ 0.610, R_inv 6.007.
  - New, 5-column files: λ 0.605, R_out 5.001, R_side 4.507,
    R_long 6.000, R²_os +0.04, R²_ol −4.03, and 1D λ 0.599, R_inv 5.999.
  - `analyze_HBTcorrelation_ebe.py`: the 40 per-event fits average to
    λ 0.600, R_out 4.999, R_side 4.500, R_long 5.999, R²_os −0.001, and
    R²_ol −4.002.
  - A 21³-row file stops with a message naming `Nq` and the job
    parameters.
- All changed files pass YAPF with no diff, and `pyflakes` reports no new
  warnings.

Not run: `analyze_thermal_photons.py` (no photon fixture) and the spin
averaging analysis end to end (no spin-data fixture).

## Remaining suggestions (not applied)

- The p–Pb centrality detector sign (see "Not checked and open questions")
  needs a check against the event generator's beam convention.
- The `*_vndata_*` column layouts are still inferred from the scripts.
