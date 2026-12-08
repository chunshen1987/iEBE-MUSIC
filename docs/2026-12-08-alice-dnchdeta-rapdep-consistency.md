# ALICE Pb–Pb 5.02 TeV dNch/dη(η) script vs arXiv:1612.08966

## Scope

This note reviews `analysisKit/ALICE_run2_dNchdeta_rapdep/analyze_rapiditydistributions.py` against ALICE, "Centrality dependence of the pseudorapidity density distribution for charged particles in Pb–Pb collisions at √s_NN = 5.02 TeV", Phys. Lett. B 772 (2017) 567 (arXiv:1612.08966).

The HEPData record is ins1507090. The folder holds its `DN_DETARAP` table, plus the `dNchdeta_C*.dat` files, which are space-separated copies of the same table.

The review follows the model quantity through the whole chain: the hadronic_afterburner_toolkit writer, `fetch_Qnch_from_hdf5.py`, and the script. It also covers how `expDataDistill/genExpData_LHC.py` reads the data.

Provenance:

- iEBE-MUSIC: commit 9df6597, branch devGPU.
- hadronic_afterburner_toolkit: fc4a1c6, the pinned revision.
- The paper was read from its PDF, decoded locally.

No code was changed.

## Model chain

1. **Toolkit.** `Analysis::FlowAnalysis_LHC` (`src/Analysis.cpp:619`) defines the charged-hadron set with `particle_monval = 9999`, `rap_type = 0` (pseudorapidity) and a 0.2–3 GeV pT window.
   - That window applies only to the vn, ⟨pT⟩ and particle-count columns. `output_rapidity_density` (`src/single_particleSpectra.cpp:2066`) writes the yield column from `dNdy_array`, which is filled with no pT cut (line 1986, "The particle yield has no pT cut").
   - The yield is divided by the number of oversampled events and by the bin width, 0.1 in η.
   - Bins are centred on `linspace(-7, 7, 141)` (`rapidity_bin`, line 1926).
2. **`fetch_Qnch_from_hdf5.py:722`** stores column 1 of `particle_9999_dNdeta_pT_0.2_3.dat` as `dNch/deta`. This is the all-pT charged dNch/dη per oversample. Despite the `pT_0.2_3` in the file name, the yield has no pT cut.
   - It also stores column −2 of `particle_99999_dNdeta_pT_0_4.dat` as `dET/deta`: all hadrons, all pT.
   - E_T = (E ∓ m_N for baryons and antibaryons)·sinθ (`transverse_energy`, line 38), which is the usual experimental convention.
   - `etadiffFlag = True` and `expFlag = "ALICE"` are the defaults.
3. **The script** selects centrality classes by the V0A + V0C charged counts and averages the event-by-event dNch/dη with equal event weights. The error is the standard error of the mean.

## What agrees with the paper

| Item | Paper / HEPData | Model / script | Status |
|---|---|---|---|
| Observable | primary charged-particle dNch/dη, all pT | charged particles from the afterburner, pseudorapidity, no pT cut | consistent |
| Primary particles | data corrected for secondaries (SPD tracklets, data-driven FMD correction) | no detector secondaries; weak decays off by default (no `_weakFD` suffix), so charged Σ, Ξ and Ω count as primaries | consistent |
| Centrality estimator | V0 amplitude, V0-A 2.8 < η < 5.1 and V0-C −3.7 < η < −1.7 | charged counts in the same η windows (`ALICE_V0A_eta_2p8_5p1_pT_0_4` + `ALICE_V0C_eta_-3p7_-1p7_pT_0_4`) | consistent (charged count instead of amplitude; the 0–4 GeV cut is negligible) |
| Centrality classes | 0–5, 5–10, 10–20, …, 80–90% | the same classes, plus 90–100% | consistent |
| Event averaging | per-event mean in each class | equal-weight mean of per-oversample event densities | consistent |
| η coverage | −3.5 < η < 5 | −7 < η < 7 | covered |
| `dNchdeta_C*.dat` files | HEPData table | column-for-column copies (checked for 0–5%) | consistent |
| `genExpData_LHC.py` row offsets | data blocks start at lines 14, 54, …, 334 | `skiprows` = 13, 53, …, 333, 34 rows each, 0–80% | consistent |

## Issues

### 1. Half of the data points are mirror copies

ALICE symmetrised the result around η = 0. They also extended it into −5 < η < −3.5 by reflecting the 3.5 < η < 5 values (paper Sec. 5).

In every one of the 10 HEPData blocks, the 14 points at −3.5 < η < 0 equal the points at 0 < η < 3.5, in both value and systematic uncertainty. Each block therefore holds 20 independent measurements, not 34.

`genExpData_LHC.py` loads all 34 points per class, which doubles the weight of |η| < 3.5 in any χ² or likelihood relative to 3.5 < η < 5.

Recommended fix:
- Use only the η > 0 points.
- Symmetrise the model output, (f(η) + f(−η))/2, before comparing. This also halves the model's statistical noise.

### 2. The systematic uncertainty treatment in `genExpData_LHC.py` does not match the paper

`computeCovarianceMatrix` treats the HEPData systematic of every point as 100% correlated across all η within a class. According to the paper:

- **Mid-rapidity (SPD, |η| < 2):** 2.6% at η = 0 and 2.9% at η = 2, "most of which is correlated over |η| < 2".
- **Forward (FMD):** "the uncertainty is uncorrelated across η", 6.4% (6.9% for η > 3.5).

The HEPData values match these magnitudes:

- 2.4–3.5% for |η| < 2;
- 4.5% for 2 < |η| < 3.5, which is 6.4%/√2 after symmetrisation;
- 6.6% for η > 3.5.

The forward points are therefore wrongly given full correlation, both with each other and with the mid-rapidity points.

Two uncertainties appear in the block headers but are not used:
- the centrality-definition uncertainty, 0.5–9% (`SYS Centrality`), which is fully correlated within a class;
- the 4% EM-contamination uncertainty for 70–80% and 80–90%.

A block structure would match the paper:
- correlated within |η| < 2;
- uncorrelated for |η| > 2;
- a separate class-wide term for centrality.

### 3. The η binning differs

HEPData uses 0.25-wide bins with edges at multiples of 0.25. The model writes 0.1-wide bins centred on multiples of 0.1.

Neither the script nor anything else in this repository maps the model onto the data bins. The comparison must average the model bins with their overlap fractions, or interpolate to the data bin centres. Because dNch/dη is smooth, interpolation to 0.125, 0.375, … differs from bin averaging by well below the 2.4% data uncertainty. This is an estimate and has not been computed.

### 4. Minor points

- `Notes.md` named only the paper and the centrality estimator. It now records the kinematics, the symmetrisation, the systematic structure and the model-side findings above.
- ALICE's primary charged particles include e± from π⁰ and η Dalitz decays. The model's charged set contains only what the afterburner outputs. This is an inference from the ALICE primary-particle definition and has not been checked in the model output. The difference is of order 1%, below the 2.6% systematic.
- `dET/deta` (all hadrons, all pT) has no data counterpart in this folder.
- The top-level `analysisKit/analyze_rapiditydistributions.py` defines centrality by the `Nch` at |η| < 0.5, not by the V0 counts. For this measurement, the folder copy is the right one.
- Centrality comes from percentiles of the simulated sample, which assumes a minimum-bias sample. Alternatively, `dNcutList` must be set by hand. This is the same as in the other ALICE scripts.

## Checks performed

- Traced the model yield through the toolkit source, `rapidity_bin`, `calculateRapidityDistribution` and `output_rapidity_density`. This confirmed that the yield column has no pT cut and that the 0.2–3 GeV window applies only to vn and ⟨pT⟩.
- Confirmed in all 10 HEPData blocks that the negative-η points mirror the positive-η points.
- Computed the ratio of systematic uncertainty to value per point for 0–5%: 0.024 at η = 0.125, 0.045 for 2 < |η| < 3.5, and 0.066 for η > 3.5.
- Checked the `genExpData_LHC.py` row offsets against the CSV header lines.
- Checked that `dNchdeta_C0-5.dat` equals the HEPData 0–5% block.

No model events were run. The model's agreement with the data was not evaluated.

## Remaining uncertainties

- HEPData gives one systematic per point and does not split it into correlated and uncorrelated parts. The block model in issue 2 follows the paper text, not a published covariance.
- The size of the Dalitz-electron difference in the model has not been checked.
