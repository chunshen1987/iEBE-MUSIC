# ALICE ⟨pT⟩-fluctuation script vs arXiv:2411.09334

## Scope

This note reviews `analysisKit/ALICE_run2_pTvar/analyze_pTfluct.py` against ALICE, "System size and energy dependence of the mean transverse momentum fluctuations at the LHC" (arXiv:2411.09334v2).

The HEPData record is ins2848476. The folder holds:
- Table 2: Pb–Pb at √s_NN = 5.02 TeV, 46 points;
- Table 3: Xe–Xe at √s_NN = 5.44 TeV.

The review also checks how `expDataDistill/genExpData_LHC.py` reads Table 2.

Provenance:
- iEBE-MUSIC: commit 9108f2c, branch devGPU.
- hadronic_afterburner_toolkit: fc4a1c6.
- The paper was read from its PDF, decoded locally.

No code was changed.

## Measurement (paper Secs. 2–4)

- **Observable:** √⟨⟨ΔpT1 ΔpT2⟩⟩/⟨⟨pT⟩⟩ for charged particles with |η| < 0.8 and 0.15 < pT < 2 GeV, with no η gap (Eqs. 1, 3–6). The paper computes the correlator from moments, ⟨(Q1² − Q2)/(N(N−1))⟩ − ⟨Q1/N⟩², where Qn = Σ pTⁿ is summed over all particles in the event (pairs with i ≠ j).
- **Event weighting:** "the sum of the product of deviates is divided by the number of pairs of particles in each event". The event ensemble average then gives each event equal weight. ⟨⟨pT⟩⟩ is ⟨Q1/N⟩, the equal-weight event average of the per-event mean pT.
- **Event classes:** the analysis "is performed in narrow intervals of the charged-particle multiplicity detected at forward rapidity", meaning V0A + V0C, "to minimize smearing effects associated with broad bin widths".
- **x-axis:** results are plotted against ⟨dNch/dη⟩ in 0.15 < pT < 2 GeV and |η| < 0.8. HEPData Table 2 has 46 such bins, from 3.7 to 1863.
- **Corrections:** none for tracking efficiency. The MC closure is within 2%.
- **Systematics:** 2.2–3.8% in Pb–Pb.

## What agrees

| Item | Paper | Script | Status |
|---|---|---|---|
| Kinematics | \|η\| < 0.8, 0.15 < pT < 2 GeV | the windows `ALICE_eta_0_0p8_pT_0p15_2` and `ALICE_eta_-0p8_0_pT_0p15_2` | consistent |
| Event classification | V0A + V0C multiplicity | V0A + V0C charged counts | consistent |
| Event weighting | equal weight per event (event-wise pair average) | `np.mean` of per-event products, with equal weights; the `dN` factors cancel | consistent |
| Mean subtraction | ⟨⟨pT⟩⟩ = event average of the event mean | event average of each half's pooled mean pT | consistent |
| Normalization | ⟨⟨pT⟩⟩ | average of the two halves' event-averaged ⟨pT⟩ | consistent |
| Self-correlations | i ≠ j | the two halves are disjoint, so no self-pairs | consistent |
| `genExpData_LHC.py` | Table 2 | reads `skiprows=13` and keeps the last 12 points (x = 303–1863) | reads correctly |

The equal event weights are correct here. The pair-weight fix that 52398c8 applied to the cumulant scripts must not be applied to this observable.

## Issues

### 1. The model uses broad centrality classes; ALICE uses narrow multiplicity bins

The script uses the classes 0–5, 5–10, 10–20, …, 90–100% and subtracts one class-wide mean ⟨pT⟩. Within a broad class, ⟨pT⟩ changes with centrality. That change adds a spurious positive term to ⟨ΔpT1 ΔpT2⟩, roughly (Δ⟨pT⟩ across the class)²/12. ALICE removes this term by working in narrow V0 intervals.

An estimate from the ALICE charged-particle ⟨pT⟩ vs centrality (arXiv:1805.04399, `ALICE_run2_dNdy_and_pTSpectra/PbPb_ch_meanpT.dat`):

| Class | Δ⟨pT⟩ across the class | Added share of C/⟨pT⟩² | Bias on √C/⟨pT⟩ |
|---|---|---|---|
| 40–50% | ≈ 0.016 GeV | ≈ 9% | ≈ +4.5% |
| 60–70% | ≈ 0.021 GeV | ≈ 7% | ≈ +3.5% |
| 0–5% | small | — | — |

This is about the size of the 2.2–3.8% data systematic.

These numbers are estimates. They rely on the slope of the measured ⟨pT⟩, not on model output.

Possible fixes:
- use narrow classes, for example 1% wide, and combine or interpolate them;
- or subtract the local mean ⟨pT⟩(N_V0) instead of the class-wide mean.

### 2. The output `Nch` column is not dNch/dη

`Nch` is `dataArr1[:, 0] + dataArr2[:, 0]`: the per-oversample particle count in |η| < 0.8 with 0.15 < pT < 2 GeV. It is not a density per unit η. The quantity that matches the HEPData x-axis is `Nch/1.6`.

The data are in 46 multiplicity bins, and `genExpData_LHC.py` keeps the last 12. The model writes 11 centrality classes. Any comparison must therefore interpolate the model against x. If that interpolation uses the `Nch` column as written, the model points sit 1.6 times too far to the right.

Nothing in this repository does the model-to-data mapping, so I could not check which convention the downstream code uses.

A related uncertainty: the HEPData x-values reach 1863 in the top bin. That is close to the all-pT dNch/dη at |η| < 0.5 for 0–5% (1943 in arXiv:1612.08966). It is well above the yield expected in 0.15–2 GeV, about 75–80% of the total. The paper's statement that x is "determined in the kinematic range 0.15 < pT < 2 GeV" may refer to the selection rather than the yield. This should be confirmed before the x-axis convention is fixed.

### 3. Only pairs across the two halves are used

The script correlates the mean pT of 0 < η < 0.8 with that of −0.8 < η < 0. Only pairs with one particle in each half enter. ALICE uses all pairs in |η| < 0.8, including pairs within the same half. `Notes.md` says "No rapidity gap between the particle pairs", but the script's estimator is a two-subevent correlator.

The difference:
- **Long-range (hydro) correlations:** small. The mean |Δη| of the pairs rises from about 0.53 to 0.8.
- **Short-range correlations:** mostly excluded. These come from resonance decays and local charge or momentum conservation in the afterburner, and the excluded part has not been quantified.

To follow the paper, the model would correlate the full |η| < 0.8 window with itself and subtract the self-pairs. That needs the Σ pT² moment per event, and the current database does not store it.

### 4. Oversampling dilutes same-event correlations

Each half's ⟨pT⟩ is pooled over the N_ev oversamples of one hydro event. Most of the pairs in the product therefore come from different oversamples, which share only the hydro fluctuation. Same-oversample correlations from decays and conservation laws enter with weight about 1/N_ev. In the data they enter with full weight.

This is a model-design choice, not a script bug, and it should be stated when the model is compared with data. It interacts with issue 3: the cross-half product already removes most short-range pairs.

### 5. Minor points

- The class mean `np.mean(dataArr[:, 1])` is computed once on the full sample and is not recomputed in each jackknife sample, so the errors ignore its fluctuation. This is a small effect.
- A negative covariance gives `nan` from `np.sqrt` without a warning. This can happen in peripheral classes with few events.
- The header line labels the observable `sqrt(var<dpT>)/<pT>`. It is actually √⟨ΔpT1 ΔpT2⟩/⟨pT⟩, a covariance rather than a variance.
- The Xe–Xe data (Table 3) have no model analysis.
- The top-level `analysisKit/analyze_pTfluct.py` is the STAR four-subevent version, with variance, skewness and kurtosis. It is a different observable.

## Checks performed

- Read the paper's definitions: Eqs. 3–6, the event weighting, the narrow V0 intervals and the x-axis. Read the HEPData Table 2 binning and the `genExpData_LHC.py` row selection.
- Traced the model inputs through `kinematicCutsDict` in `fetch_Qnch_from_hdf5.py`. The `[0]` entry is the per-oversample count in the window and `[1]` is the pooled ⟨pT⟩.
- Estimated the centrality-bin-width bias from published ⟨pT⟩ vs centrality values.

No model events or fixtures were run, so the issues above come from reading the code and the paper and from estimates.

## Remaining uncertainties

- Whether the HEPData x-axis is the all-pT or the 0.15–2 GeV dNch/dη (issue 2).
- The size of the bin-width bias (issue 1) and of the same-half pairs (issue 3) in model output.

## Follow-up: script fixes

Changes in `analysisKit/ALICE_run2_pTvar/analyze_pTfluct.py`:

- **Issue 1 (bin width):** each centrality class is split into narrow V0A + V0C multiplicity intervals. The intervals are equal-count quantiles, about `subBinWidth = 1` percent wide. ⟨pT⟩ is subtracted within each interval, and each interval's covariance is normalized by n − 1 instead of n, which corrects for subtracting the sample mean. Events keep equal weights. A warning is printed if more than 10% of the events sit in intervals with a single event.
- **Issue 2 (x axis):** the second and third output columns are now dNch/dη = count/1.6 in |η| < 0.8 and 0.15 < pT < 2 GeV, and its error. The column positions are unchanged.
- **Jackknife (issue 5):** the jackknife now recomputes the interval means and the ⟨⟨pT⟩⟩ normalization in each leave-one-out sample.
- **Negative values (issue 5):** a negative correlator is written as −√|C|/⟨⟨pT⟩⟩, with a warning, instead of `nan`.
- **Header (issue 5):** the header now names the covariance and the dNch/dη definition.
- **Notes.md:** now describes the estimator and the model analysis.

Not fixed:

- **Issue 3 (same-half pairs):** the database stores only N and ⟨pT⟩ per window, not Σ pT², so the all-pairs estimator cannot be built from it. A fix would add a per-window Σ pT² to `fetch_Qnch_from_hdf5.py`.
- **Issue 4 (oversampling dilution):** this is a model-design limitation, documented in `Notes.md`.
- **The x-axis convention question in issue 2 remains open.**

Checks:

- **Fixture:** 30,000 events uniform in centrality. ⟨pT⟩ depends on centrality as 0.70 − 0.0015c − 4×10⁻⁶c². The two halves share a correlated fluctuation with σ = 0.006(1 + c/50) and carry independent noise of 0.03/√N. The truth is the equal-weight mean of σ² over each class.
- **Through the normal entry point:** the new script matches the truth in all 11 classes, with pulls between −1.9 and +1.3 (χ² ≈ 11.6 for 11 points). The old script is 3–12σ high (+5% to +18%) from the within-class ⟨pT⟩ spread. The new dNch/dη column is 0.625 times the old count column, as expected.
- **Small samples:** 30 seeds with 1000 events per sample, so about 5–10 events per 1% interval. The mean of C relative to the truth was within 1.1σ in every class (χ² = 4.2 for 11), so the n − 1 normalization leaves no small-sample bias. An earlier set of 30 seeds had one class at 3.5σ (χ² = 21.6), and the rerun did not reproduce it.
- **Style:** YAPF was applied to the script.
- **Fixture location:** `/private/tmp/claude-503/s/523959820128/scratchpad/pTvartest/` (not in the repository).

## Estimate: all pairs vs two subevents (issue 3)

This section estimates the effect of correlating only pairs across η = 0 (the script) instead of all pairs in |η| < 0.8 (ALICE), on √C/⟨⟨pT⟩⟩. It is a toy-model estimate, not a model calculation.

**Decomposition.** Write the pair correlation density as C(Δη) = L(Δη) + S(Δη):
- L is the long-range part from hydrodynamic fluctuations of the event (initial size or entropy).
- S is the short-range part from particles of a common origin.

The two estimators weight Δη differently. All pairs in |η| < 0.8 follow a triangular distribution with ⟨|Δη|⟩ = 0.53. Cross-half pairs peak at |Δη| = 0.8, with ⟨|Δη|⟩ = 0.8.

**Long-range part.** If L decorrelates linearly by a fraction ε per unit Δη, then C_all/C_x − 1 ≈ 0.27ε. The longitudinal decorrelation of ⟨pT⟩ is not measured. Flow decorrelation (r₂) suggests ε ≲ 2% per unit Δη. That gives at most +0.5% on C, or +0.3% on √C/⟨⟨pT⟩⟩.

**Short-range part (resonance decays).** The toy, `/private/tmp/claude-503/s/523959820128/scratchpad/pairest/{toy.py,est.py}`, works as follows:
- Parents are emitted independently from a boost-invariant blast wave (T, β_s chosen per centrality).
- The decays are ρ⁰ → π⁺π⁻, ω → π⁺π⁻π⁰, η → π⁺π⁻π⁰(γ), K*⁰ → K⁺π⁻, φ → K⁺K⁻ and Δ → pπ.
- Yields are about 0.06 accepted daughter pairs per accepted particle.
- The correlation comes only from same-parent pairs. The toy computes 2Σ(pT,a − μ)(pT,b − μ)/N² over all pairs, and 4Σ(…)/N² over cross-half pairs.
- These are expressed as fractions R_all and R_x of the measured C = y²⟨⟨pT⟩⟩², where y is the HEPData value at the matching ⟨dNch/dη⟩ and N = 1.6·x.

Same-half decay pairs are nearly collinear and come from fast parents, so they correlate positively. Pairs split across η = 0 come from slow parents and correlate negatively. As a result R_x < 0 < R_all.

| Class (HEPData x, y) | R_all | R_x | √(C_all/C_x) − 1 |
|---|---|---|---|
| 0–5% (1863, 0.0100) | +1.7% (+3.0 to +3.3%) | −0.9% (−0.1 to −1.1%) | +1.3% (+1.6 to +2.7%) |
| 30–40% (476, 0.0216) | +0.1% (+0.7 to +1.0%) | −0.9% (−0.6 to −1.7%) | +0.5% (+0.8 to +1.4%) |
| 60–70% (129, 0.0363) | −0.3% (+0.3 to −0.7%) | −0.8% (−0.6 to −2.2%) | +0.3% (+0.4 to +0.8%) |

The first value in each cell is the baseline. The ranges in brackets cover three variations:
- harder transverse flow, which raises ⟨pT⟩ from 0.54 to 0.60 GeV in central;
- doubled resonance yields, standing in for the omitted higher resonances;
- the HEPData x taken as an all-pT density.

**Result for the data definition.** With full-strength short-range correlations, as in a real event, the cross-half estimator gives a √C/⟨⟨pT⟩⟩ that is lower by about:
- 1–3% in central collisions;
- 0.5–1.5% at 30–40%;
- 0.3–0.8% at 60–70%.

Adding the long-range part (≲ 0.3%) gives a total of ≲ 3% in central collisions. This is comparable to or below the 2.2–3.8% data systematic.

**Result for the model as run.** Each hydro event pools N_ev oversamples, so same-oversample short-range pairs enter both estimators with weight 1/N_ev. The model's cross-half value is therefore L + C_x^short/N_ev, while ALICE measures L + C_all^short.

- **Against the data:** the model is low by about √(1 − R_all) − 1 when N_ev ≫ 1, which is −1 to −2% in central collisions and ≲ 0.5% elsewhere.
- **Switching the model to all pairs:** this would change it by only about (R_all − R_x)/N_ev on C. In central collisions, where N_ev ≈ 3 for 10⁵ sampled hadrons, that is about 0.4% on √C/⟨⟨pT⟩⟩. It is negligible in peripheral collisions, where N_ev is large.

The oversample dilution is therefore the larger of the two model effects. Both are within the data systematic.

**Not included:**
- Bose–Einstein (HBT) correlations of identical pions at small Δη and Δp. These add a positive same-half contribution in the data, and the afterburner does not produce them.
- Local charge and momentum conservation.
- Minijet fragments below 2 GeV.
- Higher-mass resonance chains beyond the doubled-yield variation.

Each of these mainly raises the same-half (all-pairs) correlator, so the numbers above are lower bounds on the difference between the estimators.
