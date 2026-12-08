# ALICE Pb–Pb 5.02 TeV charged-hadron vn: model analysis vs. measurement

## Scope

This note checks `analysisKit/ALICE_run2_ch_vn/analyze_vnch_inte.py` against
the measurement listed in its `Notes.md`:

- **Paper:** ALICE, "Anisotropic flow of charged particles in Pb–Pb collisions
  at √s_NN = 5.02 TeV", PRL 116 (2016) 132302, arXiv:1602.01119.
- **Data:** HEPData ins1419244, Tables 1 and 2.
- **Collision system:** Pb–Pb at √s_NN = 5.02 TeV.

The script reads the pickle written by `analysisKit/fetch_Qnch_from_hdf5.py`.
The HEPData files in the folder are read by `expDataDistill/genExpData_LHC.py`,
which uses v2{2,|Δη|>1} for 0–80% and v3{2,|Δη|>1} for 0–70%.

## What the measurement is (from the paper text)

The text was extracted from the arXiv PDF.

- **Centrality.** From "the sum of the amplitudes of the V0-A and C signals",
  with V0-A covering 2.8 < η < 5.1 and V0-C −3.7 < η < −1.7.
- **Kinematics.** Charged tracks with |η| < 0.8 and 0.2 < pT < 5 GeV/c. The
  DCA cut is < 3 cm, and track efficiency is corrected with HIJING+GEANT3.
- **Two-particle cumulants.** "We require a pseudorapidity gap of |Δη| > 1"
  between the particles of a pair; the observable is vn{2,|Δη|>1} for n = 2, 3, 4.
- **Multi-particle cumulants.** v2{4}, v2{6} and v2{8} are measured without a
  gap, because non-flow is "found to be negligible in events with large
  multiplicities". The method follows Refs. [35–37], the Q-cumulants of
  Bilandzic et al. and the generic framework.
- **What the paper does not specify.** It does not say how the |Δη| > 1 pairs
  are formed. The η-gap Q-cumulant of Ref. [37], with |η| < 0.8, means two
  subevents, −0.8 < η < −0.5 and 0.5 < η < 0.8. That reading is an inference.
  Q-cumulant averages weight each event by its number of particle
  combinations, M(M−1) for ⟨2⟩ and M(M−1)(M−2)(M−3) for ⟨4⟩ (Ref. [36]).
- **Uncertainties.** HEPData gives a systematic uncertainty of about 1.5% on
  v2{2,|Δη|>1}.

## What the script computes (code reading)

For each centrality class from the V0A+V0C charged multiplicity, the script
uses the producer's flow vectors, all for 0.2–4 GeV:

| Output | Input window | Quantity |
|---|---|---|
| `vn2_sub.dat` | −0.8 < η < −0.5 and 0.5 < η < 0.8 | vn{2} with the subevent gap, n = 1–9 |
| `vn4.dat`, `vn4_over_vn2.dat`, `vn6_over_vn4.dat` | \|η\| < 0.8 | vn{4} and Cn{4} (n = 2, 3); v{4}/v{2} and Fn; v2{6}/v2{4} and γ1 |
| `vn4_2sub.dat`, `vn4_2sub_over_vn2.dat` | the two subevents | 2-subevent vn{4} and its ratio to vn{2} |

The producer stores, for each window, V_n = Q_n/N and N_total = N × N_ev.
Here N is the mean count per hadronic oversample and N_ev the number of
oversamples (toolkit `outputRapidityPTDistribution`). The script uses
Q_n = N_total V_n and M = N_total. All oversamples of a hydro event are
therefore pooled into one event.

## Findings

### Consistent

1. **Centrality.** The estimator uses the same V0A+V0C acceptance; the model
   uses charged-hadron counts in place of the amplitudes.
2. **Kinematic windows.** |η| < 0.8 for vn{4}. The two-particle subevents
   enforce |Δη| > 1, matching the paper's gap and, by inference, ALICE's
   implementation.
3. **pT range: 0.2–4 GeV vs. 0.2–5 GeV.**
   - From the ALICE 5.02 TeV identified spectra (HEPData ins1759506), the
     4–5 GeV fraction of charged particles is about 0.1–0.2%.
   - With v2(4–5 GeV) ≈ 0.15 against an integrated v2 ≈ 0.1, leaving them out
     changes v2 by less than 0.1%.
   - The claim in `Notes.md` is therefore right.
4. **Formulas.**
   - The full-event ⟨4⟩ and ⟨6⟩ match the Q-cumulant expressions of
     Bilandzic et al.
   - The 2-subevent ⟨4⟩ is the standard (Q_a² − Q_{2n,a})(Q_b*² − Q*_{2n,b})
     form.
   - cn{4} = ⟨⟨4⟩⟩ − 2⟨⟨2⟩⟩², cn{6} = ⟨⟨6⟩⟩ − 9⟨⟨2⟩⟩⟨⟨4⟩⟩ + 12⟨⟨2⟩⟩³ and
     vn{6} = (c/4)^{1/6}.
5. **Fixture check (demonstrated).** 4000 events of 3000 sampled particles
   were generated with a Bessel–Gaussian v2 (v̄ = 0.06, σ = 0.02 per
   component) and a Gaussian v3 (σ = 0.02). All outputs agree with the
   analytic values within one standard error:

   | Quantity | Analytic | Script output |
   |---|---|---|
   | v2{2} | 0.06633 | 0.06650 ± 0.00047 |
   | v2{4} (full event) | 0.0600 | 0.06023 ± 0.00043 |
   | v2{4} (2-subevent) | 0.0600 | 0.06022 ± 0.00066 |
   | v2{6}/v2{4} | 1 | 0.9998 ± 0.0012 |
   | v3{2} | 0.02828 | 0.02813 ± 0.00053 |
   | C3{4} | 0 | (2 ± 4)×10⁻⁸ |

6. **Data parsing.** In `genExpData_LHC.py`, `skiprows=14` with
   `max_rows=9`/`8` picks the 0–80% v2{2,|Δη|>1} and 0–70% v3{2,|Δη|>1}
   rows. The error columns used are stat (4) and sys (6).

### Issues

1. **v2{6} and v2{8} are not produced (medium, if they are to be compared).**
   HEPData Table 1 has v2{6} and v2{8}. The script computes C2{6} but writes
   only the ratio v2{6}/v2{4} and γ1. It does not compute the 8-particle
   cumulant.
2. **Event weights with variable oversampling (low).**
   - In the Q-cumulant averages, each event is weighted by combinations of
     the pooled multiplicity M = N_ev·n.
   - With a fixed number of oversamples (`number_of_repeated_sampling`, the
     default), this is proportional to ALICE's multiplicity weights.
   - The published LHC parameter sets use
     `sample_upto_desired_particle_number = 1` (10⁵ hadrons per hydro event).
     Then N_ev ≈ ⌈10⁵/N_hadrons⌉ varies from event to event: it is about 1/N
     with a sawtooth. The weights are then neither ALICE's nor uniform.
   - A toy with ALICE dNch/dη(c) and v2(c) inside the class, plus 3%
     multiplicity fluctuations, gives v2{2} shifts up to +1% (5–10%) and
     v2{4} shifts below 0.2%. That is below the 1.5% systematic uncertainty,
     but not controlled.
   - A fix is to keep N_total for the self-correlation subtraction and use
     the per-oversample n for the event weight. **Fixed:** see "Changes"
     below.
3. **Mixed weighting conventions (low).**
   - `vn2_sub.dat` averages the per-event correlator Q_aQ_b*/(M_aM_b) with
     equal weights.
   - `vn4_2sub.dat` and `vn4.dat` weight by M_aM_b or M(M−1).
   - The published v2{2,|Δη|>1}, which enters the Bayesian data vector, uses
     multiplicity weights. In the toy, equal weights raise v2{2} by 0.6–1%.
   - **Fixed:** see "Changes" below.
4. **Negative vn{2}² (low).** When ⟨⟨2⟩⟩ < 0, `calcualte_vn_2_with_gap`
   writes vn = 0 with an error of 1.8×10³⁰⁸ (`nan_to_num` of ±∞),
   reproduced in the fixture for harmonics without flow. This is likely for
   v1{2,|Δη|>1}, which momentum conservation makes negative. v2–v4 are
   unaffected in practice.
5. **`vn4_over_vn2.dat` uses the no-gap vn{2} (low).** The full-event
   |Q|² − M correlator includes non-flow within each oversample, diluted by
   1/N_ev. The paper does not show this ratio.
6. **Dead code (maintenance).** The nonlinear-response, symmetric-cumulant
   and identified-particle functions (about 500 lines) are defined but never
   called.

`Notes.md` is consistent with the paper. It could say that `vn4.dat` (full
event, no gap) is the counterpart of the published v2{4}, and that the
2-subevent v2{4} is a model-only cross-check.

## Changes (2026-12-08)

`analysisKit/ALICE_run2_ch_vn/analyze_vnch_inte.py`:

- **New helper `reweight_correlator`.** Each event's correlator is still
  normalized by the combinations of the pooled multiplicity N_total = N_ev·n,
  which the self-correlation terms of the pooled Q vectors require. Its event
  weight is now built from the multiplicity per oversample n (producer
  column 0):

  | Correlator | Event weight |
  |---|---|
  | ⟨2⟩, full event | n² |
  | ⟨4⟩, full event | n⁴ |
  | ⟨6⟩, full event | n⁶ |
  | ⟨2⟩, 2-subevent | n_a n_b |
  | ⟨4⟩, 2-subevent | n_a² n_b² |

  For a Poisson multiplicity of mean n, the experimental weight
  M(M−1)…(M−k+1) averages to exactly nᵏ, so these are the ALICE weights. They
  no longer depend on the number of oversamples. Events with no pooled
  combinations get weight 0.
- `calculate_vn4_vn6` and `calculate_vn4_2sub` use these weights. Their
  jackknife loops are unchanged, since they already form
  mean(numerator)/mean(weight).
- `calcualte_vn_2_with_gap` (`vn2_sub.dat`) and `calcualte_vn_2_no_rap_gap`
  now give the weighted ⟨⟨2⟩⟩ with weights n_a n_b and n², instead of equal
  weights per event. The error is the delta-method error of a weighted mean,
  propagated to vn{2}.
- File formats are unchanged. With a fixed number of oversamples per event,
  the previous v{4} and v{6} weights were proportional to the new ones, so
  only the vn{2} files change at the level of the toy estimate (≲ 1%).
- The same weights are used in the four nonlinear-response functions and the
  symmetric cumulants. Their weights are n_a n_b for ⟨2⟩, n_a² n_b² for ⟨4⟩, and
  n_a n_b (n_a + n_b) for the 3-particle numerator, which sums the a|bb and
  b|aa terms. `reweight_correlator` also accepts complex numerators.
- The fixed functions (`reweight_correlator`, `calculate_vn4_vn6`,
  `calculate_vn4_2sub`, both vn{2} functions, the nonlinear-response and
  symmetric-cumulant functions) were copied verbatim into
  `analysisKit/analyze_vnch_inte.py` and
  `analysisKit/ALICE_run2_dNdy_and_pTSpectra/analyze_dNdy_meanpT.py`. Before
  the copy, their previous versions were checked to be identical to the
  pre-fix code.
- The negative-vn{2}² output (issue 4) is unchanged.
- Not changed: other scripts that also weight events by the pooled
  multiplicity, each with its own estimator:
  - `analyze_nonlinear_coef_v5`–`v9.py`;
  - `analyze_vnpTCorr.py`;
  - the vn(pT), vn(η) and longitudinal-decorrelation scripts;
  - `average_event_spvn_h5_minimumbias_{LHC,RHIC}.py`, which read the HDF5
    files directly.

  The pT-fluctuation scripts (`analyze_pTfluct.py`,
  `ALICE_run2_pTvar/analyze_pTfluct.py`) average per-event ratios with equal
  weights. Each of these needs its own weight choice.

Validation with a variable-oversampling fixture:

- 4000 hydro events, each with a per-oversample multiplicity n ∈ [300, 900]
  in |η| < 0.8 (Poisson in each oversample).
- N_ev = ⌈6000/n⌉ oversamples, a sawtooth from 7 to 20.
- The mean v2 falls with n, from 0.12 to 0.04, with Gaussian fluctuations
  σ = 0.02 per component.
- The target is the cumulant from the true per-event v2 with nᵏ weights:
  v2{2} = 0.07574 and v2{4} = 0.07571.

| Version | v2{2,gap} | v2{4} full | v2{4} 2-sub | v2{2} no gap |
|---|---|---|---|---|
| new | 0.07539 ± 0.00049 (−0.5%) | 0.07543 ± 0.00050 (−0.4%) | 0.07557 ± 0.00055 (−0.2%) | 0.07546 ± 0.00045 (−0.4%) |
| previous (`aee9a24`) | 0.08725 ± 0.00052 (+15%) | 0.07590 ± 0.00060 (+0.2%) | 0.07573 ± 0.00067 (0.0%) | — |

The previous v2{2,gap} matches the equal-weight value, 0.08750. The 15% is an
exaggeration built into the fixture, which has a strong v2–n correlation; the
realistic toy above gives ≲ 1%. The equal-oversampling fixture of the "Fixture
check" table gives the same results within one standard error after the
change: v2{2} = 0.06647 ± 0.00047, v2{4} = 0.06023 ± 0.00043, and
v2{6}/v2{4} = 0.9998 ± 0.0012.

Validation of the nonlinear-response and symmetric-cumulant weights:

- 3000 hydro events with the same variable-oversampling layout (n ∈ [300, 900],
  N_ev = ⌈6000/n⌉).
- V2 falls with n. V3 is Gaussian. V4 = 0.8 V2² + noise, V5 = V2 V3 + noise.
- The targets are computed from the true per-event flow vectors with weights
  n², n³ and n⁴.

| Quantity | Target | New | Previous | Equal weights |
|---|---|---|---|---|
| χ₄₂₂ | 0.889 | 0.841 ± 0.040 | 0.788 ± 0.024 | 0.781 |
| χ₅₂₃ | 1.061 | 1.069 ± 0.11 | 1.012 ± 0.073 | 1.007 |
| SC(3,2) | −2.49×10⁻⁶ | −2.84×10⁻⁶ ± 0.33×10⁻⁶ | −0.50×10⁻⁶ ± 0.36×10⁻⁶ | −0.23×10⁻⁶ |
| NSC(4,2) | −0.026 | −0.027 ± 0.045 | 0.336 ± 0.051 | 0.315 |

The new values are within 1.2σ of the targets, and the previous ones follow
the pooled weighting. `analyze_vnch_inte.py` was also run end to end on this
fixture, with its windows mapped onto the fixture's. It reproduces the
targets within 1.2σ: v2{2,gap} = 0.0995 ± 0.0007 against 0.0999, with χ₄₂₂,
χ₅₂₃ and SC(3,2) as in the table. After the changes, the variable-oversampling
vn fixture and the dN/dy-script fixture give the same results as before.

## Checks performed

- Code reading of the script, the producer (`calcualte_inte_Vn_pTeta`, η and
  pT edge weights), the toolkit `outputRapidityPTDistribution` at `fc4a1c6`,
  `parameters_dict_master.py`, the published parameter sets, and
  `genExpData_LHC.py`.
- Text extraction of arXiv:1602.01119 with an ad-hoc PDF stream decoder.
- Fixture run of the script with the centrality list set to a single 0–100%
  class (table above).
- Weight toy, a scratch script not kept in the repository. Its inputs were the
  ALICE dNch/dη (1512.06104) and v2{2} (Table 1) interpolated within each
  class, N_hadrons = 12·dNch/dη, and a Gaussian v2 fluctuation σ = 0.012.

No model events were run, and the weight-effect numbers depend on the toy
assumptions.

Provenance: iEBE-MUSIC `aee9a24` (branch devGPU), hadronic_afterburner_toolkit
`fc4a1c6`.
