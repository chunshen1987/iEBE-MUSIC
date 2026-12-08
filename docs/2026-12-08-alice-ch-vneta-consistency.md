# ALICE Pb–Pb 5.02 TeV vn(η) and r_n|n scripts vs arXiv:2307.11116

## Scope

This note reviews the two scripts in `analysisKit/ALICE_run2_ch_vneta/` against the measurement they are compared to:

- `analyze_vnRapidityDistribution.py` computes vn{2}(η) for n = 2, 3.
- `analyze_longitudinalFlowDecorrelation.py` computes r_n|n(η) for n = 2, 3.

Reference: ALICE, "Pseudorapidity dependence of anisotropic flow and its decorrelations using long-range multiparticle correlations in Pb–Pb and Xe–Xe collisions", arXiv:2307.11116v2. The HEPData record is ins2679248, and Tables 1–11 are stored in the folder.

The comparison covers charged hadrons in Pb–Pb collisions at √s_NN = 5.02 TeV. The Xe–Xe results in the same paper are not covered.

Provenance:

- iEBE-MUSIC is at commit 52398c8 (branch devGPU).
- The pinned hadronic_afterburner_toolkit is fc4a1c6.
- The input is the `chVneta_pT_0_4` array written by `calcualte_inte_Vneta_pTeta`. Its rows are `[N/dη, <pT>, V1..V9, ET/dη, totalN]`. The η grid is `linspace(-7, 7, 141)`, so the bins are 0.1 wide and centred on multiples of 0.1.

No code was changed in this review.

## What agrees with the paper

| Item | Paper / HEPData | Code | Status |
|---|---|---|---|
| Centrality estimator | V0 amplitudes, V0A + V0C | `ALICE_V0A_eta_2p8_5p1` + `ALICE_V0C_eta_-3p7_-1p7` charged counts | consistent (the model counts charged hadrons rather than using an amplitude) |
| vn{2}(η) estimator, Eq. (1) | ⟨⟨2′⟩⟩/√⟨⟨2⟩⟩, with ⟨⟨2⟩⟩ = X×Y reference correlation and the assumption v^X = v^Y | ⟨Q(η)Q_ref*⟩/⟨N N_ref⟩ divided by √(⟨Q_ref1 Q_ref2*⟩/⟨N_ref1 N_ref2⟩), where the POI is always correlated with the reference on the opposite side | consistent |
| Mid-rapidity reference | 0.8 < \|η\| < 1.0, giving \|Δη\| > 0.8 at mid-rapidity and > 2.6 forward (Tables 1–3) | `[0.8, 1]` → `ALICE_v{2,3}eta_0p8_2p6_C*.txt` | consistent; one file covers both the mid and forward points, as in the HEPData table |
| r_n\|n, Eq. (5) | opposite-side ⟨cos n(φ′_C − φ_A)⟩ + ⟨cos n(φ′_B − φ_D)⟩ over the same-side ⟨cos n(φ′_B − φ_A)⟩ + ⟨cos n(φ′_C − φ_D)⟩ | `rnNum = Re[Q(−η)Q_ref+* + Q(η)Q_ref−*]` and `rnDen = Re[Q(η)Q_ref+* + Q(−η)Q_ref−*]` | consistent; `[::-1]` maps η to −η because the grid is symmetric |
| r_n reference windows | HEPData Tables 8–11: ETARAP REF 2–2.4 and 2.8–3.2 | `[2, 2.4]` and `[2.8, 3.2]`, mirrored | consistent |
| r_n output range | 0 < η < 1 (bin centres 0.12…0.84) | η ≥ 0 written | consistent |
| pT range | TPC POI 0.2–5 GeV extrapolated to pT = 0 with AMPT; FMD has no pT cut | 0–4 GeV (`_pT_0_4`) | consistent; particles above 4 GeV contribute negligibly to the integrated vn |
| Secondaries | the FMD is corrected to primary particles | the model has no secondaries | consistent |
| Error estimate | — | jackknife over events | reasonable |

## Issues

### 1. The forward reference window differs from the paper and from Notes.md (main issue)

The paper text and Fig. 1(b) define the forward reference regions as the full FMD acceptance:

- A: −3.5 < η < −1.8
- D: 1.8 < η < 5.0

These are used for vn{2, |Δη| > 2.0} at mid-rapidity and vn{2, |Δη| > 3.8} forward, which are HEPData Tables 4–6.

The code uses a symmetric pair of windows, `[2, 3.5]` and `[−3.5, −2]`. `Notes.md` lists `[2, 5]` and `[−3.5, −2]`. Neither matches the paper.

The asymmetry matters because ALICE assumes v^A = v^D. With D extending to η = 5, where vn is smaller, this assumption does not hold exactly. The measured value is then v′(η)·√(v^D/v^A) for POI correlated with D, and v′(η)·√(v^A/v^D) for POI correlated with A. The data therefore carry an η-odd distortion. The code's symmetric windows cannot reproduce it.

A toy estimate shows the size of the effect:

- Inputs: v2(η) = 0.1·exp(−η²/40) and dN/dη ∝ exp(−η²/30).
- Result: √(v^D/v^A) = 0.955, so points on one side of η = 0 would shift by about −4.5% and points on the other side by about +4.5%.
- ALICE assigns 2% (mid-rapidity) and 4% (forward) systematic uncertainty to η asymmetry, which is the same order.

To match the measurement, the code should use the asymmetric A and D windows. The POI at η ≥ 0 would be correlated with A, the POI at η < 0 with D, and the denominator would be A×D.

Unresolved point: the gaps quoted in the paper are 0.2 larger than the region edges imply. A POI at η → 0 against A at −1.8 gives 1.8, not 2.0. A forward POI at 1.8 against A at −1.8 gives 3.6, not 3.8. The code's lower edge of 2.0 reproduces the quoted gap labels, but the paper's region definitions start at 1.8. Resolving this needs the analysis note or the ALICE authors.

### 2. Event weights use pooled pair counts

Both estimators average numerators and denominators with pair counts formed from `totalN`. `totalN` is the count pooled over the N_ev oversamples of each hydro event. Published LHC configurations sample up to 10⁵ hadrons per event, so N_ev changes from event to event. Each event's weight therefore carries an extra factor of about N_ev², which is the same problem fixed in `ALICE_run2_ch_vn` (commit 52398c8).

ALICE weights by pairs per event, after per-particle efficiency weights. The fix would follow the one already in `ALICE_run2_ch_vn`:

1. Keep the pooled Q vectors for each event's correlator.
2. Weight each event by the product of the per-oversample counts, n(η)·n_ref for ⟨2′⟩ and n_ref1·n_ref2 for ⟨2⟩, using the N/dη row (row 0) times the bin width.

Self-correlations do not arise here, because the POI and the reference always lie on opposite sides of η = 0.

### 3. The reference windows are smeared by interpolation

Both scripts build the reference Q by summing `np.interp` at 16 points across the window. On the 0.1-wide grid, `[0.8, 1]` becomes bins 0.8, 0.9 and 1.0, which span [0.75, 1.05], with weights of about 1:2:1. Likewise `[2, 3.5]` effectively spans [1.95, 3.55] with half-weighted edge bins.

The normalisation cancels in every ratio, so this only blurs the window edges. The effect on vn is small, but summing whole bins with explicit edges would be clearer.

### 4. Observables in the paper that the scripts do not write

- v4{2}(η) (HEPData Tables 3 and 6): the scripts compute only n = 2, 3.
- v2{4}(η) (Table 7): this uses the TPC references B (−1, 0) and C (0, 1), with Eq. (3), v′n{4} = (−⟨⟨4′⟩⟩ + 2⟨⟨2′⟩⟩⟨⟨2⟩⟩)/(−⟨⟨4⟩⟩ + 2⟨⟨2⟩⟩²)^{3/4}. No script computes it.
- `ALICE_v{2,3}eta_forward_2_C*.txt` (`[0.2, 1]` reference): this has no HEPData counterpart among Tables 1–11. It looks like a two-particle companion to the forward v2{4} with |Δη| > 2.

`expDataDistill/genExpData_LHC.py` (lines 377–550) reads only Tables 1 and 2: v2 and v3 with the 0.8/2.6 gap, 0–60%, 30 η points each. The `[2, 3.5]` outputs and the r_n outputs are therefore not used in the distilled data set.

### 5. Minor points

- The HEPData η bins are 0.24 wide, with no points for 1.08 < |η| < 1.8. The model writes 0.1-wide bins, so any likelihood comparison must rebin or interpolate onto the data bins.
- `calculate_rneta` assigns `dN`, `nQn`, `Q01_interp` and `Q02_interp` but never uses them.
- In `Notes.md`, the r_n entry describes A/D as the full FMD regions. HEPData and the code use the narrower η_ref slices 2–2.4 and 2.8–3.2. The forward-reference entry says `[2, 5]`, while the code uses `[2, 3.5]` and the paper uses 1.8–5.0.

## Checks performed

I ran a synthetic fixture: the two functions were extracted with `ast` and called directly. The fixture had 400 events with noiseless Q vectors, v2(η) = 0.1·exp(−η²/40), dN ∝ exp(−η²/30), and a random event plane.

- **No decorrelation:** vn{2}(η) with the `[2, 3.5]` reference reproduced v(η) exactly at η = 0, 0.5, 2.5 and 4.0, and r_2\|2 = 1.00000.
- **Twisted event plane** (Ψ(η) = Ψ₀ + aη, with a ~ N(0, 0.05)): r_2\|2 at η = 0.1, 0.5 and 0.8 was 0.9960, 0.9802 and 0.9685. A Gaussian estimate that uses the window centre η_ref = 2.2 gives 0.9956, 0.9782 and 0.9654. The difference is within the 0.3% expected from averaging over the window width.

The fixture is in `/private/tmp/claude-503/s/523959820128/scratchpad/vnetatest/t.py`. It is not in the repository.

The paper was read from its PDF, decoded to text with a local script. The HEPData centrality classes, η bins and reference labels were read from the CSV headers. No model events were run, so the size of issues 1 and 2 on real iEBE-MUSIC output has not been measured.

## Remaining uncertainties

- Whether the forward reference starts at 1.8 or 2.0 (issue 1).
- How large the pooled-weight bias is on a real event sample. It depends on how much N_ev spreads within a centrality class.

## Follow-up: forward reference windows and event weights fixed

Changes, applied to both scripts:

- **Forward reference (issue 1):** `calculate_vneta` now takes separate negative and positive reference windows. The forward reference uses the paper's FMD regions, A = [−3.5, −1.8] and D = [1.8, 5.0]:
  - the POI at η ≥ 0 is correlated with A, and the POI at η < 0 with D;
  - ⟨⟨2⟩⟩ is A×D.

  The output file name `ALICE_v{2,3}eta_2_3p8_C*.txt` is unchanged. The TPC references keep their symmetric windows, [0.8, 1] and [0.2, 1].
- **Event weights (issue 2):** `two_particle_correlator` computes each event's correlator from the pooled Q vectors and weights the event by n_POI·n_ref. Here n is the per-oversample count, the N/dη row times the bin width.
  - vn{2}(η) is the ratio of the pair-weighted ⟨⟨2′⟩⟩ to √⟨⟨2⟩⟩.
  - r_n|n now averages each of its four correlators (two opposite-side, two same-side) with its own pair weight before forming the ratio.
- **Window edges (issue 3):** the reference windows are summed with exact bin-overlap fractions (`window_weights`) instead of `np.interp`. The script exits if a window lies outside the η grid.
- **Grid check:** `calculate_rneta` exits if the η grid is not symmetric, because it maps η to −η by reversing the array.
- **Notes.md:** now gives the A/D windows, the HEPData r_n reference slices and the model weighting.

Checks, using `/private/tmp/claude-503/s/523959820128/scratchpad/vnetafix/t2.py`:

- **Fixture:** 600 noiseless events with a twisted event plane. Half the events have 10 oversamples and v0 = 0.06, the other half have 1 oversample and v0 = 0.12. The per-oversample count is the same in every event, so pair weighting gives every event equal weight.
- **New code vs analytic targets:** vn{2}(η) at η = −2.5, −0.5, 0, 0.5, 2.5 and 4.0 and r_2|2 at η = 0.1, 0.5 and 0.8 match the equal-weight targets, which use the exact A/D windows, to all printed digits.
  - The A/D asymmetry shows up as expected: vn(−0.5) = 0.0913 and vn(+0.5) = 0.1022, against an underlying symmetric profile.
- **Old code on the same fixture:** vn{2}(η) is 35–40% low, from the N_ev² weighting combined with the old windows. r_n moves by less than 0.05%.
- **End-to-end:** both scripts ran on a synthetic 200-event pickle through their normal command-line entry point. They exited with status 0, printed no warnings, and wrote the same output file set as before (6 vn and 4 r_n file names per centrality class).
- **Style:** YAPF was applied to the two scripts only.

Not changed:

- The 1.8 versus 2.0 edge question in issue 1 is still open. The code follows the paper's region definitions (1.8).
- v4(η) and v2{4}(η) are still not computed.
- r_n rows at η ≥ 2 overlap the same-side reference window and include self-correlations. Only η < 1 is compared with data.
- Model results produced before this change, from the [2, 3.5] windows and pooled weights, need to be regenerated.
