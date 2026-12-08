# ALICE p–Pb 5.02 TeV v2(η) script vs arXiv:2308.16590

## Scope

This note reviews `analysisKit/ALICE_pPb5TeV_ch_vneta/analyze_vneta_3sub.py` against ALICE, "Measurements of long-range two-particle correlation over a wide pseudorapidity range in p–Pb collisions at √s_NN = 5.02 TeV" (arXiv:2308.16590v3).

The data are HEPData ins2693248, Table 3: v2{2} for pT > 0 from the template fit. It has 4 classes (0–5, 5–10, 10–20 and 20–40%), with 20 η points each over −3.1 < η < 4.8.

Provenance:
- iEBE-MUSIC: commit ece666b, branch devGPU.
- hadronic_afterburner_toolkit: fc4a1c6.
- The paper was read from its PDF, decoded locally.

Model conventions, confirmed by the user for the default p–Pb run: p is the projectile and Pb the target, and the toolkit applies `rapidity_shift = +0.465`. The model output is therefore in the ALICE lab frame with Pb toward −η.

No code was changed.

## Measurement (paper Secs. 2–3)

- **Frame:** η is in the lab frame, and positive η points in the Pb-going direction.
- **Event classes:** centrality from the V0A amplitude, V0A at 2.8 < η < 5.1 on the Pb-going side.
- **Correlation functions:** built between three detectors:
  - TPC: |η| < 0.8, trigger 0.2 < pT < 3 GeV;
  - FMD1,2: 1.7 < η < 5.1;
  - FMD3: −3.4 < η < −1.7.
- **Non-flow subtraction:** a template fit (Eq. 3), Y(Δφ) = F·Y_peri(Δφ) + G(1 + 2Σ V_n,n cos nΔφ), with the 60–100% class as the peripheral template. The fit assumes no flow in the peripheral template.
- **3×2PC:** v_n(η_a) = √(V_n,n(η_a, η_b)·V_n,n(η_a, η_c)/V_n,n(η_b, η_c)) (Eqs. 4–5).
- **Reference windows** (from Notes.md, per an email from ALICE):

  | Particles of interest | Reference A | Reference B |
  |---|---|---|
  | \|η\| < 0.8 | −3.1 < η < −2.9 | 2.9 < η < 3.1 |
  | η > 1.7 (Pb-going) | −0.4 < η < 0 | −3.1 < η < −2.9 |
  | η < −1.7 (p-going) | 0 < η < 0.4 | 2.9 < η < 3.1 |

- **pT:** the mid-rapidity v2 is extrapolated to pT = 0 (a factor of about 0.86). The FMD has no pT cut, and the FMD values are corrected to primary particles.

## What agrees

| Item | Paper | Script (model coordinates, Pb toward −η) | Status |
|---|---|---|---|
| Estimator | 3×2PC, Eq. 5 | `sqrt(corrA*corrB/corrAB)` | consistent; the fixture reproduces the input v2(η) exactly |
| Mid-rapidity references | ±(2.9, 3.1) | refs 3 and 4: [−3.1, −2.9] and [2.9, 3.1] | consistent; symmetric, so the flip does not matter |
| Pb-going references | (−0.4, 0) and (−3.1, −2.9), POI at η > 1.7 | POI at η < −1.5: [0, 0.4] and [2.9, 3.1] | consistent with the η flip |
| p-going references | (0, 0.4) and (2.9, 3.1), POI at η < −1.7 | POI at η > 1.5: [−0.4, 0] and [−3.1, −2.9] | consistent with the η flip |
| Centrality | V0A amplitude, Pb side | `ALICE_V0A_eta_-5p1_-2p8_pT_0_4` (Pb side in model coordinates, lab frame) | consistent |
| Classes | 0–5, 5–10, 10–20, 20–40% | `[0, 5, 10, 20, 40]` | consistent |
| pT range | pT > 0 (extrapolated or FMD) | `chVneta_pT_0_4` (0–4 GeV) | consistent; the reference pT cancels in Eq. 5 |
| Self-correlations | — | the POI regions never overlap their references | none |

## Issues

### 1. The output is not flipped to the ALICE η convention

The script writes the model's η grid unchanged, with Pb toward −η. The data, and the dN/dη output of `ALICE_pPb5TeV_dNchdeta_rapdep` since ece666b, use Pb toward +η. The reference windows are already mapped correctly into model coordinates, so only the written η needs the same flip, η → −η with the rows reversed.

Without the flip, the two p–Pb scripts write their results in opposite conventions. Notes.md says "apply a minus sign for all these cuts", which describes the reference windows but not the output.

### 2. Event weights use pooled pair counts

Each correlator ⟨Q_a Q_b*⟩/⟨N_a N_b⟩ uses the Q vectors and `totalN` pooled over the N_ev oversamples. Each event therefore carries an extra factor of about N_ev². This is the same problem fixed in `ALICE_run2_ch_vn` (52398c8) and `ALICE_run2_ch_vneta` (9df6597).

ALICE uses per-trigger associated yields over the event class, which is pair weighting. The fix would be the same as in 9df6597: per-event correlators weighted by n_a·n_b per oversample.

### 3. The model has no template-fit subtraction

ALICE subtracts a scaled 60–100% correlation and assumes that class has no flow. The model correlators are raw. Two things follow:
- **Non-flow:** the model's residual non-flow at the gaps used (≥ 1.5 units of η) is small, mostly resonance decays, and is further diluted by 1/N_ev from oversampling.
- **Peripheral flow:** if the 60–100% class has flow, the data's F·Y_peri term absorbs part of the genuine V_2,2, and the data come out lower than the model's raw v2.

The size of the second effect depends on F and on V_2,2 in the peripheral class. It is not computed here. The paper's appendix gives the spread across non-flow methods: standard, ZYAM and the improved template fit. A like-for-like comparison would apply the same template fit to model correlations. That needs model Y_peri, from the 60–100% class, with its F fitted from the dipole term.

### 4. Reference windows are smeared and data bins differ

- **Reference windows:** these are built from `np.interp` at 16 points over 0.1-wide bins centred on multiples of 0.1, which gives roughly 1:2:1 edge weights.
  - [2.9, 3.1] effectively covers [2.85, 3.15].
  - [0, 0.4] and [−0.4, 0] both include half of the η = 0 bin, so each effectively covers [−0.05, 0.45] or its mirror.

  The two TPC references are never correlated with each other, so no self-correlation arises. Summing exact bin-overlap fractions, as in 9df6597, would match the windows exactly.
- **Data bins:** they are 0.2 or 0.4 wide, with irregular bins near the detector edges: [1.9, 2.05] and [3.1, 3.4]. The model writes 0.1-wide bins, so it must be averaged over each data bin or interpolated after the flip. Nothing in the repository does this, and `genExpData_LHC.py` does not read this table.

### 5. Minor points

- `np.nan_to_num` silently turns a negative V_2,2 product into v2 = 0 before the jackknife. That biases the mean and the error in classes with few events.
- The POI regions use |η| = 1.5 as the boundary. ALICE uses 1.7, and there are no data between 0.8 and 1.9, so this does not affect any compared point.
- In Notes.md:
  - the 3×2PC formula reads V(η_a, η_b)V(η_b, η_c)/V(η_b, η_c), but it should be V(η_a, η_b)V(η_a, η_c)/V(η_b, η_c);
  - the FMD1,2 window is written as [4.8, 4.6];
  - the Fig. 1 detector windows are listed without stating that the per-region references are the ones from the email.
- Notes.md says "pT in TPC was extrapolated to 0 GeV". The paper applies a correction factor of about 0.86 to the mid-rapidity v2. Because the reference pT cancels in Eq. 5, the model's 0–4 GeV is the right match.

## Checks performed

- **Paper:** read the frame and direction statements, the centrality estimator, the template fit (Eq. 3), the 3×2PC (Eqs. 4–5) and the pT extrapolation.
- **References:** mapped the ALICE reference windows into model coordinates and compared them with the script's `etaRegions`.
- **Fixture:** called `calculate_vneta_3sub` directly with 300 noiseless events. They had an asymmetric v2(η), larger on the model's Pb side, a factorizing event-by-event magnitude s ∈ [0.7, 1.3] and a random plane. The output equals √⟨s²⟩·v2(η) at all checked η, from −4.7 to 3.0. The constant 1.7% offset from the population value equals the ratio of the sample to the population √⟨s²⟩ (1.0168).
- **Fixture location:** `/private/tmp/claude-503/s/523959820128/scratchpad/ppbvn/` (not in the repository).

No model events were run.

## Remaining uncertainties

- The size of the template-fit difference (issue 3) in model output.
- The bias from pooled weights (issue 2) depends on how much N_ev spreads in each class. In p–Pb, N_ev is large and varies widely, so the bias may be larger than in Pb–Pb.

## Follow-up: fixes

Changes in `analyze_vneta_3sub.py`:

- **η flip (issue 1):** the output is written with η → −η, with the rows reversed so η stays ascending. The header labels the column as η_lab in the ALICE convention, with the Pb-going direction at η > 0. The reference windows are unchanged, since they were already mapped into model coordinates.
- **Event weights (issue 2):** each V_n,n is now the event average of per-event correlators built from the pooled Q vectors. Each event is weighted by n_a·n_b, the number of pairs per oversample, using `two_particle_correlator` from the Pb–Pb vn(η) script.
- **Windows (issue 4):** the reference windows are summed with exact bin-overlap fractions (`window_weights`) instead of `np.interp`. The script exits if a window lies outside the η grid.
- **Negative values (issue 5):** a negative v_n² is written as −√|v_n²| with a warning, instead of being silently set to 0.
- **Unused argument:** the `dataRef` argument was removed.
- **Notes.md:** corrected the 3×2PC formula and the FMD1,2 window, and added the model conventions.
- **Both p–Pb scripts:** the flip in this script and in `ALICE_pPb5TeV_dNchdeta_rapdep/analyze_rapiditydistributions.py` now uses `0. - η`, so η = 0 is written as `0.000` instead of `-0.000`.

Not changed: there is still no template-fit subtraction for the model (issue 3), and the model is still not rebinned onto the data bins.

Checks (fixtures in `/private/tmp/claude-503/s/523959820128/scratchpad/ppbvn/`):

- **Fixture:** 600 noiseless events with an asymmetric v2(η), larger on the model's Pb side. Half the events have 10 oversamples and magnitude 0.03, the other half 1 oversample and magnitude 0.06. Every event has the same per-oversample count, so pair weighting gives every event equal weight. The targets use the exact windows.
- **New code:** matches the targets to 4 digits at ALICE η = −3.0, −2.0, −0.6, 0.2, 0.6, 2.0, 3.0 and 4.7. Each value appears at the flipped η, with the Pb side at +η.
- **Old code:** 36% low at every point. This comes from the N_ev² weighting combined with the anti-correlation of N_ev and flow built into the fixture.
- **End-to-end:** the script ran on a synthetic 400-event pickle through its normal command-line entry point. It exited with status 0, printed no warnings and wrote 4 class files, with η = 0 printed as `0.000`.
- **Rerun of the p–Pb dN/dη flip fixture:** after the `0. - η` change, the output prints `0.000`.
- **Style:** YAPF was applied to both scripts.
