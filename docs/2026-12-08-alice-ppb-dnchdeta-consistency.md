# ALICE p–Pb 5.02 TeV dNch/dη(η) script vs arXiv:2204.10210

## Scope

This note reviews `analysisKit/ALICE_pPb5TeV_dNchdeta_rapdep/analyze_rapiditydistributions.py` against ALICE, "System-size dependence of the charged-particle pseudorapidity density at √s_NN = 5.02 TeV for pp, p–Pb, and Pb–Pb collisions" (arXiv:2204.10210v2).

The data are HEPData ins2070408, Table 2: p–Pb, 7 centrality classes, 64 η bins each.

The review covers:
- the frame and beam-direction conventions through 3DMCGlauber, the hadronic_afterburner_toolkit and `fetch_Qnch_from_hdf5.py`;
- how `expDataDistill/genExpData_LHC.py` reads the table.

Provenance:
- iEBE-MUSIC: commit b806183, branch devGPU.
- hadronic_afterburner_toolkit: fc4a1c6.
- 3dMCGlauber: the local checkout at `/Users/gf8206/Desktop/codes/3dMCGlauber`.
- The paper was read from its PDF, decoded locally.

The η flip was added to the script afterwards (see issue 1). The model dN/dη chain (charged particles, all pT, 0.1-wide η bins, per-oversample average) is the same as for Pb–Pb. See [the Pb–Pb review](2026-12-08-alice-dnchdeta-rapdep-consistency.md).

## Conventions in the data (paper Sec. 2)

- **Frame:** the p–Pb results use η_lab, pseudorapidity in the laboratory frame. Because the beam energies are asymmetric, the NN centre-of-mass moves with y_CM = ±0.465 in the lab, toward the proton.
- **Beam direction:** in the published results the Pb ion travels toward positive η. Data from the reversed beam configuration were mirrored around η = 0. The central classes confirm this: dN/dη at η = +4.875 is 48.6, against 18.4 at −4.875 (0–5%).
- **Centrality:** "only the amplitude in the array on the lead-going side (V0A or V0C) is used". HEPData labels this `CENTV0A`, with V0A at 2.8 < η_lab < 5.1. The classes are 0–5, 5–10, 10–20, 20–40, 40–60, 60–80 and 80–100% of the visible cross section (a V0A and V0C coincidence).
- **Particles:** primary charged particles. The SPD yield is extrapolated to pT = 0.
- **Systematics:**
  - 2.7% over the SPD range, mostly correlated for |η| < 2;
  - forward (FMD): 6.4%, or 6.9% for η > 3.5, uncorrelated across η;
  - correlated normalization terms from event classification.

## Conventions in the model

- **Beam direction:** in 3DMCGlauber the projectile moves along +z (beam rapidity +y_beam) and the target along −z (`Glauber.cpp`, lines 1134 and 1173). With `Projectile = "p"` and `Target = "Pb"`, the Pb goes toward negative η.
- **Frame:** y_beam = acosh(√s/2m_p) is the same for both beams, so the hydro and the particle samples are in the NN centre-of-mass frame.
- **Rapidity shift:** `rapidity_shift.dat` from 3DMCGlauber is non-zero only for photon–nucleus (UPC) energy sampling (`Glauber.cpp:167`).
  - The toolkit applies a Lorentz boost y → y + `rapidity_shift` to every particle (`particleSamples::boostParticles`).
  - The default is `rapidity_shift = 0` (`parameters_dict_master.py:876`).
  - The configs document the value as 0.5·ln(Z_P·A_T/(A_P·Z_T)). For p+Pb that is +0.465, which boosts the model to the lab frame of the ALICE data with Pb toward −η.
- **Centrality in the model:** the script uses `ALICE_V0A_eta_-5p1_-2p8_pT_0_4`, the charged count in −5.1 < η < −2.8, which is the Pb-going side in model orientation. This matches the ALICE V0A acceptance only if the toolkit ran with `rapidity_shift = +0.465`. In the CM frame, the V0A sits at 3.27 < |η_cms| < 5.57.

## What agrees

| Item | Paper / HEPData | Script | Status |
|---|---|---|---|
| Observable | primary charged dNch/dη, all pT | charged particles from the afterburner, no pT cut on the yield | consistent |
| Centrality classes | 0–5, 5–10, 10–20, 20–40, 40–60, 60–80, 80–100% | the same | consistent |
| Centrality estimator | Pb-side V0 amplitude | Pb-side charged count in the V0A window (model orientation) | consistent, provided issue 1 is handled |
| Event averaging | per-event mean | equal-weight mean of per-oversample densities | consistent |
| `genExpData_LHC.py` row offsets | data blocks at lines 14, 84, …, 364 | `skiprows` = 13, 83, …, 363, 64 rows, 0–80% | consistent |

## Issues

### 1. The frame and orientation conventions were not documented (resolved)

**Confirmed by the user (2026-12-08):** the default p–Pb run uses `rapidity_shift = +0.465` in the toolkit, with p as the projectile and Pb as the target. The model output is therefore already in the ALICE lab frame, with Pb toward −η. To compare with the data, flip the sign of η. These conventions are now in `analysisKit/ALICE_pPb5TeV_dNchdeta_rapdep/Notes.md`.

**Follow-up:** `analyze_rapiditydistributions.py` now applies the flip. It writes η → −η, with the rows reversed so η stays ascending, and its output headers label the column as η_lab in the ALICE convention (Pb-going direction at η > 0). Checked on a synthetic asymmetric 300-event pickle through the normal entry point: all 14 output files (dN/dη and dE_T/dη, 7 classes) are exact mirror images of the old output, ascending in η, with the Pb side now at +η. Model outputs from before this change are in model orientation and must not be compared with the new ones without a flip.

The original analysis follows. It still applies to runs without the boost.

ALICE presents p–Pb dN/dη in the lab frame with Pb at +η. The model output is in the NN CM frame with Pb at −η, unless the run sets `rapidity_shift = 0.465`. Nothing in the repository closes this gap:
- the script writes the model's η grid unchanged;
- `genExpData_LHC.py` stores the data as published;
- no p–Pb 5.02 TeV config in `config/` sets the shift.

The `Notes.md` instruction to "apply a minus sign" handles the orientation but not the frame.

A toy estimate shows how much this matters. It used a boost-invariant blast wave for π, K and p, weighted by an asymmetric rapidity profile, and compared exact dN/dη_lab with alternatives:

| Treatment | Error vs exact boost |
|---|---|
| No frame change | 5–23%; −8% at η_lab = 0 and about ±20% at \|η_lab\| = 4.5 |
| η-histogram shift: η_lab = η_cms + 0.465 | up to 7%, around \|η_lab\| ≈ 1 |

The η shift fails because the Jacobian dip at low pT sits at η = 0 of whatever frame η is computed in. Only a boost of the particles moves it correctly.

The correct procedure is:
1. Run the toolkit with `rapidity_shift = +0.465` for `Projectile = "p"`, `Target = "Pb"`.
2. Compare the model at −η_data.

The boost also places the model's V0A window at the ALICE acceptance. ALICE's other p–Pb mid-rapidity cuts are also in η_lab, so the boosted output suits them too. Any observable that ALICE quotes in the CM frame would then need its own window.

### 2. The η binning differs

The data bins are 0.1 wide for |η| ≲ 1.9 and 0.25 wide further forward. Near the SPD–FMD overlap they are irregular, 0.13–0.21, with edges at ±1.91, ±2.04 and ±2.25. Elsewhere the edges sit at multiples of 0.1, while the model bins are centred on multiples of 0.1.

The model therefore has to be averaged over each data bin, weighting its bins by overlap, or interpolated. This is done after the boost and the sign flip. Nothing in the repository does it.

### 3. Systematic uncertainty treatment in `genExpData_LHC.py`

This is the same problem as for Pb–Pb. Every HEPData systematic is treated as fully correlated across η. According to the paper:
- the mid-rapidity systematic (about 2.9–3.1% in HEPData) is mostly correlated;
- the forward FMD systematic (6.3–6.6%) is uncorrelated across η.

The correlated normalization terms from event classification are not in the table.

### 4. Minor points

- **Centrality estimator:** ALICE used the Pb-side array in both beam configurations. That is V0A (2.8 < η_lab < 5.1) for Pb at +η, but V0C (1.7 < η_lab < 3.7 after mirroring) for the reversed configuration. The model uses only the V0A acceptance. The difference should be small for percentile ranking, but it has not been checked.
- **80–100% class:** this class is sensitive to the trigger efficiency (V0A and V0C coincidence, the visible cross section). The model takes percentiles of its own simulated sample. `genExpData_LHC.py` already excludes 80–100%.
- **`Notes.md`:** it lacked the frame, the shift, the `Projectile`/`Target` dependence and the systematics. It now documents all of them, including the η flip.

## Checks performed

- **Paper:** read the frame, beam-direction, centrality and systematics statements.
- **HEPData:** confirmed that the Pb side is at +η in central classes and that the data are not symmetrised. 64 non-overlapping bins span −5 to 5.
- **3DMCGlauber:** traced the projectile and target directions and the `rapidity_shift.dat` writer.
- **Toolkit:** traced the `rapidity_shift` boost.
- **Configs:** searched them for p–Pb shift settings.
- **`genExpData_LHC.py`:** checked the row offsets.
- **Frame toy:** compared exact boost, η shift and no shift. It is at `/private/tmp/claude-503/s/523959820128/scratchpad/pairest/` (inline script, not in the repository).

No model events were run.

## Remaining uncertainties

- The p–Pb production config with `rapidity_shift = 0.465` is not in the repository. The convention is confirmed by the user, not from a checked-in config.
- The size of the error in the frame toy depends on the assumed spectra and rapidity profile. The ordering is robust: exact boost, then η shift, then no shift.
