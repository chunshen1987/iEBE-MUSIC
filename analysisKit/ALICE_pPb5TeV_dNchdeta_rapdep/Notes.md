# System-size dependence of the charged-particle pseudorapidity density at √sNN = 5.02TeV for pp, p–Pb, and Pb–Pb collisions

[paper](https://arxiv.org/pdf/2204.10210v2)

[hepdata](https://www.hepdata.net/record/ins2070408)

## Kinematic cuts
Frame: p-Pb results are given in the laboratory frame ($\eta_{\rm lab}$). The
nucleon-nucleon centre-of-mass moves with $|y_{\rm CM}| = 0.465$ toward the
proton.

Direction: ALICE defines positive $\eta_{\rm lab}$ as the Pb-going direction.
Data from the reversed beam configuration were mirrored around $\eta = 0$.

Centrality: amplitude of the V0 array on the Pb-going side (HEPData `CENTV0A`,
V0A at $2.8 < \eta_{\rm lab} < 5.1$), classes 0-5, 5-10, 10-20, 20-40, 40-60,
60-80, 80-100% of the visible cross section (V0A and V0C coincidence)

Particles: primary charged particles, all $p_T$ (SPD extrapolated to
$p_T = 0$)

$\eta$ range: $-5 < \eta_{\rm lab} < 5$, 64 bins per class: 0.1 wide for
$|\eta| \lesssim 1.9$, 0.25 wide forward, and irregular widths near the
SPD-FMD overlap (edges at $\pm 1.91$, $\pm 2.04$, $\pm 2.25$)

## Model conventions (default p-Pb run)
- 3DMCGlauber: `Projectile = "p"` (moving to $+z$) and `Target = "Pb"`
  (moving to $-z$). In the simulations, Pb goes toward negative $\eta$.
- hadronic_afterburner_toolkit: `rapidity_shift = +0.465`
  ($= 0.5\ln(Z_P A_T/(A_P Z_T))$ for p+Pb). Every particle is Lorentz-boosted
  by $y \to y + 0.465$, so the model output is in the ALICE laboratory frame,
  with Pb toward $-\eta$.
- Comparison with data: flip the sign of $\eta$. The model value at $\eta$ is
  compared with the data at $\eta_{\rm lab} = -\eta$; equivalently,
  $dN/d\eta_{\rm data}(\eta) \leftrightarrow dN/d\eta_{\rm model}(-\eta)$.
  `analyze_rapiditydistributions.py` applies this flip: it writes
  $\eta \to -\eta$ (rows reversed, $\eta$ ascending), so its output files
  `ALICE_dNdeta_C*.txt` and `ALICE_dETdeta_C*.txt` are in the ALICE convention,
  with the Pb-going direction at $\eta > 0$. Do not flip them again.
- Centrality: the script uses `ALICE_V0A_eta_-5p1_-2p8_pT_0_4`, the charged
  count in $-5.1 < \eta < -2.8$. With the boost and the model orientation,
  this is the ALICE V0A acceptance on the Pb-going side.
- If `rapidity_shift` is 0, or if `Projectile`/`Target` are swapped, these
  conventions do not hold. With no boost, the model is in the centre-of-mass
  frame. Shifting the $\eta$ histogram by 0.465 does not replace the boost: a
  toy shows errors up to 7% near $|\eta| \approx 1$, because the low-$p_T$
  Jacobian dip stays at $\eta = 0$ of the frame in which $\eta$ is computed.

## Notes
- The model $dN_{ch}/d\eta$ is the all-$p_T$ charged-particle density per
  oversampled event, in 0.1-wide bins centred on multiples of 0.1. After the
  sign flip (done in the script), it must be averaged over the data bins
  (weighted by overlap) or interpolated onto them.
- The p-Pb data are not symmetrised, so all 64 points per class are
  independent.
- Systematic uncertainties (paper, Sec. 3):
  - mid-rapidity (SPD): 2.7%, mostly correlated over $|\eta| < 2$; about 3% per
    point in HEPData
  - forward (FMD): 6.4%, and 6.9% for $\eta > 3.5$, uncorrelated across
    $\eta$; 6.3-6.6% per point in HEPData
  - correlated normalization from event classification (not in the table)
- `expDataDistill/genExpData_LHC.py` reads 0-80% (64 points each) and treats
  every systematic as fully correlated across $\eta$. This contradicts the
  uncorrelated FMD systematic.
- In the reversed beam configuration, ALICE took centrality from V0C (the
  Pb-going side, $1.7 < \eta_{\rm lab} < 3.7$ after mirroring); the model uses
  the V0A acceptance only.
- The 80-100% class depends on the trigger efficiency; percentiles in the
  model come from the simulated sample.

Review: `docs/2026-12-08-alice-ppb-dnchdeta-consistency.md`
