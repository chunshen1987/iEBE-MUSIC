# Centrality dependence of the pseudorapidity density distribution for charged particles in Pb–Pb collisions at √sNN = 5.02TeV

[paper](https://arxiv.org/pdf/1612.08966)

[hepdata](https://www.hepdata.net/record/ins1507090)

## Kinematic cuts
Centrality: V0A ($\eta \in [2.8, 5.1]$) + V0C ($\eta \in [-3.7, -1.7]$) amplitude,
classes 0-5, 5-10, 10-20, ..., 80-90%

Particles: primary charged particles, all $p_T$ (no $p_T$ cut)

$\eta$ range: $-3.5 < \eta < 5$, in bins of width 0.25
- SPD tracklets for $|\eta| < 2$, FMD for $-3.5 < \eta < -1.8$ and $1.8 < \eta < 5$
- SPD and FMD averaged in the overlap region $1.8 < |\eta| < 2$

## Notes
- Symmetrised data: the result is symmetrised around $\eta = 0$. The 14 points
  at $-3.5 < \eta < 0$ in each centrality class equal the points at
  $0 < \eta < 3.5$ (checked for all 10 classes). The points at
  $-5 < \eta < -3.5$ shown in the paper are reflections of $3.5 < \eta < 5$
  and are not in HEPData. Each class has 20 independent points, not 34. Use
  only $\eta > 0$ in fits, and symmetrise the model, $(f(\eta) + f(-\eta))/2$.

- Systematic uncertainties (paper, Sec. 4):
  - mid-rapidity (SPD): 2.6% at $\eta = 0$ and 2.9% at $\eta = 2$, mostly
    correlated over $|\eta| < 2$
  - forward (FMD): uncorrelated across $\eta$; 6.4%, and 6.9% for $\eta > 3.5$
  - HEPData gives one systematic per point: 2.4-3.5% for $|\eta| < 2$, 4.5%
    for $2 < |\eta| < 3.5$ (6.4%/√2 after symmetrisation), and 6.6% for
    $\eta > 3.5$
  - centrality definition: 0.5% (0-5%) to 9% (80-90%), fully correlated within
    a class; listed as `SYS Centrality` in the HEPData block headers
  - EM contamination: 4% for 70-80% and 80-90% (block headers)

- `expDataDistill/genExpData_LHC.py` loads all 34 points of the 0-80% classes,
  which counts $|\eta| < 3.5$ twice. Its `computeCovarianceMatrix` treats every
  systematic as 100% correlated across $\eta$. This contradicts the
  uncorrelated FMD systematic, and it leaves out the centrality and EM terms.
  A block model would be: correlated within $|\eta| < 2$, uncorrelated for
  $|\eta| > 2$, plus a class-wide centrality term.

## Model analysis
- `dNch/deta` comes from column 1 of `particle_9999_dNdeta_pT_0.2_3.dat`
  (`fetch_Qnch_from_hdf5.py`). Despite the file name, the yield column has no
  $p_T$ cut: the toolkit's 0.2-3 GeV window applies only to the vn, <pT> and
  count columns. So the model dNch/deta is the all-$p_T$ charged-particle
  density, as in the data.
- `rap_type = 0`: pseudorapidity. Bins are 0.1 wide, centred on
  `linspace(-7, 7, 141)`. The yield is per oversampled event.
- Weak decays are off by default (no `_weakFD` suffix), so charged
  $\Sigma$, $\Xi$ and $\Omega$ count as primaries. This matches the ALICE
  primary-particle definition.
- Binning: the model's 0.1-wide bins must be averaged, weighted by their
  overlap, or interpolated onto the 0.25-wide data bins before comparing.
  Nothing in this repository does this yet.
- Centrality uses the charged counts in the V0A and V0C windows, with
  $0 < p_T < 4$ GeV, instead of the V0 amplitude. Percentiles are taken over
  the simulated sample, which assumes a minimum-bias sample; otherwise set
  `dNcutList`.
- Events are averaged with equal weights. The error is the standard error of
  the mean.
- ALICE primary charged particles include e$^\pm$ from $\pi^0$ and $\eta$
  Dalitz decays. The model contains only the charged particles from the
  afterburner. This is estimated at about 1%, below the 2.6% systematic, and
  has not been checked.
- `dET/deta` (all hadrons, all $p_T$; $E_T = (E \mp m_N)\sin\theta$ for
  baryons and antibaryons) has no data counterpart in this folder.

Review: `docs/2026-12-08-alice-dnchdeta-rapdep-consistency.md`
