# Measurements of long-range two-particle correlation over a wide pseudorapidity range in p–Pb collisions at √sNN = 5.02 TeV

[paper](https://arxiv.org/pdf/2308.16590v3)

[hepdata](https://www.hepdata.net/record/ins2693248)

## Kinematic cuts
Frame: $\eta$ is in the laboratory frame, and positive $\eta$ points in the
Pb-going direction.

Centrality: V0A amplitude ($2.8 < \eta < 5.1$, Pb-going side); classes 0-5,
5-10, 10-20, 20-40%. Template-fit peripheral class: 60-100%.

Particles: charged, $p_T > 0$. The mid-rapidity $v_2$ (TPC trigger
$0.2 < p_T < 3$ GeV) is extrapolated to $p_T = 0$ (factor about 0.86); the FMD
has no $p_T$ cut and is corrected to primary particles.

Detectors: TPC $|\eta| < 0.8$, FMD1,2 $1.7 < \eta < 5.1$, FMD3
$-3.4 < \eta < -1.7$.

Method: template fit (Eq. 3) to remove non-flow, assuming no flow in the
60-100% template, then the 3x2PC method (Eq. 5):
[[ v_n(\eta_a) = \sqrt{\frac{V_{n, n}(\eta_a, \eta_b) V_{n, n}(\eta_a, \eta_c)}{V_{n, n}(\eta_b, \eta_c)}} ]]

Example detector windows from Fig. 1:
TPC-FMD1,2: ($\eta \in [-0.8, 0.8]$) vs. ($\eta \in [2.9, 3.1]$)
TPC-FMD3: ($\eta \in [-0.8, 0.8]$) vs. ($\eta \in [-3.1, -2.9]$)
FMD1,2-FMD3: ($\eta \in [4.6, 4.8]$) vs. ($\eta \in [-3.1, -2.9]$)

Reference windows used for $v_2(\eta)$ (email exchange with Yuko Sekiguchi,
ALICE convention):
- Reference bins for mid-rapidity $(-0.8 < \eta < 0.8)$ are $-3.1 < \eta < -2.9$ and $2.9 < \eta < 3.1$
- Reference bins for forward rapidity $(\eta > 1.7)$ are $-0.4 < \eta < 0$ and $-3.1 < \eta < -2.9$
- Reference bins for backward rapidity $(\eta < -1.7)$ are $0 < \eta < 0.4$ and $2.9 < \eta < 3.1$

## Model analysis (`analyze_vneta_3sub.py`)
- Default p-Pb run: p is the projectile ($+z$) and Pb the target ($-z$), and
  the toolkit boosts the particles to the ALICE laboratory frame
  (`rapidity_shift = +0.465`). In the simulations, Pb goes toward negative
  $\eta$.
- The reference windows are the ALICE windows with $\eta \to -\eta$: refs 3 and
  4 ($[-3.1, -2.9]$, $[2.9, 3.1]$) for $|\eta| < 1.5$; refs 2 and 4 ($[0, 0.4]$,
  $[2.9, 3.1]$) for $\eta < -1.5$ (Pb-going); refs 1 and 3 ($[-0.4, 0]$,
  $[-3.1, -2.9]$) for $\eta > 1.5$ (p-going).
- Centrality uses `ALICE_V0A_eta_-5p1_-2p8_pT_0_4`, which is V0A on the
  Pb-going side in model coordinates.
- The output is written with $\eta \to -\eta$ (rows reversed, $\eta$
  ascending), in the ALICE convention with the Pb-going direction at
  $\eta > 0$. Do not flip it again.
- Reference windows are summed over the 0.1-wide $\eta$ bins with exact
  bin-overlap fractions.
- Each $V_{n,n}$ is the event average of per-event correlators (from the flow
  vectors pooled over the oversamples), weighted by the number of pairs per
  oversample $n_a n_b$.
- A negative $v_n^2$ is written as $-\sqrt{|v_n^2|}$, with a warning.
- The model correlators have no template-fit subtraction. If the 60-100% class
  has flow, the data's subtraction lowers the measured $v_2$ relative to the
  model's raw $v_2$; this has not been quantified.
- The data bins are 0.2-0.4 wide, irregular near the detector edges; the model
  must be averaged over them or interpolated onto them.

Review: `docs/2026-12-08-alice-ppb-vneta-consistency.md`
