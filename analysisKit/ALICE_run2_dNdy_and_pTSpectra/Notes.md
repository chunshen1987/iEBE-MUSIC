# Production of charged pions, kaons and (anti-)protons in Pb−Pb and inelastic pp collisions at √sNN = 5.02 TeV

[paper](https://arxiv.org/pdf/1910.07678)
[hepdata](https://www.hepdata.net/record/ins1759506)

Measurement of dNch/d\eta in PbPb collisions at 5.02 TeV
[paper](https://cds.cern.ch/record/2118084/files/ALICE_public_note-2015-008.pdf)
(published as [arXiv:1512.06104](https://arxiv.org/abs/1512.06104))

Measurement of mean $p_T$ in PbPb collisions at 5.02 TeV, from the Xe−Xe
$R_{AA}$ paper, which shows the Pb−Pb $\langle p_T \rangle$ for comparison
(Fig. 7, HEPData Table 8)
[paper](https://arxiv.org/pdf/1805.04399)
[hepdata](https://www.hepdata.net/record/ins1672790)

Measurement of antiparticle-to-particle yield ratios (chemical potentials) in PbPb collisions at 5.02 TeV
[paper](https://arxiv.org/pdf/2311.13332)
[hepdata](https://www.hepdata.net/record/ins2725426)

## Kinematic cuts
Centrality: V0A ($\eta \in [2.8, 5.1]$) + V0C ($\eta \in [-3.7, -1.7]$) amplitude.
Classes 0-5, 5-10, 10-20, ..., 80-90% (dN/dy, $\langle p_T \rangle$, spectra);
0-5, 5-10, 10-30, 30-50, 50-90% (ratios).

| Observable | Window | $p_T$ range |
|---|---|---|
| $\pi$, K, p dN/dy, $\langle p_T \rangle$, spectra | $\vert y \vert < 0.5$ | measured from 0.1 (π), 0.2 (K), 0.3 (p) to 20 GeV; dN/dy and $\langle p_T \rangle$ extrapolated to 0-∞ |
| $dN_{ch}/d\eta$ | $\vert \eta \vert < 0.5$ | extrapolated to $p_T = 0$ |
| charged $\langle p_T \rangle$ | $\vert \eta \vert < 0.8$ | 0-10 GeV, extrapolated below 0.15 GeV with a Hagedorn fit |
| $\pi^-/\pi^+$, $\bar{p}/p$ | $\vert y \vert < 0.5$ | 0.7-1.6 GeV ($\pi^-/\pi^+$), 0.5-3 GeV ($\bar{p}/p$), not extrapolated |

Tracks are reconstructed in $|\eta| < 0.8$; this is the detector acceptance,
not the observable window.

## Notes
- All measurements are for primary particles: feed-down from weak decays is subtracted.
- The identified dN/dy, $\langle p_T \rangle$ and spectra are for summed charges
  ($\pi^+ + \pi^-$, $K^+ + K^-$, $p + \bar{p}$).
- dN/dy and $\langle p_T \rangle$ are extrapolated to $p_T = 0$ with blast-wave fits;
  the extrapolated fractions are 3.7-5.8% (0-5%) to 8.6-10.7% (80-90%).
- The values from the tables are extracted from the paper pdf.
- The pT-differential spectra are downloaded from the hepdata. They are
  $(1/N_{ev}) d^2N/(dp_T dy)$, while `analyze_pTSpectra.py` writes the invariant
  yield $dN/(2\pi p_T dp_T dy)$.
- The antiparticle-to-particle ratios are not extrapolated to $p_T = 0$: each is
  the uncertainty-weighted average of the $p_T$-differential ratio in the
  window above. The HEPData row labelled $\pi^+$ is $\pi^-/\pi^+$.

## Model analysis (`analyze_dNdy_meanpT.py`)
- `pid_dN.dat`, `pid_meanpT.dat`: per species, in the toolkit $p_T$ window
  (`pT_min`-`pT_max`, default 0.05-4.05 GeV). $\langle p_T \rangle$ is weighted by the
  event yield, $\sum_i N_i \langle p_T \rangle_i / \sum_i N_i$, as for a
  centrality-class spectrum.
- `pid_ratios.dat`: $\pi^-/\pi^+$ and $\bar{p}/p$ in the ALICE centrality classes,
  as ratios of the class yields in the ALICE $p_T$ windows above, computed from the
  $p_T$-differential spectra.
- The toolkit $p_T$ window differs from the extrapolated data: with the default
  0.05-4.05 GeV, pion dN/dy is about 2-3% lower and pion $\langle p_T \rangle$ about
  1.5% higher than over 0-∞; kaons and protons change by about 1-2% or less.
  See `docs/2026-12-08-alice-dndy-pt-spectra-consistency.md`.
