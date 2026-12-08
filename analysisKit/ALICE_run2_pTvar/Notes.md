# System size and energy dependence of the mean transverse momentum fluctuations at the LHC 

[paper](https://arxiv.org/pdf/2411.09334)
[hepdata](https://www.hepdata.net/record/ins2848476)

## Kinematic cuts
Centrality: V0A + V0C
Charged hadrons: $|eta| < 0.8$ and $p_T \in [0.15, 2.0]$ GeV

## Notes
- No rapidity gap between the particle pairs
- Estimator (paper Eqs. 3-6): event-wise pair average of
  $(p_{T,i} - \langle\langle p_T \rangle\rangle)(p_{T,j} - \langle\langle p_T \rangle\rangle)$, $i \ne j$,
  averaged over events with equal weights; $\langle\langle p_T \rangle\rangle$ is the
  event average of the event-wise mean $p_T$
- The analysis is done in narrow intervals of the V0 multiplicity and plotted vs
  $\langle dN_{ch}/d\eta \rangle$ in $|\eta| < 0.8$, $0.15 < p_T < 2$ GeV (46 bins in Pb-Pb)

## Model analysis (`analyze_pTfluct.py`)
- Equal event weights, as in the paper (do not use pair weights here).
- $\langle p_T \rangle$ is subtracted in narrow V0 multiplicity intervals inside each
  centrality class (equal-count quantiles, `subBinWidth` = 1% wide), and the
  covariance in each interval is normalized by $(n - 1)$. This removes the
  variation of $\langle p_T \rangle$ with multiplicity within a class, which
  would otherwise add about 3-5% to the correlator in 10%-wide classes.
- The correlator is the product of the mean $p_T$ in $0 < \eta < 0.8$ and
  $-0.8 < \eta < 0$, so only pairs across $\eta = 0$ enter; the paper uses all
  pairs in $|\eta| < 0.8$. All pairs would need $\sum p_T^2$ per event, which
  the database does not store. A blast-wave toy with resonance decays shows
  that same-half decay pairs correlate positively and cross-half pairs
  negatively. At full strength, as in data, the cross-half estimator is lower by
  about 1-3% (0-5%), 0.5-1.5% (30-40%) and 0.3-0.8% (60-70%) in
  $\sqrt{C}/\langle\langle p_T \rangle\rangle$. Long-range decorrelation
  adds at most 0.3%. HBT, local conservation and minijets are not included,
  so these are lower bounds.
- Each hydro event pools its oversamples, so short-range correlations within one
  oversample enter with weight about $1/N_{ev}$. The model is therefore about
  1-2% low against the data in central collisions (less elsewhere), and
  switching it to all pairs would change it by only about
  $(R_{all} - R_x)/N_{ev}$ (about 0.4% in central collisions).
- The second output column is $dN_{ch}/d\eta$ in $|\eta| < 0.8$,
  $0.15 < p_T < 2$ GeV (count / 1.6), for interpolating onto the HEPData x axis.
  Whether the HEPData x axis is the all-$p_T$ density is not confirmed: its top
  bin (1863) is close to the all-$p_T$ 0-5% value.
- A negative correlator is written as $-\sqrt{|C|}/\langle\langle p_T \rangle\rangle$.

Review: `docs/2026-12-08-alice-pTvar-consistency.md`
