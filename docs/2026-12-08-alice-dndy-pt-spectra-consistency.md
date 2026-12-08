# ALICE Pb–Pb 5.02 TeV dN/dy, ⟨pT⟩ and spectra: model analysis vs. measurements

## Scope

This note checks the analysis scripts in `analysisKit/ALICE_run2_dNdy_and_pTSpectra/`
against the ALICE measurements listed in its `Notes.md`:

- `analyze_dNdy_meanpT.py` writes `pid_dN.dat`, `pid_meanpT.dat` and `ET.dat`.
- `analyze_pTSpectra.py` writes `pTSp_{ChargedHadron,pion,kaon,proton}_C<cen>.dat`.

Both scripts read the pickle that `analysisKit/fetch_Qnch_from_hdf5.py` writes,
which in turn reads the hadronic_afterburner_toolkit outputs. The data files in
the folder feed the Bayesian data vector built by `expDataDistill/genExpData_LHC.py`,
so that script is covered too.

Collision system: Pb–Pb at √s_NN = 5.02 TeV. References:

| Observable | Reference | Data file(s) |
|---|---|---|
| π, K, p dN/dy and ⟨pT⟩ | ALICE, PRC 101 (2020) 044907, arXiv:1910.07678, HEPData ins1759506 | `PbPb5020_ALICE_*_dNdy.dat`, `PbPb_5020_meanpT_*.txt` |
| π, K, p pT spectra | same, HEPData Tables 1, 3, 5 | `HEPData-ins1759506-v1-Table_{1,3,5}.csv` |
| dNch/dη | ALICE, PRL 116 (2016) 222302, arXiv:1512.06104 | `dNch_deta_ALICE.dat` |
| charged ⟨pT⟩ | ALICE, PLB 788 (2019) 166, arXiv:1805.04399 (Xe–Xe paper with Pb–Pb comparison), HEPData ins1672790 Table 8 | `PbPb_ch_meanpT.dat`, `HEPData-ins1672790-v3-Table_8.csv` |
| antiparticle/particle ratios | ALICE, arXiv:2311.13332, HEPData ins2725426 | `HEPData-ins2725426-v1-Ratios_{1..5}.csv` |

## What the experiments measure (from the paper text)

Quotes were extracted from the arXiv PDFs.

- **1910.07678.** Results are for primary particles, i.e. particles with
  τ > 1 cm/c. Feed-down from weak decays is removed with DCA_xy template fits.
  The rapidity window is |y| < 0.5. Centrality comes from the V0 amplitude
  (V0A + V0C), in classes 0–5, 5–10, 10–20, …, 80–90%. Table 4 lists
  dN/dy and ⟨pT⟩ for **summed charges**, π⁺+π⁻, K⁺+K⁻ and p+p̄; the 0–5%
  pion value is 1699.80. These are "determined … using an extrapolation to
  pT = 0" from Boltzmann–Gibbs blast-wave fits. The extrapolated fractions are
  5.84/5.20/3.72% (π/K/p) at 0–5% and 8.63/9.36/10.73% at 80–90%. Pions are
  measured from 0.1 GeV/c, kaons from 0.2 and protons from 0.3, up to 20 GeV/c.
  The HEPData spectra are `(1/Nev) d²N/(dpT dy)` in (GeV/c)⁻¹ for summed
  charges. They are **not** invariant yields.
- **1805.04399.** Primary charged particles in |η| < 0.8. Fig. 7 and Table 8
  give "⟨pT⟩ in the range from 0–10 GeV/c". The spectra "are extrapolated
  down to pT = 0 by fitting a Hagedorn function in the range
  0.15 < pT < 1 GeV/c". The extrapolated yield is 8% (11%) at 0–5% (70–80%).
- **2311.13332.** |y| < 0.5, V0 centrality in classes 0–5, 5–10, 10–30,
  30–50 and 50–90%. Residual weak-decay contamination is removed. Each ratio is
  "the average weighted with the total uncorrelated uncertainties of the
  pT-differential ratios" over 0.5 ≤ pT < 3 GeV/c for p̄/p and
  0.7 ≤ pT < 1.6 GeV/c for π⁻/π⁺. The ratios are **not** extrapolated to
  pT = 0. The HEPData row labelled "π⁺" is the π⁻/π⁺ ratio.
- **1512.06104** (abstract only): dNch/dη in |η| < 0.5, 0–80%,
  1943 ± 54 at 0–5%.

## What the model side computes (code reading)

Producer chain, with the default `hadronic_afterburner_toolkit_dict` in
`config/parameters_dict_master.py:840` and toolkit `fc4a1c6`:

- Identified-particle dN/dy and ⟨pT⟩ come from
  `particle_{pid}_vndata_y_-0.5_0.5.dat`
  (`fetch_Qnch_from_hdf5.py:561-566`). The toolkit counts particles with
  `rap_min < y < rap_max` and `pT_min < pT < pT_max`
  (`single_particleSpectra.cpp:796-800`), which by default is 0.05–4.05 GeV.
  dN/dy and ⟨pT⟩ are both computed in that window. They are given per species
  (π⁺ and π⁻ separately), for each event, averaged over the hadronic oversamples.
- Charged Nch and ⟨pT⟩ come from `particle_9999_vndata_eta_-0.5_0.5.dat`. For
  charged hadrons the toolkit forces pseudorapidity, |η| < 0.5, in the same pT
  window.
- The spectra come from `particle_{pid}_vndata_diff_{y,eta}_-0.5_0.5.dat`.
  Their column is `dN/(2π pT dpT dy)`, divided by the in-bin mean pT. The
  script sums the two charges of each species and averages over events with
  equal weight. The pT abscissa is a global grid, `linspace(round(first), round(last), npT)`.
- Centrality is the percentile of the charged-hadron multiplicity in
  2.8 < η < 5.1 plus −3.7 < η < −1.7. These are the V0A and V0C acceptances.
- Weak decays: `weakFDFlag = False` in the producer, and
  `resonance_weak_feed_down_flag = 0` in the toolkit. With the default UrQMD
  afterburner, the analysed particles therefore exclude weak-decay feed-down.
  This matches ALICE's primary-particle definition. This is an inference from
  the code; no run was made.

## Findings

### Consistent

1. **Rapidity windows.** π/K/p use |y| < 0.5, matching 1910.07678 and
   2311.13332. Nch uses |η| < 0.5, matching 1512.06104.
2. **Centrality.** Classes are defined by multiplicity in the V0A and V0C
   η ranges, as in all four papers. The model uses charged-hadron counts in
   place of the V0 amplitude, which is the usual approximation. The default
   bins 0–5, 5–10, 10–20, …, 80–90 match 1910.07678. The first nine rows of
   `dNch_deta_ALICE.dat` match 0–80%, and `genExpData_LHC.py` only uses those
   (`dNcenCut = 9`).
3. **Primary particles.** There is no weak feed-down on the model side
   (inference, see above).
4. **Event normalization.** Yields and spectra are plain averages over events,
   matching the experiments' (1/N_ev) normalization.
5. **Species convention in the data vector.** `genExpData_LHC.py:49-72`
   divides the summed ALICE dN/dy by 2, which gives the charge average. This
   is consistent with a model value of (π⁺ + π⁻)/2 built from the per-species
   columns of `pid_dN.dat`. The ⟨pT⟩ files are used unchanged, which is right,
   since ⟨pT⟩ of the sum is close to that of each charge at the LHC.

### Inconsistencies and issues

1. **Spectrum units (intended, no change).** `analyze_pTSpectra.py` writes
   the invariant yield `dN/(2π pT dpT dy)`, whereas the HEPData tables are
   `(1/Nev) d²N/(dpT dy)`. The author confirmed that the invariant yield is
   intended. When the model is plotted against these tables, the factor
   2π pT and the data binning (finer, up to 20 GeV) need to be accounted for.
2. **pT window: 0.05–4.05 GeV in the model vs. extrapolated 0–∞ in the data
   (low–medium).** The size was estimated from the measured HEPData spectra.
   Fractions are of the published extrapolated dN/dy. The part below
   0.05 GeV comes from a linear extrapolation of (dN/dpT)/pT from the two
   lowest data points; it is reliable for pions and crude for K and p. The
   part above 4.05 GeV is the measured spectrum, which includes the hard
   component that hydro lacks, so it is an upper bound for the model.

   | species, centrality | missing pT < 0.05 | missing pT > 4.05 | dN/dy window/full | ⟨pT⟩ window/full |
   |---|---|---|---|---|
   | π 0–5% | 1.9% | 0.06% | 0.981 | 1.013 |
   | π 70–80% | 2.7% | 0.11% | 0.972 | 1.015 |
   | K 0–5% | 0.4% | 0.2% | 0.994 | 0.995 |
   | K 70–80% | 0.7% | 0.4% | 0.989 | 0.984 |
   | p 0–5% | 0.1% | 0.7% | 0.992 | 0.984 |
   | p 70–80% | 0.4% | 0.4% | 0.992 | 0.989 |

   The biggest effects are on pions: dN/dy comes out about 2–3% low and ⟨pT⟩
   about 1.5% high in the model's window. That is a third to a half of the
   ALICE systematic uncertainty, which is 4–7% on pion dN/dy and 3–6% on pion
   ⟨pT⟩. Charged Nch and ⟨pT⟩ move the same way, but less, because the
   dη/dy Jacobian suppresses low pT. Several published parameter sets
   (`config/arXiv_2408.00537`, `arXiv_2410.22160`, …) set `pT_min = 0`, which
   removes the low-pT part; for those the cut depends on the run
   configuration.
3. **Charged ⟨pT⟩ definition (low).** The reference is 0–10 GeV, extrapolated
   to 0, in |η| < 0.8. The model uses the toolkit window in |η| < 0.5. The
   η-window difference is small near mid-rapidity. The pT window is covered
   in item 2. `Notes.md` calls 1805.04399 a Pb–Pb ⟨pT⟩ paper; it is the
   Xe–Xe R_AA paper, which shows Pb–Pb ⟨pT⟩ for comparison.
4. **Event weighting of ⟨pT⟩ (low).** `calculate_pid_meanpT` averages the
   per-event ⟨pT⟩ with equal weights. ALICE's ⟨pT⟩ comes from the
   class-summed spectrum, Σᵢ Nᵢ⟨pT⟩ᵢ / Σᵢ Nᵢ. The two differ by
   cov(N, ⟨pT⟩)/(⟨N⟩⟨pT⟩) within a class. That difference is usually small in
   5–10% bins, but it is not zero, and it is largest in peripheral bins.
   **Fixed:** see "Changes" below.
5. **p̄/p ratio (medium).** `Notes.md` says the ratios "are extrapolated to
   pT = 0", but they are pT-differential averages over 0.5–3 GeV
   (p̄/p) and 0.7–1.6 GeV (π⁻/π⁺). Their centrality classes (10–30, 30–50,
   50–90) do not match the analysis bins here, and no script in this folder
   produces a model p̄/p. `genExpData_LHC.py:133-149` does put the five ratios
   into the data vector, so the model value must come from somewhere else.
   That should be a p̄/p over 0.5–3 GeV in those five classes. Because ALICE
   finds the ratio flat in pT, a pT-integrated model ratio is a reasonable
   approximation. **Fixed:** see "Changes" below.
6. **`Notes.md` kinematics (low).** "Particle of interest: |η| < 0.8" is the
   track acceptance. The observables are |y| < 0.5 for π/K/p and p̄/p,
   |η| < 0.5 for dNch/dη, and |η| < 0.8 for charged ⟨pT⟩. **Fixed**, together
   with the ratio description and the Xe–Xe paper attribution.
7. **Minor code items.**
   - `pid_dN.dat` has no error on the summed (π⁺ + π⁻) yield. Summing the
     columns in quadrature ignores the event-by-event correlation, so the sum
     should be taken per event.
   - The centrality selection uses `> low`, which drops the
     lowest-multiplicity event from 90–100%.
   - About 900 lines of flow functions in `analyze_dNdy_meanpT.py` are never
     called.
   - `ET.dat` has no matching data in this folder.

## Changes (2026-12-08)

`analyze_dNdy_meanpT.py`:

- **Yield-weighted ⟨pT⟩.** `calculate_pid_meanpT` now writes
  Σᵢ Nᵢ⟨pT⟩ᵢ / Σᵢ Nᵢ for the charged and identified columns of
  `pid_meanpT.dat`, using the per-event yields from `pid_dN.dat`. The
  statistical error uses the delta method for a ratio of means,
  var(R) = var(a − R b)/(n⟨b⟩²), in the new helper `ratio_of_means`. Before,
  the file held the unweighted mean of the per-event ⟨pT⟩. The file format
  is unchanged.
- **Antiparticle-to-particle ratios.** The new output `pid_ratios.dat`
  holds π⁻/π⁺ over 0.7–1.6 GeV and p̄/p over 0.5–3 GeV, in |y| < 0.5 and
  in the ALICE classes 0–5, 5–10, 10–30, 30–50 and 50–90%. Each ratio is
  Σᵢ Nᵢ(anti)/Σᵢ Nᵢ(particle), computed from the per-event spectra
  `{pid}_pTArr`. Bin yields are taken as spectrum × bin-centre pT; the bin
  width and 2π cancel in the ratio. Bins partly inside the window are
  weighted by their overlap fraction (`pT_window_weights`). The script stops
  if the window is not covered by the spectra grid. The ratio of class yields
  equals ALICE's weighted average of the pT-differential ratio when the ratio
  is flat in pT, as ALICE observes. Events are selected by the new
  `select_events`, which uses the same percentile convention as the main
  loop.
- `Notes.md` was rewritten to correct the kinematics, the ratio definition
  and the 1805.04399 attribution, and to describe the model outputs.

The same yield weighting, with the same `ratio_of_means` helper, is applied to
`calculate_pid_meanpT` in `analysisKit/analyze_vnch_inte.py`, which writes
`pid_meanpT.dat`. It is also applied in
`analysisKit/ALICE_run2_ch_vn/analyze_vnch_inte.py`, where the function is
defined but not called. `analyze_vnch_inte.py` was run end to end on the
fixture, extended with the three ALICE flow-vector keys; its classes are
defined by mid-rapidity Nch. All 11 classes of `pid_meanpT.dat` agree with an
independent Σ N⟨pT⟩/Σ N to 1×10⁻⁶. The copy that is not called was compiled
and unit-tested on random input (agreement 8×10⁻⁷).

Fixture check of the changes: a synthetic pickle had 2000 events with the
default toolkit pT grid. Per-event ⟨pT⟩ was correlated with the yield, and
antiparticle/particle ratios depended on pT. Against an independent
calculation (event selection from sorted multiplicities, window overlap by
fine sampling):

- the ratios agree to 4×10⁻⁷ and the ⟨pT⟩ to 1×10⁻⁶ (output rounding);
- the ratio errors are 0.94–1.08 of a 400-sample bootstrap;
- in this fixture the unweighted ⟨pT⟩ differed from the weighted one by up to 1.5%.

The window weights integrate to exactly the window width on both the default
grid (0.05–4.05 GeV, 41 bins) and the `pT_min = 0`, `pT_max = 3.8`, 20-bin
grid of the published sets. A grid that does not cover the window exits
with an error.

## Checks performed

- Code reading of both scripts, `fetch_Qnch_from_hdf5.py`, the toolkit
  `single_particleSpectra.cpp` at the pinned `fc4a1c6` (local checkout),
  `parameters_dict_master.py`, and `genExpData_LHC.py`.
- Text extraction from the arXiv PDFs of 1910.07678, 1805.04399 and 2311.13332,
  done with an ad-hoc FlateDecode decoder because no PDF tools are installed.
  For 1512.06104 only the abstract page was read.
- Comparison of the data-file headers and values with the HEPData CSVs and the
  paper tables. The π dN/dy and ⟨pT⟩ values match Table 4 of 1910.07678.
- Truncation estimate (table above) from HEPData ins1759506 Tables 1, 3 and 5,
  normalized to the Table 4 values. It was a scratch script, not kept in the
  repository.

No model events were run, so the effects listed above are not demonstrated on
simulated output.

## Remaining uncertainties

- The K and p fractions below 0.05 GeV rest on a crude extrapolation. They are
  small either way.
- The no-weak-feed-down conclusion assumes UrQMD's default treatment of
  hyperons as stable. With SMASH or JAM, or with `perform_decays` in iSS, the
  hyperon decay settings should be checked.
- The centrality estimator, classes and pT=0 extrapolation of 1512.06104 were
  not read from the paper body.

Provenance: iEBE-MUSIC `7cede81` (branch devGPU), hadronic_afterburner_toolkit
`fc4a1c6`.
