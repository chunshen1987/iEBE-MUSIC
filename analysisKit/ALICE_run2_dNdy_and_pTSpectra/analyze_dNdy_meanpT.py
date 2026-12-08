#!/usr/bin/env python3

import sys
import pickle
import numpy as np

# output files written in this run: the first write of a file truncates
# it, so a rerun does not append to the results of an earlier run
written_files = set()


def jackknife_mean_err(sample_array):
    """
        mean and error of the jackknife samples of a ratio; samples where the
        ratio is undefined (C_n{4} or C_n{6} with the wrong sign) are NaN.
        The ratio is reported as 0 +/- 0 unless every sample is defined.
    """
    nev = len(sample_array)
    if nev == 0 or not np.all(np.isfinite(sample_array)):
        return 0., 0.
    sample_mean = np.mean(sample_array)
    sample_err = np.sqrt((nev - 1.)/nev*np.sum(
        (sample_array - sample_mean)**2.))
    return sample_mean, sample_err


def ratio_of_means(num_array, den_array):
    """
        R = <num>/<den> over events (axis 0), with the delta-method
        statistical error var(R) = var(num - R*den)/(nev*<den>^2).
    """
    nev = len(den_array)
    den_mean = np.mean(den_array, axis=0)
    ratio = np.mean(num_array, axis=0)/den_mean
    ratio_err = (np.std(num_array - ratio*den_array, axis=0)/
                 (np.sqrt(nev)*np.abs(den_mean)))
    return ratio, ratio_err


def reweight_correlator(numerator, pooled_combinations, event_weight):
    """
        The Q vectors of an event are summed over all its hadronic
        oversamples, so the per-event correlator is
        numerator/pooled_combinations, with the combinations of the pooled
        multiplicity M = N_ev*n. That multiplicity grows with the number of
        oversamples N_ev, which can vary from event to event. As event
        weight, use instead event_weight, built from the multiplicity per
        oversample n: for a Poisson multiplicity of mean n, the
        experimental weight M(M-1)...(M-k+1) averages to n^k.
        Returns (event_weight*correlator, event_weight), so that
        mean(first)/mean(second) is the weighted average over events.
    """
    good = pooled_combinations > 0.
    shape = np.broadcast_shapes(np.shape(numerator),
                                np.shape(pooled_combinations))
    dtype = np.result_type(numerator, np.float64)  # complex numerators too
    correlator = np.divide(numerator,
                           pooled_combinations,
                           out=np.zeros(shape, dtype=dtype),
                           where=good)
    weight = np.where(good, event_weight, 0.)
    return weight*correlator, weight


def help_message():
    print("Usage: {0} database_file".format(sys.argv[0]))
    exit(0)


centralityRange = 1.
pidList = ['pi+', 'pi-', 'K+', 'K-', 'p', 'pbar']
Reg_centrality_cut_list = [
    0., 5., 10., 20., 30., 40., 50., 60., 70., 80., 90., 100.
]
centralityCutList = Reg_centrality_cut_list
# centralityCutList = [0, 1, 2, 3, 4, 6, 8, 10, 15, 20, 30, 40, 50, 60,
#                      70, 80, 90, 100]
dNcutList = []  # pre-defined Nch cut if simulation is not minimum bias

# antiparticle-to-particle yield ratios, ALICE arXiv:2311.13332: |y| < 0.5,
# the ratio of the yields in the pT range where ALICE averages the
# pT-differential ratio, in the ALICE centrality classes
ratioCentralityCutList = [0., 5., 10., 30., 50., 90.]
ratioList = [  # (label, antiparticle, particle, pT_min, pT_max [GeV])
    ('pi-/pi+', 'pi-', 'pi+', 0.7, 1.6),
    ('pbar/p', 'pbar', 'p', 0.5, 3.0),
]


def calculate_pid_dN(dN_data_array, outputFilename, cenLabel):
    """
        This function computes the averaged value of the identified particle
        yields for different centralities.
    """
    nev = len(dN_data_array[:, 0])
    dN_mean = np.mean(dN_data_array, axis=0)
    dN_err = np.std(dN_data_array, axis=0)/np.sqrt(nev)

    if outputFilename in written_files:
        f = open(outputFilename, 'a')
    else:
        f = open(outputFilename, 'w')
        written_files.add(outputFilename)
        f.write("# cen  ch  ch_err  pi+  pi+_err  pi-  pi-_err  K+  K+_err  "
                "K-  K-_err  p  p_err  pbar  pbar_err\n")
    f.write("{:.3f}".format(cenLabel))
    for i in range(len(dN_mean)):
        f.write("  {:.5e}  {:.5e}".format(dN_mean[i], dN_err[i]))
    f.write("\n")
    f.close()
    return


def calculate_ET(ET_data_array, outputFilename, cenLabel):
    """
        This function computes the averaged value of transverse energy
        for different centralities.
    """
    nev = len(ET_data_array)
    ET_mean = np.mean(ET_data_array, axis=0)
    ET_err = np.std(ET_data_array, axis=0)/np.sqrt(nev)

    if outputFilename in written_files:
        f = open(outputFilename, 'a')
    else:
        f = open(outputFilename, 'w')
        written_files.add(outputFilename)
        f.write("# cen  ET  ET_err\n")
    f.write(f"{cenLabel:.3f}  {ET_mean:.5e}  {ET_err:.5e}\n")
    f.close()
    return


def calculate_pid_meanpT(pT_data_array, dN_data_array, outputFilename,
                         cenLabel):
    """
        This function computes the identified particle mean pT for
        different centralities. As in the experiments, <pT> is that of the
        centrality-class spectrum, i.e. the per-event <pT> weighted by the
        per-event yield: sum_i N_i <pT>_i / sum_i N_i.
    """
    meanpT_mean, meanpT_err = ratio_of_means(dN_data_array*pT_data_array,
                                             dN_data_array)

    if outputFilename in written_files:
        f = open(outputFilename, 'a')
    else:
        f = open(outputFilename, 'w')
        written_files.add(outputFilename)
        f.write("# cen  ch  ch_err  pi+  pi+_err  pi-  pi-_err  K+  K+_err  "
                "K-  K-_err  p  p_err  pbar  pbar_err\n")
    f.write("{:.3f}".format(cenLabel))
    for i in range(len(meanpT_mean)):
        f.write("  {:.5e}  {:.5e}".format(meanpT_mean[i], meanpT_err[i]))
    f.write("\n")
    f.close()
    return


def pT_window_weights(pTArr, pT_min, pT_max):
    """
        Fraction of each pT bin of the toolkit grid (bin centres pTArr,
        uniform width) that lies inside [pT_min, pT_max).
    """
    dpT = pTArr[1] - pTArr[0]
    edges_low = pTArr - dpT/2.
    edges_high = pTArr + dpT/2.
    if pT_min < edges_low[0] - 1e-6 or pT_max > edges_high[-1] + 1e-6:
        print(f"Error: the pT window [{pT_min}, {pT_max}) is outside the "
              + f"spectra grid [{edges_low[0]:.3f}, {edges_high[-1]:.3f}]")
        exit(1)
    overlap = (np.minimum(edges_high, pT_max) - np.maximum(edges_low, pT_min))
    return np.clip(overlap, 0., None)/dpT


def calculate_pid_ratios(data, event_list, pTArr, outputFilename, cenLabel):
    """
        This function computes the antiparticle-to-particle yield ratios
        listed in ratioList: the ratio of the centrality-class yields in
        the given pT window, sum_i N_i(anti)/sum_i N_i(particle).
        The per-event dN/(2pi pT dpT dy) are converted to bin yields with
        the bin-centre pT; the bin width and 2pi cancel in the ratio.
    """
    results = []
    for _, anti, part, pT_min, pT_max in ratioList:
        weights = pT_window_weights(pTArr, pT_min, pT_max)*pTArr
        N_anti = np.array([
            np.sum(np.real(data[ev][f'{anti}_pTArr'][0, :])*weights)
            for ev in event_list
        ])
        N_part = np.array([
            np.sum(np.real(data[ev][f'{part}_pTArr'][0, :])*weights)
            for ev in event_list
        ])
        results += list(ratio_of_means(N_anti, N_part))

    if outputFilename in written_files:
        f = open(outputFilename, 'a')
    else:
        f = open(outputFilename, 'w')
        written_files.add(outputFilename)
        f.write("# |y| < 0.5; ratio of yields in the pT window (GeV): "
                + ", ".join(f"{r[0]} {r[3]}-{r[4]}" for r in ratioList) + "\n")
        f.write("# cen_low  cen_high  "
                + "  ".join(f"{r[0]}  {r[0]}_err" for r in ratioList) + "\n")
    f.write(f"{cenLabel[0]:.1f}  {cenLabel[1]:.1f}")
    for res in results:
        f.write(f"  {res:.6e}")
    f.write("\n")
    f.close()
    return


def select_events(dNdyDict, dNdyList, cen_low, cen_high):
    """
        Return the events in the centrality class [cen_low, cen_high] (%),
        defined by percentiles of the forward multiplicity.
    """
    dN_dy_cut_high = dNdyList[int(len(dNdyList)*cen_low/100.)]
    dN_dy_cut_low = dNdyList[min(
        len(dNdyList) - 1, int(len(dNdyList)*cen_high/100.))]
    return [
        event_name for event_name, Nch in dNdyDict.items()
        if dN_dy_cut_low < Nch <= dN_dy_cut_high
    ]


def calculateSymmetricCumulant2sub(vn_data_array1, vn_data_array2,
                                   outputFileName, cenLabel):
    """
        this funciton computes the symmetric cumulant
            SC(m,n) = <v_m*conj(v_m)*v_n*conj(v_n)>
                      - <v_m*conj(v_m)>*<v_n*conj(v_n)>
        we use one flow vecotor for v_{n,m} and another for conj(v_{n,m})
        we use Jackknife resampling method to estimate the statistical error
    """
    nev = len(vn_data_array1[:, 0])
    dN1 = np.real(vn_data_array1[:, -1])
    dN2 = np.real(vn_data_array2[:, -1])

    Q2_1 = dN1*vn_data_array1[:, 3]
    Q3_1 = dN1*vn_data_array1[:, 4]
    Q4_1 = dN1*vn_data_array1[:, 5]
    Q5_1 = dN1*vn_data_array1[:, 6]
    Q6_1 = dN1*vn_data_array1[:, 7]
    Q2_2 = dN2*vn_data_array2[:, 3]
    Q3_2 = dN2*vn_data_array2[:, 4]
    Q4_2 = dN2*vn_data_array2[:, 5]
    Q5_2 = dN2*vn_data_array2[:, 6]
    Q6_2 = dN2*vn_data_array2[:, 7]

    # two-particle correlation
    N2_weight = dN1*dN2
    Q2_N2 = np.real(Q2_1*np.conj(Q2_2))
    Q3_N2 = np.real(Q3_1*np.conj(Q3_2))
    Q4_N2 = np.real(Q4_1*np.conj(Q4_2))

    # four-particle correlation
    N4_weight = dN1*(dN1 - 1)*dN2*(dN2 - 1)
    Q2Q3_N4 = (np.real(Q2_1*np.conj(Q2_2)*Q3_1*np.conj(Q3_2))
               - np.real(Q5_1*np.conj(Q2_2)*np.conj(Q3_2))
               - np.real(Q2_1*Q3_1*np.conj(Q5_2)) + np.real(Q5_1*np.conj(Q5_2)))
    Q2Q4_N4 = (np.real(Q2_1*np.conj(Q2_2)*Q4_1*np.conj(Q4_2))
               - np.real(Q6_1*np.conj(Q2_2)*np.conj(Q4_2))
               - np.real(Q2_1*Q4_1*np.conj(Q6_2)) + np.real(Q6_1*np.conj(Q6_2)))

    # event weights from the multiplicities per oversample (column 0)
    n1 = np.real(vn_data_array1[:, 0])
    n2 = np.real(vn_data_array2[:, 0])
    Q2_N2, N2_new = reweight_correlator(Q2_N2, N2_weight, n1*n2)
    Q3_N2, _ = reweight_correlator(Q3_N2, N2_weight, n1*n2)
    Q4_N2, _ = reweight_correlator(Q4_N2, N2_weight, n1*n2)
    Q2Q3_N4, N4_new = reweight_correlator(Q2Q3_N4, N4_weight, (n1*n2)**2)
    Q2Q4_N4, _ = reweight_correlator(Q2Q4_N4, N4_weight, (n1*n2)**2)
    N2_weight, N4_weight = N2_new, N4_new

    # calcualte observables with Jackknife resampling method
    SC32_array = np.zeros(nev)
    SC42_array = np.zeros(nev)
    NSC32_array = np.zeros(nev)
    NSC42_array = np.zeros(nev)
    for iev in range(nev):
        array_idx = [True]*nev
        array_idx[iev] = False
        array_idx = np.array(array_idx)

        # SC(3,2)
        v2v3 = ((np.mean(Q3_N2[array_idx])*np.mean(Q2_N2[array_idx]))/
                (np.mean(N2_weight[array_idx])**2.))
        SC32_array[iev] = (
            np.mean(Q2Q3_N4[array_idx])/np.mean(N4_weight[array_idx]) - v2v3)
        NSC32_array[iev] = SC32_array[iev]/v2v3

        # SC(4,2)
        v2v4 = ((np.mean(Q4_N2[array_idx])*np.mean(Q2_N2[array_idx]))/
                (np.mean(N2_weight[array_idx])**2.))
        SC42_array[iev] = (
            np.mean(Q2Q4_N4[array_idx])/np.mean(N4_weight[array_idx]) - v2v4)
        NSC42_array[iev] = SC42_array[iev]/v2v4

    SC32_mean = np.mean(SC32_array)
    SC32_err = np.sqrt((nev - 1.)/nev*np.sum((SC32_array - SC32_mean)**2.))
    NSC32_mean = np.mean(NSC32_array)
    NSC32_err = np.sqrt((nev - 1.)/nev*np.sum((NSC32_array - NSC32_mean)**2.))

    SC42_mean = np.mean(SC42_array)
    SC42_err = np.sqrt((nev - 1.)/nev*np.sum((SC42_array - SC42_mean)**2.))
    NSC42_mean = np.mean(NSC42_array)
    NSC42_err = np.sqrt((nev - 1.)/nev*np.sum((NSC42_array - NSC42_mean)**2.))

    results = [
        SC32_mean, SC32_err, NSC32_mean, NSC32_err, SC42_mean, SC42_err,
        NSC42_mean, NSC42_err
    ]
    dN_mean = np.real(np.mean(vn_data_array1[:, 0] + vn_data_array2[:, 0]))
    dN_err = (np.std(vn_data_array1[:, 0] + vn_data_array2[:, 0])/np.sqrt(nev))
    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# cen  Nch  Nch_err  SC(23)  SC(23)_err  NSC(23)  "
                "NSC(23)_err  SC(24)  SC(24)_err  NSC(24)  NSC(24)_err\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for ires in results:
        f.write("  {:.5e}".format(ires))
    f.write("\n")
    f.close()


def calculateNonLinearResponseV2_2sub(vn_data_array1, vn_data_array2,
                                      outputFileName, cenLabel):
    """
        this function computes the non-linear response coefficients

        chi_211 = Re<V_2*conj(V_1)^2>/(<|V_1|^4>)
        v_211 = Re<V_2*conj(V_1)^2>/sqrt(<|V_1|^4>)
        rho_211 = Re<V_2*conj(V_1)^2>/sqrt(<|V_2|^2*<|V_1|^4>)
        v2_L = sqrt(|V_2|^2 - Re<V_2*conj(V_1)^2>)

        we use one flow vector for V_n and the other for conj(V_n)
        we will use Jackknife resampling method to estimate
        the statistical error
    """
    nev = len(vn_data_array1[:, 0])
    dN1 = np.real(vn_data_array1[:, -1])
    dN2 = np.real(vn_data_array2[:, -1])

    Q1_1 = dN1*vn_data_array1[:, 2]
    Q2_1 = dN1*vn_data_array1[:, 3]

    Q1_2 = dN2*vn_data_array2[:, 2]
    Q2_2 = dN2*vn_data_array2[:, 3]

    # two-particle correlation
    N2_weight = dN1*dN2
    Q2_N2 = np.real(Q2_1*np.conj(Q2_2))

    # four-particle correlation
    N4_weight = dN1*(dN1 - 1)*dN2*(dN2 - 1)
    Q1_N4 = (np.real(Q1_1*np.conj(Q1_2)*Q1_1*np.conj(Q1_2))
             - np.real(Q2_1*np.conj(Q1_2)*np.conj(Q1_2))
             - np.real(Q1_1*Q1_1*np.conj(Q2_2)) + np.real(Q2_1*np.conj(Q2_2)))

    # three-particle correlation
    N3_weight = dN1*dN2*(dN2 - 1) + dN1*(dN1 - 1)*dN2
    chi_211_num = (Q2_1*np.conj(Q1_2)*np.conj(Q1_2) - Q2_1*np.conj(Q2_2)
                   + Q2_2*np.conj(Q1_1)*np.conj(Q1_1) - Q2_2*np.conj(Q2_1))

    # event weights from the multiplicities per oversample (column 0)
    n1 = np.real(vn_data_array1[:, 0])
    n2 = np.real(vn_data_array2[:, 0])
    Q2_N2, N2_new = reweight_correlator(Q2_N2, N2_weight, n1*n2)
    Q1_N4, N4_new = reweight_correlator(Q1_N4, N4_weight, (n1*n2)**2)
    # the 3-particle numerator sums the a|bb and b|aa terms
    chi_211_num, N3_weight = reweight_correlator(chi_211_num, N3_weight,
                                                 n1*n2*(n1 + n2))
    N2_weight, N4_weight = N2_new, N4_new

    chi_211_JK = np.zeros(nev)
    v211_JK = np.zeros(nev)
    rho211_JK = np.zeros(nev)
    v2L_JK = np.zeros(nev)
    for iev in range(nev):
        array_idx = [True]*nev
        array_idx[iev] = False
        array_idx = np.array(array_idx)

        num_JK = (np.real(np.mean(chi_211_num[array_idx]))
                  /np.mean(N3_weight[array_idx]))
        den_JK = (np.real(np.mean(Q1_N4[array_idx]))
                  /np.mean(N4_weight[array_idx]))

        v2_Psi2 = np.nan_to_num(
            np.sqrt(np.mean(Q2_N2[array_idx])/np.mean(N2_weight[array_idx])))

        chi_211_JK[iev] = num_JK/den_JK
        v211_JK[iev] = np.nan_to_num(num_JK/np.sqrt(den_JK))
        rho211_JK[iev] = v211_JK[iev]/v2_Psi2
        v2L_JK[iev] = np.nan_to_num(np.sqrt(v2_Psi2**2 - v211_JK[iev]**2.))

    chi_211_mean = np.mean(chi_211_JK)
    chi_211_err = np.sqrt((nev - 1.)/nev*np.sum(
        (chi_211_JK - chi_211_mean)**2.))
    v211_mean = np.mean(v211_JK)
    v211_err = np.sqrt((nev - 1.)/nev*np.sum((v211_JK - v211_mean)**2.))
    rho211_mean = np.mean(rho211_JK)
    rho211_err = np.sqrt((nev - 1.)/nev*np.sum((rho211_JK - rho211_mean)**2.))
    v2L_mean = np.mean(v2L_JK)
    v2L_err = np.sqrt((nev - 1.)/nev*np.sum((v2L_JK - v2L_mean)**2.))
    results = [
        v2L_mean, v2L_err, v211_mean, v211_err, rho211_mean, rho211_err,
        chi_211_mean, chi_211_err
    ]

    dN_mean = np.real(np.mean(vn_data_array1[:, 0] + vn_data_array2[:, 0]))
    dN_err = (np.std(vn_data_array1[:, 0] + vn_data_array2[:, 0])/np.sqrt(nev))
    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# cen  Nch  Nch_err  v2L  v2L_err  v_211  v_211_err  rho_211  "
                "rho_211_err  chi211  chi211_err\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for ires in results:
        f.write("  {:.5e}".format(ires))
    f.write("\n")
    f.close()


def calculateNonLinearResponseV3_2sub(vn_data_array1, vn_data_array2,
                                      outputFileName, cenLabel):
    """
        this function computes the non-linear response coefficients

        chi_312 = Re<V_3*conj(V_1*V_2)>/(<|V_1|^2|V_2|^2>)
        v_312 = Re<V_3*conj(V_1*V_2)>/sqrt(<|V_1|^2|V_2|^2>)
        rho_312 = Re<V_3*conj(V_1*V_2)>/sqrt(<|V_3|^2*<|V_1|^2*|V_2|^2>)
        v3_L = sqrt(|V_3|^2 - Re<V_3*conj(V_1*V_2)>)

        we use one flow vector for V_n and the other for conj(V_n)
        we will use Jackknife resampling method to estimate
        the statistical error
    """
    nev = len(vn_data_array1[:, 0])
    dN1 = np.real(vn_data_array1[:, -1])
    dN2 = np.real(vn_data_array2[:, -1])

    Q1_1 = dN1*vn_data_array1[:, 2]
    Q2_1 = dN1*vn_data_array1[:, 3]
    Q3_1 = dN1*vn_data_array1[:, 4]

    Q1_2 = dN2*vn_data_array2[:, 2]
    Q2_2 = dN2*vn_data_array2[:, 3]
    Q3_2 = dN2*vn_data_array2[:, 4]

    # two-particle correlation
    N2_weight = dN1*dN2
    Q3_N2 = np.real(Q3_1*np.conj(Q3_2))

    # four-particle correlation
    N4_weight = dN1*(dN1 - 1)*dN2*(dN2 - 1)
    Q1Q2_N4 = (np.real(Q1_1*np.conj(Q1_2)*Q2_1*np.conj(Q2_2))
               - np.real(Q3_1*np.conj(Q1_2)*np.conj(Q2_2))
               - np.real(Q1_1*Q2_1*np.conj(Q3_2)) + np.real(Q3_1*np.conj(Q3_2)))

    # three-particle correlation
    N3_weight = dN1*dN2*(dN2 - 1) + dN1*(dN1 - 1)*dN2
    chi_312_num = (Q3_1*np.conj(Q1_2)*np.conj(Q2_2) - Q3_1*np.conj(Q3_2)
                   + Q3_2*np.conj(Q1_1)*np.conj(Q2_1) - Q3_2*np.conj(Q3_1))

    # event weights from the multiplicities per oversample (column 0)
    n1 = np.real(vn_data_array1[:, 0])
    n2 = np.real(vn_data_array2[:, 0])
    Q3_N2, N2_new = reweight_correlator(Q3_N2, N2_weight, n1*n2)
    Q1Q2_N4, N4_new = reweight_correlator(Q1Q2_N4, N4_weight, (n1*n2)**2)
    # the 3-particle numerator sums the a|bb and b|aa terms
    chi_312_num, N3_weight = reweight_correlator(chi_312_num, N3_weight,
                                                 n1*n2*(n1 + n2))
    N2_weight, N4_weight = N2_new, N4_new

    chi_312_JK = np.zeros(nev)
    v312_JK = np.zeros(nev)
    rho312_JK = np.zeros(nev)
    v3L_JK = np.zeros(nev)
    for iev in range(nev):
        array_idx = [True]*nev
        array_idx[iev] = False
        array_idx = np.array(array_idx)

        num_JK = (np.real(np.mean(chi_312_num[array_idx]))
                  /np.mean(N3_weight[array_idx]))
        den_JK = (np.real(np.mean(Q1Q2_N4[array_idx]))
                  /np.mean(N4_weight[array_idx]))

        v3_Psi3 = np.nan_to_num(
            np.sqrt(np.mean(Q3_N2[array_idx])/np.mean(N2_weight[array_idx])))

        chi_312_JK[iev] = num_JK/den_JK
        v312_JK[iev] = np.nan_to_num(num_JK/np.sqrt(den_JK))
        rho312_JK[iev] = v312_JK[iev]/v3_Psi3
        v3L_JK[iev] = np.nan_to_num(np.sqrt(v3_Psi3**2 - v312_JK[iev]**2.))

    chi_312_mean = np.mean(chi_312_JK)
    chi_312_err = np.sqrt((nev - 1.)/nev*np.sum(
        (chi_312_JK - chi_312_mean)**2.))
    v312_mean = np.mean(v312_JK)
    v312_err = np.sqrt((nev - 1.)/nev*np.sum((v312_JK - v312_mean)**2.))
    rho312_mean = np.mean(rho312_JK)
    rho312_err = np.sqrt((nev - 1.)/nev*np.sum((rho312_JK - rho312_mean)**2.))
    v3L_mean = np.mean(v3L_JK)
    v3L_err = np.sqrt((nev - 1.)/nev*np.sum((v3L_JK - v3L_mean)**2.))
    results = [
        v3L_mean, v3L_err, v312_mean, v312_err, rho312_mean, rho312_err,
        chi_312_mean, chi_312_err
    ]

    dN_mean = np.real(np.mean(vn_data_array1[:, 0] + vn_data_array2[:, 0]))
    dN_err = (np.std(vn_data_array1[:, 0] + vn_data_array2[:, 0])/np.sqrt(nev))
    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# cen  Nch  Nch_err  v3L  v3L_err  v_312  v_312_err  rho_312  "
                "rho_312_err  chi312  chi312_err\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for ires in results:
        f.write("  {:.5e}".format(ires))
    f.write("\n")
    f.close()


def calculateNonLinearResponseV4_2sub(vn_data_array1, vn_data_array2,
                                      outputFileName, cenLabel):
    """
        this function computes the non-linear response coefficients

        chi_422 = Re<V_4*conj(V_2)^2>/(<|V_2|^4>)
        v_422 = Re<V_4*conj(V_2)^2>/sqrt(<|V_2|^4>)
        rho_422 = Re<V_4*conj(V_2)^2>/sqrt(<|V_4|^2*<|V_2|^4>)
        v4_L = sqrt(|V_4|^2 - Re<V_4*conj(V_2)^2>)

        we use one flow vector for V_n and the other for conj(V_n)
        we will use Jackknife resampling method to estimate
        the statistical error
    """
    nev = len(vn_data_array1[:, 0])
    dN1 = np.real(vn_data_array1[:, -1])
    dN2 = np.real(vn_data_array2[:, -1])

    Q2_1 = dN1*vn_data_array1[:, 3]
    Q4_1 = dN1*vn_data_array1[:, 5]
    Q2_2 = dN2*vn_data_array2[:, 3]
    Q4_2 = dN2*vn_data_array2[:, 5]

    # two-particle correlation
    N2_weight = dN1*dN2
    Q4_N2 = np.real(Q4_1*np.conj(Q4_2))

    # four-particle correlation
    N4_weight = dN1*(dN1 - 1)*dN2*(dN2 - 1)
    Q2_N4 = (np.real(Q2_1*np.conj(Q2_2)*Q2_1*np.conj(Q2_2))
             - np.real(Q4_1*np.conj(Q2_2)*np.conj(Q2_2))
             - np.real(Q2_1*Q2_1*np.conj(Q4_2)) + np.real(Q4_1*np.conj(Q4_2)))

    # three-particle correlation
    N3_weight = dN1*dN2*(dN2 - 1) + dN1*(dN1 - 1)*dN2
    chi_422_num = (Q4_1*np.conj(Q2_2)*np.conj(Q2_2) - Q4_1*np.conj(Q4_2)
                   + Q4_2*np.conj(Q2_1)*np.conj(Q2_1) - Q4_2*np.conj(Q4_1))

    # event weights from the multiplicities per oversample (column 0)
    n1 = np.real(vn_data_array1[:, 0])
    n2 = np.real(vn_data_array2[:, 0])
    Q4_N2, N2_new = reweight_correlator(Q4_N2, N2_weight, n1*n2)
    Q2_N4, N4_new = reweight_correlator(Q2_N4, N4_weight, (n1*n2)**2)
    # the 3-particle numerator sums the a|bb and b|aa terms
    chi_422_num, N3_weight = reweight_correlator(chi_422_num, N3_weight,
                                                 n1*n2*(n1 + n2))
    N2_weight, N4_weight = N2_new, N4_new

    chi_422_JK = np.zeros(nev)
    v422_JK = np.zeros(nev)
    rho422_JK = np.zeros(nev)
    v4L_JK = np.zeros(nev)
    for iev in range(nev):
        array_idx = [True]*nev
        array_idx[iev] = False
        array_idx = np.array(array_idx)

        num_JK = (np.real(np.mean(chi_422_num[array_idx]))
                  /np.mean(N3_weight[array_idx]))
        den_JK = (np.real(np.mean(Q2_N4[array_idx]))
                  /np.mean(N4_weight[array_idx]))

        v4_Psi4 = np.nan_to_num(
            np.sqrt(np.mean(Q4_N2[array_idx])/np.mean(N2_weight[array_idx])))

        chi_422_JK[iev] = num_JK/den_JK
        v422_JK[iev] = np.nan_to_num(num_JK/np.sqrt(den_JK))
        rho422_JK[iev] = v422_JK[iev]/v4_Psi4
        v4L_JK[iev] = np.nan_to_num(np.sqrt(v4_Psi4**2 - v422_JK[iev]**2.))

    chi_422_mean = np.mean(chi_422_JK)
    chi_422_err = np.sqrt((nev - 1.)/nev*np.sum(
        (chi_422_JK - chi_422_mean)**2.))
    v422_mean = np.mean(v422_JK)
    v422_err = np.sqrt((nev - 1.)/nev*np.sum((v422_JK - v422_mean)**2.))
    rho422_mean = np.mean(rho422_JK)
    rho422_err = np.sqrt((nev - 1.)/nev*np.sum((rho422_JK - rho422_mean)**2.))
    v4L_mean = np.mean(v4L_JK)
    v4L_err = np.sqrt((nev - 1.)/nev*np.sum((v4L_JK - v4L_mean)**2.))
    results = [
        v4L_mean, v4L_err, v422_mean, v422_err, rho422_mean, rho422_err,
        chi_422_mean, chi_422_err
    ]

    dN_mean = np.real(np.mean(vn_data_array1[:, 0] + vn_data_array2[:, 0]))
    dN_err = (np.std(vn_data_array1[:, 0] + vn_data_array2[:, 0])/np.sqrt(nev))
    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# cen  Nch  Nch_err  v4L  v4L_err  v_422  v_422_err  rho_422  "
                "rho_422_err  chi422  chi422_err\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for ires in results:
        f.write("  {:.5e}".format(ires))
    f.write("\n")
    f.close()


def calculateNonLinearResponseV5_2sub(vn_data_array1, vn_data_array2,
                                      outputFileName, cenLabel):
    """
        this function computes the non-linear response coefficients

        chi_523 = Re<V_5*conj(V_2*V_3)>/(<|V_2|^2*|V_3|^2>)
        v_523 = Re<V_5*conj(V_2*V_3)>/sqrt(<|V_2|^2*|V_3|^2>)
        rho_523 = Re<V_5*conj(V_2*V_3)>/sqrt(<|V_5|^2><|V_2|^2*|V_3|^2>)
        v5_L = sqrt(|V_5|^2 - Re<V_5*conj(V_2*V_3)>)

        we use one flow vector for V_n and the other for conj(V_n)
        we will use Jackknife resampling method to estimate
        the statistical error
    """
    nev = len(vn_data_array1[:, 0])
    dN1 = np.real(vn_data_array1[:, -1])
    dN2 = np.real(vn_data_array2[:, -1])

    Q2_1 = dN1*vn_data_array1[:, 3]
    Q3_1 = dN1*vn_data_array1[:, 4]
    Q5_1 = dN1*vn_data_array1[:, 6]
    Q2_2 = dN2*vn_data_array2[:, 3]
    Q3_2 = dN2*vn_data_array2[:, 4]
    Q5_2 = dN2*vn_data_array2[:, 6]

    # two-particle correlation
    N2_weight = dN1*dN2
    Q5_N2 = np.real(Q5_1*np.conj(Q5_2))

    # four-particle correlation
    N4_weight = dN1*(dN1 - 1)*dN2*(dN2 - 1)
    Q2Q3_N4 = (np.real(Q2_1*np.conj(Q2_2)*Q3_1*np.conj(Q3_2))
               - np.real(Q5_1*np.conj(Q2_2)*np.conj(Q3_2))
               - np.real(Q2_1*Q3_1*np.conj(Q5_2)) + np.real(Q5_1*np.conj(Q5_2)))

    # three-particle correlation
    N3_weight = dN1*dN2*(dN2 - 1) + dN1*(dN1 - 1)*dN2
    chi_523_num = (Q5_1*np.conj(Q2_2)*np.conj(Q3_2) - Q5_1*np.conj(Q5_2)
                   + Q5_2*np.conj(Q2_1)*np.conj(Q3_1) - Q5_2*np.conj(Q5_1))

    # event weights from the multiplicities per oversample (column 0)
    n1 = np.real(vn_data_array1[:, 0])
    n2 = np.real(vn_data_array2[:, 0])
    Q5_N2, N2_new = reweight_correlator(Q5_N2, N2_weight, n1*n2)
    Q2Q3_N4, N4_new = reweight_correlator(Q2Q3_N4, N4_weight, (n1*n2)**2)
    # the 3-particle numerator sums the a|bb and b|aa terms
    chi_523_num, N3_weight = reweight_correlator(chi_523_num, N3_weight,
                                                 n1*n2*(n1 + n2))
    N2_weight, N4_weight = N2_new, N4_new

    chi_523_JK = np.zeros(nev)
    v523_JK = np.zeros(nev)
    rho523_JK = np.zeros(nev)
    v5L_JK = np.zeros(nev)
    for iev in range(nev):
        array_idx = [True]*nev
        array_idx[iev] = False
        array_idx = np.array(array_idx)

        num_JK = (np.real(np.mean(chi_523_num[array_idx]))
                  /np.mean(N3_weight[array_idx]))
        den_JK = (np.real(np.mean(Q2Q3_N4[array_idx]))
                  /np.mean(N4_weight[array_idx]))

        v5_Psi5 = np.nan_to_num(
            np.sqrt(np.mean(Q5_N2[array_idx])/np.mean(N2_weight[array_idx])))

        chi_523_JK[iev] = num_JK/den_JK
        v523_JK[iev] = np.nan_to_num(num_JK/np.sqrt(den_JK))
        rho523_JK[iev] = v523_JK[iev]/v5_Psi5
        v5L_JK[iev] = np.nan_to_num(np.sqrt(v5_Psi5**2 - v523_JK[iev]**2.))

    chi_523_mean = np.mean(chi_523_JK)
    chi_523_err = np.sqrt((nev - 1.)/nev*np.sum(
        (chi_523_JK - chi_523_mean)**2.))
    v523_mean = np.mean(v523_JK)
    v523_err = np.sqrt((nev - 1.)/nev*np.sum((v523_JK - v523_mean)**2.))
    rho523_mean = np.mean(rho523_JK)
    rho523_err = np.sqrt((nev - 1.)/nev*np.sum((rho523_JK - rho523_mean)**2.))
    v5L_mean = np.mean(v5L_JK)
    v5L_err = np.sqrt((nev - 1.)/nev*np.sum((v5L_JK - v5L_mean)**2.))
    results = [
        v5L_mean, v5L_err, v523_mean, v523_err, rho523_mean, rho523_err,
        chi_523_mean, chi_523_err
    ]

    dN_mean = np.real(np.mean(vn_data_array1[:, 0] + vn_data_array2[:, 0]))
    dN_err = (np.std(vn_data_array1[:, 0] + vn_data_array2[:, 0])/np.sqrt(nev))
    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# cen  Nch  Nch_err  v5L  v5L_err  v_523  v_523_err  rho_523  "
                "rho_523_err  chi523  chi523_err\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for ires in results:
        f.write("  {:.5e}".format(ires))
    f.write("\n")
    f.close()


def calculate_vn4_vn6(vn_data_array, outputFileName_vn4, outputFileName42,
                      outputFileName64, cenLabel):
    """
        this funciton computes the 4 particle cumulant vn{4}
            vn{4} = (2 <v_n*conj(v_n)>**2 - <(v_n*conj(v_n))**2.>)**(1/4)

        this funciton also computes the ratio of
        the 4-particle cumulant vn{4} over the 2-particle cumulant vn{2}
        and Fn = sqrt((vn{2}^2 - vn{4}^2)/(vn{2}^2 + vn{4}^2))

            vn{4} = (2 <v_n*conj(v_n)>**2 - <(v_n*conj(v_n))**2.>)**(1/4)
            vn{2} = (<v_n*conj(v_n)>)**(1/2)

        this funciton also computes the ratio of
        the 6-particle cumulant vn{6} over the 4-particle cumulant vn{4}
            cn{6} = <<6>> - 9<<2>><<4>> + 12<<2>>^3
            vn{6} = (cn{6}/4)**(1/6)
            vn{4} = (2 <v_n*conj(v_n)>**2 - <(v_n*conj(v_n))**2.>)**(1/4)
        and compute skewness estimator gamma_1
            gamma_1 = -6\\sqrt{2}*vn{4}^2*(vn{4} - vn{6})
                                         /(vn{2}^2 - vn{4}^2)^(3/2)

        we will use Jackknife resampling method to estimate
        the statistical error
    """
    nev = len(vn_data_array[:, 0])
    dN = np.real(vn_data_array[:, -1])
    Q2 = dN*vn_data_array[:, 3]
    Q3 = dN*vn_data_array[:, 4]
    Q4 = dN*vn_data_array[:, 5]
    Q6 = dN*vn_data_array[:, 7]

    # two-particle correlation
    N2_weight = dN*(dN - 1.)
    Q2_N2 = np.real(Q2*np.conj(Q2)) - dN
    Q3_N2 = np.real(Q3*np.conj(Q3)) - dN

    # four-particle correlation
    N4_weight = dN*(dN - 1.)*(dN - 2.)*(dN - 3.)
    Q2_4 = ((np.abs(Q2)**4.) - 2.*np.real(Q4*np.conj(Q2)*np.conj(Q2)) - 4.*
            (dN - 2.)*(np.abs(Q2)**2.) + np.abs(Q4)**2. + 2*dN*(dN - 3.))
    Q3_4 = ((np.abs(Q3)**4.) - 2.*np.real(Q6*np.conj(Q3)*np.conj(Q3)) - 4.*
            (dN - 2.)*(np.abs(Q3)**2.) + np.abs(Q6)**2. + 2*dN*(dN - 3.))

    # six-particle correlation
    N6_weight = dN*(dN - 1.)*(dN - 2.)*(dN - 3.)*(dN - 4.)*(dN - 5.)
    Q2_6 = (np.abs(Q2)**6. + 9*(np.abs(Q4)**2.)*(np.abs(Q2)**2.)
            - 6.*np.real(Q4*Q2*np.conj(Q2)*np.conj(Q2)*np.conj(Q2))
            + 4.*np.real(Q6*np.conj(Q2)*np.conj(Q2)*np.conj(Q2))
            - 12.*np.real(Q6*np.conj(Q4)*np.conj(Q2)) + 18.*
            (dN - 4.)*np.real(Q4*np.conj(Q2)*np.conj(Q2)) + 4.*
            (np.abs(Q6)**2.) - 9.*(dN - 4.)*((np.abs(Q2)**4.) +
                                             (np.abs(Q4)**2.)) + 18.*(dN - 5.)*
            (dN - 2.)*(np.abs(Q2)**2.) - 6.*dN*(dN - 4.)*(dN - 5.))

    # event weights from the multiplicity per oversample (column 0)
    n = np.real(vn_data_array[:, 0])
    Q2_N2, w2 = reweight_correlator(Q2_N2, N2_weight, n**2)
    Q3_N2, _ = reweight_correlator(Q3_N2, N2_weight, n**2)
    N2_weight = w2
    Q2_4, w4 = reweight_correlator(Q2_4, N4_weight, n**4)
    Q3_4, _ = reweight_correlator(Q3_4, N4_weight, n**4)
    N4_weight = w4
    Q2_6, N6_weight = reweight_correlator(Q2_6, N6_weight, n**6)

    # calcualte observables with Jackknife resampling method
    C2_4_array = np.zeros(nev)
    C3_4_array = np.zeros(nev)
    r2_array = np.full(nev, np.nan)
    r3_array = np.full(nev, np.nan)
    F2_array = np.full(nev, np.nan)
    F3_array = np.full(nev, np.nan)
    r26_array = np.full(nev, np.nan)
    gamma1_array = np.full(nev, np.nan)
    for iev in range(nev):
        array_idx = [True]*nev
        array_idx[iev] = False
        array_idx = np.array(array_idx)

        # C_n{4}
        C_2_2 = np.mean(Q2_N2[array_idx])/np.mean(N2_weight[array_idx])
        C24_tmp = np.mean(Q2_4[array_idx])/np.mean(N4_weight[array_idx])
        C_2_4 = C24_tmp - 2.*(C_2_2**2.)
        C_2_6 = (np.mean(Q2_6[array_idx])/np.mean(N6_weight[array_idx])
                 - 9.*C_2_2*C24_tmp + 12.*(C_2_2**3.))
        C2_4_array[iev] = C_2_4
        if C_2_4 < 0. and C_2_2 > 0.:
            v2_4 = (-C_2_4)**0.25
            v2_2 = np.sqrt(C_2_2)
            r2_array[iev] = v2_4/v2_2
            F2_array[iev] = np.nan_to_num(
                np.sqrt((v2_2**2. - v2_4**2.)/(v2_2**2. + v2_4**2. + 1e-15)))
            if C_2_6 > 0.:
                v2_6 = (C_2_6/4.)**(1./6.)
                r26_array[iev] = v2_6/v2_4
                gamma1_array[iev] = (-6.*np.sqrt(2)*(v2_4**2.)*(v2_4 - v2_6)/
                                     (v2_2**2. - v2_4**2.)**(1.5))

        C_3_2 = np.mean(Q3_N2[array_idx])/np.mean(N2_weight[array_idx])
        C34_tmp = np.mean(Q3_4[array_idx])/np.mean(N4_weight[array_idx])
        C_3_4 = C34_tmp - 2.*C_3_2**2.
        C3_4_array[iev] = C_3_4
        if C_3_4 < 0. and C_3_2 > 0.:
            v3_4 = (-C_3_4)**0.25
            v3_2 = np.sqrt(C_3_2)
            r3_array[iev] = v3_4/v3_2
            F3_array[iev] = np.sqrt((v3_2**2. - v3_4**2.)/
                                    (v3_2**2. + v3_4**2. + 1e-15))

    dN_mean = np.real(np.mean(vn_data_array[:, 0]))
    dN_err = np.std(vn_data_array[:, 0])/np.sqrt(nev)
    C2_4_mean = np.mean(C2_4_array)
    C2_4_err = np.sqrt((nev - 1.)/nev*np.sum((C2_4_array - C2_4_mean)**2.))
    C3_4_mean = np.mean(C3_4_array)
    C3_4_err = np.sqrt((nev - 1.)/nev*np.sum((C3_4_array - C3_4_mean)**2.))

    v2_4 = 0.0
    v2_4_err = 0.0
    if C2_4_mean < 0:
        v2_4 = (-C2_4_mean)**0.25
        v2_4_err = 0.25*((-C2_4_mean)**(-0.75))*C2_4_err

    v3_4 = 0.0
    v3_4_err = 0.0
    if C3_4_mean < 0:
        v3_4 = (-C3_4_mean)**0.25
        v3_4_err = 0.25*((-C3_4_mean)**(-0.75))*C3_4_err
    results = [
        v2_4,
        v2_4_err,
        C2_4_mean,
        C2_4_err,
        v3_4,
        v3_4_err,
        C3_4_mean,
        C3_4_err,
    ]
    if outputFileName_vn4 in written_files:
        f = open(outputFileName_vn4, 'a')
    else:
        f = open(outputFileName_vn4, 'w')
        written_files.add(outputFileName_vn4)
        f.write(
            "# cen  Nch  Nch_err  vn{4}  vn{4}_err  Cn{4}  Cn{4}_err (n=2-3)\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for ires in results:
        f.write("  {:.5e}".format(ires))
    f.write("\n")
    f.close()

    # now the ratios
    r2_mean, r2_err = jackknife_mean_err(r2_array)
    r3_mean, r3_err = jackknife_mean_err(r3_array)

    F2_mean, F2_err = jackknife_mean_err(F2_array)
    F3_mean, F3_err = jackknife_mean_err(F3_array)
    results = [
        r2_mean, r2_err, F2_mean, F2_err, r3_mean, r3_err, F3_mean, F3_err
    ]
    if outputFileName42 in written_files:
        f = open(outputFileName42, 'a')
    else:
        f = open(outputFileName42, 'w')
        written_files.add(outputFileName42)
        f.write(
            "# cen  Nch  Nch_err  vn{4}/vn{2}  (vn{4}/vn{2})_err  Fn  Fn_err "
            "(n = 2-3)\n")
        f.write("# Fn = sqrt((vn{2}^2 - vn{4}^2)/(vn{2}^2 + vn{4}^2))\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for ires in results:
        f.write("  {:.5e}".format(ires))
    f.write("\n")
    f.close()

    r26_mean, r26_err = jackknife_mean_err(r26_array)
    gamma1_mean, gamma1_err = jackknife_mean_err(gamma1_array)
    if outputFileName64 in written_files:
        f = open(outputFileName64, 'a')
    else:
        f = open(outputFileName64, 'w')
        written_files.add(outputFileName64)
        f.write("# cen  Nch  Nch_err  vn{6}/vn{4}  (vn{6}/vn{4})_err  "
                + "gamma_1  gamma_1_err\n")
    f.write("{:.3f}  {:.5e}  {:.5e}  {:.5e}  {:.5e}  {:.5e}  {:.5e}\n".format(
        cenLabel, dN_mean, dN_err, r26_mean, r26_err, gamma1_mean, gamma1_err))
    f.close()
    return


def calculate_vn4_2sub(vn_data_array1, vn_data_array2, outputFileName_vn4,
                       outputFileName42, cenLabel):
    """
        this funciton computes the 4 particle cumulant vn{4}
            vn{4} = (2 <v_n*conj(v_n)>**2 - <(v_n*conj(v_n))**2.>)**(1/4)

        this funciton also computes the ratio of
        the 4-particle cumulant vn{4} over the 2-particle cumulant vn{2}
        and Fn = sqrt((vn{2}^2 - vn{4}^2)/(vn{2}^2 + vn{4}^2))

            vn{4} = (2 <v_n*conj(v_n)>**2 - <(v_n*conj(v_n))**2.>)**(1/4)
            vn{2} = (<v_n*conj(v_n)>)**(1/2)

        we will use Jackknife resampling method to estimate
        the statistical error
    """
    nev = len(vn_data_array1[:, 0])
    dN1 = np.real(vn_data_array1[:, -1])
    dN2 = np.real(vn_data_array2[:, -1])
    Q2_1 = dN1*vn_data_array1[:, 3]
    Q2_2 = dN2*vn_data_array2[:, 3]
    Q3_1 = dN1*vn_data_array1[:, 4]
    Q3_2 = dN2*vn_data_array2[:, 4]
    Q4_1 = dN1*vn_data_array1[:, 5]
    Q4_2 = dN2*vn_data_array2[:, 5]
    Q6_1 = dN1*vn_data_array1[:, 7]
    Q6_2 = dN2*vn_data_array2[:, 7]

    # two-particle correlation
    N2_weight = dN1*dN2
    Q2_N2 = np.real(Q2_1*np.conj(Q2_2))
    Q3_N2 = np.real(Q3_1*np.conj(Q3_2))

    # four-particle correlation
    N4_weight = dN1*(dN1 - 1)*dN2*(dN2 - 1)
    Q2_N4 = (np.real(Q2_1*np.conj(Q2_2)*Q2_1*np.conj(Q2_2))
             - np.real(Q4_1*np.conj(Q2_2)*np.conj(Q2_2))
             - np.real(Q2_1*Q2_1*np.conj(Q4_2)) + np.real(Q4_1*np.conj(Q4_2)))

    Q3_N4 = (np.real(Q3_1*np.conj(Q3_2)*Q3_1*np.conj(Q3_2))
             - np.real(Q6_1*np.conj(Q3_2)*np.conj(Q3_2))
             - np.real(Q3_1*Q3_1*np.conj(Q6_2)) + np.real(Q6_1*np.conj(Q6_2)))

    # event weights from the multiplicities per oversample (column 0)
    n1 = np.real(vn_data_array1[:, 0])
    n2 = np.real(vn_data_array2[:, 0])
    Q2_N2, w2 = reweight_correlator(Q2_N2, N2_weight, n1*n2)
    Q3_N2, _ = reweight_correlator(Q3_N2, N2_weight, n1*n2)
    N2_weight = w2
    Q2_N4, w4 = reweight_correlator(Q2_N4, N4_weight, (n1*n2)**2)
    Q3_N4, _ = reweight_correlator(Q3_N4, N4_weight, (n1*n2)**2)
    N4_weight = w4

    # calcualte observables with Jackknife resampling method
    C2_4_array = np.zeros(nev)
    C3_4_array = np.zeros(nev)
    r2_array = np.full(nev, np.nan)
    r3_array = np.full(nev, np.nan)
    F2_array = np.full(nev, np.nan)
    F3_array = np.full(nev, np.nan)
    for iev in range(nev):
        array_idx = [True]*nev
        array_idx[iev] = False
        array_idx = np.array(array_idx)

        # C_n{4}
        C_2_2 = np.mean(Q2_N2[array_idx])/np.mean(N2_weight[array_idx])
        C24_tmp = np.mean(Q2_N4[array_idx])/np.mean(N4_weight[array_idx])
        C_2_4 = C24_tmp - 2.*C_2_2**2.
        C2_4_array[iev] = C_2_4
        if C_2_4 < 0. and C_2_2 > 0.:
            v2_4 = (-C_2_4)**0.25
            v2_2 = np.sqrt(C_2_2)
            r2_array[iev] = v2_4/v2_2
            F2_array[iev] = np.sqrt((v2_2**2. - v2_4**2.)/
                                    (v2_2**2. + v2_4**2. + 1e-15))

        C_3_2 = np.mean(Q3_N2[array_idx])/np.mean(N2_weight[array_idx])
        C34_tmp = np.mean(Q3_N4[array_idx])/np.mean(N4_weight[array_idx])
        C_3_4 = C34_tmp - 2.*C_3_2**2.
        C3_4_array[iev] = C_3_4
        if C_3_4 < 0. and C_3_2 > 0.:
            v3_4 = (-C_3_4)**0.25
            v3_2 = np.sqrt(C_3_2)
            r3_array[iev] = v3_4/v3_2
            F3_array[iev] = np.sqrt((v3_2**2. - v3_4**2.)/
                                    (v3_2**2. + v3_4**2. + 1e-15))

    C2_4_mean = np.mean(C2_4_array)
    C2_4_err = np.sqrt((nev - 1.)/nev*np.sum((C2_4_array - C2_4_mean)**2.))
    C3_4_mean = np.mean(C3_4_array)
    C3_4_err = np.sqrt((nev - 1.)/nev*np.sum((C3_4_array - C3_4_mean)**2.))

    v2_4 = 0.0
    v2_4_err = 0.0
    if C2_4_mean < 0:
        v2_4 = (-C2_4_mean)**0.25
        v2_4_err = 0.25*((-C2_4_mean)**(-0.75))*C2_4_err

    v3_4 = 0.0
    v3_4_err = 0.0
    if C3_4_mean < 0:
        v3_4 = (-C3_4_mean)**0.25
        v3_4_err = 0.25*((-C3_4_mean)**(-0.75))*C3_4_err
    results = [
        v2_4,
        v2_4_err,
        C2_4_mean,
        C2_4_err,
        v3_4,
        v3_4_err,
        C3_4_mean,
        C3_4_err,
    ]

    dN_mean = np.real(np.mean(vn_data_array1[:, 0] + vn_data_array2[:, 0]))
    dN_err = (np.std(vn_data_array1[:, 0] + vn_data_array2[:, 0])/np.sqrt(nev))
    if outputFileName_vn4 in written_files:
        f = open(outputFileName_vn4, 'a')
    else:
        f = open(outputFileName_vn4, 'w')
        written_files.add(outputFileName_vn4)
        f.write(
            "# cen  Nch  Nch_err  vn{4}  vn{4}_err  Cn{4}  Cn{4}_err (n=2-3)\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for ires in results:
        f.write("  {:.5e}".format(ires))
    f.write("\n")
    f.close()

    # now the ratios
    r2_mean, r2_err = jackknife_mean_err(r2_array)
    r3_mean, r3_err = jackknife_mean_err(r3_array)

    F2_mean, F2_err = jackknife_mean_err(F2_array)
    F3_mean, F3_err = jackknife_mean_err(F3_array)

    results = [
        r2_mean, r2_err, F2_mean, F2_err, r3_mean, r3_err, F3_mean, F3_err
    ]
    if outputFileName42 in written_files:
        f = open(outputFileName42, 'a')
    else:
        f = open(outputFileName42, 'w')
        written_files.add(outputFileName42)
        f.write(
            "# cen  Nch  Nch_err  vn{4}/vn{2}  (vn{4}/vn{2})_err  Fn  Fn_err "
            "(n = 2-3)\n")
        f.write("# Fn = sqrt((vn{2}^2 - vn{4}^2)/(vn{2}^2 + vn{4}^2))\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for ires in results:
        f.write("  {:.5e}".format(ires))
    f.write("\n")
    f.close()
    return


def calcualte_vn_2_no_rap_gap(vn_data_array, outputFileName, cenLabel):
    """
        this function computes vn{2} and its stat. err.
    """
    nev = len(vn_data_array[:, 0])
    dN = np.real(vn_data_array[:, -1])
    dN = dN.reshape(len(dN), 1)
    Qn_array = dN*vn_data_array[:, 2:-2]

    # multiplicity-weighted <<2>>: weights n^2 from the multiplicity per
    # oversample n (see reweight_correlator)
    n = np.real(vn_data_array[:, 0]).reshape(-1, 1)
    corr_w, weight = reweight_correlator(
        np.real(Qn_array*np.conj(Qn_array)) - dN, dN*(dN - 1),
        np.broadcast_to(n**2, Qn_array.shape))
    vn2_sq, vn2_sq_err = ratio_of_means(corr_w, weight)
    vn_2 = np.nan_to_num(np.sqrt(vn2_sq))
    vn_2_err = np.nan_to_num(vn2_sq_err/2./vn_2)
    dN_mean = np.real(np.mean(vn_data_array[:, 0]))/2.
    dN_err = np.std(vn_data_array[:, 0])/(2.*np.sqrt(nev))
    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# cen  Nch  Nch_err  vn{2}  vn{2}_err (n = 1-9)\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for i in range(len(vn_2)):
        f.write("  {:.5e}  {:.5e}".format(vn_2[i], vn_2_err[i]))
    f.write("\n")
    f.close()
    return


def calcualte_vn_2_with_gap(vn_data_array_sub1, vn_data_array_sub2,
                            outputFileName, cenLabel):
    """
        this function computes vn{2} and its stat. err.
        using two subevents with a eta gap
    """
    nev = len(vn_data_array_sub1[:, 0])
    dN1 = np.real(vn_data_array_sub1[:, -1])
    dN1 = dN1.reshape(len(dN1), 1)
    dN2 = np.real(vn_data_array_sub2[:, -1])
    dN2 = dN2.reshape(len(dN2), 1)
    Qn_array1 = dN1*vn_data_array_sub1[:, 2:-2]
    Qn_array2 = dN2*vn_data_array_sub2[:, 2:-2]

    # multiplicity-weighted <<2>>_{a|b}, as in the experimental Q-cumulants:
    # weights n_a*n_b from the multiplicities per oversample (see
    # reweight_correlator), not equal weights per event
    n1 = np.real(vn_data_array_sub1[:, 0]).reshape(-1, 1)
    n2 = np.real(vn_data_array_sub2[:, 0]).reshape(-1, 1)
    corr_w, weight = reweight_correlator(
        np.real(Qn_array1*np.conj(Qn_array2)),
        np.broadcast_to(dN1*dN2, Qn_array1.shape),
        np.broadcast_to(n1*n2, Qn_array1.shape))
    vn2_sq, vn2_sq_err = ratio_of_means(corr_w, weight)
    vn_2 = np.nan_to_num(np.sqrt(vn2_sq))
    vn_2_err = np.nan_to_num(vn2_sq_err/2./vn_2)
    dN_mean = np.real(
        np.mean(vn_data_array_sub1[:, 0] + vn_data_array_sub2[:, 0]))
    dN_err = (np.std(vn_data_array_sub1[:, 0] + vn_data_array_sub2[:, 0])
              /np.sqrt(nev))
    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# cen  Nch  Nch_err  vn{2}  vn{2}_err (n = 1-9)\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for i in range(len(vn_2)):
        f.write("  {:.5e}  {:.5e}".format(vn_2[i], vn_2_err[i]))
    f.write("\n")
    f.close()
    return


try:
    database_file = str(sys.argv[1])
except IndexError:
    help_message()

with open(database_file, "rb") as pf:
    data = pickle.load(pf)

dNdyDict = {}
for event_name in data.keys():
    if 'global' not in event_name:
        Nch = np.real(data[event_name]['ALICE_V0A_eta_2p8_5p1_pT_0_4'][0]
                      + data[event_name]['ALICE_V0C_eta_-3p7_-1p7_pT_0_4'][0])
        dNdyDict[event_name] = Nch
dNdyList = -np.sort(-np.array(list(dNdyDict.values())))
print(f"Number of good events: {len(dNdyList)}")

for icen in range(len(centralityCutList) - 1):
    if centralityCutList[icen + 1] < centralityCutList[icen]:
        continue

    selected_events_list = []
    dN_dy_cut_high = dNdyList[int(len(dNdyList)*centralityCutList[icen]/100.)]
    dN_dy_cut_low = dNdyList[min(
        len(dNdyList) - 1, int(len(dNdyList)*centralityCutList[icen + 1]/100.))]

    if len(dNcutList) == len(centralityCutList):
        dN_dy_cut_high = dNcutList[icen]
        dN_dy_cut_low = dNcutList[icen + 1]

    for event_name in dNdyDict.keys():
        if (dNdyDict[event_name] > dN_dy_cut_low
                and dNdyDict[event_name] <= dN_dy_cut_high):
            selected_events_list.append(event_name)

    nev = len(selected_events_list)
    if nev <= 0:
        continue

    cenLabel = (centralityCutList[icen]
                + centralityCutList[icen + 1])/2.*centralityRange
    print("analysis {}%-{}% nev = {}...".format(
        centralityCutList[icen]*centralityRange,
        centralityCutList[icen + 1]*centralityRange, nev))
    print("dNdy: {0:.2f} - {1:.2f}".format(dN_dy_cut_low, dN_dy_cut_high))

    piddNArr = []
    pidmeanpTArr = []
    ETArr = []
    for event_name in selected_events_list:
        dNtmp = []
        meanpTtmp = []
        dNtmp.append(data[event_name]['Nch'])
        meanpTtmp.append(data[event_name]['mean_pT_ch'])
        ETArr.append(data[event_name]['ET'])
        for pidName in pidList:
            tmp = data[event_name][f'{pidName}_dNdy_meanpT']
            dNtmp.append(tmp[0])
            meanpTtmp.append(tmp[1])
        piddNArr.append(dNtmp)
        pidmeanpTArr.append(meanpTtmp)
    piddNArr = np.array(piddNArr)
    pidmeanpTArr = np.array(pidmeanpTArr)
    ETArr = np.array(ETArr)

    calculate_pid_dN(piddNArr, "pid_dN.dat", cenLabel)
    calculate_pid_meanpT(pidmeanpTArr, np.real(piddNArr), "pid_meanpT.dat",
                         cenLabel)
    calculate_ET(ETArr, "ET.dat", cenLabel)

# antiparticle-to-particle yield ratios in the ALICE centrality classes
if 'pTArr' not in data['global']:
    print("Warning: no pT-differential spectra in the database; "
          + "skip the antiparticle-to-particle ratios")
else:
    pTArr = np.real(np.array(data['global']['pTArr']))
    for icen in range(len(ratioCentralityCutList) - 1):
        cen_low = ratioCentralityCutList[icen]
        cen_high = ratioCentralityCutList[icen + 1]
        selected_events_list = select_events(dNdyDict, dNdyList, cen_low,
                                             cen_high)
        if len(selected_events_list) == 0:
            continue
        print("ratios {}%-{}% nev = {}...".format(cen_low, cen_high,
                                                  len(selected_events_list)))
        calculate_pid_ratios(data, selected_events_list, pTArr,
                             "pid_ratios.dat", (cen_low, cen_high))
