#!/usr/bin/env python3

import sys
import pickle
import numpy as np

# output files written in this run: the first write of a file truncates
# it, so a rerun does not append to the results of an earlier run
written_files = set()


def help_message():
    print("Usage: {0} database_file".format(sys.argv[0]))
    exit(0)


centralityRange = 1.
Reg_centrality_cut_list = [
    0., 5., 10., 20., 30., 40., 50., 60., 70., 80., 90., 100.
]
centralityCutList = Reg_centrality_cut_list
#centralityCutList = [0, 1, 2, 3, 4, 6, 8, 10, 15, 20, 30, 40, 50, 60,
#                     70, 80, 90, 100]
dNcutList = []  # pre-defined Nch cut if simulation is not minimum bias

# width (in percent of the event sample) of the narrow multiplicity intervals
# in which <pT> is subtracted; the paper uses narrow intervals of the V0
# multiplicity to remove the variation of <pT> within a centrality class
subBinWidth = 1.

# pseudorapidity width of each of the two subevents (0 < eta < 0.8 and
# -0.8 < eta < 0)
subEventDeta = 0.8


def computeJKMeanandErr(dataArr):
    nev = len(dataArr)
    dataMean = np.mean(dataArr)
    dataErr = np.sqrt((nev - 1)/nev*np.sum((dataArr - dataMean)**2))
    return dataMean, dataErr


def signed_sqrt(x):
    return np.sign(x)*np.sqrt(np.abs(x))


def calculate_pTfluct(dataArr1, dataArr2, subBinIdx, outputFileHeader: str,
                      cenLabel: float) -> None:
    """
        paper: https://arxiv.org/pdf/2411.09334v2
        this function calculates the normalized transverse momentum
        correlator sqrt(<<Delta pT1 Delta pT2>>)/<<pT>>

        <<Delta pT1 Delta pT2>> is the event average, with equal event
        weights, of (<pT>_1 - <<pT>>)(<pT>_2 - <<pT>>), where <pT>_1 and
        <pT>_2 are the event-wise mean pT in 0 < eta < 0.8 and
        -0.8 < eta < 0. <<pT>> is subtracted in narrow multiplicity
        intervals (subBinIdx) so that the variation of <pT> with
        multiplicity within the centrality class does not contribute. In
        each interval the covariance is normalized by (n - 1) to correct
        for the subtraction of the sample mean.

        dataArr = [N, <pT>, Vn, ET, totalN]
    """
    nev = len(dataArr1[:, 0])
    pT1 = np.real(dataArr1[:, 1])
    pT2 = np.real(dataArr2[:, 1])

    # sums in each narrow multiplicity interval
    bins, binIdx = np.unique(subBinIdx, return_inverse=True)
    nb = np.bincount(binIdx).astype(float)
    S1 = np.bincount(binIdx, weights=pT1)
    S2 = np.bincount(binIdx, weights=pT2)
    S12 = np.bincount(binIdx, weights=pT1*pT2)

    def covariance(n, s1, s2, s12):
        good = n > 1
        num = np.sum(np.where(good, s12 - s1*s2/np.where(good, n, 1.), 0.))
        den = np.sum(np.where(good, n - 1., 0.))
        return num/den

    # calcualte observables with Jackknife resampling method
    meanPT_array = np.zeros(nev)
    varPT_array = np.zeros(nev)
    sumPT = np.sum(pT1 + pT2)/2.
    for iev in range(nev):
        b = binIdx[iev]
        n_jk, S1_jk, S2_jk, S12_jk = (nb.copy(), S1.copy(), S2.copy(),
                                      S12.copy())
        n_jk[b] -= 1
        S1_jk[b] -= pT1[iev]
        S2_jk[b] -= pT2[iev]
        S12_jk[b] -= pT1[iev]*pT2[iev]
        meanPT_array[iev] = (sumPT - (pT1[iev] + pT2[iev])/2.)/(nev - 1)
        varPT_array[iev] = (signed_sqrt(covariance(n_jk, S1_jk, S2_jk, S12_jk))
                            /meanPT_array[iev])

    covPT = covariance(nb, S1, S2, S12)
    if covPT < 0:
        print(f"Warning: <<Delta pT1 Delta pT2>> = {covPT:.3e} < 0 "
              + f"at centrality {cenLabel}; writing -sqrt(|C|)/<pT>")
    if np.sum(nb[nb > 1]) < 0.9*nev:
        print("Warning: more than 10% of the events are in multiplicity "
              + f"intervals with a single event at centrality {cenLabel}")

    meanPTMean, meanPTErr = computeJKMeanandErr(meanPT_array)
    varPTMean, varPTErr = computeJKMeanandErr(varPT_array)

    pTfluctResults = [
        meanPTMean,
        meanPTErr,
        varPTMean,
        varPTErr,
    ]

    # dNch/deta in |eta| < 0.8, 0.15 < pT < 2 GeV (x axis of HEPData Table 2)
    dNdeta = np.real(dataArr1[:, 0] + dataArr2[:, 0])/(2.*subEventDeta)
    dN_mean = np.mean(dNdeta)
    dN_err = np.std(dNdeta)/np.sqrt(nev)

    outputFileName = outputFileHeader + "pTFluct.dat"
    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# cen  dNch/deta  dNch/deta_err  <<pT>>  <<pT>>_err  "
                "sqrt(<<dpT1 dpT2>>)/<<pT>>  sqrt(<<dpT1 dpT2>>)/<<pT>>_err\n"
                "# dNch/deta in |eta| < 0.8, 0.15 < pT < 2 GeV; a negative "
                "correlator is written as -sqrt(|<<dpT1 dpT2>>|)/<<pT>>\n")
    f.write("{:.3f}  {:.5e}  {:.5e}".format(cenLabel, dN_mean, dN_err))
    for ires in pTfluctResults:
        f.write("  {:.5e}".format(ires))
    f.write("\n")
    f.close()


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

    # narrow multiplicity intervals inside the centrality class: equal-count
    # quantiles of the V0A + V0C multiplicity, about subBinWidth percent wide
    nSubBins = max(
        1,
        int(
            round((centralityCutList[icen + 1] - centralityCutList[icen])
                  /subBinWidth)))
    V0rank = np.argsort(np.argsort(
        [-dNdyDict[event_name] for event_name in selected_events_list],
        kind='stable'),
                        kind='stable')
    subBinIdx = (V0rank*nSubBins) // nev

    QnArr1 = []
    QnArr2 = []
    for event_name in selected_events_list:
        QnArr1.append(data[event_name]['ALICE_eta_0_0p8_pT_0p15_2'])
        QnArr2.append(data[event_name]['ALICE_eta_-0p8_0_pT_0p15_2'])
    QnArr1 = np.array(QnArr1)
    QnArr2 = np.array(QnArr2)
    calculate_pTfluct(QnArr1, QnArr2, subBinIdx, "ALICE", cenLabel)
