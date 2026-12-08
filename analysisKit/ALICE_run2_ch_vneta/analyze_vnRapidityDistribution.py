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


def computeJKMeanandErr(dataArr):
    nev, nEta = dataArr.shape
    dataMean = np.mean(dataArr, axis=0)
    dataErr = np.sqrt((nev - 1)/nev*np.sum((dataArr - dataMean)**2, axis=0))
    return dataMean, dataErr


def window_weights(etaArr, etaWindow):
    """
        fraction of each eta bin (centred at etaArr, width deta) that lies
        inside etaWindow = [etaMin, etaMax]
    """
    dEta = etaArr[1] - etaArr[0]
    if (etaWindow[0] < etaArr[0] - dEta/2.
            or etaWindow[1] > etaArr[-1] + dEta/2.):
        print(f"The eta window {etaWindow} is outside the eta grid")
        exit(1)
    low = np.maximum(etaArr - dEta/2., etaWindow[0])
    high = np.minimum(etaArr + dEta/2., etaWindow[1])
    return np.clip(high - low, 0., None)/dEta


def window_sums(etaArr, dataArr, nOrder, etaWindow):
    """
        sum the eta bins of an eta window for every event

        returns the flow vector Q_n and the particle number pooled over
        the oversamples, and the mean particle number per oversample
    """
    weights = window_weights(etaArr, etaWindow)
    dEta = etaArr[1] - etaArr[0]
    Qn = np.sum(dataArr[:, nOrder + 1, :]*dataArr[:, -1, :]*weights, axis=1)
    totalN = np.sum(np.real(dataArr[:, -1, :])*weights, axis=1)
    n = np.sum(np.real(dataArr[:, 0, :])*dEta*weights, axis=1)
    return Qn, totalN, n


def two_particle_correlator(Qn1, totalN1, n1, Qn2, totalN2, n2):
    """
        per-event two-particle correlator between two eta regions that do
        not overlap, and its event weight

        The correlator uses the flow vectors pooled over the oversamples.
        The event weight is the number of pairs per oversample, n1*n2, as in
        the ALICE pair-weighted average, so events with more oversamples do
        not get a larger weight.
    """
    pairs = totalN1*totalN2
    good = pairs > 0.
    correlator = np.divide(np.real(Qn1*np.conj(Qn2)),
                           pairs,
                           out=np.zeros(np.shape(pairs)),
                           where=good)
    weight = np.where(good, n1*n2, 0.)
    return correlator, weight


def calculate_vneta(etaArr, dataArr, etaRefNeg, etaRefPos, nOrder,
                    outputFileName: str) -> None:
    """
        this function calculates the pseudorapidity dependence of v_n{2}
        (arXiv:2307.11116, Eq. 1)

            v_n(eta) = <<2'>>/sqrt(<<2>>)

        The particles of interest at eta >= 0 are correlated with the
        reference region etaRefNeg, and those at eta < 0 with etaRefPos.
        <<2>> correlates the two reference regions. The reference regions
        may be asymmetric, as the FMD regions A and D in the paper.

        dataArr = [dN/deta, <pT>, Vn, dET/deta, totalN]
    """
    nev, _, nEta = dataArr.shape

    QnNeg, totalNNeg, nNeg = window_sums(etaArr, dataArr, nOrder, etaRefNeg)
    QnPos, totalNPos, nPos = window_sums(etaArr, dataArr, nOrder, etaRefPos)

    Qneta = dataArr[:, nOrder + 1, :]*dataArr[:, -1, :]
    totalNeta = np.real(dataArr[:, -1, :])
    neta = np.real(dataArr[:, 0, :])*(etaArr[1] - etaArr[0])

    posIdx = (etaArr >= 0)
    QnRef = np.where(posIdx, QnNeg[:, None], QnPos[:, None])
    totalNRef = np.where(posIdx, totalNNeg[:, None], totalNPos[:, None])
    nRef = np.where(posIdx, nNeg[:, None], nPos[:, None])
    c2p, w2p = two_particle_correlator(Qneta, totalNeta, neta, QnRef, totalNRef,
                                       nRef)
    c2, w2 = two_particle_correlator(QnPos, totalNPos, nPos, QnNeg, totalNNeg,
                                     nNeg)

    # calcualte observables with Jackknife resampling method
    vnEta_array = np.zeros([nev, nEta])
    for iev in range(nev):
        array_idx = [True]*nev
        array_idx[iev] = False
        array_idx = np.array(array_idx)

        # averages weighted by the number of particle pairs per oversample
        num = (np.sum(w2p[array_idx]*c2p[array_idx], axis=0)
               /np.sum(w2p[array_idx], axis=0))
        den = np.sum(w2[array_idx]*c2[array_idx])/np.sum(w2[array_idx])
        vnEta_array[iev, :] = num/np.sqrt(den)

    vnMean, vnErr = computeJKMeanandErr(vnEta_array)

    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# eta  v_n(eta)  v_n(eta)_err\n")
    for ieta in range(nEta):
        f.write("{:.3f}  {:.5e}  {:.5e}\n".format(etaArr[ieta], vnMean[ieta],
                                                  vnErr[ieta]))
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

    cenLabel = "{:02d}-{:02d}".format(int(centralityCutList[icen]),
                                      int(centralityCutList[icen + 1]))
    print("analysis {}%-{}% nev = {}...".format(
        centralityCutList[icen]*centralityRange,
        centralityCutList[icen + 1]*centralityRange, nev))
    print("dNdy: {0:.2f} - {1:.2f}".format(dN_dy_cut_low, dN_dy_cut_high))

    etaArr = data['global']['etaArr']
    QnArrEta = []
    for event_name in selected_events_list:
        QnArrEta.append(data[event_name]['chVneta_pT_0_4'])

    QnArrEta = np.array(QnArrEta)

    # mid-rapidity reference: TPC 0.8 < |eta| < 1.0
    # (|Delta eta| > 0.8 at mid-rapidity, > 2.6 forward)
    for n in [2, 3]:
        calculate_vneta(etaArr, QnArrEta, [-1.0, -0.8], [0.8, 1.0], n,
                        f"ALICE_v{n}eta_0p8_2p6_C{cenLabel}.txt")
    # forward reference: FMD regions A (-3.5 < eta < -1.8) and
    # D (1.8 < eta < 5.0) (|Delta eta| > 2.0 at mid-rapidity, > 3.8 forward)
    for n in [2, 3]:
        calculate_vneta(etaArr, QnArrEta, [-3.5, -1.8], [1.8, 5.0], n,
                        f"ALICE_v{n}eta_2_3p8_C{cenLabel}.txt")
    # TPC reference 0.2 < |eta| < 1.0 (|Delta eta| > 2 for forward eta)
    for n in [2, 3]:
        calculate_vneta(etaArr, QnArrEta, [-1.0, -0.2], [0.2, 1.0], n,
                        f"ALICE_v{n}eta_forward_2_C{cenLabel}.txt")
