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
centralityCutList = [0, 5, 10, 20, 40]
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


def calculate_vneta_3sub(etaArr, dataArr, etaRef1, etaRef2, etaRef3, etaRef4,
                         nOrder: int, outputFileName: str) -> None:
    """
        this function calculates the pseudorapidity dependence of v_n with
        the 3x2PC method (arXiv:2308.16590, Eq. 5)

            v_n(eta) = sqrt(V_nn(eta, A) V_nn(eta, B) / V_nn(A, B))

        Each V_nn is a two-particle correlator averaged over events with the
        number of particle pairs per oversample as weight.

        The model has p as the projectile (+z) and Pb as the target (-z), and
        the toolkit boosts it to the ALICE laboratory frame
        (rapidity_shift = +0.465), so Pb goes toward negative eta. The
        reference windows below are the ALICE windows with eta -> -eta, and the
        output is written with eta -> -eta, in the ALICE convention (Pb-going
        direction at positive eta).

        dataArr = [dN/deta, <pT>, Vn, dET/deta, totalN]
    """
    nev, _, nEta = dataArr.shape

    refs = {
        i: window_sums(etaArr, dataArr, nOrder, window)
        for i, window in enumerate([etaRef1, etaRef2, etaRef3, etaRef4], 1)
    }

    Qneta = dataArr[:, nOrder + 1, :]*dataArr[:, -1, :]
    totalNeta = np.real(dataArr[:, -1, :])
    neta = np.real(dataArr[:, 0, :])*(etaArr[1] - etaArr[0])

    # (POI eta range, reference A, reference B), in model coordinates
    etaRegions = [
        (np.abs(etaArr) < 1.5, 3, 4),
        (etaArr < -1.5, 2, 4),
        (etaArr > 1.5, 1, 3),
    ]
    terms = []
    for poiIdx, refA, refB in etaRegions:
        QA, NA, nA = refs[refA]
        QB, NB, nB = refs[refB]
        cA, wA = two_particle_correlator(Qneta[:, poiIdx], totalNeta[:, poiIdx],
                                         neta[:, poiIdx], QA[:, None],
                                         NA[:, None], nA[:, None])
        cB, wB = two_particle_correlator(Qneta[:, poiIdx], totalNeta[:, poiIdx],
                                         neta[:, poiIdx], QB[:, None],
                                         NB[:, None], nB[:, None])
        cAB, wAB = two_particle_correlator(QA, NA, nA, QB, NB, nB)
        terms.append((poiIdx, cA, wA, cB, wB, cAB, wAB))

    def weighted_mean(c, w, idx):
        return np.sum(w[idx]*c[idx], axis=0)/np.sum(w[idx], axis=0)

    # calcualte observables with Jackknife resampling method
    vn2Eta_array = np.zeros([nev, nEta])
    for iev in range(nev):
        array_idx = [True]*nev
        array_idx[iev] = False
        array_idx = np.array(array_idx)

        for poiIdx, cA, wA, cB, wB, cAB, wAB in terms:
            vn2Eta_array[iev, poiIdx] = (weighted_mean(cA, wA, array_idx)
                                         *weighted_mean(cB, wB, array_idx)
                                         /weighted_mean(cAB, wAB, array_idx))
    # a negative v_n^2 is written as -sqrt(|v_n^2|)
    vnEta_array = np.sign(vn2Eta_array)*np.sqrt(np.abs(vn2Eta_array))
    vnMean, vnErr = computeJKMeanandErr(vnEta_array)
    if np.any(vnMean < 0):
        print(f"Warning: negative v_n^2 at {np.sum(vnMean < 0)} eta points "
              + f"in {outputFileName}; written as -sqrt(|v_n^2|)")

    # write in the ALICE convention: eta -> -eta, eta ascending
    etaOut = 0. - etaArr[::-1]  # 0. - x avoids writing -0.000
    vnMean = vnMean[::-1]
    vnErr = vnErr[::-1]

    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# eta_lab (ALICE convention: Pb-going direction at eta > 0)  "
                "v_n(eta)  v_n(eta)_err\n")
    for ieta in range(nEta):
        f.write("{:.3f}  {:.5e}  {:.5e}\n".format(etaOut[ieta], vnMean[ieta],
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
        Nch = np.real(data[event_name]['ALICE_V0A_eta_-5p1_-2p8_pT_0_4'][0])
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

    # ALICE references (Pb-going at +eta): mid-rapidity POI with
    # (-3.1, -2.9) and (2.9, 3.1); eta > 1.7 with (-0.4, 0) and (-3.1, -2.9);
    # eta < -1.7 with (0, 0.4) and (2.9, 3.1). In model coordinates (eta ->
    # -eta) these are refs 3 and 4, refs 2 and 4 (eta < -1.5), and refs 1 and 3
    # (eta > 1.5).
    calculate_vneta_3sub(etaArr, QnArrEta, [-0.4, 0], [0, 0.4], [-3.1, -2.9],
                         [2.9, 3.1], 2, f"ALICE_v2eta_3sub_C{cenLabel}.txt")
