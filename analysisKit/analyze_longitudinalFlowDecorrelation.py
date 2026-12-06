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
centralityCutList = [0, 20, 40, 60]
#centralityCutList = [0, 1, 2, 3, 4, 6, 8, 10, 15, 20, 30, 40, 50, 60,
#                     70, 80, 90, 100]
dNcutList = []  # pre-defined Nch cut if simulation is not minimum bias


def computeJKMeanandErr(dataArr):
    nev, nEta = dataArr.shape
    dataMean = np.mean(dataArr, axis=0)
    dataErr = np.sqrt((nev - 1)/nev*np.sum((dataArr - dataMean)**2, axis=0))
    return dataMean, dataErr


def calculate_rneta(etaArr, dataArr, etaRef, nOrder: int,
                    outputFileName: str) -> None:
    """
        this function calculates the longitudinal decorrelation
        r_n =  (<Q_n(-eta) Q_n(etaRef)> + < Q_n(eta) Q_n(-etaRef)>)
              /(<Q_n(-eta) Q_n(-etaRef)> + < Q_n(eta) Q_n(etaRef)>)

        dataArr = [Nch, <pT>, Vn, totalN]
    """
    nev, nQn, nEta = dataArr.shape
    nQn = nQn - 3
    dN = np.real(dataArr[:, -1])

    etaRefMin = etaRef[0]
    etaRefMax = etaRef[1]
    etaRef1Interp = np.linspace(etaRefMin, etaRefMax, 16)
    etaRef2Interp = np.linspace(-etaRefMax, -etaRefMin, 16)
    QnRef1 = []
    QnRef2 = []
    for iev in range(nev):
        Qn1_interp = np.interp(etaRef1Interp, etaArr,
                               dataArr[iev, -1, :]*dataArr[iev, nOrder + 1, :])
        Qn2_interp = np.interp(etaRef2Interp, etaArr,
                               dataArr[iev, -1, :]*dataArr[iev, nOrder + 1, :])
        Q01_interp = np.interp(etaRef1Interp, etaArr, dataArr[iev, -1, :])
        Q02_interp = np.interp(etaRef2Interp, etaArr, dataArr[iev, -1, :])
        QnRef1.append(np.sum(Qn1_interp))
        QnRef2.append(np.sum(Qn2_interp))

    QnRef1 = np.array(QnRef1).reshape((nev, 1))
    QnRef2 = np.array(QnRef2).reshape((nev, 1))

    Qneta = dataArr[:, nOrder + 1, :]*dataArr[:, -1, :]
    rnNum = np.real(Qneta[:, ::-1]*np.conj(QnRef1) + Qneta*np.conj(QnRef2))
    rnDen = np.real(Qneta*np.conj(QnRef1) + Qneta[:, ::-1]*np.conj(QnRef2))

    # calcualte observables with Jackknife resampling method
    rn_array = np.zeros([nev, nEta])
    for iev in range(nev):
        array_idx = [True]*nev
        array_idx[iev] = False
        array_idx = np.array(array_idx)

        rn_array[iev, :] = (np.mean(rnNum[array_idx, :], axis=0)
                            /np.mean(rnDen[array_idx, :], axis=0))

    rnMean, rnErr = computeJKMeanandErr(rn_array)

    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# eta  r_n(eta)  r_n(eta)_err\n")
    for ieta in range(nEta):
        if etaArr[ieta] >= 0.:
            f.write("{:.3f}  {:.5e}  {:.5e}\n".format(etaArr[ieta],
                                                      rnMean[ieta],
                                                      rnErr[ieta]))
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
    QnArr = []
    for event_name in selected_events_list:
        QnArr.append(data[event_name]['chVneta_pT_0_4'])

    QnArr = np.array(QnArr)

    calculate_rneta(etaArr, QnArr, [3.5, 4.9], 2,
                    f"ALICE_r2eta_Ref_3p5_4p9_C{cenLabel}.txt")
    calculate_rneta(etaArr, QnArr, [3.5, 4.9], 3,
                    f"ALICE_r3eta_Ref_3p5_4p9_C{cenLabel}.txt")
    calculate_rneta(etaArr, QnArr, [2.1, 3.3], 2,
                    f"ALICE_r2eta_Ref_2p1_3p3_C{cenLabel}.txt")
    calculate_rneta(etaArr, QnArr, [2.1, 3.3], 3,
                    f"ALICE_r3eta_Ref_2p1_3p3_C{cenLabel}.txt")
