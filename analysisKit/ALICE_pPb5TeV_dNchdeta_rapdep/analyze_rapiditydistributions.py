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
centralityCutList = [0, 5, 10, 20, 40, 60, 80, 100]
dNcutList = []  # pre-defined Nch cut if simulation is not minimum bias


def calculate_dNdeta(etaArr, dNdetaArr, outputFileName: str) -> None:
    """
        this function calculates the rapidity distribution of dN/deta

        etaArr[neta]
    """
    dNMean = np.mean(dNdetaArr, axis=0)
    dNerr = np.std(dNdetaArr, axis=0)/np.sqrt(len(dNdetaArr[:, 0]))

    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# eta_lab (ALICE convention: Pb-going direction at eta > 0)  "
                "dN/deta  dN/deta_err\n")
    for ieta in range(len(etaArr)):
        f.write("{:.3f}  {:.5e}  {:.5e}\n".format(etaArr[ieta], dNMean[ieta],
                                                  dNerr[ieta]))
    f.close()


def calculate_dETdeta(etaArr, dETdetaArr, outputFileName: str) -> None:
    """
        this function calculates the rapidity distribution of dET/deta

        etaArr[neta]
    """
    dETMean = np.mean(dETdetaArr, axis=0)
    dETerr = np.std(dETdetaArr, axis=0)/np.sqrt(len(dETdetaArr[:, 0]))

    if outputFileName in written_files:
        f = open(outputFileName, 'a')
    else:
        f = open(outputFileName, 'w')
        written_files.add(outputFileName)
        f.write("# eta_lab (ALICE convention: Pb-going direction at eta > 0)  "
                "dET/deta  dET/deta_err\n")
    for ieta in range(len(etaArr)):
        f.write("{:.3f}  {:.5e}  {:.5e}\n".format(etaArr[ieta], dETMean[ieta],
                                                  dETerr[ieta]))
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

    dNdetaArr = []
    dETdetaArr = []
    etaArr = data["global"]['etaArr']
    for event_name in selected_events_list:
        dNdetaArr.append(data[event_name]['dNch/deta'])
        dETdetaArr.append(data[event_name]['dET/deta'])

    dNdetaArr = np.array(dNdetaArr)
    dETdetaArr = np.array(dETdetaArr)

    # The default p-Pb run has p as the projectile (+z) and Pb as the target
    # (-z), and the toolkit boosts it to the ALICE laboratory frame
    # (rapidity_shift = +0.465), so Pb goes toward negative eta. ALICE defines
    # the Pb-going direction as positive eta_lab, so flip eta -> -eta (and
    # reverse the arrays to keep eta ascending) to write the results in the
    # ALICE convention.
    etaArr = 0. - etaArr[::-1]  # 0. - x avoids writing -0.000
    dNdetaArr = dNdetaArr[:, ::-1]
    dETdetaArr = dETdetaArr[:, ::-1]

    calculate_dNdeta(etaArr, dNdetaArr, f"ALICE_dNdeta_C{cenLabel}.txt")
    calculate_dETdeta(etaArr, dETdetaArr, f"ALICE_dETdeta_C{cenLabel}.txt")
