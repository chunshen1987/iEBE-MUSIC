#!/usr/bin/env python3

import pickle
import sys
import string
import random

import numpy as np


def help_message():
    print("Usage: {0} dataFile1 dataFile2 ...".format(sys.argv[0]))
    print("merge dataFile2 ... into dataFile1")
    exit(0)


if len(sys.argv) < 3:
    help_message()

database_file1 = str(sys.argv[1])
database_fileList = [str(i) for i in sys.argv[2:]]

with open(database_file1, "rb") as pf:
    data1 = pickle.load(pf)
print(f"File {database_file1} has {len(list(data1.keys()))} entries ...")


def same_global(global1, global2) -> bool:
    """check that two databases share the same grids in 'global'"""
    if global1.keys() != global2.keys():
        return False
    return all(
        np.array_equal(np.asarray(global1[key]), np.asarray(global2[key]))
        for key in global1)


letters = string.ascii_lowercase
for i, database_file2 in enumerate(database_fileList):
    keyList = set(data1.keys())
    with open(database_file2, "rb") as pf:
        data2 = pickle.load(pf)
    print(f"File {database_file2} has {len(list(data2.keys()))} entries ...")

    # 'global' holds the grids shared by all events; keep a single copy
    global2 = data2.pop("global", None)
    if global2 is not None:
        if "global" not in data1:
            data1["global"] = global2
        elif not same_global(data1["global"], global2):
            print(f"Warning: the 'global' grids of {database_file2} differ "
                  + f"from those of {database_file1}; keeping the latter.")

    key2 = set(data2.keys())
    if len(keyList.intersection(key2)) > 0:
        addLetter = letters[i] if i < len(letters) else str(i)
        for key_i in list(data2.keys()):
            newKey = f"{key_i}_{addLetter}"
            if newKey in keyList:
                print(f"Error: renamed event {newKey} already exists.")
                exit(1)
            data2[newKey] = data2.pop(key_i)
    data1 = data1 | data2

with open("combined.pkl", "wb") as pf:
    pickle.dump(data1, pf)
