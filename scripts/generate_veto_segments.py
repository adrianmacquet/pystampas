#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Generate segments from a list of DQ flags.

Arguments
---------
vetos : str
    File containing the list of DQ flags to be used.
vetoDefFile : str
    Path to populated veto definer file (.h5 file)
saveFile : str
    Path to output file.
"""

import argparse
from datetime import datetime

import numpy as np
from gwpy.segments import DataQualityDict, DataQualityFlag


def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument("vetos", type=str, help="File containing vetos to use")
    parser.add_argument("vetoDefFile", type=str, help="Path to veto definer file")
    parser.add_argument("saveFile", type=str, help="Output file")
    args = parser.parse_args()

    return args


args = parse_input()

vetos_list = np.genfromtxt(args.vetos, dtype=str)
veto_def_file = args.vetoDefFile
filename = args.saveFile

print("Read veto definer file...")
vetos = DataQualityDict.read(veto_def_file)

vetoed_segments = DataQualityFlag()

if vetos_list.size == 1:
    vetoed_segments = vetos[str(vetos_list)]
else:
    for flag in vetos_list:
        veto = vetos[flag]

        vetoed_segments = vetoed_segments | veto

print("Total deadtime: " + str(vetoed_segments.livetime))

segments = vetoed_segments.active
segments.write(filename)

with open(filename, "a") as f:
    f.write(
        "# generated with scripts/generate_veto_segments.py on " + str(datetime.now())
    )

print("Done. Segments written in " + filename + ".")
