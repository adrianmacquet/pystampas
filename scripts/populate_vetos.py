#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Query dqsegdb database for a given veto definer file to get the list active segments for each flag.

Arguments
---------
file: str
    Path to veto definer file
--output: str, optional
    Path to output file. Default is the same as 'file' but wuth a .h5 extension

Example
-------
python populate_vetos.py vetos/burst/O2/H1L1-HOFT_C02_O2_BURST.xml --output DQflags_O2.h5

Note
----
The output is an HDF5 file containing a gwpy DataQualityDict with the active segments for each flag.
Querying the database can take a long time.
"""

import argparse
import os

from gwpy.segments import DataQualityDict


def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument("file", type=str, help="Path to veto definer file")
    parser.add_argument("--output", type=str, help="Path to output file (optional)")
    args = parser.parse_args()

    return args


args = parse_input()

veto_definer_file = args.file
print("Query segments database for veto definer file " + veto_definer_file)
print("This may take a while...")
vetos = DataQualityDict.from_veto_definer_file(veto_definer_file)
try:
    vetos.populate()
except RuntimeError as e:
    print(e)
    print("Init proxy to access the database.")

if args.output is not None:
    filename = args.output
else:
    filename = os.environ["STAMPASDIR"] + "/" + veto_definer_file.replace("xml", "h5")
if os.path.exists(filename):
    os.remove(filename)
vetos.write(filename)
