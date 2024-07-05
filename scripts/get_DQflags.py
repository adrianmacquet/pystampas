#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Get list of active DQ flags at a given time.

Arguments
---------
ifo : str
    Detector name.
time : float
    GPS time
file : str
    Path to file containing the list of active segments for each flag.
"""

import argparse

from gwpy.segments import DataQualityDict, Segment


def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument("ifo", type=str, help="Detector name")
    parser.add_argument("time", type=float, help="GPS time")
    parser.add_argument("dur", type=float, help="Duration")
    parser.add_argument(
        "VDF",
        type=str,
        help="Path to VDF file containing the \
                        list of flags.",
    )
    args = parser.parse_args()

    return args


args = parse_input()

fp = args.VDF
ifo = args.ifo
time = args.time
dur = args.dur

segment_of_interest = Segment(time, time + dur)

# print('Read veto definer file ' + fp)

flags = DataQualityDict.from_veto_definer_file(
    fp, start=time, end=time + dur, ifo=ifo, format="ligolw"
)
flags.populate()

print(
    "\nList of "
    + ifo
    + " DQ flags active within "
    + str(dur)
    + "s of GPS time "
    + str(time)
    + ":"
)

noFlag = True

for fl in flags:
    flag = flags[fl]
    if flag.ifo != ifo:
        continue
    if flag.active.intersects_segment(segment_of_interest) == True:
        noFlag = False
        print("Flag: " + flag.name)
        print("Category: " + str(flag.category))
        print("Deadtime: " + str(flag.livetime) + " s")
        print("Description: " + str(flag.description))

if noFlag == True:
    print("no coincident DQ flag found in veto definer file " + fp + ".")
