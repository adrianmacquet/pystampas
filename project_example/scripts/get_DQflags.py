#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Get Data Quality flags that are active for a given GPS time and detector.

Arguments
---------

"""

import argparse

from gwpy.segments import DataQualityDict, Segment

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('ifo', type=str, help='Detector name')
    parser.add_argument('time', type=float, help='GPS time')
    parser.add_argument('file', type=str, help='Path to veto definer file')

    args=parser.parse_args()

    return args

args = parse_input()

filename = args.file
ifo = args.ifo
time = args.time
    
segment_of_interest = Segment(time - 10, time + 10)

print('Read veto definer file ' + filename)
flags = DataQualityDict.read(filename)
print('List of ' + ifo + ' DQ flags active within 20s of GPS time ' + str(time) + ':')

noFlag = True

for fl in flags:
    flag = flags[fl]
    if flag.ifo != ifo:
        continue
    if flag.active.intersects_segment(segment_of_interest) == True:
        noFlag = False
        print('\nFlag: ' + flag.name)
        print('Category: ' + str(flag.category))
        print('Deadtime: ' + str(flag.livetime) + ' s')
        print('Description: ' + str(flag.description))
        
if noFlag == True:
    print('\nno coincident DQ flag found in veto definer file ' + filename + '.')
    