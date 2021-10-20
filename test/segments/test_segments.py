#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Oct 20 10:30:16 2021

@author: amacquet
"""

import numpy as np

from pystampas.segments import generate_intersected_segments

generate_intersected_segments(['H1', 'L1'], 'O3', 'C01', t_start=1238175433, \
                                                   t_end=1253973796)
segments_pystampas = np.genfromtxt('segments/segments-H1L1.txt')
segments_STAMPAS = np.genfromtxt('jobsH1L1.txt')

# STAMP-AS remove segments with length lower than 200 s while PySTAMPAS does not at this stage
good_segments = np.where(segments_pystampas[:,3]>=200)
segments_pystampas = segments_pystampas[good_segments]

print(len(segments_STAMPAS), len(segments_pystampas))

good_start = np.all(segments_STAMPAS[:,1] == segments_pystampas[:,1])
good_stop = np.all(segments_STAMPAS[:,2] == segments_pystampas[:,2])

segments_ok = good_start and good_stop

if segments_ok == True:
    print('All segments are identical between STAMP-AS and PySTAMPAS')
else:
    print('Segments are not identical between STAMP-AS and PySTAMPAS.')