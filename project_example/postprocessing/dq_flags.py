#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jul  1 14:02:31 2021

@author: amacquet
"""

from gwpy.segments import DataQualityFlag

# Read flagged segments
filename = '/home/amacquet/These/analyses/O2_freqmed/DQflags/O2_H1_C02_flagged_segments.h5'
segs = DataQualityFlag.read(filename)

filename = '/home/amacquet/These/analyses/O2_freqmed/DQflags/clusters_H1_noCut.npy'
