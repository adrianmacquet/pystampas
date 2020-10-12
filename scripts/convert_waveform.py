#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Converts a waveform file formated in 3 columns (t, h+, hx) to a 2-column file (hp, hx).
"""

import sys

import numpy as np


waveform_file = sys.argv[1]
new_waveform_file = sys.argv[2]
data = np.loadtxt(waveform_file, comments='%')
new_data = np.column_stack((data[:,1], data[:,2]))
np.savetxt(new_waveform_file, new_data)