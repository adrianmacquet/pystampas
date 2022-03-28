#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Test script to check that the frequency notch mechanism is correctly implemented.
"""

import os

import numpy as np
import matplotlib.pyplot as plt

from pystampas.preproc import preproc_for_one_window
from pystampas.params import read_yaml
from pystampas.ftmap import FTmap

print('Test frequency notch for multi-resolution ft-maps')
# Generate random ft-maps with different resolutions
default_params = read_yaml(os.environ['STAMPASDIR'] + '/params/bkg.yml')
default_params['DO_MC'] = True
default_params['DELTA_T'] = [0.5, 1.0, 2.0, 4.0]
default_params['DELTA_F'] = [1/dt for dt in  [0.5, 1.0, 2.0, 4.0]]

print('Generate ft-maps of colored Gaussian noise')
ftmaps = preproc_for_one_window('H1', 1185580818, 1185581218, default_params)

# Get frequency file

freqs = np.loadtxt('frequencies_notched.txt')
print('List of frequency bins to be notched:')
print(freqs)
for ftmap in ftmaps:
    ftmap.notch_frequencies(freqs)
    
print('Plot multi-resolution ft-map')
ftmap = FTmap.concatenate(ftmaps)
ftmap.abs().plot()
plt.show()
