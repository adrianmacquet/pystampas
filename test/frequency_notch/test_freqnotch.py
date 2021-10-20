#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Oct 20 13:55:20 2021

@author: amacquet
"""

import os

import numpy as np
import matplotlib.pyplot as plt

from pystampas.preproc import preproc_for_one_window
from pystampas.params import read_yaml

# Generate random ft-maps with different resolutions
default_params = read_yaml(os.environ['STAMPASDIR'] + '/params/utils.yml')

default_params['DELTA_T'] = [0.5, 1.0, 2.0, 4.0]
default_params['DELTA_F'] = [1/dt for dt in  [0.5, 1.0, 2.0, 4.0]]

#ftmaps = preproc_for_one_window('H1', 1185580818, 1185581218, default_params)

# Get frequency file

freqs = np.loadtxt('frequencies_notched.txt')

for ftmap in ftmaps:
    ftmap.notch_frequencies(freqs)
    
print(freqs)
ftmaps[0].abs().plot()
ftmaps[1].abs().plot()    
