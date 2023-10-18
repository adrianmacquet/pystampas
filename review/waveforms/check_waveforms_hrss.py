#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Computes the hrss of each waveform present in the waveforms/ directory directly from the + and x polarizations
and compares it with the value provided in the waveform description file.

Creates a txt file with a table summarizing the results.
"""

import os
import glob
import yaml

import numpy as np
from tabulate import tabulate

from pystampas.utils import compute_waveform_energy, compute_waveform_hrss

wvf_yaml_files = sorted(glob.glob('../../waveforms/*.yml'))
n_wvf = len(wvf_yaml_files)


names = np.zeros(n_wvf, dtype='<U100')
hrss = np.zeros(n_wvf, dtype='<U100')
fmin = np.zeros(n_wvf, dtype='<U100')
fmax = np.zeros(n_wvf, dtype='<U100')
duration = np.zeros(n_wvf, dtype='<U100')
distance = np.zeros(n_wvf, dtype='<U100')
energy = np.zeros(n_wvf, dtype='<U100')

hrss_computed = np.zeros(n_wvf, dtype='<U100')
energy_computed = np.zeros(n_wvf, dtype='<U100')

error = np.zeros(n_wvf, dtype='<U100')

i = 0
for file in wvf_yaml_files:
    if file == 'dic.yml':
        continue
    with open(file, 'r') as f:
        dic = yaml.load(f, Loader=yaml.FullLoader)
        if dic['TYPE'] == 'onthefly':
            continue
            
        name = os.path.split(file)[-1]
        name = name[:-4]
        print(name)
        names[i] = name
        hrss[i] = dic.get('HRSS', 'missing')
        fmin[i] = dic.get('FMIN', 'missing')
        fmax[i] = dic.get('FMAX', 'missing')
        duration[i] = dic.get('DURATION', 'missing')
        distance[i] = dic.get('DISTANCE', 'missing')

        hrss_compute = compute_waveform_hrss(name)
        hrss_computed[i] = format(hrss_compute, '.3e')
        err = (hrss_compute - float(hrss[i])) / float(hrss[i])
        error[i] = format(err, '.3e')
    i = i + 1
        
        
table = np.column_stack((names, duration, fmin, fmax, hrss, hrss_computed, error))
T = tabulate(table, headers=['name', 'duration [s]', 'fmin [Hz]', 'fmax [Hz]', 'reference hrss', \
                             'computed hrss', 'relative difference'], tablefmt='github')      
        
with open('waveforms_hrss.txt', 'w') as f:
    f.write(T)        
        
        
        
        
