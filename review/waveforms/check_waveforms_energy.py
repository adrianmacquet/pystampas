#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Computes the energy of each waveform present in the waveforms/ directory 
directly from the + and x polarizations and compares it with the value
provided in the waveform description file.

Creates a txt file with a table summarizing the results.
"""

import os
import glob
import yaml

import numpy as np
from tabulate import tabulate

from pystampas.waveforms import compute_waveform_energy

c = 3e8
G = 6.67e-11
Mpc = 3.08e22
Msun = 1.988e30

wvf_yaml_files = sorted(glob.glob('../../waveforms/*.yml'))
n_wvf = len(wvf_yaml_files)


names = np.zeros(n_wvf, dtype='<U100')
fmin = np.zeros(n_wvf, dtype='<U100')
fmax = np.zeros(n_wvf, dtype='<U100')
duration = np.zeros(n_wvf, dtype='<U100')
distance = np.zeros(n_wvf, dtype='<U100')
energy = np.zeros(n_wvf, dtype='<U100')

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
        distance[i] = dic.get('DISTANCE', '0')
        if distance[i] == 'missing':
            distance[i] = 0
        print(name)
        names[i] = name
        energy[i] = format(dic.get('ENERGY', 0), '.3e')
        fmin[i] = dic.get('FMIN', 'missing')
        fmax[i] = dic.get('FMAX', 'missing')
        duration[i] = dic.get('DURATION', 'missing')

        energy_compute = compute_waveform_energy(name, float(distance[i]))
        energy_computed[i] = format(energy_compute, '.3e')
        err = (energy_compute - float(energy[i])) / float(energy[i])
        error[i] = format(err, '.3e')
        
        
    i = i + 1
        
        
table = np.column_stack((names, duration, distance,  fmin, fmax, energy, energy_computed, error))
T = tabulate(table, headers=['name', 'duration [s]', 'fmin [Hz]', 'fmax [Hz]', 'distance', 'reference energy', \
                             'computed energy', 'relative difference'], tablefmt='github')      
        
with open('waveforms_energy.txt', 'w') as f:
    f.write(T)        
        
        
        
        
