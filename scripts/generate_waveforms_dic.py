#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Sep 16 14:01:32 2022

@author: amacquet
"""

# import argparse

# def parse_input():
#     parser = argparse.ArgumentParser()
#     parser.add_argument('run', type=str)
#     parser.add_argument('t_start', type=float)
#     parser.add_argument('t_end', type=float)
#     parser.add_argument('paramsFile', type=str)

#     parser.add_argument('--ifos', type=str, nargs='+')
#     parser.add_argument('--calibration', type=str, nargs='+')
#     parser.add_argument('--outputFile', type=str, default=None)

#     args=parser.parse_args()

#     return args

# args = parse_input()

import os
import glob
import yaml

import numpy as np
from tabulate import tabulate

from pystampas.utils import compute_waveform_energy, compute_waveform_hrss

wvf_yaml_files = sorted(glob.glob('../waveforms/*.yml'))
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

i = 0
for file in wvf_yaml_files:
    if file == 'dic.yml':
        continue
    with open(file, 'r') as f:
        dic = yaml.load(f, Loader=yaml.FullLoader)
        name = os.path.split(file)[-1]
        name = name[:-4]
        print(name)
        names[i] = name
        hrss[i] = dic.get('HRSS', 'missing')
        fmin[i] = dic.get('FMIN', 'missing')
        fmax[i] = dic.get('FMAX', 'missing')
        duration[i] = dic.get('DURATION', 'missing')
        distance[i] = dic.get('DISTANCE', 'missing')
        energy[i] = dic.get('ENERGY', 'missing')

        hrss_computed[i] = format(compute_waveform_hrss(name), '.3e')
        
        if distance[i] == 'missing' or distance[i] == 'adhoc':
            energy_computed[i] = 'missing'
        else:
            energy_computed[i] = format(compute_waveform_energy(name, float(distance[i])), '.3e')

    i = i + 1
        
        
table = np.column_stack((names, duration, fmin, fmax, hrss, hrss_computed, distance,\
                         energy, energy_computed))
T = tabulate(table, headers=['name', 'duration [s]', 'fmin [Hz]', 'fmax [Hz]', 'hrss', \
                             'true hrss', 'distance [Mpc]', 'energy [Solar masses]',\
                             'true energy'], tablefmt='github')      
        
with open('waveforms_dic.txt', 'w') as f:
    f.write(T)        
        
        
        
        
