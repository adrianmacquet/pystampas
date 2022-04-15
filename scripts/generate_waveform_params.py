#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Oct 12 13:41:33 2020

@author: amacquet
"""


import yaml
import numpy as np
import sys

from pystampas.utils import compute_hrss, compute_energy

waveform = sys.argv[1]
distance = float(sys.argv[2])
print(waveform, distance)

data_name=''.join(["data/", waveform, ".txt"])

dic = {'DATA':data_name,
       'DISTANCE': 'adhoc',
       'TYPE':'file',
       'FMIN':145,
       'FMAX':155,
       'FS':4096
       }

fname = '../waveforms/' + waveform + '.yml'


data = np.loadtxt('../waveforms/' + dic['DATA'])
hrss = compute_hrss(data, 4096)
energy = compute_energy(data, 4096, distance)


dic['HRSS'] = float(hrss)
dic['ENERGY'] = float(energy)
print(hrss, energy)
#with open(fname, 'w') as f:
#    yaml.dump(dic, f)

