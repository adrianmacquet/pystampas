#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Oct 12 13:41:33 2020

@author: amacquet
"""


import yaml
import numpy as np

from pystampas.utils import compute_hrss, compute_energy

waveform = 'bns'

dic = {'DATA':'data/bns.txt',
       'DISTANCE': 'adhoc',
       'TYPE':'file',
       'FMIN':40,
       'FMAX':1000,
       'FS':4096
       }

fname = '../waveforms/' + waveform + '.yml'


data = np.loadtxt('../waveforms/' + dic['DATA'])
hrss = compute_hrss(data, 4096)
energy = compute_energy(data, 4096, 1*1e6)


dic['HRSS'] = float(hrss)
dic['ENERGY'] = float(energy)

with open(fname, 'w') as f:
    yaml.dump(dic, f)

