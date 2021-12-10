#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Jan 11 13:05:00 2021

@author: amacquet

Generate a sine damped waveform.

Arguments
---------
duration [s]
f0 [Hz]
hrss
"""

import os
import sys

import yaml
import numpy as np

from pystampas.utils import compute_hrss

# Parse input : fs, hrss, duration, f0...

duration = float(sys.argv[1])
f0 = float(sys.argv[2])
hrss_0 = float(sys.argv[3])

name = 'sineDamped-' + format(duration, '.0f') + 's-' + format(f0, '.0f') + 'Hz'
fs = 4096
tau = duration / 5
t = np.arange(0, duration, 1 / fs)
data_file = os.environ['STAMPASDIR'] + '/waveforms/data/' + name + '.txt'
dic_file =  os.environ['STAMPASDIR'] + '/waveforms/' + name + '.yml'

print('Generate damped sine signal with following parameters :')
print('Duration  \t' + str(duration) + ' s')
print('Frequency \t' + str(f0) + ' Hz')
print('Hrss \t\t' + str(hrss_0) + '\n')

# Generate sinusoid
hp = np.cos(2 * np.pi * f0 * t)
hx = np.cos(2 * np.pi * f0 * t)

# Generate exponential enveloppe
env = np.exp(-t / tau)

hp *= env
hx *= env

# Taper first and last second with hann window
n_pts = fs * 2.0
hann = np.hanning(n_pts)

hp[0:int(n_pts/2)] *= hann[0:int(n_pts/2)]
hx[0:int(n_pts/2)] *= hann[0:int(n_pts/2)]

hp[-int(n_pts/2):] *= hann[-int(n_pts/2):]
hx[-int(n_pts/2):] *= hann[-int(n_pts/2):]

# Normalize hrss
hrss = compute_hrss(np.column_stack((hp, hx)), fs)
norm = hrss_0 / hrss

hp *= norm
hx *= norm

# Save data
np.savetxt(data_file, np.column_stack((hp, hx)))
print('Data saved in ' + data_file + '.')
# Save metadata

dic = {'NAME' : name,
       'DISTANCE' : 'adhoc',
       'HRSS' : hrss_0,
       'FMIN' : f0 - 5,
       'FMAX' : f0 + 5,
       'DURATION' : duration,
       'FAMILY' : 'damped sine',
       'FS' : fs,
       'DATA' : 'data/' + name + '.txt'
       }

with open(dic_file, 'w') as f:
    yaml.dump(dic, f)

print('Dictionary saved in ' + dic_file + '.')














