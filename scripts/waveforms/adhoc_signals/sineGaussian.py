#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Jan 11 13:05:00 2021

@author: amacquet

Generate a sine gaussian waveform.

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
from pystampas.utils import compute_energy

# Parse input : fs, hrss, duration, f0...
print(sys.argv)
if len(sys.argv) !=4:
    print('Arg 1: duration')
    print('Arg 2: frequency')
    print('Arg 3: nominal hrss')
    exit(1)

duration = float(sys.argv[1])
f0 = float(sys.argv[2])
hrss_0 = float(sys.argv[3])

name = 'sg-' + format(duration, '.0f') + 's-' + format(f0, '.0f') + 'Hz'
fs = 4096
tau = duration / 5
t = np.arange(0, duration, 1 / fs)
data_file = os.environ['STAMPASDIR'] + '/waveforms/data/' + name + '.txt'
dic_file =  os.environ['STAMPASDIR'] + '/waveforms/' + name + '.yml'

print('Generate damped sine signal with following parameters :')
print('Duration  \t' + str(duration) + ' s')
print('Frequency \t' + str(f0) + ' Hz')
print('Hrss \t\t' + str(hrss_0) + '\n')

# inclination angle / ellipticity (iota in degrees / psi in degrees )
iota=0. 
psi=0.  
iota = iota*(np.pi/180)
psi = iota*(np.pi/180)   

# Offset within output time series (as part of block)
offset_frac = 0.5

# Generate sinusoid
Phit = 2*np.pi*f0*t
Ap = (1+np.cos(iota)**2)/2
Ax = np.cos(iota)
hp = Ap*np.cos(2*psi)*np.cos(Phit) - Ax*np.sin(2*psi)*np.sin(Phit)
hx = Ap*np.sin(2*psi)*np.cos(Phit) + Ax*np.cos(2*psi)*np.sin(Phit)

# Generate Gaussian enveloppe
tOffset = duration * offset_frac
tg = t - tOffset
gauss = np.exp(-(tg/tau)**2)

hp *= gauss
hx *= gauss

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

# Compute energy for a source at 10 kpc
distance=0.01
energy = compute_energy(np.column_stack((hp, hx)), fs, distance)

# Save data
fmt = '%1.9g', '%1.9g'
np.savetxt(data_file, np.column_stack((hp, hx)), fmt=fmt)
print('Data saved in ' + data_file + '.')
# Save metadata

dic = {'FILE' : name + '.yml',
        'XLABEL' : 'hrss',
        'LEGEND' : 'SG ' + str(f0) + ' Hz',
        'DISTANCE' : distance,
        'HRSS' : hrss_0,
        'FMIN' : f0 - 5,
        'FMAX' : f0 + 5,
        'DURATION' : duration,
        'TYPE' : 'file',
        'ENERGY' : round(energy, 10),
        'FAMILY' : 'sineGaussian',
        'FS' : fs,
        'DATA' : 'data/' + name + '.txt'
        }


with open(dic_file, 'w') as f:
    yaml.dump(dic, f)

print('Dictionary saved in ' + dic_file + '.')

