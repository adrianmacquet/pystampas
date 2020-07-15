#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Feb  1 11:19:07 2020

@author: amacquet
"""

import os

import yaml
import numpy as np
import matplotlib.pyplot as plt

from gwpy.spectrogram import Spectrogram
from pystampas.detectors import Detector
from pystampas.preproc import preproc_for_one_window, build_supermap

def build_coherent_ftmap(ftmap1, ftmap2, det1, det2, ra, dec):

    Y1 = ftmap1.value
    Y2 = ftmap2.value

    t = ftmap1.times.value
    f = ftmap1.frequencies.value

    # Compute the filter function Q
    Tau = det1.compute_delay(t, ra, dec) - det2.compute_delay(t,ra,dec)
    F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
    F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    Epsilon = (0.5 * (F1_p * F2_p + F1_x * F2_x))
    Epsilon = np.diag(1/Epsilon)

    phase = np.outer(Tau , f) #2d array
    Q = np.dot(Epsilon, np.exp(-2  * np.pi * phase * 1j))
    Y = np.real(Q*Y1*np.conj(Y2))
    sigma = np.abs(Q)

    coherent_ftmap = Spectrogram( Y / sigma, times = ftmap1.times, frequencies = ftmap1.frequencies)


    return coherent_ftmap


with open('params.yml', 'r') as f:
    p = yaml.load(f, Loader=yaml.FullLoader)

p['PSD_FILES'] = {'H1' :  'psd/O2_H1.dat',
                  'L1' :  'psd/O2_L1.dat'}

if p['DO_INJ'] == True:
    injection_params = p['INJ']
else:
    injection_params = None

start = p['START']
stop = p['STOP']

ftmaps1 = preproc_for_one_window(p['DET1'], start, stop, p, injection_params)
ftmap1 = build_supermap(ftmaps1)
fig1 = ftmap1.abs().plot(vmin=0, vmax=2)
fig1.savefig('/home/adrian.macquet/public_html/pystampas/O3/GRB200219A/ftmaps/GRB200019A_H1_meanPSD.png')
ftmaps2 = preproc_for_one_window(p['DET2'], start, stop, p, injection_params)
ftmap2 = build_supermap(ftmaps2)
fig2 = ftmap2.abs().plot(vmin=0,vmax=2)
fig2.savefig('/home/adrian.macquet/public_html/pystampas/O3/GRB200219A/ftmaps/GRB200219A_L1_meanPSD.png')
det1 = Detector(p['DET1'])
det2 = Detector(p['DET2'])
coherent_ftmap = build_coherent_ftmap(ftmap1, ftmap2, det1, det2, 22.8, -59.1)

if p['PLOT_FTMAP'] == True:
    f = coherent_ftmap.plot(vmin=0, vmax=2)
    f.savefig('ftmap_' + str(start) + '_' + str(stop) + '_' + p['DET1'] + p['DET2'] + '.png')






