#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 16 14:08:27 2019

@author: amacquet
"""

import yaml
import os

import numpy as np

from pystampas.detectors import Detector
from pystampas.params import read_inj_params

def new_injection(det, p):
    """Builds the TimeSeries corresponding to an injected waveform.
    Parameters
    ----------
    p : 'dict'
        parameters dictionary
    """

    # Read parameters
    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp, Loader=yaml.FullLoader)

    inj_params = read_inj_params(p['WVF'])



    start = p['START']
    alpha = p['ALPHA']
    ifo = Detector(det)
    ra = p['RA']
    dec = p['DEC']
    iota = p['IOTA']
    psi = p['PSI']

    print('Setting up an injection at GPS time ' + str(start) + '...')

    # Get injection data : h_p, h_x
    data_file = cfg['WVF_FOLDER'] + '/' + inj_params['DATA']
    try:
        h = np.loadtxt(data_file)
    except OSError:
        print('Error : cannot read injection file ' + data_file + '.')

    # Compute h_p and h_x in the equatorial basis
    c_psi = np.cos(2.0 * psi)
    s_psi = np.sin(2.0 * psi)
    a_p = (1.0 + np.cos(iota)**2) / 2.0
    a_x = np.cos(iota)

    h_p = a_p * c_psi * h[:,0] - a_x * s_psi * h[:,1]
    h_x = a_p * s_psi * h[:,0] + a_x * c_psi * h[:,1]

    # Compute time delay and set time vector
    time_delay = ifo.compute_delay(start, ra, dec)
    start = start - time_delay
    times = np.linspace(start, start + inj_params['DURATION'], len(h))

    print('Time delay for ifo ' + det + ' : ' + str(time_delay) + ' s.')

    # Compute antenna factors
    f_p, f_x = ifo.compute_antenna_factor(times, ra, dec)
    print('Mean antenna factor : ' + str(np.mean(0.5 * np.sqrt(f_p**2 + f_x**2))))
    # Compute the strain amplitude expected in the detector
    h_strain = np.sqrt(alpha) * (h_p * f_p + h_x * f_x)

    # DEBUG
    #h_strain = h[:,0]

    return times, h_strain

def test_injection(wvf):


    # Read parameters


    start =1243544010
    alpha = 1.0
    ifo = Detector('H1')
    ra = 1.4823831027344143
    dec = 0.81079526383
    iota = 0.3
    psi = 0

    print('Setting up an injection at GPS time ' + str(start) + '...')

    # Get injection data : h_p, h_x
    data_file = '/home/amacquet/PyStampas/waveforms/data/' + wvf + '.dat'
    try:
        h = np.loadtxt(data_file)
    except OSError:
        print('Error : cannot read injection file ' + data_file + '.')

    raw_hrss = compute_hrss(h[:,0], h[:,1], 1/4096)
    print(raw_hrss)
    # Compute h_p and h_x in the equatorial basis
    c_psi = np.cos(2.0 * psi)
    s_psi = np.sin(2.0 * psi)
    a_p = (1.0 + np.cos(iota)**2) / 2.0
    a_x = np.cos(iota)

    h_p = a_p * c_psi * h[:,0] - a_x * s_psi * h[:,1]
    h_x = a_p * s_psi * h[:,0] + a_x * c_psi * h[:,1]

    # Compute time delay and set time vector
    time_delay = ifo.compute_delay(start, ra, dec)
    start = start - time_delay
    #times = np.linspace(start, start + inj_params['DURATION'], len(h))
    hrss = compute_hrss(h_p, h_x)
    print(hrss)
    print('Time delay for ifo ' + 'H1' + ' : ' + str(time_delay) + ' s.')

    # Compute antenna factors
    f_p, f_x = ifo.compute_antenna_factor(times, ra, dec)
    print('Mean antenna factor : ' + str(np.mean(0.5 * np.sqrt(f_p**2 + f_x**2))))
    # Compute the strain amplitude expected in the detector
    h_strain = np.sqrt(alpha) * (h_p * f_p + h_x * f_x)

    # DEBUG
    #h_strain = h[:,0]

def compute_hrss(hp, hx, dt):
    from scipy.integrate import cumtrapz
    hrss = np.sum(hp**2+hx**2)
    hrss = np.sqrt(hrss * dt)

    return hrss

def generate_injection_times(windows, N_inj, duration):
    """Picks random starting times for injections, accounting for segments."""

    start = windows[0,0]
    stop = windows[-1,1]

    N = 0
    times = np.empty(0)

    while N < N_inj :
        t = np.random.random()*(stop-start) + start
        good_time = valid_time(t, windows, duration)
        if good_time == True:
            times = np.append(times, t)
            N = N + 1

    return times



def valid_time(t, windows, duration):
    """Checks if an injection can be performed at a given time without being cut."""

    start_ok = False
    stop_ok = False
    # Loop over segments
    for i, w in enumerate(windows) :
        if t >= w[0] and t <= w[1] :
            start_ok = True
        if t + duration >= w[0] and t + duration <= w[1] :
            stop_ok = True
    if start_ok == True and stop_ok == True:
        return True

    return False


def generate_injection_parameters(p):

    if p['INJ']['RA'] == 'random':
        ra = np.random.random() * 24
    else:
        ra = p['INJS']['RA']

    if p['INJ']['DEC'] == 'random':
        dec = (180 / np.pi) * (np.arccos(1-2*np.random.random()) - np.pi/2)
    else:
        dec = p['INJS']['DEC']

    if p['INJ']['PSI'] == 'random':
        psi = np.random.random() * 24
    else:
        psi = p['INJS']['PSI']

    if p['INJ']['IOTA'] == 'random':
        iota = (180 / np.pi) * (np.arccos(1-2*np.random.random()) - np.pi/2)
    else:
        iota = p['INJS']['IOTA']

    inj_params = {
            'WVF': p['INJ']['WVF'],
            'ALPHA': p['INJ']['ALPHA'],
            'START': p['INJ']['START'],
            'RA': ra,
            'DEC': dec,
            'IOTA': iota,
            'PSI': psi
            }
    return inj_params











