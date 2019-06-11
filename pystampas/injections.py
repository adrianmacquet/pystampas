#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 16 14:08:27 2019

@author: amacquet
"""

import yaml
import os

import numpy as np
from scipy.interpolate import interp1d


from gwpy.timeseries import TimeSeries
from pystampas.detectors import Detector
from pystampas.preproc import MResFTmap

def perform_one_injection(p, start, stop):
    """Performs and analyzes one injection."""

    # Get background data
    preproc = MResFTmap(start=start, stop=stop, params=p)
    tsd = preproc.get_data(p, p['DET'])

    # Get injection data - resample and interpolate to make it compatible with background data
    inj_t, inj_h = new_injection(p)

    f = interp1d(inj_t, inj_h, bounds_error=False, fill_value=0)
    new_h = f(tsd.times.value)

    inj_tsd = TimeSeries(new_h, times = tsd.times.value)

    # Perform injection
    tsd = tsd.inject(inj_tsd)

    # PREPROC
    preproc.build(p, tsd)
    if p['SAVE_PREPROC']:
        folder = p['PREPROC_DIR'] + '/' + p['DET'] + '/' + p['DET'] + '-PREPROC-' + '{:6.0f}'.format(start//10000)
        fname = folder + '/' + p['DET'] + '-PREPROC-' + '{:10.0f}'.format(start) + '-' + '{:10.0f}'.format(stop) + '.h5'
        if not os.path.exists(folder):
            os.makedirs(folder)
        preproc.save(fname)

    # STAGE1
    clusters = 'todo'

    # STAGE2
    triggers = 'todo'

    # Save triggers and injection parameters

def new_injection(p):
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

    inj_file = cfg['WVF_FOLDER'] + '/' + p['INJ']['WVF'] + '.yml'
    with open(inj_file, 'r') as f:
        inj_params = yaml.load(f, Loader=yaml.FullLoader)

    if p['INJ']['RA'] == 'random':
        ra = np.random.random() * 24
    else:
        ra = p['INJ']['RA']

    if p['INJ']['DEC'] == 'random':
        dec = (180 / np.pi) * (np.arccos(1-2*np.random.random()) - np.pi/2)
    else:
        dec = p['INJ']['DEC']

    if p['INJ']['PSI'] == 'random':
        psi = np.random.random() * 24
    else:
        psi = p['INJ']['PSI']

    if p['INJ']['IOTA'] == 'random':
        iota = (180 / np.pi) * (np.arccos(1-2*np.random.random()) - np.pi/2)
    else:
        iota = p['INJ']['IOTA']

    start = p['INJ']['START']
    alpha = p['INJ']['ALPHA']
    det = Detector(p['DET'])


    # Get injection data : h_p, h_x
    data_file = cfg['WVF_FOLDER'] + '/' +inj_params['DATA']
    h = np.loadtxt(data_file)

    # Compute h_p and h_x in the equatorial basis
    c_psi = np.cos(2.0 * psi)
    s_psi = np.sin(2.0 * psi)
    a_p = (1.0 + np.cos(iota)**2) / 2.0
    a_x = np.cos(iota)

    h_p = a_p * c_psi * h[:,0] - a_x * s_psi * h[:,1]
    h_x = a_p * s_psi * h[:,0] + a_x * c_psi * h[:,1]

    # Compute time delay and set time vector
    time_delay = det.compute_delay(start, ra, dec)
    start = start - time_delay
    times = np.linspace(start, start + inj_params['DURATION'], len(h))


    # Compute antenna factors
    f_p, f_x = det.compute_antenna_factor(times, ra, dec)

    # Compute the strain amplitude expected in the detector
    h_strain = alpha * (h_p * f_p + h_x * f_x)

    return times, h_strain



def generate_injection_times(windows, N_inj, duration):
    """Picks random starting times for injections, accounting for segments.

    Parameters
    ----------
    windows : 'numpy.ndarray'
        list of windows in the analysis
    N_inj : 'int'
        Number of injections per waveform and amplitude
    duration : 'flot'
        duration of the waveform

    Returns
    ----------
    times : 'numpy float array'
        injection starting times
    good_windows_index : 'numpy int array'
        index of windows containing injections
    """

    start = windows[0,0]
    stop = windows[-1,1]

    N = 0
    times = np.empty(0)
    good_windows_index = np.empty(0, dtype = int)

    while N < N_inj :
        t = np.random.random()*(stop-start) + start
        good_time, iwin = valid_time(t, windows, duration)
        if  good_time == True:
            times = np.append(times, t)
            good_windows_index = np.append(good_windows_index, iwin)
            N = N + 1




    return times, good_windows_index



def valid_time(t, windows, duration):
    """Checks if an injection can be performed at a given time without being cut."""
    # Loop over segments
    for i, w in enumerate(windows) :
        if t >= w[0] and t + duration <= w[1] :
            return True, int(i)

    return False, -1





