#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 16 14:08:27 2019

@author: amacquet
"""

import yaml
import numpy as np

def new_injection(p):
    """Builds the TimeSeries corresponding to an injected waveform.
    
    Notes
    ----------
    - Time delay
    - Modulation factor from polarisation (iota, psi)
    - Antenna pattern

    """    
    # Read injection parameters file
    filename = p['WAVEFORMS_DIR'] + '/' + p['INJ']['FILE']
    with open(filename, 'r') as f:
        p_inj = yaml.load(f)
        
    # Get injection h_p(t) and h_x(t)
    h = np.loadtxt(p_inj['DATA'])

    # Resample if necessary


    times = np.linspace(p['INJ']['START'], p['INJ']['START'] + p_inj['DURATION'], len(h[:,0]))
    # Compute time delay between the detector and the center of the Earth
    dt = 0
    times = times - dt
    # Compute antenna factor
    
    # Compute the strain amplitude expected in the detector
    
    h_strain = h[:,0]
    
    return times, h_strain



def generate_injection_times(windows, N_inj, max_duration):
    """Picks random starting times for injections, accounting for segments."""
    
    start = windows[0,0]
    stop = windows[-1,1]
    
    N = 0
    times = []
    
    while N < N_inj :
        # pick a random time between start and stop and verify it is a valid time for an injection
        t = np.random.random()*(stop-start) + start
        if valid_time(t, segments, max_duration) :
            times = np.append(times, t)
    
    return times
    
def valid_time(t, segments, duration):
        
    # Loop over segments
    for seg in segments :
        if t >= seg[0] and t + duration <= seg[1] :
            return True
    
    return False





    