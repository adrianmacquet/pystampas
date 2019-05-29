#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 16 14:08:27 2019

@author: amacquet
"""

import yaml
import numpy as np

def perform_one_injection(p, win):
    """Performs and analyzes one injection."""
    print('todo')
    
    # Computes strain h(t) in both ifos
    
    
    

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





    