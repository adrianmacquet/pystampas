#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 17 14:49:07 2019

@author: amacquet
"""
import yaml, os
import numpy as np
from pystampas import windows


    
    
def generate_injection_times(segments, N_inj, max_duration):
    """Picks random starting times for injections
    
    """
    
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





















    
        
        
        
        

    