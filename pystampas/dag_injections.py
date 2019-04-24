#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 17 14:49:07 2019

@author: amacquet
"""
import yaml, os
import numpy as np
from pystampas import windows

def dag_injections():
    """Creates the injections dag file.

    """
    # Read parameters
    cfg_file = os.environ.get("STAMPASDIR") + '/config/config.yml'
    with open(cfg_file, 'r') as fp:
        cfg = yaml.load(fp)
    
    params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['PREPROC']
    with open(params_file, 'r') as f :
        p = yaml.load(f)
        
    # Check injections parameters    
    
    # Create windows file from segments
    win_file = '/home/amacquet/pystampas/windows/windows-' + p['DET'][0] + p['DET'][1] +'.txt'
    N_win, wins = windows.windows_from_segments(p['SEGMENTS_FILE'], win_file, p)
    
    # Generate random injection times
    
    # Create and write the dag file
    jobId = 1
    with open('/home/amacquet/pystampas/dag/stamp_as_preproc.dag','w') as f:
        for det in p['DET']:
            wstart = 0
            wstop = min(p['JOB_SIZE'], N_win)
            while wstop < N_win :
                f.write('JOB '+ str(jobId) + ' dag/stamp_as_preproc.sub \n')
                f.write('RETRY ' + str(jobId) + ' 1 \n')
                f.write('VARS '+ str(jobId) + '\n')
                f.write('CMD=\"dagPreprocJob\" ')
                f.write('DET=\"' + str(det) + '\" ')
                f.write('WSTART=\"' + str(wstart) + '\" ')
                f.write('WSTOP=\"' + str(wstop) + '\" ')
                f.write('\n \n')
                
                jobId = jobId + 1
                wstart = wstop
                wstop = min(wstop + p['JOB_SIZE'], N_win)
    
    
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





















    
        
        
        
        

    