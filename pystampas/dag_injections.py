#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 17 14:49:07 2019

@author: amacquet
"""
import yaml
import numpy as np
from pystampas import preproc, windows

def dagInjections(start, stop):
    """Creates the injections dag file.
    
    Parameters
    ----------
    start : `float`
        beggining of the analysis
    stop : `float`
        end of the analysis
    p    :
        a parameters object
    """
    # Read parameters
    with open('/home/amacquet/pystampas/config/injections.yml', 'r') as fp:
        p = yaml.load(fp)
    
    # check injections params    
    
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
    
    
def generate_injection_times(start, stop, N_inj, max_duration):
    
    times = start + np.random.random()*(stop-start)
    return times
        
        
        
        
        

    