#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Apr 11 12:15:51 2019

@author: amacquet
"""
import preproc, windows
import yaml
import numpy as np

def preprocOneWindow(start, stop, p):
    """Build a MResFTmap for one window and save it if requested.
    
    Parameters
    ----------
    start : `float`
        starting time of the map
    stop : `float`
        ending time of the map
    p : 'parameters'
        a parameters object 
    Notes
    -----"""
    preprocList = preproc.MResFTmap(start, stop, p)
    preprocList.get_data(p)
    preprocList.build(p)
    
    if p['SAVE_PREPROC']:
        folder = p['PREPROC_DIR'] + '/' + p['DET'] + '-PREPROC-' + '{:6.0f}'.format(start//10000) 
        fname = folder + '/' + p['DET'] + '-PREPROC-' + '{:6.0f}'.format(start) + '-' + '{:.0f}'.format(p['MAP_DUR']) + '.h5'
        preprocList.save(fname)
        
    return preprocList

def dagPreprocJob(det, wstart, wstop):
    """Preprocess all windows beteen [wstart wstop) listed in a windows file.
    
    Parameters
    ----------
    det : `str`
        detector
    wstart : `int`
        index of the first window to process
    wstop : 'int'
        index of the last window to process (+1)
    Notes
    -----"""
    
    det = 'H1'
    wstart = 0
    wstop  = 2
    
    # Read and parameters
    with open('/home/amacquet/pystampas/config/preproc.yml', 'r') as fp:
        p = yaml.load(fp)
        
    p['DET'] = det
    
    # Read windows file
    wins = np.loadtxt('/home/amacquet/pystampas/windows/windows-H1L1.txt')
    
    # Loop over windows to analyze
    for start, stop in zip(wins[wstart:wstop,1], wins[wstart:wstop,2]) :
        preprocOneWindow(start, stop, p)
    

def dagPreproc(start, stop, p):
    """Create the dag file for preprocessing.
    
    Parameters
    ----------
    start : `float`
        beggining of the analysis
    stop : `float`
        end of the analysis
    p    :
        a parameters object
    Notes
    -----"""
    
    
    # Create windows file from segments
    win_file = '/home/amacquet/pystampas/windows/windows-' + p['DET'][0] + p['DET'][1] +'.txt'
    N_win = windows.windows_from_segments(p['SEGMENTS_FILE'], win_file, p)
    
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
    
    
    
    
    
    
    
    