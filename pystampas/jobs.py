#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 17 16:13:56 2019

@author: amacquet
"""
import numpy as np
import yaml
from preproc import preprocOneWindow

def dagPreprocJob(det, wstart, wstop):
    """Preprocesses all windows beteen [wstart wstop) listed in a windows file.
    
    Parameters
    ----------
    det : `str`
        detector
    wstart : `int`
        index of the first window to process
    wstop : 'int'
        index of the last window to process (+1)
    Notes
    -----
    This is the function called by the preproc jobs."""
    
    # Read and set parameters
    with open('/home/amacquet/pystampas/config/preproc.yml', 'r') as fp:
        p = yaml.load(fp)
        
    p['DET'] = det
    
    # Read windows file
    wins = np.loadtxt('/home/amacquet/pystampas/windows/windows-H1L1.txt')
    
    # Loop over windows to analyze
    for start, stop in zip(wins[wstart:wstop,1], wins[wstart:wstop,2]) :
        preprocOneWindow(start, stop, p)