#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 17 16:13:56 2019

@author: amacquet
"""
import numpy as np
import yaml, os
from pystampas.preproc import preprocOneWindow

def dag_preproc_job(det, wstart, wstop):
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
    with open(os.environ.get("STAMPASDIR") + '/config/config.yml', 'r') as fp:
        cfg = yaml.load(fp)
        
    params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['PREPROC']
    with open(params_file, 'r') as f :
        p = yaml.load(f)
           
    # Read windows file
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + p['DET'][0] + p['DET'][1] + '.txt'
    wins = np.loadtxt(win_file)
    
    p['DET'] = det

    # Loop over windows to analyze
    for start, stop in zip(wins[wstart:wstop + 1 , 0], wins[wstart:wstop + 1 , 1]):
        preprocOneWindow(start, stop, p)