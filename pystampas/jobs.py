#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 17 16:13:56 2019

@author: amacquet
"""
import numpy as np
import yaml, os
from pystampas.preproc import preproc_for_one_window
from pystampas.stage1 import stage1_for_one_window
from pystampas.stage2 import stage2_for_one_window

def dag_preproc_job(det, wstart, wstop):
    """Builds single-ifo multi-resolution ft-maps for windows between wstart and wstop.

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
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det + '.txt'
    wins = np.loadtxt(win_file)
    
    

    # Loop over windows to analyze
    for start, stop in zip(wins[wstart:wstop + 1 , 0], wins[wstart:wstop + 1 , 1]):
        preproc_for_one_window(det, start, stop, p)

def dag_stage1_job(det, wstart, wstop):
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
        
    params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['STAGE1']
    with open(params_file, 'r') as f :
        p = yaml.load(f)
           
    # Read windows file
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows-' + det + '.txt'
    wins = np.loadtxt(win_file)
    
    

    # Loop over windows to analyze
    for start, stop in zip(wins[wstart:wstop + 1 , 0], wins[wstart:wstop + 1 , 1]):
        stage1_for_one_window(det, start, stop, p)    


def dag_bkg_job(lag, wstart, wstop):

    # Read and set parameters
    with open(os.environ.get("STAMPASDIR") + '/config/config.yml', 'r') as fp:
        cfg = yaml.load(fp)
        
    params_file = os.getcwd() + '/' + cfg['DIRECTORIES']['PARAMS_DIR'] + '/' + cfg['PARAMS_FILES']['BKG']
    with open(params_file, 'r') as f :
        p = yaml.load(f)
           
    # Read windows file
    win_file = os.getcwd() + '/' + cfg['DIRECTORIES']['DAG_DIR'] + '/windows.txt'
    wins = np.loadtxt(win_file)
    
    for i in range(len(wins)):
        current_win = wins[i]
        lag_win = wins[(i + lag) % len(wins)]
        
        offset = lag_win[0] - current_win[0]
        
        stage2_for_one_window(current_win[0], current_win[1], p, offset = offset)













    

