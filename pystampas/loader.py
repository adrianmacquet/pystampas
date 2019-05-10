#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 10 10:34:24 2019

@author: amacquet
"""

import numpy as np
from pystampas.preproc import MResFTmap

def load_preproc(preproc_dir, det, start, stop):
    """
    Notes
    ----------
    This function is intended to be used to load preproc data for a single window (i.e : duration ~500s).
    """
    
    if (stop - start) > 2000: #Max duration for windows
        print('WARNING : load_preproc is loading more than 2000s of data all at once.')
    
    # Find the right folders
    
    start_dir = start // 10000
    stop_dir = stop // 10000
    dir_times = np.arange(start_dir, stop_dir + 1, 1)
    dirs = []

    for t in dir_times:
        path = preproc_dir + '/' + det + '/' + det + '-PREPROC-' + '{:6.0f}'.format(t) 
        dirs.append(path)
        
    # Find the right files
    files = []
    ftmaps = []
    for folder in dirs:
        
        # 'windows.txt' contains the list of windows [start stop] that are stored in the directory
        wins = np.loadtxt(folder + '/windows.txt')
        good_wins = wins[np.where((wins[:,1] >= start) & (wins[:,0] <= stop))]
        print(wins)
        print(good_wins)
        for wstart, wstop in zip(good_wins[:,0], good_wins[:,1]):
            fname = folder + '/' + det + '-PREPROC-' + '{:10.0f}'.format(wstart) + '-' + '{:.0f}'.format(wstop) + '.h5'        
            files.append(fname)
            
    # Open files
        
    for f in files:
        ftmap = MResFTmap.load(f)
        ftmaps.append(ftmap)
        
    # Concatenate data into a single MResFTmap
    
    final_ftmap = MResFTmap.concatenate(ftmaps)

    for ftmap in final_ftmap.ftmaps:
        ftmap.crop(start, stop)
    
    return final_ftmap
    
    
    
    
    
    
    
    
    
    
    
    
    
    
