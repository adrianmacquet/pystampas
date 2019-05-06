#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 10 13:57:13 2019

@author: amacquet
"""

import numpy as np


def windows_from_segments(seg_file, win_file, p , start = np.NINF, stop = np.inf):
    """
    Builds a windows file from a segments file.
    Parameters 
    ----------
    seg_file : 'str'
        segments file 
    win_file : 'str' 
        windows file
    p : 'dict'
        a parameters dictionnary
    start : 'float', optional
    
    stop : 'float', optional
    """
    # Read segments file
    try:
        segments = np.loadtxt(seg_file)
    except OSError:
        print('Warning : no segments file found. Will assume continuous data.')
        segments = np.array([[start, stop]])
    # Divide segments into windows
    win_starts = []
    win_stops = []
    for seg_start, seg_stop in zip(segments[:,0], segments[:,1]):
        starts, stops = divide_segment(seg_start, seg_stop, p["MAP_DUR"], p["OVERLAP"])
        win_starts = np.append(win_starts, starts)
        win_stops = np.append(win_stops, stops)
    
    windows = np.column_stack((win_starts, win_stops))
    
    # Select windows that overlap [start stop]
    mask = np.where((win_starts >= start) & (win_stops <= stop))
    windows = windows[mask]
    np.savetxt(win_file, windows, fmt = "%10.0f")
    
    return windows
    
def divide_segment(seg_start, seg_stop, map_duration, overlap):
    """
    Divides a segment [seg_start seg_stop] into windows of duration map_duration. Manages overlap.
    """
    win_start = seg_start
    win_stop = min(seg_start + map_duration, seg_stop)
    starts = []
    stops = []
    if win_stop == seg_stop:
        return starts, stops
       
    while win_stop <= seg_stop:
        starts = np.append(starts,win_start)
        stops = np.append(stops,win_stop)
        
        win_start = win_stop - overlap
        win_stop = win_start + map_duration
        
    return starts, stops
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
