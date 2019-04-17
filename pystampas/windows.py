#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 10 13:57:13 2019

@author: amacquet
"""
import yaml
import numpy as np

with open('/home/amacquet/pystampas/config/preproc.yml', 'r') as fp:
    p = yaml.load(fp)

p["MAP_DURATION"] = 400
p["OVERLAP"] = 200


def windows_from_segments(seg_file, win_file, p):
    """
    Builds a windows file from a segments file.
    Arguments :
        - seg_file : segments file 
        - win_file : windows file
        - p        : a parameters dictionnary where MAP_DURATION and OVERLAP are defined
    """

    # Check input
    if not ("MAP_DUR" in p):
        raise KeyError("Parameter missing : MAP_DUR")
    if not ("OVERLAP" in p):
        raise KeyError("Parameter missing : OVERLAP")
    
    # Read segments file
    segments = np.loadtxt(seg_file)
    
    # Divide segments into windows
    win_starts = []
    win_stops = []
    
    for seg_start, seg_stop in zip(segments[:,0], segments[:,1]):
        starts, stops = divide_segment(seg_start, seg_stop, p["MAP_DUR"], p["OVERLAP"])
        win_starts = np.append(win_starts, starts)
        win_stops = np.append(win_stops, stops)
    
    windows = np.column_stack((win_starts, win_stops))
    np.savetxt(win_file, windows, fmt = "%10.0f")
    
    return len(win_starts), windows
    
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
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        