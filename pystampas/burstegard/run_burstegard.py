#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May  3 10:58:11 2019

@author: amacquet
"""
from collections import namedtuple
from pystampas.burstegard.burstegard import Seed

import numpy as np

def run_burstegard(ftmaps, thr, r, min_pix):
    """
    Parameters
    ----------
    
    
    Returns
    ----------
    clusters :
        list of clusters
    """
    # Select pixels above threshold for all resolutions :
    pixels = []
    for ftmap in ftmaps.ftmaps:
        pix = select_pixels_above_threshold(ftmap, thr)
        pixels = np.append(pixels, pix)
        
    # Call C++ burstegard
    
    
    # Convert C++ burstegard output into Cluster objects
        
    return clusters    
    
def select_pixels_above_threshold(ftmap, thr):
    
    data = ftmap.value
    good_x, good_y = np.where(np.abs(data) > thr)
    
    good_pixels = []
    
    starts = ftmap.times[good_x].value
    fmins = ftmap.frequencies[good_y].value
    
    # That loop is neither elegant nor efficient, try to find a way to get rid of it
    for i in range(len(starts)):
        pix = Seed(starts[i], fmins[i], ftmap.dt, ftmap.df,0,0)
        good_pixels.append(pix)
        
    return good_pixels