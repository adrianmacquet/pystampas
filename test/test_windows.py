#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Sep 17 11:15:31 2022

@author: amacquet
"""

import numpy as np

from pystampas import windows

    
def test_divide_segment():
    seg_start = 0
    seg_stop = 1545
    map_duration = 512
    buffer = 4.0
    overlap = 256

    w_start, w_stop = windows.divide_segment(seg_start, seg_stop, map_duration, buffer=buffer, \
                                             overlap=overlap)
        
    true_start = np.array([4, 260, 516, 772, 1028])
    true_stop = np.array([516, 772, 1028, 1284, 1540])
    
    assert (w_start == true_start).all()
    assert (w_stop == true_stop).all()