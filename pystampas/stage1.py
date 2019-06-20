#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:15:34 2019

@author: amacquet
"""

import os

import numpy as np

from pystampas.loader import load_preproc
from pystampas.algorithms import burstegard as b

def stage1_for_one_window(det, start, stop, p):
    """Performs stage 1 (clustering step) for one window."""

    print('Stage 1 for window '+ det + ' [' + str(start) + ' ' + str(stop) + ']')
    print
    # Load preproc
    preproc = load_preproc(det, start, stop, p)

    # Notch freauencies if requested

    if p['DO_FREQUENCY_NOTCH'] == True:
        print('todo')

    # Call clustering algorithm
    cluster_method = p['ALGORITHM']

    if cluster_method == 'burstegard':
        thr = p['BURSTEGARD']['THR']
        radius = p['BURSTEGARD']['RADIUS']
        min_pix = p['BURSTEGARD']['MIN_PIXEL']

        clusters = b.burstegard_dummy(preproc, thr, radius, min_pix)

    return clusters













