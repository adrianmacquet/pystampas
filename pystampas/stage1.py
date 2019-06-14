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
    """Performs stage 1 (clustering step) for one window.
    Builds and saves single-detector clusters using the clustering algorithm specifed in parameters.

    Parameters
    ----------
    det : 'str'
        detector
    start : 'float'
        start time
    stop : 'float'
        end time
    p : 'dict'
        parameters dictionary
    """
    print('Stage 1 for window '+ det + ' [' + str(start) + ' ' + str(stop) + ']')

    # Load preproc
    preproc = load_preproc(p['PREPROC_DIR'], det, start, stop)

    # Notch freauencies if requested

    freq_file = os.getcwd() + '/' + p['FREQ_NOTCH_FILE']
    freqs_to_notch = np.loadtxt(freq_file)

    for freq_segment in freqs_to_notch:
        preproc.notch_frequencies(freq_segment)

    # Frequency notch
    if p['DO_FREQUENCY_NOTCH'] == True:
        print('todo')

    # Call clustering algorithm
    cluster_method = p['ALGORITHM']

    if cluster_method == 'burstegard':
        thr = p['BURSTEGARD']['THR']
        radius = p['BURSTEGARD']['R']
        min_pix = p['BURSTEGARD']['MIN_PIX']

        clusters = b.burstegard_dummy(preproc, thr, radius, min_pix)

    # Save clusters

    # NAMING FORMAT
    # directory : CLUSTER_DIR/DET/DET-STAGE1-Start/10000/
    # file : DET-CLUSTER-START-STOP.h5
    # Example : analysis_dir/preproc/H1/H1-PREPROC-123456/H1-PREPROC-1234567890-1234567891.h5
    if p['SAVE_CLUSTER'] == True:
        for cl in clusters:
            folder = p['CLUSTER_DIR'] + '/' + det + '/' + det + '-STAGE1-' + '{:6.0f}'.format(start//10000)
            fname = folder + '/' + det + '-CLUSTER-' + '{:10.0f}'.format(cl.start) + '-' + '{:10.0f}'.format(cl.stop) + '.h5'
            if not os.path.exists(folder):
                os.makedirs(folder)

            cl.save(fname)















