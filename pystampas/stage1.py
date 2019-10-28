#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:15:34 2019

@author: amacquet
"""
import os

import numpy as np

from pystampas.loader import load_preproc, load_preproc_go, load_preproc_random, load_fft_go
from pystampas.algorithms import burstegard as b
from pystampas.preproc import notch_frequency_segment

def stage1_bkg(det, start, stop, p):
    """Stage 1 for one window.
    Function used by BKG jobs (load preproc files from disk).
    Parameters
    ----------
    det : 'str'
        detector
    start : 'float'
        window start time
    stop : 'float'
        window end time
    p : 'dict'
        parameters
    """

    print('Stage 1 for window '+ det + ' [' + str(start) + ' ' + str(stop) + ']')

    # Load preproc
    ft_maps = load_preproc(det, start, stop, p)

    # Notch freauencies if requested
    if p['DO_FREQUENCY_NOTCH'] == True:
        freq_file = p['FREQ_NOTCH_FILES'][det]
        print(freq_file)
        try:
            freqs = np.loadtxt(freq_file)
        except OSError:
            print('Warning : no frequency notch file found.')
            freqs = []
        for f_seg in freqs:
            for ft_map in ft_maps:
                notch_frequency_segment(ft_map, f_seg)

    # Call clustering algorithm
    cluster_method = p['CLUSTERING_ALGORITHM']

    if cluster_method == 'burstegard':
        thr = p['BURSTEGARD']['THR']
        radius = p['BURSTEGARD']['RADIUS']
        min_pix = p['BURSTEGARD']['MIN_PIXEL']

        #clusters = burstegard(ft_maps, thr, radius, min_pix)
        clusters = b.burstegard(ft_maps, thr, radius, min_pix)
    return clusters

def stage1_for_one_window(ft_maps, det, start, stop, p):
    """Stage 1 for one window.
    Function used by INJ jobs (preproc is passed directly to the function).
    Parameters
    ----------
    ft_maps : '[gwpy.spectrogram.Spectrogram]'
        array of multi-resolution ft-maps
    det : 'str'
        detector
    start : 'float'
        window start time
    stop : 'float'
        window end time
    p : 'dict'
        parameters
    """
    print('Stage 1 for window '+ det + ' [' + str(start) + ' ' + str(stop) + ']')

    # Notch freauencies if requested
    if p['DO_FREQUENCY_NOTCH'] == True:
        print(det)
        print(p['FREQ_NOTCH_FILES'])
        freq_file = p['FREQ_NOTCH_FILES'][det]
        print(freq_file)
        try:
            freqs = np.loadtxt(freq_file)
        except OSError:
            print('Warning : no frequency notch file found.')
            freqs = []
        for f_seg in freqs:
            for ft_map in ft_maps:
                notch_frequency_segment(ft_map, f_seg)
                print('notch')
    # Call clustering algorithm
    cluster_method = p['CLUSTERING_ALGORITHM']

    if cluster_method == 'burstegard':
        thr = p['BURSTEGARD']['THR']
        radius = p['BURSTEGARD']['RADIUS']
        min_pix = p['BURSTEGARD']['MIN_PIXEL']

        clusters = b.burstegard(ft_maps, thr, radius, min_pix)

    print(str(len(clusters)) + ' cluster(s) found.')

    return clusters











