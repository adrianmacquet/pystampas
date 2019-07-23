#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:15:34 2019

@author: amacquet
"""
import os

import numpy as np

from pystampas.loader import load_preproc, load_preproc_go, load_preproc_random, load_fft_go
from pystampas.algorithms.burstegard import burstegard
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
    ft_maps = load_preproc_random(det, start, stop, p)

    # Notch freauencies if requested
    if p['DO_FREQUENCY_NOTCH'] == True:
        freq_file = os.getcwd() + '/params/freqs_' + det + '.txt'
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

        clusters = burstegard(ft_maps, thr, radius, min_pix)

    return clusters

def stage1_inj(ft_maps, det, start, stop, p):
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

    for i, f in enumerate(ft_maps):
        print('crop frequency' + str(p['FMIN']))
        ft_maps[i] = f.crop_frequencies(p['FMIN'], p['FMAX'])


    print(ft_maps[4].f0)
    # Notch freauencies if requested
    if p['DO_FREQUENCY_NOTCH'] == True:
        freq_file = os.getcwd() + '/freqs_' + det + '.txt'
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

        clusters = burstegard(ft_maps, thr, radius, min_pix)

    print(str(len(clusters)) + ' cluster(s) found.')

    return clusters











