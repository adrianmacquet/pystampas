#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:15:34 2019

@author: amacquet
"""


from pystampas.algorithms import burstegard

def stage1_for_one_window(ft_maps, det, start, stop, p):
    """Stage 1 for one window.
    Parameters
    ----------
    ft_maps : '[Spectrogram]'
        array of gwpy Spectrogram objects
    det : 'str'
        detector
    start : 'float'
        window start time
    stop : 'float'
        window end time
    p : 'dict'
        parameters
    Returns
    -------
    clusters : '[Cluster]'
        array of Cluster objects
    """
    print('Stage 1 for window '+ det + ' [' + str(start) + ' ' + str(stop) + ']')

    # Call clustering algorithm
    cluster_method = p['CLUSTERING_ALGORITHM']

    if cluster_method == 'burstegard':
        thr = p['BURSTEGARD']['THR']
        radius = p['BURSTEGARD']['RADIUS']
        min_pix = p['BURSTEGARD']['MIN_PIXEL']

        clusters = burstegard.burstegard(ft_maps, thr, radius, min_pix)

        print(str(len(clusters)) + ' cluster(s) found.')

    elif cluster_method == 'seedless':
        print('Seedless not implemented yet')
        exit(1)

    return clusters











