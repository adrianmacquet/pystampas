#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions related to stage 1 of the analysis (the clustering step).

Notes
-----
New clustering algorithms should be connected to the main pipeline here.
"""

import numpy as np

from pystampas.algorithms import burstegard

# Comment ok

def stage1_for_one_window(ft_maps, ifo, start, stop, p):
    """Run a clustering algorithm over a given window.

    Parameters
    ----------
    ft_maps : Array of gwpy.spectrogram.Spectrogram
        Array of gwpy Spectrogram objects representing ft-maps for each resolution.
    ifo : str
        Name of the detector
    start : float
        Window start GPS time.
    stop : 'float'
        Window end GPS time.
    p : dict
        Dictionary containing parameters for clustering

    Returns
    -------
    clusters : list of gwpy.cluster.Cluster
        List of clusters extracted.
    """

    print('Stage 1 for window '+ ifo + ' [' + str(start) + ' ' + str(stop) + ']')

    # Call clustering algorithm
    cluster_method = p['CLUSTERING_ALGORITHM']

    if cluster_method == 'burstegard':
        thr = p['BURSTEGARD']['THR']
        radius = p['BURSTEGARD']['RADIUS']
        min_pix = p['BURSTEGARD']['MIN_PIXEL']

        clusters = burstegard.burstegard(ft_maps, thr, radius, min_pix)

        print(str(len(clusters)) + ' cluster(s) found.')
        if len(clusters) <= 1:
            return clusters

        # Apply selection over clusters
        energy = list(cl.compute_snr() for cl in clusters)
        dur = list(cl.stop - cl.start for cl in clusters)

        select = p['BURSTEGARD'].get('SELECT_CLUSTER', 'all')

        if select == 'loudest':
            loudest = np.argmax(energy)
            clusters = np.array([clusters[loudest]])

        if select == 'longest':
            longest = np.argmax(dur)
            clusters = np.array([clusters[longest]])

    elif cluster_method == 'seedless':
        print('Seedless not implemented yet')
        exit(1)


    return clusters











