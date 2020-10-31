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
from pystampas.cluster import Cluster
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
    clusters : [pystampas.cluster.Cluster]
        Array of clusters extracted.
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

    elif cluster_method == 'seedless':
        print('Seedless not implemented yet')
        exit(1)

    else:
        print('Clustering algorithm ' + cluster_method + ' not regonized.')
        exit(1)

    # Apply cluster selection if requested
    if 'CLUSTER_SELECTION' in p:
        clusters = apply_cluster_selection(clusters, p['CLUSTER_SELECTION'])
    print(str(len(clusters)) +  ' cluster(s) remaining')
    return clusters

def apply_cluster_selection(clusters, selection_params):

    n_initial = len(clusters)

    if 'MIN_DURATION' in selection_params:
        min_dur = selection_params['MIN_DURATION']
        duration = np.array(list(cl.duration for cl in clusters))
        
        i_good = np.where(duration >= min_dur)
        clusters = clusters[i_good]
        n_vetoed = len(clusters) - n_initial
        print(str(n_vetoed) + ' cluster(s) rejected because of MIN_DURATION')
    if 'FREQUENCY_ZONES' in selection_params:
        freqs = selection_params['FREQUENCY_ZONES']
        clusters = select_by_frequency(clusters, freqs)

    return clusters

def select_by_frequency(clusters, freqs):
    """Select clusters by frequency zones.
     
    Parameters
    ----------
    clusters : [pystampas.cluster.Cluster]
        Array of Cluster objects
    freqs : [float]
        1d array containing frequency zones definitions (e.g [30, 120, 2000])
    """
    
    print('Select clusters by frequency zone')
    
    mean_frequency = np.array(list(0.5 * (cl.fmin + cl.fmax) for cl in clusters))
    selected_clusters = np.empty(0, dtype=Cluster)

    for i in range(len(freqs) - 1):
        print('Frequency range : [' + str(freqs[i]) + '-' + str(freqs[i+1]), '] Hz')
        i_good_clusters = np.where((mean_frequency >= freqs[i])&(mean_frequency < freqs[i+1]))
        good_clusters = clusters[i_good_clusters]
        if len(good_clusters) == 0:
            continue
        print(str(len(good_clusters) - 1) + ' eliminated.')
        energy = list(cl.compute_snr() for cl in good_clusters)
        loudest = np.argmax(energy)
        selected_clusters = np.append(selected_clusters, good_clusters[loudest])
    
    return selected_clusters
    
    
    
    
    
    
    
    
    
    
    
    
    
    
