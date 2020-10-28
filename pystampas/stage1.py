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


    if 'SELECT_CLUSTERS_BY_FREQUENCY_ZONE' in p['BURSTEGARD']:
        freqs = p['BURSTEGARD']['SELECT_CLUSTERS_BY_FREQUENCY_ZONE']
        clusters = select_by_frequency(clusters, freqs)
    return clusters

def apply_frequency_veto(clusters, bad_frequencies):
    """Remove clusters that have their mean frequency inside a bad frequency segment.
    
    Parameters
    ----------
    clusters : [pystampas.cluster.Cluster]
        Array of Cluster objects
    bad_frequency : [float]
        2d array containing bad frequency segments.
    """
    
    print('Apply frequency veto...')
    
    mean_frequency = np.array(list(0.5 * (cl.fmin + cl.fmax) for cl in clusters))
    i_bad_clusters = np.empty(0, dtype=int)
    
    for freq in bad_frequencies:
        i_bad = np.where((mean_frequency >= freq[0])&(mean_frequency <= freq[1]))
        i_bad_clusters = np.append(i_bad_clusters, i_bad[0])

    good_clusters = np.delete(clusters, i_bad_clusters)

    return good_clusters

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
    selected_clusters = np.empty(dtype=Cluster)

    for i in range(len(freqs) - 1):
        print('Frequency range : [' + str(freqs[i]) + '-' + str(freqs[i+1]), '] Hz')
        i_good_clusters = np.where((mean_frequency >= freqs[i])&(mean_frequency < freqs[i+1]))
        good_clusters = clusters[i_good_clusters]
        print(str(len(good_clusters)) + ' eliminated.')
        energy = list(cl.compute_snr() for cl in good_clusters)
        loudest = np.argmax(energy)
        selected_clusters = np.append(selected_clusters, good_clusters[loudest])
    
    return selected_clusters
    
    
    
    
    
    
    
    
    
    
    
    
    
    
