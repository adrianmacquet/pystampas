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


    # Apply frequency veto if requested
    if p['DO_FREQUENCY_VETO'] == True:
        filename = p['FREQUENCY_VETO_FILES'][ifo]
        
        try:
            bad_frequencies = np.loadtxt(filename)
        
        except OSError:
            print('Error : impossible to read file ' + filename + '. No frequency veto will be \
                  applied.')
        else:
            clusters = apply_frequency_veto(clusters, bad_frequencies)
        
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




