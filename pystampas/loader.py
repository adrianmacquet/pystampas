#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 10 10:34:24 2019

@author: amacquet
"""

import numpy as np
from pystampas.preproc import MResFTmap
from pystampas.classes import Cluster

def load_preproc(preproc_dir, det, start, stop):
    """
    Parameters
    ---------
    preproc_dir : 'str'
        root directory where preproc files are stored
    det : 'str'
        detector
    start : 'float'
    stop : 'float'

    Returns
    ----------
    final_ftmap : 'MResFtmap'
        Multi-resolution ft-map with boundaries [start stop]
    """

    if (stop - start) > 2000:
        print('WARNING : load_preproc is loading more than 2000s of data all at once.')

    # Find good folders
    # NAMING FORMAT
    # directory : PREPROC_DIR/DET/DET-PREPROC-Start/10000/
    # file : DET-PREPROC-START-DURATION.h5
    # Example : analysis_dir/preproc/H1/H1-PREPROC-123456/H1-PREPROC-1234567890-1234567891.h5
    start_dir = start // 10000
    stop_dir = stop // 10000
    dir_times = np.arange(start_dir, stop_dir + 1, 1)
    dirs = []

    for t in dir_times:
        path = preproc_dir + '/' + det + '/' + det + '-PREPROC-' + '{:6.0f}'.format(t)
        dirs.append(path)

    # Find the right files
    files = []
    ftmaps = []
    for folder in dirs:

        # 'windows.txt' contains the list of windows [start stop] that are stored in the directory
        wins = np.loadtxt(folder + '/windows.txt')
        good_wins = wins[np.where((wins[:,1] >= start) & (wins[:,0] <= stop))]

        for wstart, wstop in zip(good_wins[:,0], good_wins[:,1]):
            fname = folder + '/' + det + '-PREPROC-' + '{:10.0f}'.format(wstart) + '-' + '{:.0f}'.format(wstop) + '.h5'
            files.append(fname)

    # Open files
    for f in files:
        ftmap = MResFTmap.load(f)
        ftmaps.append(ftmap)
    # Concatenate data into a single MResFTmap


    final_ftmap = MResFTmap.concatenate(ftmaps)
    final_ftmap.crop_time(start,stop)

    return final_ftmap

def load_cluster(cluster_dir, det, start, stop):

    print('Load clusters for ' + det + ' [' + start + ' ' + stop +']')

    clusters = np.empty(0)

    # Find good folders
    # NAMING FORMAT
    # directory : CLUSTER_DIR/DET/DET-STAGE1-Start/10000/
    # file : DET-CLUSTER-START-DSTOP.h5
    # Example : analysis_dir/stage1/H1/H1-STAGE1-123456/H1-CLUSTER-1234567890-1234567891.h5
    start_dir = start // 10000
    stop_dir = stop // 10000
    dir_times = np.arange(start_dir, stop_dir + 1, 1)
    dirs = []

    for t in dir_times:
        path = cluster_dir + '/' + det + '/' + det + '-STAGE1-' + '{:6.0f}'.format(t)
        dirs.append(path)

    # Find the right files
    files = []
    for folder in dirs:

        # 'clusters.txt' contains the list of clusters [start stop] that are stored in the directory
        cl = np.loadtxt(folder + '/clusters.txt')
        good_cl = cl[np.where((cl[:,1] >= start) & (cl[:,0] <= stop))]

        for cl_start, cl_end in zip(good_cl[:,0], good_cl[:,1]):
            fname = folder + '/' + det + '-CLUSTER-' + '{:10.0f}'.format(cl_start) + '-' + '{:.0f}'.format(cl_end) + '.h5'
            files.append(fname)

    # Open files
    for f in files:
        clust = Cluster.load(f)
        clusters = np.append(clusters, clust)



    return clusters










