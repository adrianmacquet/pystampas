#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:15:34 2019

@author: amacquet
"""
import numpy as np
import h5py
import os
import hickle

from gwpy.spectrogram import Spectrogram
from pystampas.loader import load_preproc
from pystampas.algorithms import burstegard



class Pixel:
    """Represents a pixel of a ft-map.
    a Pixel is defined by the coordinates (t,f) of their bottom-left corner and their (dt, df) resolution.
    """
    def __init__(self, t, f, dt, df, v):
        self.t = t
        self.f = f
        self.dt = dt
        self.df = df
        self.v = v

class Cluster:
    """Represents a (single-ifo) cluster.
    A Cluster consists in an array of Pixels plus other informations such are t_start, t_stop,
    fmin, fmax...
    """

    def __init__(self, seeds):
        self.start = np.min(list(p.t for p in seeds))
        self.stop = np.max(list(p.t + p.dt for p in seeds))
        self.fmin = np.min(list(p.f for p in seeds))
        self.fmax = np.max(list(p.f + p.df for p in seeds))
        self.dt = np.min(list(p.dt for p in seeds))
        self.df = np.min(list(p.df for p in seeds))
        self.seeds = seeds

    def reconstruct_ftmap(self):
        """Reconstructs a ft-map from that cluster.

        Returns
        ----------
        ft-map : 'gwpy.spectrogram.Spectrogram'
            a Spectrogram object containing the reconstructed ft-map.
        """
        return Spectrogram(np.random.random(10,10)) # Dummy object

    def save(self, fname):
        hickle.dump(self, fname)

    @classmethod
    def load(cls, fname):
        cl = hickle.load(fname)
        return cl



def stage1_for_one_window(det, start, stop, p):
    """Performs stage 1 (clustering step) for one window.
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
    preproc = load_preproc(p['PREPROC_DIR'], start, stop)

    # Call clustering algorithm
    cluster_method = p['ALGORITHM']

    if cluster_method == 'burstegard':
        thr = p['BURSTEGARD']['THR']
        radius = p['BURSTEGARD']['R']
        min_pix = p['BURSTEGARD']['MIN_PIX']

        clusters = burstegard(preproc, thr, radius, radius, min_pix)

    # Save clusters

    # NAMING FORMAT
    # directory : CLUSTER_DIR/DET/DET-STAGE1-Start/10000/
    # file : DET-CLUSTER-START-STOP.h5
    # Example : analysis_dir/preproc/H1/H1-PREPROC-123456/H1-PREPROC-1234567890-1234567891.h5
    if p['SAVE_CLUSTER'] == True:
        for cl in clusters:
            folder = p['CLUSTER_DIR'] + '/' + det + '/' + det + '-STAGE1-' + '{:6.0f}'.format(start//10000)
            fname = folder + '/' + p['DET'] + '-CLUSTER-' + '{:10.0f}'.format(cl.start) + '-' + '{:10.0f}'.format(cl.stop) + '.h5'
            if not os.path.exists(folder):
                os.makedirs(folder)

            cl.save(fname)



def save_cluster_list(clusters, filename):

    with h5py.File(filename, 'w') as f:
        for i, cl in enumerate(clusters):
            grp = f.create_group('cluster ' + str(i))
            pix = convert_pixels(cl.seeds)
            grp.create_dataset("seeds", data = pix)


def convert_pixels(pixels):

    pixs = np.empty((len(pixels), 6))
    for i, p in enumerate(pixels):
        pix = np.array([p.t, p.f, p.dt, p.df, p.r, p.i])
        pixs[i]=pix

    return pixs














