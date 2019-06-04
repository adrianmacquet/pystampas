#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:15:34 2019

@author: amacquet
"""

import os
import hickle
import numpy as np

from gwpy.spectrogram import Spectrogram

from pystampas.algorithms.burstegard import burstegard as b
from pystampas.loader import load_preproc

class Pixel:
    """Represents a single pixel of a ft-map."""

    def __init__(self, t, f, dt, df, v):
        self.t = t
        self.f = f
        self.dt = dt
        self.df = df
        self.v = v

class PixelMap:
    """Represents a map of pixels from ft-maps with different resolutions."""

    def __init__(self, times, freqs, dt, df, values):

        # times, freq and values : numpy 1d arrays of same length and resp. type 'float', 'float', 'complex'
        # dt and df : numpy 1d array of same length than times, freq and values OR single 'float'
        #TODO add verifications for parameters format

        self.t = times
        self.f = freqs
        self.v = values

        if type(dt) == type(df) == float:
            self.dt = np.full(len(times), dt)
            self.df = np.full(len(times), df)
        else:
            self.dt = dt
            self.df = df

    def append(self, other):
        """Merges two PixelMap"""

        self.t = np.append(self.t, other.t)
        self.f = np.append(self.f, other.f)
        self.dt = np.append(self.dt, other.dt)
        self.df = np.append(self.df, other.df)
        self.v = np.append(self.v, other.v)

    def select(self, index):
        """Returns the PixelMap object that corresponds to this index.
        Parameters
        ----------
        index : 'numpy.ndarray'
            indexes of the pixels to return
        Returns
        ----------
        PixelMap
        """
        # Could be optimized
        return PixelMap(self.t[index], self.f[index], self.dt[index], self.df[index], self.v[index])
    def select_pixel(self,index):
        """Returns a Pixel object corresponding to this index.
        Parameters
        ----------
        index : 'int'
            index of the pixel to return
        Returns
        ----------
        Pixel
        """
        # Could be optimized
        return Pixel(self.t[index], self.f[index], self.dt[index], self.df[index], self.v[index])

    def delete(self, index):
        """Deletes a specific seed from the SeedMap.
        Parameters
        ----------
        index : 'int' or 'numpy.ndarray'
            index or indexes of seed(s) to remove
        """

        self.t = np.delete(self.t, index)
        self.f = np.delete(self.f, index)
        self.dt = np.delete(self.dt, index)
        self.df = np.delete(self.df, index)
        self.v = np.delete(self.v, index)



    @classmethod
    def concatenate(cls, pixelmap_array):
        """Concatenates several PixelMap into a single one.
        Parameters
        ---------
        pixelmap_array : 'numpy.ndarray'
            array of PixelMap
        """
        res = pixelmap_array[0]
        for pixs in pixelmap_array[1:]:
            res.append(pixs)

        return res


class Cluster:
    """Represents a (single-ifo) cluster.
    A Cluster consists in an array of Pixels plus other informations such are t_start, t_stop,
    fmin, fmax...
    """
    # Could inherit from PixelMap (Cluster is basically a PixelMap + boundaries)
    def __init__(self, seeds):
        self.start = np.min(seeds.t)
        self.stop = np.max(seeds.t + seeds.dt)
        self.fmin = np.min(seeds.f)
        self.fmax = np.max(seeds.f + seeds.df)
        self.dt = np.min(seeds.dt)
        self.df = np.min(seeds.df)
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

    # Frequency notch
    if p['DO_FREQUENCY_NOTCH'] == True:
        print('todo')

    # Call clustering algorithm
    cluster_method = p['ALGORITHM']

    if cluster_method == 'burstegard':
        thr = p['BURSTEGARD']['THR']
        radius = p['BURSTEGARD']['R']
        min_pix = p['BURSTEGARD']['MIN_PIX']

        clusters = b.burstegard(preproc, thr, radius, radius, min_pix)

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















