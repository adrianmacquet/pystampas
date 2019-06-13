#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jun  4 13:28:44 2019

@author: amacquet
"""

import hickle
import numpy as np

from gwpy.spectrogram import Spectrogram

seed = np.dtype([('t','float64'), ('f','float64'),('dt','float64'),('df','float64'),('v','complex128')])

class Cluster:
    """Represents a (single-ifo) cluster.
    A Cluster consists in an array of Pixels plus other informations such are t_start, t_stop,
    fmin, fmax...
    """
    # Could inherit from PixelMap (Cluster is basically a PixelMap + boundaries)
    def __init__(self, seeds):
        self.start = np.min(seeds['t'])
        self.stop = np.max(seeds['t'] + seeds['dt'])
        self.fmin = np.min(seeds['f'])
        self.fmax = np.max(seeds['f'] + seeds['df'])
        self.dt = np.min(seeds['dt'])
        self.df = np.min(seeds['df'])
        self.seeds = seeds
        self.nb_pix = len(seeds)

    def reconstruct_ftmap(self):
        """Reconstructs a ft-map from that cluster.
        Returns
        ----------
        ft-map : 'gwpy.spectrogram.Spectrogram'
            a Spectrogram object containing the reconstructed ft-map.
        """

        # Build a Spectrogram with the correct parameters
        n_t = int((self.stop - self.start) / self.dt)
        n_f = int((self.fmax - self.fmin) / self.df)

        data = np.zeros((n_t, n_f))
        ft_map = Spectrogram(data, t0=self.start, dt=self.dt, f0=self.fmin, df=self.df, dtype=np.complex)

        # Fill the spectrogram
        for i in range(self.nb_pix):
            start = self.seeds[i]['t']
            stop = self.seeds[i]['t'] + self.seeds[i]['dt']
            fmin = self.seeds[i]['f']
            fmax = self.seeds[i]['f'] + self.seeds[i]['df']
            value = self.seeds[i]['v']

            # Get index of pixels that correspond to that seed
            x_0 = int((start - self.start) / self.dt)
            y_0 = int((fmin - self.fmin) / self.df)
            x_1 = int((stop - self.start) / self.dt)
            y_1 = int((fmax - self.fmin) / self.df)



            ft_map[x_0:x_1,y_0:y_1] = value


        return ft_map

    def save(self, fname):
        hickle.dump(self, fname)

    @classmethod
    def load(cls, fname):
        cl = hickle.load(fname)
        return cl
