#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jun  4 13:28:44 2019

@author: amacquet
"""

import hickle
import numpy as np

from gwpy.spectrogram import Spectrogram

class Cluster:
    """Represents a (single-ifo) cluster.
    A Cluster consists in an array of Pixels plus other informations such are t_start, t_stop,
    fmin, fmax...
    """
    # Could inherit from PixelMap (Cluster is basically a PixelMap + boundaries)
    def __init__(self, seeds, dt, df):
        self.start = np.min(seeds[:,0])
        self.stop = np.max(seeds[:,0] + seeds[:,2])
        self.fmin = np.min(seeds[:,1])
        self.fmax = np.max(seeds[:,1] + seeds[:,3])
        self.dt = dt
        self.df = df
        self.seeds = seeds
        self.nb_pix = len(seeds)
        self.duration = self.stop - self.start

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
        times = np.arange(self.start, self.stop, self.dt)
        freqs = np.arange(self.fmin, self.fmax, self.df)
        seeds = self.seeds
        for i, t in enumerate(times):
            for j, f in enumerate(freqs):
                # Get all seeds that correspond to that time and frequency
                i_good_seeds = np.where((self.seeds[:,0] <= t) & (self.seeds[:,0] + self.seeds[:,2] >= t + self.dt) & (self.seeds[:,1] <= f) & (self.seeds[:,1] + seeds[:,3] >= f + self.df))
                good_seeds = self.seeds[i_good_seeds]
                value = good_seeds[:,4] + good_seeds[:,5] *1j
                if len(value) == 0:
                    ft_map[i,j] = 0
                else:
                    ft_map[i,j] = np.max(value)

        return ft_map

    def compute_snr(self):
        snr = np.sum(np.sqrt(self.seeds[:,4]**2 + self.seeds[:,5]**2))
        return snr

    def save(self, fname):
        ftmap = self.reconstruct_ftmap()
        ftmap.write(fname, path='ABSOLUTE')

    @classmethod
    def load(cls, fname):
        ftmap = Spectrogram.read(fname)

        return ftmap

class Trigger:
    def __init__(self, ft_map, snr, Lambda, ra, dec, det1, det2):
        self.ft_map = ft_map
        self.snr =snr
        self.Lambda = Lambda
        self.ra = ra
        self.dec = dec
        self.start = ft_map.t0.value
        self.stop = ft_map.t0.value + len(ft_map.times) * ft_map.dt.value
        self.fmin = ft_map.f0.value
        self.fmax = ft_map.f0.value + len(ft_map.frequencies) * ft_map.df.value
        self.det1 = det1
        self.det2 = det2

    def save(self, fname):
        hickle.dump(self, fname, mode = 'w')
        #data = np.array([self.snr, self.Lambda, self.ra, self.dec, self.start, self.stop. self.fmin, self.fmax])
        #np.savetxt(fname, data)
    @classmethod
    def load(cls, fname):
        tr = hickle.load(fname)
        return tr
