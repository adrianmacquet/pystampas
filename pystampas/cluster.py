#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Cluster class representing output of stage 1.
"""

import numpy as np

from gwpy.spectrogram import Spectrogram

# Comment ok

class Cluster:
    """Represent a cluster of pixels in a ft-map.

    Attributes
    ----------
    start : float
        GPS start time.
    stop : float
        GPS end time
    fmin : float
        Lower frequency.
    fmax : float
        higher frequency.
    dt : float
        Time resolution of the pixels
    df : float
        Frequency resolution of the pixels
    seeds :

    nb_pix : int
        Number of seeds in the cluster.
    duration : float
        Duration of the cluster.

    Methods
    -------
    reconstruct_ftmap() :
        Build a ft-map from the list of seeds.

    Notes
    -----
    This is implemented for burstegard or other seed-based clustering algorithms.
    """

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

    def update_caracteristics(self):
        """Update cluster caracteristics."""
        self.start = np.min(self.seeds[:,0])
        self.stop = np.max(self.seeds[:,0] + self.seeds[:,2])
        self.fmin = np.min(self.seeds[:,1])
        self.fmax = np.max(self.seeds[:,1] + self.seeds[:,3])
        self.nb_pix = len(self.seeds)
        self.duration = self.stop - self.start

    def compute_snr(self):
        energy = np.sum(self.seeds[:,4]**2 + self.seeds[:,5]**2)
        return energy
    #TODO: Cythonize this method (not urgent)
    def reconstruct_ftmap(self):
        """Builds a ft-map from the cluster seeds.

        The resulting ft-map has resolution min(dt)*min(df). Each pixel has the value of the most
        energetic seed that overlap.

        Returns
        -------
        ft_map : gwpy.spectrogram.Spectrogram
            ft-map of the cluster
        Notes
        -----
        The resulting ft-map has 0 value outside of the pixels that overlap with cluster seeds.
        """

        # Build a Spectrogram with the correct parameters
        n_t = int((self.stop - self.start) / self.dt)
        n_f = int((self.fmax - self.fmin) / self.df)

        data = np.zeros((n_t, n_f), dtype=complex)
        ft_map = Spectrogram(data, t0=self.start, dt=self.dt, f0=self.fmin, df=self.df)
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
                    good_index = np.argmax(np.abs(value))
                    ft_map[i,j] = value[good_index]

        return ft_map

    def merge(self, other):
        """Merge two clusters.

        Parameters
        ----------
        other : gwpy.cluster.Cluster
            Cluster to merge.
        """

        self.seeds = np.append(self.seeds, other.seeds)
        self.update_caracteristics()




