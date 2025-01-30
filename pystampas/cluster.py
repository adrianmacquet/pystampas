#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Cluster class representing output of stage 1.
"""

import numpy as np

from pystampas.ftmap import FTmap


class Cluster:
    """
    Represent a cluster of pixels in a ft-map.

    Parameters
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
        self.start = np.min(seeds[:, 0])
        self.stop = np.max(seeds[:, 0] + seeds[:, 2])
        self.fmin = np.min(seeds[:, 1])
        self.fmax = np.max(seeds[:, 1] + seeds[:, 3])
        self.dt = dt
        self.df = df
        self.seeds = seeds
        self.nb_pix = len(seeds)
        self.duration = self.stop - self.start

    def update_caracteristics(self):
        """Update cluster caracteristics."""
        self.start = np.min(self.seeds[:, 0])
        self.stop = np.max(self.seeds[:, 0] + self.seeds[:, 2])
        self.fmin = np.min(self.seeds[:, 1])
        self.fmax = np.max(self.seeds[:, 1] + self.seeds[:, 3])
        self.nb_pix = len(self.seeds)
        self.duration = self.stop - self.start

    def compute_snr(self):
        energy = np.sum(self.seeds[:, 4] ** 2 + self.seeds[:, 5] ** 2)
        return energy

    # TODO: Cythonize this method (not urgent - works fine in python)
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
        n_t = max(int((self.stop - self.start) / self.dt), 2)
        n_f = max(int((self.fmax - self.fmin) / self.df), 2)

        data = np.zeros((n_t, n_f), dtype=complex)
        ft_map = FTmap(data, t0=self.start, dt=self.dt, f0=self.fmin, df=self.df)
        times = np.arange(self.start, self.stop, self.dt)
        freqs = np.arange(self.fmin, self.fmax, self.df)
        seeds = self.seeds
        for i, t in enumerate(times):
            for j, f in enumerate(freqs):
                # Get all seeds that correspond to that time and frequency
                i_good_seeds = np.where(
                    (self.seeds[:, 0] <= t)
                    & (self.seeds[:, 0] + self.seeds[:, 2] >= t + self.dt)
                    & (self.seeds[:, 1] <= f)
                    & (self.seeds[:, 1] + seeds[:, 3] >= f + self.df)
                )
                good_seeds = self.seeds[i_good_seeds]
                value = good_seeds[:, 4] + good_seeds[:, 5] * 1j
                if len(value) == 0:
                    ft_map[i, j] = 0
                else:
                    good_index = np.argmax(np.abs(value))
                    ft_map[i, j] = value[good_index]

        return ft_map

    def merge(self, other):
        """Merge two clusters.

        Parameters
        ----------
        other : gwpy.cluster.Cluster
            Cluster to merge.
        """

        merged_cluster = Cluster(self.seeds, self.dt, self.df)

        merged_cluster.seeds = np.append(self.seeds, other.seeds, axis=0)
        merged_cluster.update_caracteristics()

        return merged_cluster

    @classmethod
    def merge_clusters(cls, clusters):
        """Merge several clusters into one single cluster.

        Parameters
        ----------
        clusters : [Cluster]
            List / array of Cluster objects to merge

        Return
        ------
        merged_cluster : Cluster
            The big resulting cluster
        """
        n = len(clusters)

        merged_cluster = clusters[0]
        for i in range(1, n):
            merged_cluster = merged_cluster.merge(clusters[i])

        merged_cluster.update_caracteristics()
        return merged_cluster

    def get_dist(self, other):
        y_dist = min(np.abs(self.fmax - other.fmin), np.abs(self.fmin - other.fmax))
        x_dist = min(np.abs(self.stop - other.start), np.abs(self.start - other.stop))

        return x_dist, y_dist

    @classmethod
    def merge_splitted_clusters(cls, clusters, x_radius, y_radius):
        print("Try to regroup clusters that may have been splitted...")
        n = len(clusters)
        print("DEBUG : " + str(n) + " clusters considered.")
        clustered = np.zeros(n)
        final_clusters = np.empty(0, dtype=Cluster)
        for i in range(n):
            if clustered[i] == 1:
                continue

            ref_cluster = clusters[i]
            meta_cluster = np.array([ref_cluster])
            clustered[i] = 1

            i_cl = 0
            while i_cl < len(meta_cluster):
                # Get all unclustered clusters close to i_cl
                current_cluster = meta_cluster[i_cl]
                for j_cl in range(n):
                    if clustered[j_cl] == 1:
                        continue
                    x_dist, y_dist = current_cluster.get_dist(clusters[j_cl])
                    if x_dist <= x_radius and y_dist <= y_radius:
                        meta_cluster = np.append(meta_cluster, clusters[j_cl])
                        clustered[j_cl] = 1
                i_cl += 1
            print("DEBUG : merge " + str(len(meta_cluster)) + " clusters into one.")
            big_cluster = Cluster.merge_clusters(meta_cluster)
            final_clusters = np.append(final_clusters, big_cluster)

        return final_clusters

    def save(self, filename):
        """Save the Cluster to a  .npz file."""

        try:
            np.savez(filename, seeds=self.seeds, dt=self.dt, df=self.df)
        except OSError as error:
            print(error)

    @classmethod
    def load(cls, filename):
        """Load a Cluster from an npz file."""

        try:
            obj = np.load(filename)
        except OSError as error:
            print(error)
            return
        cluster = Cluster(obj["seeds"], obj["dt"], obj=obj["df"])

        return cluster

class NewCluster:
    
    def __init__(self, ftmap=None, values=None, times=None, freqs=None, dt=None, df=None):
        
        self.pixels = 0
        self.dt = 0
        self.df = 0
        
        if ftmap is not None:
            self.build_from_ftmap(ftmap)
        
        else:
            self.values = values
            self.times = times
            self.freqs = freqs
            self.dt = dt
            self.df = df
            
        self.t_start = np.min(self.times)
        self.t_end = np.max(self.times)
        self.fmin = np.min(self.freqs)
        self.fmax = np.max(self.freqs)
        
    def build_from_ftmap(self, ftmap):
        
        
        x_index = np.arange(ftmap.shape[0])
        y_index = np.arange(ftmap.shape[1])
        pixels = ftmap.value.flatten()
        mask = pixels != 0
        new_x_index = np.repeat(x_index, ftmap.shape[1])
        new_y_index = np.tile(y_index, ftmap.shape[0])
        
        self.values = pixels[mask]
        time_index = new_x_index[mask]
        frequency_index = new_y_index[mask]
        self.times = ftmap.times.value[time_index]
        self.freqs = ftmap.frequencies.value[frequency_index]

        self.dt = ftmap.dt.value
        self.df = ftmap.df.value

    def save(self, filename):
        
        try:
            np.savez(filename, values=self.values, times=self.times, freqs=self.freqs, dt=self.dt, df=self.df)
        except Exception as e:
            print(e)
            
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
    
        t_start = np.min(self.times)
        t_end = np.max(self.times)
        fmin = np.min(self.freqs)
        fmax = np.max(self.freqs)
    
        n_t = int((t_end - t_start) / self.dt) + 1
        n_f = int((fmax - fmin) / self.df) + 1
    
        data = np.zeros((n_t, n_f), dtype=complex)
        ftmap = FTmap(data, t0=t_start, dt=self.dt, f0=fmin, df=self.df)
        values = self.values
    
        for i in range(len(values)):
            time_index = int((self.times[i] - t_start) / self.dt)
            freq_index = int((self.freqs[i] - fmin) / self.df)
    
            ftmap[time_index, freq_index] = values[i]
        return ftmap

            
    @classmethod
    def load(cls, filename):
        """Load a Cluster from an npz file."""

        try:
            obj = np.load(filename)
        except Exception as e:
            print(e)
            return
        cluster = NewCluster(values=obj["values"], times=obj["times"], freqs=obj["freqs"], dt=obj["dt"], df=obj["df"])

        return cluster


        