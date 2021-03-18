#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Cluster class representing output of stage 1.
"""

import numpy as np

from gwpy.spectrogram import Spectrogram

data = np.random.random((10,5))
s = Spectrogram(data)
#s.plot()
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
        self.upper_freqnotch = -1
        self.lower_freqnotch = -1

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
        n_t = max(int((self.stop - self.start) / self.dt), 2) 
        n_f = max(int((self.fmax - self.fmin) / self.df), 2) 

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

        merged_cluster = Cluster(self.seeds, self.dt, self.df)

        merged_cluster.seeds = np.append(self.seeds, other.seeds, axis=0)
        merged_cluster.update_caracteristics()
    
        return merged_cluster
    
    def get_dist(self, other):

        y_dist = min(np.abs(self.fmax - other.fmin), np.abs(self.fmin - other.fmax))
        t_dist = min(np.abs(self.stop - other.start), np.abs(self.start - other.stop))

        return np.sqrt(t_dist**2 + y_dist**2)


    def intersects_FrequencyNotch(self, FrequencyMask):
        
        upper_freq = np.where(FrequencyMask[:,0] == self.fmax)[0]
    
        if len(upper_freq) == 0:
            upper = -1
        elif len(upper_freq) == 1:
            upper = upper_freq[0] # Index of frequency mask segment that intersects fmax
        else:
            print('Warning : bad behaviour in cluster.Cluster.intersects_FrequenCyNotch.')
        
        lower_freq = np.where(FrequencyMask[:,1] == self.fmin)[0]
    
        if len(lower_freq) == 0:
            lower = -1
        elif len(lower_freq) == 1:
            lower = lower_freq[0] # Index of frequency mask segment that intersects fmax
        else:
            print('Warning : bad behaviour in cluster.Cluster.intersects_FrequenCyNotch.')

        self.upper_freqnotch = upper
        self.lower_freqnotch = lower
    
    
    def get_time_distance(self, other):
        t_dist = min(np.abs(self.stop - other.start), np.abs(self.start - other.stop))
        return t_dist


    def get_upper_cluster_index(self, clusters):
        
        others_lower_limit = np.array([cl.lower_freqnotch for cl in clusters])
        
        # CASE NO UPPER NOTCH BOUNDARY
        if self.upper_freqnotch == -1:
            return -1
        # CASE UPPER NOTCH BOUNDARY
        candidates = np.where(others_lower_limit == self.upper_freqnotch)[0]
        if len(candidates) == 0:
            return -1
        
        if len(candidates == 1):
            return candidates[0]
        
        if len(candidates > 1):
            delta_t = np.zeros(len(candidates))
            for i in range(len(candidates)):
                delta_t[i] = self.get_time_distance(clusters[candidates[i]])
            good_i = np.argmin(delta_t)
            
            return candidates[good_i]
        
    def get_lower_cluster_index(self, clusters):
        
        others_upper_limit = np.array([cl.upper_freqnotch for cl in clusters])
        
        # CASE NO UPPER NOTCH BOUNDARY
        if self.lower_freqnotch == -1:
            return -1
        # CASE UPPER NOTCH BOUNDARY
        candidates = np.where(others_upper_limit== self.lower_freqnotch)[0]
        print(candidates)
        if len(candidates) == 0:
            return -1
        
        if len(candidates == 1):
            return candidates[0]
        
        if len(candidates > 1):
            delta_t = np.zeros(len(candidates))
            for i in range(len(candidates)):
                delta_t[i] = self.get_time_distance(clusters[candidates[i]])
            good_i = np.argmin(delta_t)
            
            return candidates[good_i]
        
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
    
    def is_cut(self, ftmaps):
        
        fmax = self.fmax
        fmin = self.fmin
        
        cutted_on_top = False
        cutted_on_bottom = False
        for ftmap in ftmaps:
            f0 = ftmap.f0.value
            df = ftmap.df.value
            i_fmax = int((fmax - f0) / df)
            if i_fmax == len(ftmap.frequencies) - 1:
                continue
            if np.any(ftmap.abs()[:,i_fmax + 1].value == 0):
                cutted_on_top = True
                
            i_fmin = int((fmin - f0) / df)
            if i_fmin == 0:
                continue
            if np.any(ftmap.abs()[:,i_fmin - 1].value == 0):
                cutted_on_bottom = True

        return cutted_on_top, cutted_on_bottom
    
    def group_clusters(clusters, dt_max):
        """Merge clusters that have been splitted because of frequency notch.
        
        Parameters
        ----------
        clusters : [Cluster]
            List / array of Cluster objects to merge
        dt_max : float
            Maximal time separation between two clusters [s]
        
        Return 
        ------
        new_clusters : [Cluster]
            List / array of Cluster objects merged accordingly.
        """
        
        n = len(clusters)
        done = np.zeros(n)
        
        all_clusters = np.empty(0)
        
        print('Apply merging algorithm over ' + str(n) + ' clusters...\n')
        
        # Loop over each cluster
        for i in range(n):
            print('Start with cluster ' + str(i) + '...')
            if done[i] == True:
                print('Already ' + str(i) + ' done.')
                continue
            
            current_cluster = clusters[i]
            cluster_group = np.array([current_cluster])
            done[i] = 1
            
            i_current = 0
            
            # While clusters are still added to the group
            while i_current < len(cluster_group) and i_current < 5:
                print('Current cluster : ' + str(i_current))
                current_cluster = cluster_group[i_current]
                
                # Get potential clusters that should be putted together
                i_up = current_cluster.get_upper_cluster_index(clusters)
                i_down = current_cluster.get_lower_cluster_index(clusters)
                # Add clusters to the group
                if i_up != -1 and current_cluster.get_time_distance(clusters[i_up]) <= dt_max and done[i_up] ==0:
                   print('Add cluster ' + str(i_up) + ' to the supercluster.')
                   cluster_group = np.append(cluster_group, clusters[i_up])
                   done[i_up] = 1
                if i_down != -1 and current_cluster.get_time_distance(clusters[i_down]) <= dt_max and done[i_down] == 0:
                   print('Add cluster ' + str(i_down) + ' to the supercluster.')
                   cluster_group = np.append(cluster_group, clusters[i_down])
                   done[i_down] = 1
    
                i_current += 1
                print(i_current, len(cluster_group))
            # No more clusters to add to that group
            print('Merge ' + str(len(cluster_group)) + ' clusters.')
            merged_cluster = Cluster.merge_clusters(cluster_group)
            merged_cluster.update_caracteristics()
            
            all_clusters = np.append(all_clusters, merged_cluster)
    
        return all_clusters
    
    


















