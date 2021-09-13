#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May  6 14:35:58 2021

@author: amacquet
"""
import numpy as np
from pystampas.ftmap import FTmap

p = {'MIN_PIX' : 45,
     'THR_ABS' : 1.5,
     'THR_REL' : 0.7,
     'MAX_ITER' : 100,
     'MAX_BANDWIDTH' : 3,
     'STOP_THR' : 1,
     'XRANGE' : 3,
     'YRANGE' : 2
     }

p_start = {'X_RADIUS' : 10,
           'Y_RADIUS' : 5,
           'THR': 0.03
          }

p['START_CLUSTER'] = p_start
def find_track(ftmap, params):
    
    # Loop over seeds by decreasing value of |y|^2
    
    clusters = []
    
    j = 0
    working_ftmap = ftmap.copy()
    seed_index = np.argmax(working_ftmap.abs().value)
    i_seed, j_seed = np.unravel_index(seed_index, working_ftmap.shape)
    val = working_ftmap.abs().value[i_seed, j_seed]
    while j < params['MAX_ITER']:
        j = j + 1
        seed_index = np.argmax(working_ftmap.abs().value)
        i_seed, j_seed = np.unravel_index(seed_index, working_ftmap.shape)
        # Check whether the seed is promising or not
        start_cluster = inspect_neighbours(working_ftmap, i_seed, j_seed, params['START_CLUSTER'])
        if start_cluster == False:
            continue
        else:   # Grow cluster from that seed
            print('Grow cluster from seed ' + str(j) + ' ' + str(i_seed) + ' ' + str(j_seed))
            cluster = TransientTrack(params)
            cluster.grow_cluster_from_seed(working_ftmap, i_seed, j_seed)
            for i in range(len(cluster.i_list)):
                working_ftmap[cluster.i_list[i], cluster.j_list[i]] = 0

        if cluster.keep_cluster() == True:
            clusters.append(cluster)
            
    return clusters

def inspect_neighbours(ftmap, i_seed, j_seed, params):
    
    j_max = j_seed + params['Y_RADIUS']
    j_min = j_seed - params['Y_RADIUS']

    i_max = i_seed + params['X_RADIUS']
    i_min = i_seed - params['X_RADIUS']

    j_max = min(j_max, len(ftmap.frequencies))
    j_min = max(j_min, 0)
    i_max = min(i_max, len(ftmap.times))
    i_min = max(i_min, 0)

    neighbours = ftmap.abs().value[i_min:i_max, j_min:j_max].flatten()
    i_seed = np.where(neighbours==ftmap.abs().value[i_seed, j_seed])

    neighbours = np.delete(neighbours, i_seed)

    # Check condition
    local_mean = np.mean(neighbours)
    all_mean = np.mean(ftmap.abs().value)
    
    if local_mean - all_mean >= params['THR']:
        return True
    else : 
        return False


class TransientTrack:
    
    def __init__(self, parameters={}, **kwargs):
        
        self.abs_thr = parameters.get('THR_ABS', 1.5)
        self.rel_thr = parameters.get('THR_REL', 0.5)
        self.max_iter = parameters.get('MAX_ITER', 1000)
        self.max_bandwidth = parameters.get('MAX_BANDWIDTH', 20)
        self.thr_low = parameters.get('STOP_THR',1)
        self.min_pix = parameters.get('MIN_PIX', 50)

    def grow_cluster_from_seed(self, ftmap, i_seed, j_seed):
        """Grow a TransientTrack cluster from a given seed pixel.
        
        Parameters
        ----------
        ftmap : pystampas.ftmap.FTmap
            Time-frequency map
        i_seed : int 
            x-index of the seed
        j_seed : int
            y-index of the seed
        
        Return
        ------
        i_list : [int]
            List of cluster pixels' x-index
        j_list : [int]
            List of cluster pixels' y-index
        """
                
        # Output arrays
        i_list = []
        j_list = []
        
        i = i_seed
        j = j_seed
        i_list.append(i_seed)
        j_list.append(j_seed)
            
        bandwith = self.max_bandwidth
        mv = ftmap.abs().value[i_seed, j_seed]
        # Main loop : cluster horizontally    
        
        slope = 0
        n = 0
        
        # Cluster to the left
        while n < self.max_iter:
            n = n + 1
            new_i, new_j, j_max, new_mv = cluster_leftward(ftmap, i, j, bandwith * 2 , slope, \
                                                           abs_thr=self.abs_thr, rel_thr=self.rel_thr)
            i = i - 1
            if i <= 0:
                break
            slope = (j_max - j)
            j = j_max
            if len(new_j) == 0:
                break
            
            if (mv + new_mv) / 2 <= self.thr_low:
                print(mv, new_mv)
                break
            mv = new_mv
            
            j_list.extend(new_j)
            i_list.extend(new_i)
    
        slope = 0
        n = 0
        i = i_seed
        j = j_seed
        
        # Cluster to the right
        while n < self.max_iter:
            n = n+1
            new_i, new_j, j_max, new_mv = cluster_rightward(ftmap, i, j, bandwith * 2, slope, \
                                                            abs_thr=self.abs_thr, rel_thr=self.rel_thr)
            i = i + 1
            if i >= len(ftmap.times) -1:
                break
            slope = (j_max - j)
            j = j_max
            if len(new_j) == 0:
                break
            
            if (mv + new_mv) / 2 <= self.thr_low:
                print(mv, new_mv)
                break
            
            j_list.extend(new_j)
            i_list.extend(new_i)
    
        self.i_list = i_list
        self.j_list = j_list
        self.nb_pix = len(j_list)
        self.t_start = ftmap.times.value[np.min(i_list)]
        self.t_end = ftmap.times.value[np.max(i_list)]
        self.fmin = ftmap.frequencies.value[np.min(j_list)]
        self.fmax = ftmap.frequencies.value[np.max(j_list)]

    def keep_cluster(self):
        n_pix = len(self.i_list)
        if n_pix < self.min_pix:
            return False
        else:
            return True
    def reconstruct_ftmap(self, ftmap):
        """Reconstruct a time-frequency map from cluster seeds indexes.
        
        Parameters
        ----------
        ftmap : pystampas.ftmap.FTmap
            Original time-frequency map
        i_seed : [int] 
            x-indexes of the cluster's pixels
        j_seed : [int]
            y-indexes of the cluster's pixels
        
        Return
        ------
        clustermap : pystampas.ftmap.FTmap
            FTmap containing only the clustered pixels
        """
        # Build a Spectrogram with the correct parameters
        
        i_list = self.i_list
        j_list = self.j_list
        
        clustermap = ftmap.copy()
        clustermap[:] = 0
        i_min = np.min(i_list)
        j_min = np.min(j_list)
        i_max = max(np.max(i_list), i_min + 2)
        j_max = max(np.max(j_list), j_min +2)
        
        for i, j in zip(i_list, j_list):
           
                clustermap[i, j] = ftmap[i, j]
        
        clustermap = clustermap[i_min: i_max +1, j_min :j_max +1 ]
        
        return clustermap     



def cluster_leftward(ftmap, i_seed, j_seed, freq_range, slope, abs_thr=2, rel_thr=0.5):
    """
    Grow a cluster in the left direction.
    """
    JMAX = len(ftmap.frequencies)
    JMIN = 0
    
    
    seed_value = ftmap.abs()[i_seed, j_seed].value
    # get left pixels
    j_min = max(int(j_seed - freq_range + slope), JMIN)
    j_max = min(int(j_seed + freq_range + slope), JMAX)
    
    j_list = np.arange(j_min, j_max, 1)
    
    pixels = ftmap.abs().value[i_seed - 1, j_min : j_max]
    good_pixels = ((pixels >=abs_thr)|(pixels  >= rel_thr * seed_value))&(pixels>0.8)
    
    if len(pixels[good_pixels]) > 0:
        mean_value = np.max(pixels[good_pixels])
        
    else:
        j_list = []
        i_list = []
        j_max = 0
        mean_value = 0
        return i_list, j_list, j_max, mean_value
    j_list = j_list[good_pixels]
    j_max = j_min + np.argmax(pixels)
    
    i_list = np.array([i_seed - 1 for i in j_list])
    return i_list, j_list, j_max, mean_value

def cluster_rightward(ftmap, i_seed, j_seed, freq_range, slope, abs_thr=2, rel_thr=0.5):
    
    JMAX = len(ftmap.frequencies)
    JMIN = 0
    IMAX = len(ftmap.times)
    
    if i_seed + 1 >= IMAX:
        j_list = []
        i_list = []
        j_max = 0
        mean_value = 0
        return i_list, j_list, j_max, mean_value

    seed_value = ftmap.abs()[i_seed, j_seed].value
    # get left pixels
    j_min = max(int(j_seed - freq_range + slope), JMIN)
    j_min = min(j_min, JMAX)
    j_max  = min(int(j_seed + freq_range + slope), JMAX)
    j_max = max(j_max, JMIN)
    j_list = np.arange(j_min, j_max, 1)
    
    pixels = ftmap.abs().value[i_seed + 1, j_min : j_max]
    good_pixels = (pixels >=abs_thr)|(pixels  >= rel_thr * seed_value)
    
    if len(pixels[good_pixels]) > 0:
        mean_value = np.max(pixels[good_pixels])
        
    else:
        j_list = []
        i_list = []
        j_max = 0
        mean_value = 0
        return i_list, j_list, j_max, mean_value
    try:
        j_list = j_list[good_pixels]
    except IndexError:
        print(j_min, j_max)
        print(good_pixels)
        print(j_list)
        return
    j_max = j_min + np.argmax(pixels)
    i_list = np.array([i_seed + 1 for i in j_list])
    
    return i_list, j_list, j_max, mean_value

def find_neighbours(ftmap, i_seed, j_seed, x_range=10, y_range=5, n_thr=4):
    
    IMAX = len(ftmap.times)
    JMAX = len(ftmap.frequencies)
    
    i_min = max(i_seed - x_range, 0)
    i_max = min(i_seed + x_range, IMAX)
    j_min = max(j_seed - y_range, 0)
    j_max = min(j_seed + y_range, JMAX)
    pixels = ftmap.abs().value[i_min:i_max, j_min:j_max]
    pixels = pixels[pixels >0]
    val = ftmap.abs().value[i_seed, j_seed]
    pixels = pixels[pixels !=val]
    pixels = np.sort(pixels)
    print(len(pixels))
    if len(pixels) < int(n_thr):
        return 0
    return pixels[-2]
    
    

