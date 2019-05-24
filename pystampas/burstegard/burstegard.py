#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May 23 13:38:17 2019

@author: amacquet
"""
import numpy as np

from pystampas.stage1 import Pixel, Cluster

def select_pixels_above_threshold(mres_ftmap, thr):

    good_pixels = []
    
    for ftmap in mres_ftmap.ftmaps:
        print('ok')
        data = ftmap.value
        good_x, good_y = np.where(np.abs(data) > thr)
        
        good_pixels = []
        
        starts = ftmap.times[good_x].value
        fmins = ftmap.frequencies[good_y].value
        
        # That loop is neither elegant nor efficient, try to find a way to get rid of it
        for i in range(len(starts)):
            pix = Pixel(starts[i], fmins[i], ftmap.dt, ftmap.df,0)
            good_pixels.append(pix)
        
    return good_pixels

def burstegard(mres_ftmap, thr, r, min_pix):

    clusters = np.empty(0)
    
    x_metric = np.min(mres_ftmap.dt)
    y_metric = np.min(mres_ftmap.df)
    
    # Select pixels above threshold
    seeds = select_pixels_above_threshold(mres_ftmap, thr)
    
    # Loop over seeds
    while len(seeds) > 0:
        
        # Take the first pixel in the list as seed for a potential cluster
        current_seed = seeds[0]
        candidate_cluster = Cluster(np.array([current_seed]))
        seeds = seeds[1:]
        
        # Try to cluster other seeds to current seed
        i_seed = 0
        while i_seed < len(candidate_cluster.seeds):
            current_seed = candidate_cluster.seeds[i_seed]

            # Loop over remaining un-clustered pixels            
            i_pixel = 0            
            while i_pixel < len(seeds): 
                pix = seeds[i_pixel]
                
                if distance(current_seed, pix,x_metric, y_metric) <= r:
                    candidate_cluster.seeds = np.append(candidate_cluster.seeds, pix)
                    seeds = np.delete(seeds, i_pixel)
                
                # Jump to next pixel
                i_pixel = i_pixel + 1
            
            # Jump to next seen in candidate cluster
            i_seed = i_seed + 1
            
        if len(candidate_cluster.seeds >= min_pix):
            candidate_cluster.update_boundaries()
            clusters = np.append(clusters, candidate_cluster)
            
        return clusters
            
def distance(pix1, pix2, x_metric, y_metric):
    dist = ((pix1.t - pix2.t)/x_metric)**2 +  ((pix1.f - pix2.f)/y_metric)**2
    
    return np.sqrt(dist)
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    