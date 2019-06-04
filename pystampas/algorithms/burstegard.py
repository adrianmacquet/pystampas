#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May 23 13:38:17 2019

@author: amacquet
"""
import numpy as np

from pystampas.cluster import PixelMap, Cluster


def select_pixels_above_threshold(mresftmap, thr):
    """Selects all pixels from a multi-resolution ft-map with an absolute value
    above a threshold.

    Parameters
    ----------
    mresftmap : 'MResFTmap'
        multi-resolution ft-map from which pixels will be extracted
    thr : 'float'
        threshold

    Returns
    ----------
    good_pixel : 'PixelMap'
        selected pixels

    Notes
    ----------
    Tested OK
    """
    pixs = np.empty(0)

    for ftmap in mresftmap.ftmaps:
        data = ftmap.value
        good_x, good_y = np.where(np.abs(data) > thr)

        starts = ftmap.times[good_x].value
        fmins = ftmap.frequencies[good_y].value
        v = ftmap[good_x,good_y].value

        pix = PixelMap(starts, fmins, ftmap.dt.value, ftmap.df.value,v)
        pixs = np.append(pixs, pix)

    good_pixels = PixelMap.concatenate(pixs)


    return good_pixels

def burstegard(mres_ftmap, thr, r, min_pix):

    count = 0

    clusters = np.empty(0)

    x_metric = np.min(mres_ftmap.dt)
    y_metric = np.min(mres_ftmap.df)

    # Select pixels above threshold
    seeds = select_pixels_above_threshold(mres_ftmap, thr) # PixelMap
    lseed = len(seeds.t)

    # Loop over seeds
    while len(seeds.t) > min_pix:

        # Take the first pixel in the list as seed for a potential cluster
        i_current_seed = 0
        candidate_cluster = seeds.select(np.array([0])) # PixelMap
        seeds.delete(0)

        count +=1
        print('Burstegard is running, seed number ' + str(count) + ' / ' + str(lseed))

        # Try to cluster other seeds to that potential cluster
        while i_current_seed < len(candidate_cluster.t):
            current_seed = candidate_cluster.select_pixel(i_current_seed) # Pixel

            i, seeds_in_range = cluster_around_seed(current_seed, seeds, x_metric, y_metric, r) # PixelMap
            candidate_cluster.append(seeds_in_range)
            seeds.delete(i)

            i_current_seed += 1 # Go to next seed in the potential cluster
        # No more seeds to add to that cluster :
        print(len(candidate_cluster.t))
        if len(candidate_cluster.t) >= min_pix:
            cluster = Cluster(candidate_cluster)
            clusters = np.append(clusters, cluster)

    return clusters

def distance(pix1, pix2, x_metric, y_metric):
    dist = ((pix1.t - pix2.t)/x_metric)**2 +  ((pix1.f - pix2.f)/y_metric)**2

    return np.sqrt(dist)


def cluster_around_seed(pixel, pixelmap, x_metric, y_metric, radius):

        t = pixel.t
        f = pixel.f

        t_dist = np.abs(pixelmap.t - t)/x_metric
        f_dist = np.abs(pixelmap.f - f)/y_metric
        dist = np.sqrt(t_dist**2 + f_dist **2)

        mask = np.where(dist <= radius)
        pixs_in_range = pixelmap.select(mask[0])

        return mask, pixs_in_range
















