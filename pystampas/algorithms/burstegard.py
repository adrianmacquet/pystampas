#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May 23 13:38:17 2019

@author: amacquet
"""
import numpy as np

from pystampas.cluster import Cluster

seed = np.dtype([('t','float64'), ('f','float64'),('dt','float64'),('df','float64'),('v','complex128')])


def select_pixels_above_threshold(ft_maps, thr):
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
    t = np.empty(0)
    f = np.empty(0)
    dt = np.empty(0)
    df = np.empty(0)
    v = np.empty(0, dtype=complex)

    for ftmap in ft_maps:
        data = ftmap.value
        good_x, good_y = np.where(np.abs(data) > thr)

        t = np.hstack((t, ftmap.times[good_x].value))
        f = np.hstack((f, ftmap.frequencies[good_y].value))
        v = np.hstack((v,ftmap[good_x,good_y].value))
        dt = np.hstack((dt, np.full(len(good_x), ftmap.dt.value)))
        df = np.hstack((df, np.full(len(good_x), ftmap.df.value)))

    good_pixels = np.zeros(len(t), dtype=seed)
    good_pixels['t'] = t
    good_pixels['f'] = f
    good_pixels['dt'] = dt
    good_pixels['df'] = df
    good_pixels['v'] = v


    return good_pixels


def burstegard(mres_ftmap, thr, r, min_pix):

    count = 0

    clusters = np.empty(0)

    x_metric = np.min(mres_ftmap.dt)
    y_metric = np.min(mres_ftmap.df)

    # Select pixels above threshold
    seeds = select_pixels_above_threshold(mres_ftmap, thr) # PixelMap


    # Loop over seed
    while len(seeds) > min_pix:


        # Take the first pixel in the list as seed for a potential cluster
        i_current_seed = 0
        candidate_cluster = np.array([seeds[0]])
        seeds = np.delete(seeds, 0, axis=0)

        # Try to cluster other seeds to that potential cluster
        while i_current_seed < len(candidate_cluster):
            current_seed = candidate_cluster[i_current_seed]
            i, seeds_in_range = cluster_around_seed(current_seed, seeds, x_metric, y_metric, r) # PixelMap
            candidate_cluster = np.hstack((candidate_cluster, seeds_in_range))
            seeds = np.delete(seeds, i)
            i_current_seed += 1 # Go to next seed in the potential cluster

        # No more seeds to add to that cluster :
        if len(candidate_cluster) >= min_pix:
            cluster = Cluster(candidate_cluster)
            clusters = np.append(clusters, cluster)
    return clusters

def distance(pix1, pix2, x_metric, y_metric):
    dist = ((pix1.t - pix2.t)/x_metric)**2 +  ((pix1.f - pix2.f)/y_metric)**2

    return np.sqrt(dist)


def cluster_around_seed(pixel, pixelmap, x_metric, y_metric, radius):
    # 1 ms
    t = pixel[0]
    f = pixel[1]

    t_dist = np.abs(pixelmap['t'] - t) / x_metric
    f_dist = np.abs(pixelmap['f'] - f) / y_metric
    dist = np.sqrt(t_dist**2 + f_dist **2)

    mask = np.where(dist <= radius)
    pixs_in_range = pixelmap[mask]


    return mask, pixs_in_range



def burstegard_dummy(ft_maps, thr, r, min_pix):

    # Select pixels above threshold
    seeds = select_pixels_above_threshold(ft_maps, thr) # PixelMap
    N = len(seeds)

    cl_1 = np.random.randint(0, N - 1, 100)
    cl_1 = np.random.randint(0, N - 1, 150)
    cl_1 = np.random.randint(0, N - 1, 200)

    cluster_1 = Cluster(seeds[cl_1])
    cluster_2 = Cluster(seeds[cl_1])
    cluster_3 = Cluster(seeds[cl_1])

    clusters = np.array([cluster_1, cluster_2, cluster_3])
    return clusters


from gwpy.timeseries import TimeSeries

data = np.random.normal(size=4096 * 60)
tsd = TimeSeries(data, t0 = 100.0, sample_rate = 4096)
ft_gram = tsd.spectrogram2(1.0, overlap=0.5)
ft_gram2 = tsd.fftgram(1.0, overlap=0.5)









