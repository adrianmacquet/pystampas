#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May 23 13:38:17 2019

@author: amacquet
"""
import time

import numpy as np
from loguru import logger
from tqdm import tqdm

from pystampas.cluster import BurstegardCluster


def select_pixels_above_threshold(ft_maps, thr):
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
        v = np.hstack((v, ftmap[good_x, good_y].value))
        dt = np.hstack((dt, np.full(len(good_x), ftmap.dt.value)))
        df = np.hstack((df, np.full(len(good_x), ftmap.df.value)))

    good_pixels = np.zeros((len(t), 8))
    good_pixels[:, 0] = t
    good_pixels[:, 1] = f
    good_pixels[:, 2] = dt
    good_pixels[:, 3] = df
    good_pixels[:, 4] = np.real(v)
    good_pixels[:, 5] = np.imag(v)
    good_pixels[:, 6] = np.zeros(len(t))
    # Sort pixels by time
    sort = np.argsort(t)
    good_pixels = good_pixels[sort]
    good_pixels[:, 7] = np.arange(0, len(good_pixels), 1)  # index

    return good_pixels


def get_ghost_pixels(ft_maps, freqnotch_value=0):
    t = np.empty(0)
    f = np.empty(0)
    dt = np.empty(0)
    df = np.empty(0)
    v = np.empty(0, dtype=complex)

    for ftmap in ft_maps:
        data = ftmap.value
        good_x, good_y = np.where(np.abs(data) == freqnotch_value)

        t = np.hstack((t, ftmap.times[good_x].value))
        f = np.hstack((f, ftmap.frequencies[good_y].value))
        v = np.hstack((v, ftmap[good_x, good_y].value))
        dt = np.hstack((dt, np.full(len(good_x), ftmap.dt.value)))
        df = np.hstack((df, np.full(len(good_x), ftmap.df.value)))

    good_pixels = np.zeros((len(t), 8))
    good_pixels[:, 0] = t
    good_pixels[:, 1] = f
    good_pixels[:, 2] = dt
    good_pixels[:, 3] = df
    good_pixels[:, 4] = np.real(v)
    good_pixels[:, 5] = np.imag(v)
    good_pixels[:, 6] = np.zeros(len(t))
    # Sort pixels by time
    sort = np.argsort(t)
    good_pixels = good_pixels[sort]
    good_pixels[:, 7] = np.arange(0, len(good_pixels), 1)  # index

    return good_pixels


def burstegard(ft_maps, thr, x_r, y_r, min_pix, context=True):
    """Run the burstegard clustering algorithm over a set of ft-maps of different resolution.

    The algorithm groups pixels with statistic |y| above 'thr' together via next nearest neighbour
    clustering.

    Parameters
    ----------
    ft_maps : [FTmap]
        Array of ft-maps of different resolutions. All maps should have same f-t boundaries.
    thr : float
        Threshold on |y(t;f)| to consider seeds.
    x_r : float
        Clustering radius on the time axis [s]
    y_r : float
        Clustering radius on the frequency axis [Hz]
    min_pix : int
        Minimum number of seeds in one cluster
    context : bool
        Indicate that ft-maps segments are 50% overlaping

    Return
    ------
    clusters : [Cluster]
        Array of clusters extracted from the maps
    """

    n = 0
    max_pix = 0
    total_time = time.time()
    cluster_time = 0

    clusters = np.empty(0)

    x_metric_1 = np.min(list(f.dt.value for f in ft_maps))  # 0.25
    y_metric = np.min(list(f.df.value for f in ft_maps))  # 0.0625

    seeds = select_pixels_above_threshold(ft_maps, thr)  # PixelMap
    logger.info("Run burstegard over " + str(len(seeds)) + " seeds...")
    if context == True:
        x_metric = x_metric_1 * 2
        seeds[:, 2] *= 2

    # Select pixels above threshold

    for i in tqdm(range(len(seeds))):
        if seeds[i, 6] == 1 or seeds[i, 0] == 0:
            continue
        seed = seeds[i]
        seeds[i, 6] = 1
        candidate_cluster = np.array([seed])
        i_current_seed = 0

        while i_current_seed < len(candidate_cluster):
            current_seed = candidate_cluster[i_current_seed]
            index = int(current_seed[7])
            # new_seeds,tim = cluster_around_seed(current_seed, seeds[index-1000:index+1000], x_metric, y_metric, r)
            new_seeds, tim = cluster_around_seed(current_seed, seeds, x_r, y_r)

            n = n + 1
            cluster_time += tim
            candidate_cluster = np.append(candidate_cluster, new_seeds, axis=0)
            i_current_seed += 1
        # No more seeds to add to that cluster :
        if len(candidate_cluster) >= max_pix:
            max_pix = len(candidate_cluster)
        if len(candidate_cluster) >= min_pix:
            if context == True:
                candidate_cluster[:, 2] /= 2.0
            cluster = BurstegardCluster(candidate_cluster, x_metric_1, y_metric)

            # ResolutionFrac
            frac = len(candidate_cluster[candidate_cluster[:, 2] == 0.25]) / len(
                candidate_cluster
            )
            # if frac < 0.8: #cluster.duration < 512.0: # and cluster.compute_snr() >= 10000:
            clusters = np.append(clusters, cluster)

    total_time = time.time() - total_time
    logger.debug("Number of pixels in largest cluster: " + str(max_pix))
    return clusters


def cluster_around_seed(pixel, pixelmap, x_metric, y_metric):
    t2 = time.time()

    # Get center of pixel
    start = pixel[0]
    stop = pixel[0] + pixel[2]
    fmin = pixel[1]
    fmax = pixel[1] + pixel[3]

    good_t_seeds = np.where(
        (pixelmap[:, 6] == 0)
        & (pixelmap[:, 0] < stop + x_metric)
        & (pixelmap[:, 0] + pixelmap[:, 2] > start - x_metric)
    )

    t_candidates = pixelmap[good_t_seeds]
    good_f_seeds = np.where(
        (t_candidates[:, 1] < fmax + y_metric)
        & (t_candidates[:, 1] + t_candidates[:, 3] > fmin - y_metric)
        & (t_candidates[:, 6] == 0)
    )

    pixs_in_range = t_candidates[good_f_seeds]
    good_seeds = good_t_seeds[0][good_f_seeds[0]]
    pixelmap[good_seeds, 6] = 1

    pixs_in_range = pixelmap[good_seeds]
    t1 = time.time()

    return pixs_in_range, t1 - t2
