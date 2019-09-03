#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May 23 13:38:17 2019

@author: amacquet
"""
import numpy as np
from pystampas.cluster import Cluster
import time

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
        v = np.hstack((v,ftmap[good_x,good_y].value))
        dt = np.hstack((dt, np.full(len(good_x), ftmap.dt.value)))
        df = np.hstack((df, np.full(len(good_x), ftmap.df.value)))

    good_pixels = np.zeros((len(t), 7))
    good_pixels[:, 0] = t
    good_pixels[:, 1] = f
    good_pixels[:, 2] = dt
    good_pixels[:, 3] = df
    good_pixels[:, 4] = np.real(v)
    good_pixels[:, 5] = np.imag(v)
    good_pixels[:, 6] = np.zeros(len(t))



    return good_pixels


def random_cluster(ft_maps, thr,  r,  min_pix, context=True):

    seeds = select_pixels_above_threshold(ft_maps, 0.0) # PixelMap
    npix = min_pix + np.random.randint(0,100)

    start = ft_maps[0].t0 + 10.0 + np.random.randint(0,100)
    stop = start + 20 + np.random.randint(0,100)

    fmin = ft_maps[0].f0 + 50.0 + np.random.randint(0,1000)
    fmax = fmin + 5 + np.random.randint(0,20)


    good_index = np.where((seeds[:,0] > start)&(seeds[:,0] < stop)&(seeds[:,1] > fmin)&(seeds[:,1] < fmax))
    good_seeds = seeds[good_index]

    good_seeds = np.random.choice(good_seeds, size=npix)

    clusters = np.empty(0)
    if context == True:
        good_seeds[:,2] /= 2.0
    cluster = Cluster(seeds, 0.25, 0.0625)
    clusters = np.append(clusters, cluster)
    return clusters

def burstegard(ft_maps, thr,  r,  min_pix, context=True):

    max_pix = 0
    total_time = time.clock()
    cluster_time = 0

    clusters = np.empty(0)

    x_metric_1 = np.min(list(f.dt.value for f in ft_maps))
    y_metric = np.min(list(f.df.value for f in ft_maps))

    seeds = select_pixels_above_threshold(ft_maps, thr) # PixelMap

    if context == True:
        x_metric = x_metric_1 * 2
        seeds[:,2]*=2
    print(x_metric, y_metric)
    # Select pixels above threshold
    print(len(seeds))

    for i in range(len(seeds)):
        if i % 10000 == 0:
            print(i, len(seeds))

        if seeds[i,6] == 1:
            continue
        seed = seeds[i]
        seeds[i,6] = 1
        candidate_cluster = np.array([seed])
        i_current_seed = 0


        while i_current_seed < len(candidate_cluster):
            current_seed  = candidate_cluster[i_current_seed]
            new_seeds,tim = cluster_around_seed(current_seed, seeds, x_metric, y_metric, r)

            cluster_time += tim
            candidate_cluster = np.append(candidate_cluster, new_seeds, axis=0)
            i_current_seed += 1
        # No more seeds to add to that cluster :
        if len(candidate_cluster)>= max_pix:
                max_pix = len(candidate_cluster)
        if len(candidate_cluster) >= min_pix:
            if context == True:
                candidate_cluster[:,2] /= 2.0
            cluster = Cluster(candidate_cluster, x_metric_1, y_metric)
            clusters = np.append(clusters, cluster)
    total_time = time.clock() - total_time
    print(total_time, cluster_time, )
    print('cluster_time : ')
    print(cluster_time)
    print(max_pix)
    return clusters



def test(c1):
    i = np.random.randint(0,84)
    candidate_cluster = np.array([c1[i]])
    i_current_seed = 0
    c1[:,2]*=2
    c1[0,6]=1
    while i_current_seed < len(candidate_cluster):
        current_seed  = candidate_cluster[i_current_seed]
        new_seeds,_ = cluster_around_seed(current_seed, c1, 0.5, 1/16, 2)

        candidate_cluster = np.append(candidate_cluster, new_seeds, axis=0)
        i_current_seed += 1
    c1[:,6]=0
    return len(candidate_cluster), i



def cluster_around_seed(pixel, pixelmap,  x_metric,  y_metric,  radius):

    t2 = time.clock()

    # Get center of pixel
    start =pixel[0]
    stop = pixel[0] + pixel[2]
    fmin = pixel[1]
    fmax = pixel[1] + pixel[3]

    good_t_seeds = np.where((pixelmap[:,0] < stop + radius * x_metric) & (pixelmap[:,0] + pixelmap[:,2] > start - radius * x_metric) & (pixelmap[:,6] ==0))
    print('gts')
    print(np.shape(good_t_seeds))

    t_candidates = pixelmap[good_t_seeds]
    good_f_seeds = np.where((t_candidates[:,1] < fmax + radius * y_metric) & (t_candidates[:,1] + t_candidates[:,3] > fmin - radius * y_metric) & (t_candidates[:,6] ==0))

    print('tc')
    print(np.shape(t_candidates))


    pixs_in_range = t_candidates[good_f_seeds]
    good_seeds = good_t_seeds[0][good_f_seeds[0]]
    pixelmap[good_seeds, 6] = 1

    print('gc')
    print(np.shape(good_seeds))


    pixs_in_range = pixelmap[good_seeds]
    t1 = time.clock()

    return pixs_in_range, t1-t2






