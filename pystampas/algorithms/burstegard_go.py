#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Aug  1 10:43:06 2019

@author: amacquet
"""
import time
import numpy as np
from pystampas.cluster import Cluster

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

    good_pixels = np.zeros((len(t), 6))
    good_pixels[:, 0] = t
    good_pixels[:, 1] = f
    good_pixels[:, 2] = dt * 2
    good_pixels[:, 3] = df
    good_pixels[:, 4] = np.real(v)
    good_pixels[:, 5] = np.imag(v)

    return good_pixels

def burstegard(ftmaps, thr, r, min_pix):

    t_0 = time.clock()

    clusters = np.empty(0)
    # Step 1 : select pixels that are above threshold
    seeds = select_pixels_above_threshold(ftmaps, thr)
    print('Running burstegard on ' + str(len(seeds)) + ' seeds.')
    # Sort seeds by time
    args = np.argsort(seeds[:,0])
    for i in range(6):
        seeds[:,i] = seeds[:,i][args]

    npix=0
    dt = np.min(seeds[:,2])
    df = np.min(seeds[:,3])
    print(dt,df)
    # seeds : array of unclustered seeds
    while len(seeds) > 0:
        if len(seeds) % 1000 == 0:
            print(len(seeds))

        # Initialize a new candidate cluster seedlist
        seedlist = np.array([seeds[0]])
        seeds = seeds[1:]
        # Set cluster limits
        start = seedlist[0,0]
        stop = seedlist[0,0] + seedlist[0,2]
        fmin = seedlist[0,1]
        fmax = seedlist[0,1] + seedlist[0,3]

        i_seedlist = 0
        n_seedlist = len(seedlist)

        # Loop over each seed belonging to the candidate cluster
        while i_seedlist < n_seedlist:
            i_seed = 0
            n_max = len(seeds)

            # Loop over unclustered seeds, trying to cluster
            while i_seed < n_max:

                # seed before cluster start
                if (start - seeds[i_seed,0] - seeds[i_seed,2]) / dt > r:
                    i_seed = i_seed + 1
                    continue

                #seed after cluster stop
                if (seeds[i_seed, 0] - stop) / dt > r:
                    break

                # Case 1 : no time overlap between candidate seed and cluster seed
                if seeds[i_seed,0] + seeds[i_seed,2] < seedlist[i_seedlist,0] or \
                seeds[i_seed,0] > seedlist[i_seedlist,0] + seedlist[i_seedlist,2]:

                        ti = max(seedlist[i_seedlist,0], seeds[i_seed,0])
                        te = min(seedlist[i_seedlist,0] + seedlist[i_seedlist,2], seeds[i_seed,0] + seeds[i_seed,2])

                        # seeds are too far away in time : test next seed
                        if np.abs(te - ti) / dt > r:
                            i_seed = i_seed + 1
                            continue

                        # Now we test if there is frequency overlap
                        if seeds[i_seed,1] + seeds[i_seed,3] < seedlist[i_seedlist,1] or \
                        seeds[i_seed,1] > seedlist[i_seedlist,1] + seedlist[i_seedlist,3]:

                            fi = max(seedlist[i_seedlist,1], seeds[i_seed,1])
                            fe = min(seedlist[i_seedlist,1] + seedlist[i_seedlist,3], seeds[i_seed,1] + seeds[i_seed,3])

                            # seeds are too far away in frequency
                            if np.abs(fe - fi) / df > r:
                                i_seed = i_seed + 1
                                continue

                            # seeds do not overlap in t and f but are within clustering radius
                            # Add that seed to the cluster
                            R = seeds[i_seed]
                            R2 = np.array([R])
                            seedlist = np.append(seedlist, R2, axis=0)
                            n_seedlist = n_seedlist + 1

                            # Remove seed from seed list
                            if i_seed == 0:
                                seeds = seeds[1:]
                            elif i_seed == len(seeds) - 1:
                                seeds = seeds[:-1]
                            else:
                                seeds = np.append(seeds[:i_seed], seeds[i_seed + 1 :], axis=0)

                            # Update cluster boundaries
                            start = min(start, R[0])
                            stop = max(stop, R[0] + R[2])
                            fmin = min(fmin, R[1])
                            fmax = max(fmax, R[1] + R[3])

                            n_max = n_max - 1

                            # go to next seed
                            continue
                        # seeds overlap in f
                        R = seeds[i_seed]
                        R2 = np.array([R])
                        seedlist = np.append(seedlist, R2, axis=0)
                        n_seedlist = n_seedlist + 1

                        # Remove seed from seed list
                        if i_seed == 0:
                            seeds = seeds[1:]
                        elif i_seed == len(seeds) - 1:
                            seeds = seeds[:-1]
                        else:
                            seeds = np.append(seeds[:i_seed], seeds[i_seed + 1 :], axis=0)

                        # Update cluster boundaries
                        start = min(start, R[0])
                        stop = max(stop, R[0] + R[2])
                        fmin = min(fmin, R[1])
                        fmax = max(fmax, R[1] + R[3])

                        n_max = n_max - 1

                # Case 2 : overlap in time
                # Test if no frequency overlap
                elif seeds[i_seed,1] + seeds[i_seed,3] < seedlist[i_seedlist,1] or \
                seeds[i_seed,1] > seedlist[i_seedlist,1] + seedlist[i_seedlist,3]:

                    fi = max(seedlist[i_seedlist,1], seeds[i_seed,1])
                    fe = min(seedlist[i_seedlist,1] + seedlist[i_seedlist,3], seeds[i_seed,1] + seeds[i_seed,3])

                    # seeds are too far away in frequency
                    if np.abs(fe - fi) / df > r:
                        i_seed = i_seed + 1
                        continue

                    # Add that seed to the cluster
                    R = seeds[i_seed]
                    R2 = np.array([R])
                    seedlist = np.append(seedlist, R2, axis=0)
                    n_seedlist = n_seedlist + 1

                    # Remove seed from seed list
                    if i_seed == 0:
                        seeds = seeds[1:]
                    elif i_seed == len(seeds) - 1:
                        seeds = seeds[:-1]
                    else:
                        seeds = np.append(seeds[:i_seed], seeds[i_seed + 1 :], axis=0)

                    # Update cluster boundaries
                    start = min(start, R[0])
                    stop = max(stop, R[0] + R[2])
                    fmin = min(fmin, R[1])
                    fmax = max(fmax, R[1] + R[3])

                    n_max = n_max - 1

                # Overlap in both t and f
                else:
                    # Add that seed to the cluster
                    R = seeds[i_seed]
                    R2 = np.array([R])
                    seedlist = np.append(seedlist, R2, axis=0)
                    n_seedlist = n_seedlist + 1

                    # Remove seed from seed list
                    if i_seed == 0:
                        seeds = seeds[1:]
                    elif i_seed == len(seeds) - 1:
                        seeds = seeds[:-1]
                    else:
                        seeds = np.append(seeds[:i_seed], seeds[i_seed + 1 :], axis=0)

                    # Update cluster boundaries
                    start = min(start, R[0])
                    stop = max(stop, R[0] + R[2])
                    fmin = min(fmin, R[1])
                    fmax = max(fmax, R[1] + R[3])

                    n_max = n_max - 1

            i_seedlist = i_seedlist + 1
        npix = max(npix,len(seedlist))
        if len(seedlist) >= min_pix:
            # cluster
            seedlist[:,2] /=2
            cluster = Cluster(seedlist, dt / 2, df)
            clusters = np.append(clusters, cluster)

    t_1 = time.clock()
    print('Burstegard done : ' + str(len(clusters)) + ' cluster(s) found.')
    print('Burstegard running time : ' + str(t_1 - t_0) + ' s.')

    return clusters







