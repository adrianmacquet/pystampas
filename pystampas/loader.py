#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 10 10:34:24 2019

@author: amacquet
"""

import numpy as np
import glob
import re

from gwpy.spectrogram import Spectrogram

def load_preproc(det, start, stop, params):
    """Loads preproc files.

    Returns
    ----------
    ft_maps : array of Spectrogram
    """

    print('Loading preproc for ' + det + ' [' + str(start) + ' ' + str(stop) +']')

    # Adjust start and stop to ensure pixel correspondance
    dt_max = int(np.max(params['DELTA_T']))/2
    if start % dt_max > 0:
        start = start - start % dt_max
        print('Start time modified to ensure pixel correspondance. New start time : ' + str(start))

    if stop % dt_max > 0:
        stop = stop  - stop % dt_max + dt_max
        print('End time modified to ensure pixel correspondance. New end time : ' + str(stop))

    n_res = len(params['DELTA_T'])
    ft_maps = np.zeros(n_res, dtype=Spectrogram)

    # Load ft-map for each resolution
    for i in range(n_res):
        ft_maps[i] = load_ftmap(params['PREPROC_DIR'], det, start, stop, params['DELTA_T'][i], params['DELTA_F'][i], params['FMIN'], params['FMAX'])

    return ft_maps


def load_ftmap(preproc_dir, det, start, stop , delta_t, delta_f, fmin, fmax):
    """
    Loads a gwpy Spectrogram object (single-resolution ft-map)
    """
    # Get good directories
    start_dir = start // 10000
    stop_dir = stop // 10000
    dir_times = np.arange(start_dir, stop_dir + 1, 1)
    dirs = []

    good_files = []

    # Get all preproc files that overlap [start stop]
    for t in dir_times:
        path = preproc_dir + '/' + det + '/' + 'RES-' + str(delta_t) + 's-' + str(delta_f) + 'Hz/TIME-' + '{:.0f}'.format(start//10000)
        dirs.append(path)

        for folder in dirs:
            #good_wins = wins[np.where((wins[:,1] >= new_start) & (wins[:,0] <= new_stop))]
            files= sorted(glob.glob(folder + '/PREPROC*'))
            for f in files:
                t_1, t_2 = re.findall('[0-9]{10}', f)
                if float(t_1) < stop and float(t_2) > start:
                    good_files.append(f)

    # Open files
    good_files = np.unique(good_files)
    ft_map = Spectrogram.read(good_files[0], path='ABSOLUTE')
    for f in good_files[1:]:
        ftmap = Spectrogram.read(f, path='ABSOLUTE')

        ft_map = ft_map.append(ftmap)

    ft_map = ft_map.crop(start=start, end=stop)
    ft_map = ft_map.crop_frequency(low=fmin, high=fmax)

    return ft_map


def load_preproc2(det, start, stop, params):
    """Loads preproc files.

    Returns
    ----------
    ft_maps : array of Spectrogram
    """

    print('Loading preproc for ' + det + ' [' + str(start) + ' ' + str(stop) +']')

    # Adjust start and stop to ensure pixel correspondance
    dt_max = int(np.max(params['DELTA_T']))/2
    if start % dt_max > 0:
        start = start - start % dt_max
        print('Start time modified to ensure pixel correspondance. New start time : ' + str(start))

    if stop % dt_max > 0:
        stop = stop  - stop % dt_max + dt_max
        print('End time modified to ensure pixel correspondance. New end time : ' + str(stop))

    n_res = len(params['DELTA_T'])
    ft_maps = np.zeros(n_res, dtype=Spectrogram)

    # Load ft-map for each resolution
    for i in range(n_res):
        ft_maps[i] = load_ftmap(params['PREPROC_DIR'], det, start, stop, params['DELTA_T'][i], params['DELTA_F'][i])

    return ft_maps




