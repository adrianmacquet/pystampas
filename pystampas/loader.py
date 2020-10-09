#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 10 10:34:24 2019

@author: amacquet
Contains functions to search and load preproc files and stage1 clusters.
"""

import sys
import glob
import re
import os
import h5py

import numpy as np
from gwpy.spectrogram import Spectrogram

from pystampas.preproc import notch_frequency_segment, preproc_for_one_window
from pystampas.params import read_params

def load_spectrogram(filename):
    """Load a spectrogram and generate the corresponding Spectrogram object.

    Parameters
    ----------
    filename : str
        Path to the file.

    Returns
    -------
    ftmap : gwpy.spectrogram.Spectrogram
        Ft-map.

    Notes
    -----
    For now ft-maps are saved in numpy npz format.
    """

    try:
        obj = np.load(filename)
    except OSError as error:
        print(error + '\n' + filename, file=sys.stderr)
        sys.exit(1)
    ftmap = Spectrogram(obj['data'], times=obj['times'], frequencies=obj['freqs'])

    return ftmap

def load_preproc(det, start, stop, params, idx):
    """Load preproc files.

    Parameters
    ----------
    det : str
        Name of the detector.
    start : float
        Start GPS time.
    stop : float
        End GPS time.
    params : dict
        Parameters dictionnary.

    Returns
    -------
    ft_maps : list of gwpy.spectrogram.Spectrogram
        List of Spectrogram objects containing ft-maps of several resolutions.
    """

    print('Loading preproc for ' + det + ' [' + str(start) + ' ' + str(stop) +']')

    # Adjust start and stop to ensure pixel correspondance
    dt_max = int(np.max(params['DELTA_T']))/2
    #if start % dt_max > 0:
        #start = start - start % dt_max
        #print('Start time modified to ensure pixel correspondance. New start time : ' + str(start))

    #if stop % dt_max > 0:
        #stop = stop  - stop % dt_max + dt_max
        #print('End time modified to ensure pixel correspondance. New end time : ' + str(stop))

    n_res = len(params['DELTA_T'])
    ft_maps = np.zeros(n_res, dtype=Spectrogram)

    # Load ft-map for each resolution
    if params['PREPROC_DIR'] == 'onthefly':
        preproc_params = read_params('preproc')
        ft_maps = preproc_for_one_window(det, start, stop, preproc_params)
    else:
        for i in range(n_res):
            ftmap = load_ftmap(params['PREPROC_DIR'], det, start, stop, params['DELTA_T'][i], params['DELTA_F'][i], idx)
            ft_maps[i] = ftmap

    # Notch freauencies if requested
    if params['DO_FREQUENCY_NOTCH'] == True:
        freq_file = params['FREQ_NOTCH_FILES'][det]
        try:
            freqs = np.loadtxt(freq_file)
            print('Doing frequency notch')
        except OSError:
            print('Warning : no frequency notch file found.')
            freqs = []
        for f_seg in freqs:
            for ft_map in ft_maps:
                notch_frequency_segment(ft_map, f_seg)

    return ft_maps



def load_ftmap(preproc_dir, det, start, stop , delta_t, delta_f, idx):
    """
    Loads a gwpy Spectrogram object (single-resolution ft-map)
    """

    good_files = np.empty(0)
    folder = preproc_dir + '/' + det + '/' + 'RES-' + str(delta_t) + 's-' + str(delta_f) + 'Hz'

        #good_wins = wins[np.where((wins[:,1] >= new_start) & (wins[:,0] <= new_stop))]
    files= sorted(glob.glob(folder + '/PREPROC*'))
    print(files)
    for f in files:
        t_1, t_2 = re.findall('[0-9]{10}', f)
        print(t_1,t_2)
        if float(t_1) < stop and float(t_2) > start:
            good_files = np.append(good_files,f)

    # Remove double  files
    good_files = np.unique(good_files)

    if len(good_files) == 0:
        print('Error : could not find files')

    ft_map = load_spectrogram(good_files[0])


    print('Loading ft-map from file ' + good_files[0])
    for f in good_files[1:]:
        print('Loading ft-map from file ' + f + '...')
        ftmap = load_spectrogram(f)



        ft_map = ft_map.append(ftmap, inplace=False)

    ft_map = ft_map.crop(start=start, end=stop)

    return ft_map


def load_preproc_go(det, start, stop, params):

    det = 'L1'
    # Select a random file
    dirs = glob.glob('/home/adrian.macquet/o2-allsky/C02/STAMPAS2/workspace/preproc_2017/preproc_noHP/' + det[0] + '*')
    random_dir = np.random.choice(dirs, 1)[0]
    files = glob.glob(random_dir + '/*')
    random_file = np.random.choice(files, 1)[0]

    ft_maps = np.zeros(6, dtype=Spectrogram)
    if not os.path.exists(random_file):
        print('File not found')
        print(dirs,files)
    with h5py.File(random_file) as f:
        for i in range(6):
            stri = 'ftmap-' + str(i)
            data = f[stri][:]
            data = data[:,:,0] + data[:,:,1]*1j
            data = np.transpose(data)

            ft_maps[i] = Spectrogram(data, t0=start, dt = params['DELTA_T'][i]/2, f0=30, df=params['DELTA_F'][i])
            ft_maps[i] = ft_maps[i].crop_frequencies(low=params['FMIN'], high=params['FMAX'])

    return ft_maps

def load_preproc_random(det, start, stop, params):
    det = 'L1'
    ft_maps = np.zeros(6, dtype=Spectrogram)

    # Select a random file
    for i in range(6):
        delta_t = params['DELTA_T'][i]
        delta_f = params['DELTA_F'][i]

        dirs = glob.glob('/home/adrian.macquet/o3-allsky/phase_preproc_MC/' + det + '/RES-' + str(delta_t) + 's-' + str(delta_f) + 'Hz/*')
        print(det + '/RES-' +str(delta_t) + 's-' + str(delta_f) + 'Hz/' )
        random_dir = np.random.choice(dirs, 1)[0]
        files = glob.glob(random_dir + '/*')
        random_file = np.random.choice(files, 1)[0]

        ft_maps[i] = Spectrogram.read(random_file, path='ABSOLUTE')
        ft_maps[i].t0 = start
    return ft_maps

def load_fft_go(det, start, stop, params):
    det = 'L1'
    # Select a random file
    dirs = glob.glob('/home/adrian.macquet/o2-allsky/C02/STAMPAS2/workspace/preproc_2017/preproc_null/' + det[0] + '*')
    random_dir = np.random.choice(dirs, 1)[0]
    files = glob.glob(random_dir + '/*')
    random_file = np.random.choice(files, 1)[0]

    ft_maps = np.zeros(6, dtype=Spectrogram)

    with h5py.File(random_file) as f:
        for i in range(6):
            stri = 'ftmap-' + str(i)
            data = f[stri][:]
            data = data[:,:,0] + data[:,:,1]*1j
            data = np.transpose(data)

            ft_maps[i] = Spectrogram(data, t0=start, dt = params['DELTA_T'][i]/2, f0=30, df=params['DELTA_F'][i])
            ft_maps[i] = ft_maps[i].crop_frequencies(low=params['FMIN'], high=params['FMAX'])

                # Estimate PSD
            sigma = psd.psd_estimation(ft_maps[i], params)
            ft_maps[i][:] = ft_maps[i][:]/np.sqrt(2*sigma**2)

    return ft_maps





