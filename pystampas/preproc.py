# -*- coding: utf-8 -*-
"""
Created on Mon Apr  8 10:39:58 2019

@author: amacquet
"""


import os
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat

import numpy as np
import h5py
from scipy.ndimage import median_filter, convolve1d
from gwpy.spectrogram import Spectrogram

from pystampas.timedata import get_tsd


class FTmap(Spectrogram):

    def __init__(self, data, unit=None, t0=None, dt=None, f0=None, df=None,
                times=None, frequencies=None,
                name=None, channel=None, **kwargs):
        super().__new__(Spectrogram, data, unit=None, t0=None, dt=None, f0=None, df=None,
                times=None, frequencies=None,
                name=None, channel=None, **kwargs)

    def save(self, filename):
        with h5py.File(filename, mode='w', swmr=True) as f:
            dset = f.create_dataset('ftmap', data=self.value)
            dset.attrs['t0'] = self.t0.value
            dset.attrs['dt'] = self.dt.value
            dset.attrs['f0'] = self.f0.value
            dset.attrs['df'] = self.df.value
    @classmethod
    def load(cls, filename):
        with h5py.File(filename, mode='r', swmr=True) as f:
            metadata = f['ftmap'].attrs
            result = FTmap(f['ftmap'][:], t0=metadata['t0'], dt=metadata['dt'], f0=metadata['f0'], df=metadata['df'])
        return result

# Main function
def preproc_for_one_window(det, start, stop, params, inj_params=None):
    """Builds and saves ft-maps for one window and several resolutions.
    Parameters
    ----------
    det : detector ['H1', 'L1', 'V1']
    start : start time
    stop : end time
    params : preproc parameters
    injection_params : injection parameters (optionnal)
    Returns
    ----------
    ft_maps : array of FTmap representing ft-maps for each resolution
    """

    print('Preprocessing for window ' + det + ' [' + str(int(start)) +' '+ str(int(stop)) + ']')

    dt = params['DELTA_T']
    df = params['DELTA_F']
    buffer = params['TIME_BUFFER'] * np.max(dt)
    n_res = len(dt)
    params['DET'] = det

    # Get time-domain data
    tsd = get_tsd(det, start - buffer, stop + buffer, params, inj_params)

    # Build and save ft-maps
    ft_maps = np.zeros(n_res, dtype=FTmap)
    with ProcessPoolExecutor() as executor:
        res = executor.map(build_ftmap, repeat(tsd), repeat(start), repeat(stop), dt, df, repeat(params))

    for i, ftmap in enumerate(res):
        ft_maps[i] = ftmap
        if params['SAVE_PREPROC']:
            folder = params['PREPROC_DIR'] + '/' + det + '/' + 'RES-' + str(dt[i]) + 's-' + str(df[i]) + 'Hz'
            os.makedirs(folder, exist_ok=True)
            fname = folder + '/PREPROC-' + '{:10.0f}'.format(start) + '-' + '{:10.0f}'.format(stop) + '.h5'
            if not os.path.exists(fname):
                ft_maps[i].save(fname, path='ABSOLUTE')

    return ft_maps


def build_ftmap(tsd, start, stop, dt, df, p):
    """Builds a ft-map from a time series.
    Parameters
    ----------
    tsd : 'gwpy.timeseries.TimeSeries'
        time serie
    start, stop : 'float'
        ft-map start and end time
    dt, df : 'float'
        ft-map time and frequency resolutions
    p : 'dict'
        parameters dictionary
    Returns
    -------
    fftgram : 'FTmap'
        ft-map
    """

    # Compute spectrogram (FFT)
    fftgram = compute_fftgram(tsd, dt, df, p)

    # Estimate PSD
    sigma = compute_psd(fftgram, p)
    sigma[sigma==0] = 1 # To avoid division by zero -- This happens only in the buffer so it does not affect data

    # Whighten the data
    fftgram[:] = fftgram[:] / np.sqrt(2*sigma**2)

    # Crop buffers
    fftgram = fftgram.crop(start=start, end=stop)
    fftgram = fftgram.crop_frequencies(low=p['FMIN'] + p['FREQUENCY_BUFFER'], high=p['FMAX'] - p['FREQUENCY_BUFFER'])

    return fftgram

def compute_fftgram(tsd, dt, df, params):

    ft_map = FTmap(tsd.fftgram(dt, overlap=dt/2))
    ft_map[:] = np.abs(np.real(ft_map)) + np.abs(np.imag(ft_map)) * 1j

    return ft_map

def compute_psd(fftgram, p):
    """Calls the PSD estimation method specified in the parameters.

    Parameters
    ----------
    fftgram : 'Spectrogram'
        A spectrogram object containing the primary FFT.
    p : 'dict'
        A parameters object.
    """

    method = p['PSD_ESTIMATION_METHOD']
    if method == 'null' :
        return 1.0
    elif method == 'mmedian' :
        return run_medfilt(fftgram[:], p['MMEDIAN']['WINDOW'], fftgram.df.value)

    elif method == 'mean':
        return run_meanfilt(fftgram[:], p['MEAN']['SEGMENT_SIZE'], fftgram.dt.value)


def run_medfilt(data, window, df):
    """Evaluates the PSD by median filtering over frequency axis.
    """
    print('Computing PSD')
    win_size = int(window / df)
    ones = np.ones(int(win_size/2))
    footprint = np.hstack((ones, 0, ones))
    footprint = np.vstack((np.zeros(len(footprint)), np.hstack((ones, 0, ones))))
    psd = median_filter(np.abs(data), footprint=footprint, mode='nearest')

    return psd

def run_meanfilt(data, window, dt):

    footprint = np.hstack((np.ones(window), 0, np.ones(window)))
    footprint = footprint / (len(footprint) - 1)
    psd = convolve1d(np.abs(data), footprint, axis=0)

    return psd

# Multi-resolution related functions

def crop_frequencies_multi(ftmaps, fmin, fmax):

    true_fmin = min(int(fmin/ftmap.df.value)* ftmap.df.value for ftmap in ftmaps) + ftmaps[0].f0.value
    true_fmax = max((int(fmin/ftmap.df.value) + 1) * ftmap.df.value for ftmap in ftmaps) + ftmaps[0].f0.value

    crop_ftmaps = np.zeros(len(ftmaps), dtype=Spectrogram)
    for i in range(len(ftmaps)):
        crop_ftmaps[i] = ftmaps[i].crop_frequencies(true_fmin, true_fmax)
    return crop_ftmaps

def concatenate_ftmaps(ft_maps):
    """Concatenates ft-maps of different resolution into a single ft-map.
    For each time and frequency bin the value is the one of the pixel with highest SNR.
    Parameters
    ----------
    ft_maps : '[gwpy.spectrogram.Spectrogram]'
        array of Spectrogram that will be concatenated

    Returns
    ----------
    ft_map : 'gwpy.spectrogram.Spectrogram'
        Concatenated ft-map
    """

    start = np.min(list(ft_map.t0.value for ft_map in ft_maps))
    fmin = np.min(list(ft_map.f0.value for ft_map in ft_maps))

    d_t = np.min(list(ft_map.dt.value for ft_map in ft_maps))
    d_f = np.min(list(ft_map.df.value for ft_map in ft_maps))

    n_res = len(ft_maps)
    n_t = np.max(list(np.shape(ft_map)[0] for ft_map in ft_maps))
    n_f = np.max(list(np.shape(ft_map)[1] for ft_map in ft_maps))

    data_cube = np.zeros((n_res, n_t, n_f), dtype=complex)
    for i in range(n_res):
        data_cube[i] = increase_ft_map_resolution(ft_maps[i], d_t, d_f)


    final_data = np.max(data_cube, axis=0)

    ft_map = Spectrogram(final_data, t0=start, dt=d_t, f0=fmin, df=d_f)

    return ft_map

def increase_ft_map_resolution(ft_map, new_dt, new_df):

    t_mult = ft_map.dt.value / new_dt
    f_mult = ft_map.df.value / new_df

    if not (t_mult.is_integer() and f_mult.is_integer()):
        print('Impossible to concatenate ft-maps')
        return -1

    data = ft_map[:].value
    new_data = np.repeat(data, repeats=int(t_mult), axis = 0)
    new_data = np.repeat(new_data, repeats=int(f_mult), axis = 1)

    return new_data



def notch_frequency_segment(specgram, freqs, fill_value=0.0+0j):

    i_start = int(np.floor((freqs[0] - specgram.f0.value) / specgram.df.value))
    i_stop = int(np.ceil((freqs[1] - specgram.f0.value) / specgram.df.value))
    i_notch = np.arange(i_start, i_stop, 1, dtype=int)

    specgram[:, i_notch] = fill_value

def catmap(ftmaps):


    start = ftmaps[0].xspan[0]
    stop = ftmaps[0].xspan[1]
    fmin = ftmaps[0].yspan[0]
    fmax = ftmaps[0].yspan[1]
    dt = min(list(f.dt.value for f in ftmaps))
    df = min(list(f.df.value for f in ftmaps))

    nt = int((stop - start) / dt)
    nf = int((fmax - fmin) / df)

    final_data = np.zeros((nt, nf), dtype=complex)

    for i in range(len(ftmaps)):
        print(i)
        data = ftmaps[i].value
        for i_t, t in enumerate(ftmaps[i].times.value):
            i_t0 = int ((t - start) / dt)
            i_t1 = i_t0 + int(ftmaps[i].dt.value / dt)

            for i_f, f in enumerate(ftmaps[i].frequencies.value):
                i_f0 = int ((f - fmin) / df)
                i_f1 = i_f0 + int(ftmaps[i].df.value / df)

                for j in range(i_t0, i_t1):
                    for k in range(i_f0, i_f1):
                        if np.abs(final_data[j,k]) < np.abs(data[i_t, i_f]):
                            final_data[j,k] = data[i_t, i_f]

    ftmap = Spectrogram(final_data, t0=start, dt=dt, fmin=fmin, df=df)

    return ftmap

#SAVE
#def preproc_for_one_window(det, start, stop, params, inj_params=None):
#    """Builds and saves ft-maps for one window and several resolutions.
#    Parameters
#    ----------
#    det : detector ['H1', 'L1', 'V1']
#    start : start time
#    stop : end time
#    params : preproc parameters
#    injection_params : injection parameters (optionnal)
#    Returns
#    ----------
#    ft_maps : array of gwpy Spectrogram representing ft-maps for each resolution
#    """
#
#    print('Preprocessing for window ' + det + ' [' + str(int(start)) +' '+ str(int(stop)) + ']')
#
#    dt = params['DELTA_T']
#    df = params['DELTA_F']
#    buffer = params['TIME_BUFFER'] * np.max(dt)
#    n_res = len(dt)
#    params['DET'] = det
#
#    # Get time-domain data
#    tsd = get_tsd(det, start - buffer, stop + buffer, params, inj_params)
#
#    # Build and save ft-maps
#    ft_maps = np.zeros(n_res, dtype=Spectrogram)
#
#    for i in range(n_res):
#        print('Building ft-map with resolution ' + str(dt[i]) + 's / ' + str(df[i]) + ' Hz...')
#        ft_maps[i] = build_ftmap(tsd, start, stop, dt[i], df[i], params)
#
#        if params['SAVE_PREPROC']:
#            folder = params['PREPROC_DIR'] + '/' + det + '/' + 'RES-' + str(dt[i]) + 's-' + str(df[i]) + 'Hz'
#            os.makedirs(folder, exist_ok=True)
#            fname = folder + '/PREPROC-' + '{:10.0f}'.format(start) + '-' + '{:10.0f}'.format(stop) + '.h5'
#            if not os.path.exists(fname):
#                ft_maps[i].write(fname, path='ABSOLUTE')
#
#    return ft_maps




