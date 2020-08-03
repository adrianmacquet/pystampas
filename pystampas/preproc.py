# -*- coding: utf-8 -*-
"""
Created on Mon Apr  8 10:39:58 2019
@author: amacquet

Contains functions to build ft-maps (FFT, PSD estimation...).
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat

import numpy as np
from scipy.ndimage import median_filter, convolve1d
from gwpy.spectrogram import Spectrogram

from pystampas.timedata import get_tsd
from pystampas.supermap.concatenate import merge_ftmaps

def save_spectrogram(ftmap, filename):
    '''Saves a Spectrogram object in an npz format.'''

    # This function was created because there were bugs when using hdf5 default Spectrogram format.

    data = ftmap[:].value
    times = ftmap.times.value
    freqs = ftmap.frequencies.value

    try:
        np.savez(filename, data=data, times=times, freqs=freqs)
    except OSError as error:
        print(error, file=sys.stderr)
        sys.exit(1)


def preproc_for_one_window(det, start, stop, params, inj_params=None):
    """Builds and saves ft-maps for one window and several resolutions.
    Parameters
    ----------
    det : detector ['H1', 'L1', 'V1']
    start : GPS start time
    stop : GPS end time
    params : preproc parameters
    injection_params : injection parameters (optional)
    Returns
    ----------
    ft_maps : array of Spectrogram objects representing ft-maps for each resolution
    """

    print('Preprocessing for window ' + det + ' [' + str(int(start)) +' '+ str(int(stop)) + ']')

    dt = params['DELTA_T']
    df = params['DELTA_F']
    buffer = params['TIME_BUFFER'] * np.max(dt)
    n_res = len(dt)
    params['DET'] = det

    # Get time series
    tsd = get_tsd(det, start - buffer, stop + buffer, params, inj_params)

    # Build and save ft-maps
    ft_maps = np.zeros(n_res, dtype=Spectrogram)
    with ProcessPoolExecutor() as executor: #Parallel processing
        res = executor.map(build_ftmap, repeat(tsd), repeat(start), repeat(stop), dt, df, repeat(params))

    for i, ftmap in enumerate(res):
        ft_maps[i] = ftmap
        if params['SAVE_PREPROC']:
            folder = params['PREPROC_DIR'] + '/' + det + '/' + 'RES-' + str(dt[i]) + 's-' + str(df[i]) + 'Hz'
            os.makedirs(folder, exist_ok=True)
            fname = folder + '/PREPROC-' + '{:10.0f}'.format(start) + '-' + '{:10.0f}'.format(stop) + '.h5'
            if not os.path.exists(fname):
                #ft_maps[i].write(fname)
                save_spectrogram(ft_maps[i], fname)
    return ft_maps


def build_ftmap(tsd, start, stop, dt, df, p):
    """Builds a ft-map from a time series and parameters.
    Parameters
    ----------
    tsd : gwpy TimeSeries object containing strain data
    start : GPS start time
    stop : GPS end time
    dt : time resolution
    df : frequency resolution
    p : parameters dictionary

    Returns
    -------
    ftmap : gwpy Spectrogram object
    """

    # Compute spectrogram (FFT)
    fftgram = compute_fftgram(tsd, dt, df, p)

    # Estimate PSD
    sigma = compute_psd(fftgram, p)
    sigma[sigma==0] = 1 # To avoid division by zero -- This happens only in the buffer so it does not affect data

    # Whighten the data
    fftgram[:] = fftgram[:] / np.sqrt(2*sigma**2)

    # Crop buffers
    ftmap = fftgram.crop(start=start, end=stop)
    ftmap = ftmap.crop_frequencies(low=p['FMIN'] + p['FREQUENCY_BUFFER'], high=p['FMAX'] - p['FREQUENCY_BUFFER'])
    return ftmap

def compute_fftgram(tsd, dt, df, params):
    """Computes the non-averaged spectrogram of a given time series using gwpy TimeSeries fftgram
    method.
    Time bins have a 50% overlap so the actual time resolution of the spectrogram is dt / 2.
    """
    ftmap = tsd.fftgram(dt, overlap=dt/2)

    return ftmap

def compute_psd(fftgram, p):
    """Calls the PSD estimation method specified in the parameters."""

    method = p['PSD_ESTIMATION_METHOD']
    if method == 'null' :
        return fftgram * 0 + 1
    elif method == 'mmedian' :
        return run_medfilt(fftgram[:], p['MMEDIAN']['WINDOW'], fftgram.df.value)

    elif method == 'mean':
        return run_meanfilt(fftgram[:], p['MEAN']['SEGMENT_SIZE'], fftgram.dt.value)

    elif method == 'mediantime':
        return run_medfilt_time(fftgram[:], p['MMEDIAN']['WINDOW'], fftgram.dt.value)

    elif method == 'mean_allmap':
        psd = np.repeat(np.mean(fftgram.abs().value, axis=0, keepdims=True), len(fftgram), axis=0)
        return psd

def run_medfilt(data, window, df):
    """Evaluates the PSD by median filtering over the frequency axis."""
    print('Computing PSD - Median filtering')
    win_size = int(window / df)
    win_size = window
    ones = np.ones(int(win_size/2))
    footprint = np.hstack((ones, 0, ones))
    footprint = np.vstack((np.zeros(len(footprint)), np.hstack((ones, 0, ones))))
    psd = median_filter(np.abs(data), footprint=footprint, mode='nearest')

    return psd

def run_medfilt_time(data, window, df):
    """Evaluates the PSD by median filtering over the time axis."""
    print('Computing PSD - Median time filtering')
    win_size = int(window / df)
    win_size = window
    ones = np.ones(int(win_size/2))
    footprint = np.vstack((ones, 0, ones))
    footprint = np.hstack((np.zeros(len(footprint)), np.hstack((ones, 0, ones))))
    psd = median_filter(np.abs(data), footprint=footprint, mode='nearest')

    return psd

def run_meanfilt(data, window, dt):
    """Evaluates the PSD by moving average over the time axis."""

    print('Computing PSD - Moving average')
    footprint = np.hstack((np.ones(window), 0, np.ones(window)))
    footprint = footprint / (len(footprint) - 1)
    psd = convolve1d(np.abs(data), footprint, axis=0)

    return psd

def notch_frequency_segment(ftmap, freqs, fill_value=np.nan):
    """Notches a frequency segment of a ft-map.
    Parameters
    ----------
    ftmap : gwpy Spectrogram object
    freqs : frequency segment to notch [fmin, fmax]
    fill_value : optional
    """
    i_start = int(np.floor((freqs[0] - ftmap.f0.value) / ftmap.df.value))
    i_stop = int(np.ceil((freqs[1] - ftmap.f0.value) / ftmap.df.value))
    i_notch = np.arange(i_start, i_stop, 1, dtype=int)

    ftmap[:, i_notch] = fill_value


def build_supermap(ftmaps):
    """Concatenates ftmaps of different resolutions into a single "supermap"."""
    if len(ftmaps) == 1:
        return ftmaps[0]

    res = ftmaps[0].value
    dt = min([ftmap.dt.value for ftmap in ftmaps])
    df = min([ftmap.df.value for ftmap in ftmaps])

    for i in range(1, len(ftmaps)):
        # Call cython function
        res = merge_ftmaps(res, ftmaps[i])

    supermap = Spectrogram(res, t0=ftmaps[0].t0, f0=ftmaps[0].f0, dt=dt, df=df)
    return supermap


# END

def crop_frequencies_multi(ftmaps, fmin, fmax):

    true_fmin = min(int(fmin/ftmap.df.value)* ftmap.df.value for ftmap in ftmaps) + ftmaps[0].f0.value
    true_fmax = max((int(fmin/ftmap.df.value) + 1) * ftmap.df.value for ftmap in ftmaps) + ftmaps[0].f0.value

    crop_ftmaps = np.zeros(len(ftmaps), dtype=Spectrogram)
    for i in range(len(ftmaps)):
        crop_ftmaps[i] = ftmaps[i].crop_frequencies(true_fmin, true_fmax)
    return crop_ftmaps




def concatenate_ftmaps2(ft_maps):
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

    ft_map = FTmap(final_data, t0=start, dt=d_t, f0=fmin, df=d_f)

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








