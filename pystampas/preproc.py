# -*- coding: utf-8 -*-
"""
Functions related to preprocessing and time-frequency maps :
    - ft-map generation
    - PSD estimation methods
    - handling of multi-resolution
    - Frequency notch
    
Time-frequency maps are stored in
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

def preproc_for_one_window(ifo, start, stop, params, inj=None):
    """Build and save ft-maps for one window and multiple resolutions.

    Parameters
    ----------
    ifo : str
        Name of the detector.
    start : float
        GPS start time of the window.
    stop : float
        GPS end time of the window.
    params : dict
        Dictionnary containing preprocessing parameters.
    injs : pystampas.injections.Injection, optional
        Injection object.

    Returns
    -------
    ft_maps : [gwpy.spectrogram.Spectrogram]
        Array of gwpy Spectrogram objects representing ft-maps for each resolution.

    """

    print('Preprocessing for window ' + ifo + ' [' + str(int(start)) +' '+ str(int(stop)) + ']...\n')

    dt = params['DELTA_T']
    df = params['DELTA_F']
    buffer = params['TIME_BUFFER'] * np.max(dt)
    n_res = len(dt)
    params['ifo'] = ifo

    # Get time series
    tsd = get_tsd(ifo, start - buffer, stop + buffer, params, inj)
    # Build and save ft-maps
    ft_maps = np.zeros(n_res, dtype=Spectrogram)
    with ProcessPoolExecutor() as executor: #Parallel processing
        res = executor.map(build_ftmap, repeat(tsd), repeat(start), repeat(stop), dt, df, repeat(params))
    
    
    if params['SAVE_PREPROC'] == True:
        for i, ftmap in enumerate(res):
            ft_maps[i] = ftmap
            save_dir = params['PREPROC_DIR'] + '/' + ifo + '/' + 'RES-' + str(dt[i]) + 's-' + \
            str(df[i]) + 'Hz'
            os.makedirs(save_dir, exist_ok=True)
            filename = save_dir + '/PREPROC-' + '{:10.0f}'.format(start) + '-' + \
            '{:10.0f}'.format(stop) + '.h5'
            if not os.path.exists(filename):
                try:
                    ft_maps[i].write(filename, path='ABSOLUTE')
                except Exception as e:
                    print('Error occured when trying to save Spectrogram object onh the disk :')
                    print(e)
                    print('Spectrogram will be saved with npz format.')
                    save_spectrogram(ft_maps[i], filename)
    else:
        for i, ftmap in enumerate(res):
            ft_maps[i] = ftmap
            
    # Search for instrumental lines
    # Save the mean value of each frequency bin for each resolution for further outlier detection.
    if params.get('FIND_LINES', False) == True:
        print('Analyze ft-map for instrumental lines...')
         
        for i, ftmap in enumerate(ft_maps):
            freqs = ftmap.frequencies.value
            median = np.median(ftmap.abs().value, axis=0) # average over time
            mean = np.mean(ftmap.abs().value, axis=0)
            save_dir = params['PREPROC_DIR'] + '/psd/' + ifo + '/' + 'RES-' + str(dt[i]) + 's-' + \
            str(df[i]) + 'Hz'
            os.makedirs(save_dir, exist_ok=True)
            filename = save_dir + '/PSD-' + '{:10.0f}'.format(start) + '-' + \
                '{:10.0f}'.format(stop) + '.npy'
            if not os.path.exists(filename):
                np.save(filename, np.column_stack((freqs, median, mean)))

    return ft_maps


def build_ftmap(tsd, start, stop, dt, df, p):
    """Build a ft-map from a time series and parameters.

    Parameters
    ----------
    tsd : gwpy.timeseries.TimeSeries
        Strain time-series from which to build the ft-map.
    start : float
        GPS start time.
    stop : float
        GPS end time.
    dt : float
        Time resolution of the ft-map.
    df : float
        frequency resolution of the ft-map.
    p : dict
        Dictionary of parameters.

    Returns
    -------
    ftmap : gwpy.spectrogram.Spectrogram
        Spectrogram containing the ft-map and its metadata.

    Notes
    -----
    'dt' is the length of the time segments over which the FFT is computed. Because of the 50 %
    overlap, 'ftmap' has in fact a time resolution of dt/2.
    """
    print('Build ft-map with resolution dt = ' + str(dt) + ' s and df = ' + str(df) + ' Hz...')
    # Compute spectrogram (FFT)
    fftgram = compute_fftgram(tsd, dt, df, p)

    # Estimate PSD
    sigma = compute_psd(fftgram, p)
    sigma[sigma==0] = 1 # Avoid divide by zero (happens only in the buffer)
    

    # Whighten the data
    fftgram[:] = fftgram[:] / np.sqrt(2*sigma**2)

    # Cut buffers
    # Uncomment in case of bug or strange behaviour when concatenating resolutions
#    print('Cut buffers for res ' + str(dt) +' : ')
#    print('Old start : ' + str(fftgram.xspan[0]))
#    print('New start : ' + str(start))
#    print('Old end : ' + str(fftgram.xspan[1]))
#    print('New end : ' + str(stop))

    ftmap = fftgram.crop(start=start, end=stop)
    ftmap = ftmap.crop_frequencies(low=p['FMIN'] + p['FREQUENCY_BUFFER'], high=p['FMAX'] - p['FREQUENCY_BUFFER'])

    return ftmap

def compute_fftgram(tsd, dt, df, params):
    """Compute the complex non-averaged spectrogram of a given time series.

    Parameters
    ----------
    tsd : gwpy.timeseries.TimeSeries
        Strain time-series from which to build the fftgram
    dt : float
        Time resolution of the fftgram.
    df : float
        frequency resolution of the fftgram.
    params : dict
        Dictionary of parameters.

    Returns
    -------
    fftgram : gwpy.spectrogram.Spectrogram
        Spectrogram containing the fftgram and its metadata.

    Notes
    -----
    This function is just a wrapper that calls gwpy.timeseries.TimeSeries.fftgram().
    """

    fftgram = tsd.fftgram(dt, overlap=dt/2)

    return fftgram

def compute_psd(fftgram, p):
    """Compute the PSD for a given fftgram.

    The PSD is computed using the method specified in the parameters.

    Parameters
    ----------
    fftgram : gwpy.spectrogram.Spectrogram
        Spectrogram containing complex fft values.
    p : dict
        Dictionary of parameters.

    Returns
    -------
    psd : 2D numpy array of floats
        Array containing the estimated value of the PSD for each pixel of the fftgram.
    """

    method = p['PSD_ESTIMATION_METHOD']
    if method == 'null' :
        return fftgram * 0 + 1
    elif method == 'mmedian' :
        return run_medfilt(fftgram[:], p['MMEDIAN']['WINDOW'], fftgram.df.value)

    elif method == 'mean':
        return run_meanfilt(fftgram[:], p['MEAN']['SEGMENT_SIZE'])

    elif method == 'mediantime':
        return run_medfilt_time(fftgram[:], p['MMEDIAN']['WINDOW'], fftgram.dt.value)

    elif method == 'mean_allmap':
        psd = np.repeat(np.mean(fftgram.abs().value, axis=0, keepdims=True), len(fftgram), axis=0)
        
    if p.get('DO_LOW_FREQ_PSD', False) == True:
        psd = estimate_psd(fftgram, p)
    
    return psd

def estimate_psd(fftgram, params):
    
    psd = np.zeros(fftgram.shape)
    
    flim = params['LOW_FREQ_PSD']['F_LIM']

    i_flim = int((flim - fftgram.f0.value) / fftgram.df.value) 

    # For frequencies above flim : average over whole map
    psd[:, i_flim:] = np.repeat(np.mean(fftgram[:, i_flim:].abs().value, axis=0, keepdims=True), \
       len(fftgram), axis=0)
    
    # For frequencies under flim : average over shorter time segment
    segment_size = params['LOW_FREQ_PSD']['SEGMENT_SIZE']
    psd[:, :i_flim] = run_meanfilt(fftgram[:, :i_flim], segment_size)
    
    
    return psd
def run_medfilt(data, window, delta_f):
    """Evaluates the PSD by median filtering over the frequency axis.

    Parameters
    ----------
    data : 2d numpy array of complex
        Array containing the fftgram.
    window : int
        Length of the moving median window [pixels].

    Returns
    -------
    psd : 2D numpy array of floats
    Array containing the estimated value of the PSD for each pixel of the fftgram.
    """
    print('Computing PSD - Median filtering')
    win_size = int(window / delta_f)    # number of frequency bins to consider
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
    footprint = np.vstack((ones, np.zeros(5), ones))
    footprint = np.hstack((np.zeros(len(footprint)), np.hstack((ones, np.zeros(5), ones, ones))))
    psd = median_filter(np.abs(data), footprint=footprint, mode='nearest')

    return psd

def run_meanfilt(data, window):
    """Evaluates the PSD by moving average over the time axis.

    Parameters
    ----------
    data : 2d numpy array of complex
        Array containing the fftgram.
    window : int
        Length of the moving average window [pixels].

    Returns
    -------
    psd : 2D numpy array of floats
    Array containing the estimated value of the PSD for each pixel of the fftgram.
    """

    print('Computing PSD - Moving average')
    footprint = np.hstack((np.ones(window), 1, np.ones(window)))
    footprint = np.hstack((np.ones(window), np.zeros(15), np.ones(window)))
    psd = convolve1d(np.abs(data), footprint, axis=0) / (2 * window)

    

    return psd

# Frequency notch functions

def apply_frequency_notch(ftmap, suspicious_bins, thr=1.0, fill_value=0):
    
    mean = np.mean(ftmap.abs().value, axis=0)
    i_freqs_excited = np.where(mean>=thr)
    
    i_notch = np.intersect1d(suspicious_bins, i_freqs_excited)
    ftmap[:, i_notch.astype(int)] = fill_value

def notch_frequency_segment(ftmap, freqs, fill_value=0):
    """Notches a frequency segment of a ft-map.

    Parameters
    ----------
    ftmap : gwpy.spectrogram.Spectrogram
        Ft-map over which to perform notch.
    freqs : list
        Frequency segment to notch [fmin, fmax].
    fill_value : str, optional
        Filling value for the notched pixels.
    """
    i_start = int(np.floor((freqs[0] - ftmap.f0.value) / ftmap.df.value))
    i_stop = int(np.ceil((freqs[1] - ftmap.f0.value) / ftmap.df.value))
    i_notch = np.arange(i_start, i_stop, 1, dtype=int)
    print(freqs[0], freqs[1])
    ftmap[:, i_notch] = fill_value

def build_supermap(ftmaps):
    """Concatenates ft-maps of different resolutions into a single "supermap".

    Parameters
    ----------
    ft_maps : Array of gwpy.spectrogram.Spectrogram
        Array of gwpy Spectrogram objects representing ft-maps for each resolution.

    Returns
    -------
    supermap : gwpt.spectrogram.Spectrogram
        Spectrogram object containing the concatenated ft-map.

    Notes
    -----
    This function calls pystampas.supermap.merge_ftmaps() which is written in Cython.
    """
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

def save_spectrogram(ftmap, filename):
    """Save a Spectrogram object in an npz format.

    Parameters
    ----------
    ftmap : gwpy.spectrogram.Spectrogram
        Ft-map to save.
    filename : str
        Path to file.
    """

    data = ftmap[:].value
    times = ftmap.times.value
    freqs = ftmap.frequencies.value

    try:
        np.savez(filename, data=data, times=times, freqs=freqs)
    except OSError as error:
        print(error)
        sys.exit(1)
