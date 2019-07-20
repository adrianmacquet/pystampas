# -*- coding: utf-8 -*-
"""
Created on Mon Apr  8 10:39:58 2019

@author: amacquet
"""


import yaml
import os

import numpy as np
from scipy.interpolate import interp1d
from scipy.fftpack import ifft


from gwpy.timeseries import TimeSeries
from gwpy.spectrogram import Spectrogram
from gwpy.frequencyseries import FrequencySeries

from pystampas import psd
from pystampas.injections import new_injection
from pystampas.fft import compute_fftgram

# Main function
def preproc_for_one_window(det, start, stop, params, injection_params=None):
    """Builds and saves ft-maps for one window and several resolutions.
    Parameters
    ----------
    det : 'str'
        Detector ['H1', 'L1', 'V1']
    start : 'float'
        start time
    stop : 'float'
        end time
    params : 'dict'
        parameters for preprocessing
    injection_params : 'dict', optional
        parameters for injection
    Returns
    ----------
    ft_maps : '[gwpy.spectrogram.Spectrogram]'
        array of gwpy Spectrogram representing ft-maps for each resolution
    """

    print('Preprocessing for window ' + det + ' [' + str(int(start)) +' '+ str(int(stop)) + ']')

    d_t = params['DELTA_T']
    d_f = params['DELTA_F']
    buffer = params['TIME_BUFFER'] * np.max(d_t)
    n_res = len(d_t)
    params['DET'] = det

    # Get time-domain data
    if params['DO_MC'] == True:
        tsd = get_simulated_data(start - buffer, stop + buffer, params)
    else:
        tsd = get_real_data(start - buffer, stop + buffer, params)

    # TODO add time-domain data processing (HP filter, line removal...)

    # Injection
    if params.get('DO_INJ', False) == True:
        t_inj, h_inj = new_injection(det, injection_params)
    # interpolate injection times with tsd times
        f = interp1d(t_inj, h_inj, bounds_error=False, fill_value=0)
        new_h = f(tsd.times.value)

        tsd_inj = TimeSeries(new_h, times = tsd.times.value)
        tsd = tsd.inject(tsd_inj)

    # Build and save ft-maps
    ft_maps = np.zeros(n_res, dtype=Spectrogram)

    for i in range(n_res):
        ft_maps[i] = build_ftmap(tsd, start, stop, d_t[i], d_f[i], params)
        if params['SAVE_PREPROC']:
            folder = params['PREPROC_DIR'] + '/' + det + '/' + 'RES-' + str(d_t[i]) + 's-' + str(d_f[i]) + 'Hz/' + 'TIME-' + '{:.0f}'.format(start//10000)
            os.makedirs(folder, exist_ok=True)
            fname = folder + '/PREPROC-' + '{:10.0f}'.format(start) + '-' + '{:10.0f}'.format(stop) + '.h5'
            if not os.path.exists(fname):
                ft_maps[i].write(fname, path='ABSOLUTE')

            if (stop // 10000) != (start // 10000):
                folder = params['PREPROC_DIR'] + '/' + det + '/' + 'RES-' + str(d_t[i]) + 's-' + str(d_f[i]) + 'Hz/' + 'TIME-' + '{:.0f}'.format(stop//10000)
                os.makedirs(folder, exist_ok=True)
                fname = folder + '/PREPROC-' + '{:10.0f}'.format(start) + '-' + '{:10.0f}'.format(stop) + '.h5'
                if not os.path.exists(fname):
                    ft_maps[i].write(fname, path='ABSOLUTE')


    return ft_maps

# Functions to get time series data

def get_void_data(start, stop, p):

    T = stop - start
    N = T * p['SAMPLE_RATE']

    data = np.zeros(int(N))

    tsd = TimeSeries(data, t0=start, sample_rate=p['SAMPLE_RATE'])

    return tsd

def get_simulated_data2(start, stop, p):

    T = stop - start
    N = T * p['SAMPLE_RATE']

    data = np.random.normal(loc=0.0, scale= 1e-22, size=int(N))

    tsd = TimeSeries(data, t0=start, sample_rate=p['SAMPLE_RATE'])
    return tsd


def get_real_data(start, stop, p):
    """Returns a TimeSeries containing real data.
    Parameters
    ----------
    start : 'float'
        start time
    stop : 'float'
        end time
    p : 'dict'
        parameters dictionnary

    Returns
    ----------
    tsd : 'gwpy.timeseries.TimeSeries'
    """

    # Get run configuration
    with open(os.environ['STAMPASDIR'] + '/config/run.yml') as f:
        run_config = yaml.load(f, Loader=yaml.FullLoader)

    run_config = run_config[p['RUN']]

    i_det = run_config['DET'].index(p['DET'])
    frames_type = run_config[p['CALIBRATION']]['FRAMES_TYPE'][i_det]
    channel = run_config[p['CALIBRATION']]['CHANNELS'][i_det]

    # Get data
    tsd = TimeSeries.find(channel, start, stop, frametype=frames_type)

    # Resample data to the required sample rate
    resampled_tsd = tsd.resample(p['SAMPLE_RATE'])

    return resampled_tsd


def get_simulated_data(start, stop, p):

    T = stop - start
    #f_s = p['SAMPLE_RATE']
    f_s=4096
    N = int(T*f_s)

    psd_file = '/home/adrian.macquet/pystampas/psd/O2_L1.dat'
    psd_file = '/home/amacquet/PyStampas/pystampas/psd/O2_L1.dat'

    asd = np.loadtxt(psd_file)
    f = asd[:,0]
    psd = (asd[:,1])

    psd_of_f = interp1d(f, psd, bounds_error=False, fill_value=0)
    norm = 0.5 / np.sqrt(f_s)

    res = np.zeros(N, dtype=float)
    amp=0
    for i in range(0, int(N/2)):
        xi = i / T
        if xi > f[0] and xi < f[len(f)-1]:
            amp = psd_of_f(i / T)
            res[i] = np.sqrt(amp)*norm #* np.exp(np.random.normal() * 1j)
    res[int(N/2):] = np.flip(res[:int(N/2)])
    h_t = ifft(res)
    h_t = np.fft.fft(res)
    print(h_t[10000])
    tsd = TimeSeries(np.abs(h_t), t0=start, sample_rate=f_s)
    return tsd, res


def build_ftmap(tsd, start, stop, dt, df, p):
    """Builds a ft-map from a time series.
    Parameters
    ----------
    tsd : 'gwpy.timeseries.TimeSeries'
        Time series
    start : 'float'
        start time of the ft-map
    stop : 'float'
        end time of the ft-map
    dt : 'float'
        time resolution of the ft-map
    df : 'float'
        frequency resolution of the ft-map
    p : 'dict'
        parameters
    """


    # Compute FFT
    # The method fftgram computes the FFT for each time segment and returns a Spectrogram with
    # frequency range [0, fs/2] and frequency resolution 1/d_t
    fft = compute_fftgram(tsd, dt, df, p)

    # TODO Resample to the right d_f if necessary (not necessary if df = 1/d_t)
    if fft.df.value != df:
        todo = 1

    # Estimate PSD
    sigma = psd.psd_estimation(fft, p)
    fft[:] = fft[:]/np.sqrt(2*sigma**2)

    # Crop buffers
    fft = fft.crop(start=start, end=stop)
    fft = fft.crop_frequencies(low=p['FMIN'], high=p['FMAX'])

    return fft

# Multi-resolution related functions
def concatenate_ftmaps(ft_maps):
    """Concatenates ft-maps of different resolution into a single ft-map.
    For each time and frequency bin the value is the one of the pixel with the highest statistic.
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









