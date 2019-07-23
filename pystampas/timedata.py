#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Jul 21 13:47:37 2019

@author: amacquet

Functions related to time series data
"""

import os
import yaml


import numpy as np
from scipy.interpolate import interp1d
from scipy.fftpack import ifft

from gwpy.timeseries import TimeSeries

from pystampas.injections import new_injection


def get_tsd(det, start, stop, params):

    # Get raw data
    if params['DO_MC'] == True:
        tsd = get_simulated_data(det, start, stop, params)
    elif params['DO_MC'] == 'load':
        tsd = load_data(det, params['N_TSD'])
    else:
        tsd = get_real_data(det, start, stop, params)

    # Do HP filter
    if params['DO_HP'] == True:
        tsd = tsd.highpass(params['HP_FREQ'])

    # Do injection
    if params['DO_INJ'] == True:
        params_inj = params['INJ']
        tsd = do_injection(tsd, det, params_inj)

    return tsd

def do_injection(tsd, det, params_inj):

    t_inj, h_inj = new_injection(det, params_inj)

    # interpolate injection times with tsd times
    f = interp1d(t_inj, h_inj, bounds_error=False, fill_value=0)
    new_h = f(tsd.times.value)

    tsd_inj = TimeSeries(new_h, times = tsd.times.value)
    tsd = tsd.inject(tsd_inj)

    return tsd

def get_real_data(det, start, stop, p):
    """Returns a TimeSeries containing real data.
    Parameters
    ----------
    start : start time
    stop : end time
    p : parameters dictionnary
    """

    # Get run configuration
    with open(os.environ['STAMPASDIR'] + '/config/run.yml') as f:
        run_config = yaml.load(f, Loader=yaml.FullLoader)

    run_config = run_config[p['RUN']]

    i_det = run_config['DET'].index(det)
    frames_type = run_config[p['CALIBRATION']]['FRAMES_TYPE'][i_det]
    channel = run_config[p['CALIBRATION']]['CHANNELS'][i_det]

    # Get data
    tsd = TimeSeries.find(channel, start, stop, frametype=frames_type)

    # Resample data to the required sample rate
    resampled_tsd = tsd.resample(p['SAMPLE_RATE'])

    return resampled_tsd


def get_simulated_data(det, start, stop, p):

    T = stop - start
    fs = p['SAMPLE_RATE']

    psd_file = p['PSD_FILES'][det]
    psd = np.loadtxt(psd_file)

    h_t = gaussian_noise(psd, T, fs)

    tsd = TimeSeries(h_t, t0=start, sample_rate=fs)
    return tsd

def generate_gaussian_noise(psd, duration, sample_rate):

    freqs = psd[:,0]
    psd = psd[:,1]
    psd_of_f = interp1d(freqs, psd, bounds_error=False, fill_value=0)

    N = duration * sample_rate

    if N % 2 == 0:
        N_freqs = int(N / 2 -1)
    else:
        N_freqs = int((N - 1) / 2)

    df = 1 / duration
    f = np.arange(0, N_freqs, 1) * df

    dt = 1 / sample_rate
    psd_interp = psd_of_f(f)
    amp = np.sqrt(N / (2 * dt)) * np.sqrt(psd_interp)
    re = np.sqrt(0.5) * amp * np.random.normal(size=N_freqs)
    im = np.sqrt(0.5) * amp * np.random.normal(size=N_freqs)

    h_tilde = re + im * 1j

    if N % 2 == 0:
        h_f = np.hstack((0, h_tilde, 0, np.flip(np.conj(h_tilde))))
    else:
        h_f = np.hstack((0, h_tilde, np.flip(np.conj(h_tilde))))

    data = ifft(h_f)

    return np.real(data), h_f


def load_data(det, n_tsd, start):

    folder = '/home/adrian.macquet/o2-allsky/C02/STAMPAS2/stampas/tsd/'
    ti = 1185580818 - 64.0
    i = int((start - ti) / 528)

    fname = folder + 'tsd_' + det + '_' + str(i) + '.dat'
    data = np.loadtxt(fname)

    tsd = TimeSeries(data[:,1], t0=start, sample_rate=4096)

    return tsd

def gaussian_noise(psd, duration, sample_rate):

    N = int(duration * sample_rate)
    freqs = psd[:,0]
    asd = np.sqrt(psd[:,1])

    asd_of_f = interp1d(freqs, asd, bounds_error=False, fill_value=0)


    h_tilde = np.zeros(N, dtype=complex) + asd[10]

    for i in range(1, int(N/2)):
        x_i = i / duration
        if x_i > freqs[0] and x_i < freqs[-1]:
            amp = asd_of_f(x_i) #* np.random.normal()
            h_tilde[i] = amp * np.exp(np.random.random() * 2 * np.pi * 1j)
            h_tilde[-i] = np.conj(h_tilde[i])

    h_t = np.fft.ifft(h_tilde)

    h_f = np.fft.fft(np.real(h_t))
    psd_s = np.abs(h_f)[:int(len(h_f)/2)]**2
    f = np.linspace(0,2048,len(psd_s))

    return h_t

def generate_gaussian_noise2(psd, duration, sample_rate):

    freqs = psd[:,0]
    psd = np.sqrt(psd[:,1])
    psd_of_f = interp1d(freqs, psd, bounds_error=False, fill_value=0)

    N = duration * sample_rate

    time_data = np.random.normal(size=N)
    freq_data = np.fft.fft(time_data)
    f = np.linspace(0, 2048, int(N/2))

    pos_psd = psd_of_f(f)
    neg_psd = np.flip(pos_psd)
    all_psd = np.hstack((pos_psd, neg_psd))

    coloured_data = freq_data * all_psd
    h_t = np.fft.ifft(coloured_data)

    h_f = np.fft.fft((h_t))
    psd_s = np.abs(h_f)[:int(len(h_f)/2)]**2
    f = np.linspace(0,2048,len(psd_s))

    return np.real(h_t)

