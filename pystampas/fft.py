#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jul 18 13:27:33 2019

@author: amacquet
"""

import numpy as np
from scipy.fftpack import fft
from scipy.ndimage import median_filter

from gwpy.spectrogram import Spectrogram

def compute_fftgram(tsd, dt, df, params):

    start = tsd.t0.value
    stop = start + len(tsd) * tsd.dt.value
    fs = params['SAMPLE_RATE']
    NT = int((stop - start) / dt) * 2
    N_freq = int(fs / (2 * df))

    data = np.zeros((NT, N_freq), dtype=complex)

    # Compute fft for each time bin
    for i in range(NT-1):

        i_start = int(i * dt * fs/2)
        i_stop = int(i_start + fs * dt)
        segment = tsd[i_start:i_stop].value
        f, freq_segment = compute_fft(segment, df)

        data[i,:] = freq_segment

    ft_map = Spectrogram(data, t0=start, dt=dt/2, f0=f[0], df=df)
    return ft_map

def compute_fft(segment, df):
    """Computes the fft over a time bin

    """

    N = len(segment)
    window, norm = hann(N)
    weighted_segment = segment * window
    tf = fft(weighted_segment)
    tf = tf[0:int(N/2)]
    norm = 1 / (2 * np.pi * np.sqrt(norm))
    tf = tf * norm

    # Y = |Re(fft)| + i|Im(fft)|
    tf = np.abs(np.real(tf)) + np.abs(np.imag(tf)) * 1j

    f = np.arange(0, int(N/2), df)

    return f,tf

def hann(N_pts):

    i = np.arange(0, N_pts, 1)
    t = i / (N_pts - 1)
    hann = 0.5 * (1 - np.cos(2 * np.pi * t))
    norm = np.sum(hann)

    return hann, norm

#
#def load_go(fname):
#    start = 1185580818
#
#    with h5py.File(fname) as f:
#
#        data = f['ftmap-4'][:]
#        data = data[:,:,0] + data[:,:,1]*1j
#        data = np.transpose(data)
#
#        ftmap = Spectrogram(data, t0=start, dt = 0.5, f0=30, df=1.0)
#
#    return ftmap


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
        return median_filter2(fftgram[:],p['MMEDIAN']['WINDOW'])


def median_filter2(data, window):
    """Evaluates the PSD by median filtering over frequency axis.
    """

    win_size = window
    psd = median_filter(np.abs(data),(1,win_size), mode='nearest')
    return psd


















