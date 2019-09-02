#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jul 18 13:27:33 2019

@author: amacquet
"""

import numpy as np
from scipy.fftpack import fft as fft2
from scipy.signal import medfilt
from scipy.ndimage import median_filter

from gwpy.spectrogram import Spectrogram

def compute_fftgram(tsd, dt, df, params):

#    start = tsd.t0.value
#    stop = start + len(tsd) * tsd.dt.value
#    fs = params['SAMPLE_RATE']
#    NT = int((stop - start) / dt) * 2
#    N_freq = int(fs / (2 * df))
#
#    data = np.zeros((NT, N_freq), dtype=complex)
#
#    # Compute fft for each time bin
#    for i in range(NT-1):
#
#        i_start = int(i * dt * fs/2)
#        i_stop = int(i_start + fs * dt)
#        segment = tsd[i_start:i_stop].value
#        f, freq_segment = compute_fft(segment, df)
#
#        data[i,:] = freq_segment
#
#    ft_map = Spectrogram(data, t0=start, dt=dt/2, f0=f[0], df=df)

    ft_map = tsd.fftgram(dt, overlap=dt/2)
    ft_map[:] = np.abs(np.real(ft_map)) + np.abs(np.imag(ft_map)) * 1j
    return ft_map

def compute_fft(segment, df):
    """Computes the fft over a time bin

    """

    N = len(segment)
    window, norm = hann(N)
    weighted_segment = segment * window
    tf = fft2(weighted_segment)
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
        return median_filter2(fftgram[:],p['MMEDIAN']['WINDOW'], fftgram.df.value)
        #return mmedian(fftgram.value, p['MMEDIAN']['WINDOW'], fftgram.df.value)


def median_filter2(data, window, df):
    """Evaluates the PSD by median filtering over frequency axis.
    """
    print('Computing PSD')
    win_size = int(window / df) 
    ones = np.ones(int(win_size/2))
    footprint = np.hstack((ones, 0, ones))
    footprint = np.vstack((np.zeros(len(footprint)), np.hstack((ones, 0, ones))))
    psd = median_filter(np.abs(data), footprint=footprint, mode='nearest')

    return psd


#    win_size = int(window / df)
#
#    ones = np.ones(int(win_size/2))
#    footprint = np.hstack((ones,0,ones))
#    footprint = np.vstack((np.zeros(len(footprint)), np.hstack((ones,0,ones))))
#
#    #psd = median_filter(np.abs(data), size=(1, win_size), origin=(0,-1))
#    psd = median_filter(np.abs(data), footprint=footprint, mode='nearest')


def mmedian(data, window, df):

    npix = (window / df)
    data = np.abs(data)
    sigma = np.zeros_like(data)
    for i, segment in enumerate(data):
        sigma[i] = moving_median(segment, npix)
        print(i, len(segment))

    return sigma

def moving_median(data, window):
    w2 = (window) / 2
    N = len(data)
    m = np.empty(N)

    for i in range(len(data)):
        if i - w2 < 0 or i + w2 + 1 >= N:
            m[i] = 0
        else:
            seg = data[int(i-w2):int(i+w2+1)]
            seg = np.delete(seg, int(w2))
            m[i] = np.median(seg)

#    for i in range(len(data)):
#        for k in range(len(swin)):
#            idx = int(i - w2 + k)
#            if k == w2:
#                continue
#            if idx < 0:
#                swin[k] = data[0]
#            elif idx >= N:
#                swin[k] = data[N-1]
#            else:
#                swin[k] = data[idx]
#
#        m[i] = np.median(swin)

    return m
















