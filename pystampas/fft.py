#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jul 18 13:27:33 2019

@author: amacquet
"""
import h5py

import numpy as np
from scipy.fftpack import fft

from gwpy.spectrogram import Spectrogram


def compute_fftgram(tsd, dt, df, params):

    start = tsd.t0.value
    stop = start + len(tsd) * tsd.dt.value
    #fs = params['SAMPLE_RATE']
    fs = 4096
    NT = int((stop - start) / dt) * 2
    #NF = int((params['FMAX'] - params['FMIN']) / df )

    N_freq = int(fs / (2 * df))

    data = np.zeros((NT, N_freq), dtype=complex)

    for i in range(NT-1):

        i_start = int(i * dt * fs/2)
        i_stop = int(i_start + fs * dt)
        segment = tsd[i_start:i_stop].value
        f, freq_segment = compute_fft(segment, df)

        data[i,:] = freq_segment

    ft_map = Spectrogram(data, t0=start, dt=dt/2, f0=f[0], df=df)
    return ft_map

def compute_fft(segment, df):
    N = len(segment)
    window, norm = hann(N)
    weighted_segment = segment * window
    tf = fft(weighted_segment)
    tf = tf[0:int(N/2)]
    norm = 1 / (2 * np.pi * np.sqrt(norm))
    tf = tf * norm

    tf = np.abs(np.real(tf)) + np.abs(np.imag(tf)) * 1j

    f = np.arange(0, int(N/2), df)

    return f,tf

def hann(N_pts):

    i = np.arange(0, N_pts, 1)
    t = i / (N_pts - 1)
    hann = 0.5 * (1 - np.cos(2 * np.pi * t))
    norm = np.sum(hann)

    return hann, norm


def load_go(fname):
    start = 1185580818

    with h5py.File(fname) as f:

        data = f['ftmap-4'][:]
        data = data[:,:,0] + data[:,:,1]*1j
        data = np.transpose(data)

        ftmap = Spectrogram(data, t0=start, dt = 0.5, f0=30, df=1.0)

    return ftmap





















