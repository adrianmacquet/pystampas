#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr  8 15:37:14 2019

@author: amacquet
"""
from scipy.signal import medfilt
from scipy.ndimage import median_filter

import numpy as np

def psd_estimation(fftgram, p):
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

def moving_median(data, window):
    w2 = (window - 1) / 2
    N = len(data)
    swin = np.empty(window)
    m = np.empty(N)

    for i in range(len(data)):
        for k in range(len(swin)):
            idx = int(i - w2 + k)
            if idx < 0:
                swin[k] = data[0]
            elif idx >= N:
                swin[k] = data[N-1]
            else:
                swin[k] = data[idx]

        m[i] = np.median(swin)

    return m





