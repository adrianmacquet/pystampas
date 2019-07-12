#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr  8 15:37:14 2019

@author: amacquet
"""
from scipy.signal import medfilt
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
        return median_filter(fftgram[:],p['MMEDIAN']['WINDOW'])


def median_filter(data, window):
    """Evaluates the PSD by median filtering over frequency axis.
    """

    win_size = window
    psd = medfilt(np.abs(data),(1,win_size))
    return psd






