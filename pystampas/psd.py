#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions used to estimate PSD.
"""

import numpy as np
from scipy.ndimage import median_filter, convolve1d

def median_over_freqs(data, window, delta_f):
    """Evaluates the PSD by median filtering over the frequency axis.

    Parameters
    ----------
    data : 2d numpy array of complex
        Array containing the fftgram (rows = times, columns = frequencies)
    window : int
        Length of the moving median window [pixels]

    Returns
    -------
    psd : 2D numpy array of floats
    Array containing the estimated value of the PSD for each pixel of the fftgram.
    """

    win_size = int(window / delta_f)    # number of frequency bins to consider
    ones = np.ones(int(win_size/2))
    
    footprint = np.hstack((ones, 0, ones))
    footprint = np.vstack((np.zeros(len(footprint)), np.hstack((ones, 0, ones))))
    psd = median_filter(np.abs(data)**2, footprint=footprint, mode='nearest')

    return np.sqrt(psd)

def average_over_times(data, window):
    """Evaluates the PSD by averaging over neighbouring time segments.

    Parameters
    ----------
    data : 2d numpy array of complex
        Array containing the fftgram (rows = times, columns = frequencies)
    window : int
        Length of the moving average window [pixels]
        
    Returns
    -------
    psd : 2D numpy array of floats
        Array containing the estimated value of the PSD for each pixel of the fftgram.
    """
    footprint = np.hstack((np.ones(window), 1, np.ones(window)))
    footprint = np.hstack((np.ones(window), 1, np.ones(window)))
    psd = convolve1d(np.abs(data)**2, footprint, axis=0) / np.sum(footprint)

    return np.sqrt(psd)

def median_over_map(data):
    """Evaluates the PSD by taking the median over neighbouring time segments.

    Parameters
    ----------
    data : 2d numpy array of complex
        Array containing the fftgram (rows = times, columns = frequencies)
    window : int
        Length of the moving median window [pixels]
        
    Returns
    -------
    psd : 2D numpy array of floats
        Array containing the estimated value of the PSD for each pixel of the fftgram.
    """
    
    psd = np.median(np.abs(data)**2, axis=0)
    psd_array = np.tile(psd, (data.shape[0], 1))


    return np.sqrt(psd_array)
