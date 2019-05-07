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
        return fftgram.value
    elif method == 'mmedian' :
        return medianFilter(fftgram,p)
    

def medianFilter(fftgram, p):
    """Evaluates the PSD by median filtering.
    
    Parameters
    ----------
    fftgram : 'Spectrogram'
        A spectrogram object containing the primary FFT.
    p : 'dict'
        A parameters object.
    """
    
    
    win_size = p['MMEDIAN']['WINDOW']
    psd = medfilt(np.abs(fftgram.value),(1,win_size))
    return psd
    
