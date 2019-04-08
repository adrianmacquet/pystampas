#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr  8 15:37:14 2019

@author: amacquet
"""
from scipy.signal import medfilt
import numpy as np

def psd_estimation(fftgram, p):
    """
    Call the PSD estimation method specified in the parameters.
    """
    
    method = p['PSD_ESTIMATION_METHOD']
    if method == 'null' :        
        return fftgram
    elif method == 'mmedian' :
        return medianFilter(fftgram,p)

def medianFilter(fftgram, p):
    
    win_size = p['MMEDIAN']['WINDOW']
    psd = medfilt(np.abs(fftgram.value),(1, win_size))
        
    return psd
    
