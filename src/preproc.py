#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr  8 10:39:58 2019

@author: amacquet
"""

from gwpy.spectrogram import Spectrogram
from gwpy.timeseries import TimeSeries
import yaml
import numpy as np
import psd


with open('/home/amacquet/pystampas/config/preproc.yml', 'r') as fp:
    p = yaml.load(fp)

class MResFTmap :
    """
    Multi-resolution FT-Map.
    
    Attributes :
        ftmaps : array of Spectrogram objects (one for each resolution)
        start, stop, fmin, fmax : boundaries of the FT-Map
        det : detector
        data : TimeSeries object
        
    Instanciation :
        ftmap = MResFTmap(start, stop, params)
    """
    def __init__(self, start,stop, p):
        
        duration = stop - start
        frequency_band = p['FMAX'] - p['FMIN']
        N_res = len(p['DELTA_T'])
        ftmaps = [Spectrogram]*N_res
        
        for i in range(N_res):
            dt = p['DELTA_T'][i]
            df = p['DELTA_F'][i]

            data = np.zeros((int(duration/ dt) , int(frequency_band / df)))
            t = np.arange(start, stop, dt)
            f = np.arange(p['FMIN'], p['FMAX'], df)
            
            ftmaps[i] = Spectrogram(data, times = t, frequencies = f)
           
            
        self.ftmaps = ftmaps
        self.start = start
        self.stop = stop
        self.fmin = p['FMIN']
        self.fmax = p['FMAX']
        self.det = p['DET']
        self.data = TimeSeries(np.zeros(int(duration*p['SAMPLE_RATE'])))
    
    def get_data(self, p):
        """
        Get the TimeSeries object associated to the FT-map.
        TODO : 
            - manage the 2 cases MC/Real data
            - manage channels
        """
        #Dummy data for tests
        data = np.loadtxt('../tests/tsd_H1.dat')
        self.data = TimeSeries(data[:,1], sample_rate = 4096)
                
    def build(self, p):
        """
        Build the multi-resolution ft-map from its TimeSeries.
        TODO :
            - step 1 : implement filters
            - step 2 : implement injection
            - step 3 : loop on resolutions - buildOneResolution
        """
        print('implement_build')
        
        
def buildOneResolution(data, dt, df, p):
    """
    Build and return a single-resolution ft-map.
    TODO :
        - step 1 : FFTW
        - step 2 : PSD Estimation
    """
        
    overlap = None    
    if p['OVERLAP_SEGMENTS'] :
        overlap = dt / 2
    
    # Compute fft
    fft = data.fftgram(dt, overlap = overlap, window = 'hann')
        
    # Estimate PSD
    sigma = psd.psd_estimation(fft, p)
        
    Y = fft.value/sigma
    ftmap = Spectrogram(Y)
    
    return ftmap



    





















        
        
        
        
        
        