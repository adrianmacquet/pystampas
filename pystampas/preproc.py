#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Apr  8 10:39:58 2019

@author: amacquet
"""

from gwpy.spectrogram import Spectrogram
from gwpy.timeseries import TimeSeries
import numpy as np
import yaml,os
from pystampas import psd
from pystampas import injections as inj
from pystampas.utils import copySpectrogram
from pystampas.io_management import saveFTmap

class MResFTmap :
    """Multi-resolution FT-Map.
    
    Attributes
    ----------
    ftmaps : 'Spectrogram'
        array of Spectrogram objects (one for each resolution)
    start, stop, fmin, fmax : 'float'
        boundaries of the FT-Map
    det : 'str'
        detector
    data : 'TimeSeries' 
        TimeSeries associated to this FT-map
        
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
        self.dt = p['DELTA_T']
        self.df = p['DELTA_F']
    
    def get_data(self, p):
        
        if not p['DO_MC'] :
            self.data = get_real_data(p, self.start, self.stop)
        else :
            print("MC not implemented yet")
            exit(1)

    
    
                
    def build(self, p):
        """Builds the multi-resolution ft-map from its TimeSeries.
        TODO :
            - step 1 : implement filters
            - step 2 : implement injection
            - step 3 : loop on resolutions - buildOneResolution
        """
        # Filters
        
        # Injection
        #if p['DO_INJ']:
         #   t, h = inj.new_injection(p)
        # Interpolate injection t-axis with data t-axis
        
        
        # Build ft-map for each resolution 
        for i in range(len(p['DELTA_T'])) :
            dt = p['DELTA_T'][i]
            df = p['DELTA_F'][i]
            self.ftmaps[i] = buildOneResolution(self.data, dt, df, p)
            # Remove buffers
            self.ftmaps[i] = self.ftmaps[i].crop_frequencies(p['FMIN'], p['FMAX'])
            self.ftmaps[i] = self.ftmaps[i].crop(start = self.start, end = self.stop)
            
        
def buildOneResolution(data, dt, df, p):
    """Builds and returns a single-resolution ft-map from a TimeSeries.

    Parameters
    ----------
    data : 'TimeSeries'
        The TimeSeries to build the ft-map
    dt, df : 'float'
        Time and frequency resolution of the ft-map
    p : 'dict'
        A parameters dictionnary
        
    Returns
    ----------
    ftmap : 'Spectrogram'
        A Spectrogram object containing the ft-map
    """
    
    # Overlap for FFT segments
    overlap = None    
    if p['OVERLAP_SEGMENTS'] :
        overlap = dt / 2
    
    # Compute FFT
    # The method fftgram computes the FFT for each time segment and returns a Spectrogram with frequency range [0 fs/2].
    fft = data.fftgram(dt, overlap = overlap, window = 'hann')
    fft = fft.crop_frequencies(p['FMIN'] - p['FREQUENCY_BUFFER'], p['FMAX']+ p['FREQUENCY_BUFFER'])
    
    # Estimate PSD
    sigma = psd.psd_estimation(fft, p)
    Y = fft.value/np.sqrt(2*sigma**2)

    ftmap = copySpectrogram(fft,Y)
    #ftmap = fft
    
    return ftmap


def preprocOneWindow(det, start, stop, p):
    """Builds a MResFTmap for one window and saves it if requested.
    
    Parameters
    ----------
    start : `float`
        starting time of the map
    stop : `float`
        ending time of the map
    p : 'parameters'
        a parameters object 
    """
    if stop - start != p['MAP_DUR']:
        print("Warning : maps might not have the right duration")
        
    p['DET'] = det 
    preprocList = MResFTmap(start, stop, p)
    preprocList.get_data(p)
    preprocList.build(p)
    
    # NAMING FORMAT 
    # directory : PREPROC_DIR/DET-PREPROC-Start/10000/
    # file : DET-PREPROC-START-DURATION.h5
    # Example : analysis_dir/preproc/H1-PREPROC-123456/H1-PREPROC-1234567890-400.h5
    if p['SAVE_PREPROC']:
        folder = p['PREPROC_DIR'] + '/' + det + '-PREPROC-' + '{:6.0f}'.format(start//10000) 
        fname = folder + '/' + p['DET'] + '-PREPROC-' + '{:6.0f}'.format(start) + '-' + '{:.0f}'.format(p['MAP_DUR']) + '.h5'
        if not os.path.exists(folder):
            os.makedirs(folder)
        saveFTmap(preprocList,fname)
        
    return preprocList

    


def plotFTmap(ftmap):
    
    Y = np.abs(ftmap.value)
    ftmap2 = copySpectrogram(ftmap, Y)
    plot = ftmap2.plot(vmin=0, vmax=10)
    ax = plot.gca()
    ax.set_ylim(30, 2000)

    ax.colorbar(label='SNR ratio $Y / \sigma$')
    plot.show()


        
def get_real_data(p, start, stop):
        """Gets the TimeSeries object associated to the FT-map.
        TODO : 
            - manage the 2 cases MC/Real data
            - manage channels
        """
        
        buffer = np.max(p['DELTA_T'])*p['TIME_BUFFER']
        
        # Get run configuration
        with open(os.environ['STAMPASDIR'] + '/config/run.yml') as f:
            run_config = yaml.load(f)
        
        
        with open(os.getcwd() + '/' + 'analysis.yml') as f:
            analysis = yaml.load(f)
            
        run_config = run_config[analysis['RUN']]
        
        
        i_det = run_config['DET'].index(p['DET'])
        frames_type = run_config[analysis['CALIBRATION']]['FRAMES_TYPE'][i_det]
        channel = run_config[analysis['CALIBRATION']]['CHANNELS'][i_det]
        
        # Get data
        data = TimeSeries.find(channel, start - buffer, stop + buffer, frametype = frames_type)

        # Resample data to the requiref frequency rate
        resampled_data = data.resample(p['SAMPLE_RATE'])
        
        return resampled_data
        
