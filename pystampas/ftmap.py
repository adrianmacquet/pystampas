#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Mar 17 11:23:59 2021

@author: amacquet
"""

import os
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
import glob 
import re

import numpy as np
import matplotlib.pyplot as plt
from gwpy.spectrogram import Spectrogram

from pystampas.timedata import get_tsd
from pystampas.supermap.concatenate import merge_ftmaps
from pystampas.params import read_params

from gwpy.time import tconvert

#from pystampas.supermap.concatenate import merge_ftmaps
from pystampas.psd import median_over_freqs, average_over_times


class FTmap(Spectrogram):
    """Represent a time-frequency map.
    
    FTmap inherits from gwpy.spectrogram.Spectrogram and redefine some of its methods in a way
    more adapted to PySTAMPAS.
    
    Methods
    -------
    
    """
    def __init__(self, data=None, **kwargs):
        super().__init__()
        
    def crop(self, t_start=None, t_end=None):
        
        if t_end < t_start or t_start < self.t0.value or t_end > self.xspan[1]:
            print('Crop : times given outside the ftmap. No effect.')
            return self
        
        
        if t_start != None:
            t_before = t_start - self.t0.value
            i_start = int(t_before/self.dt.value)

        else:
            i_start = 0
         
        if t_end != None:
            t_after = t_end - self.t0.value
            i_end = int(t_after/self.dt.value)
        else:
            i_end = -1
    
        cropped_ftmap = self[i_start:i_end, :]
    
        return cropped_ftmap

    def crop_frequencies(self, low=None, high=None):
                    
        if high < low or low < self.f0.value or high > self.yspan[1]:
            print('Crop : frequencies given outside the ftmap. No effect.')
            return self
        
        
        if low != None:
            f_before = low - self.f0.value
            i_start = int(f_before/self.df.value)

        else:
            i_start = 0
         
        if high != None:
            f_after = high - self.f0.value
            i_end = int(f_after/self.df.value)
        else:
            i_end = -1
    
        cropped_ftmap = self[:, i_start:i_end]
    
        return cropped_ftmap
    
 
    def plot(self, figsize=(12,6), **kwargs):
        fig = plt.figure(figsize=figsize)
        t0 = tconvert(self.t0.value)
        ax = fig.gca()
        f = ax.imshow(self, origin='lower', extent = (0, self.xspan[1] - self.xspan[0], self.yspan[0], self.yspan[1]), aspect='auto', **kwargs)
        ax.grid()
        ax.set_xlabel('Time [s] from ' + str(t0))
        ax.set_ylabel('Frequency [Hz]')
        plt.colorbar(f, ax=ax, label='Y')
 
        return fig, ax


    def notch_frequencies(self, freqs, fill_value=0):
        
        fmin = self.yspan[0]
        fmax = self.yspan[1]
        good_freqs = freqs[(freqs >= fmin)&(freqs<fmax)]
        bins = ((good_freqs - self.f0.value) / self.df.value).astype(int)
        self[:, bins.astype(int)] = fill_value

    def psd(self, method='mmedian', window=20):
    
        if method == 'null' :
            return self
        
        elif method == 'mmedian' :
            return median_over_freqs(self.value, window, self.df.value)
    
        elif method == 'mean':
            return average_over_times(self.value, window)

    def save(self, filename):
    
        data = self[:].value
        times = self.times.value
        freqs = self.frequencies.value
    
        try:
            np.savez(filename, data=data, times=times, freqs=freqs)
        except OSError as error:
            print(error)

    def cross_correlate(self, ftmap2, filter_function=None, filter_params=None):
        
        if filter_function == 'unpolarized':
            ra = filter_params['RA']
            dec = filter_params['DEC']
            
            Q = compute_unpolarized_filter(times, frequencies, ra, dec, ifo1, ifo2)

        elif filter_function == 'polarized':
            ra = filter_params['RA']
            dec = filter_params['DEC']
            iota = filter_params['IOTA']
            psi = filter_params['PSI']
            
            Q = compute_polarized_filter(times, frequencies, ra, dec, iota, psi, ifo1, ifo2)
          
        else:
            Q = 1
        snr = np.real(Q * self.conjugate() * ftmap2)
        
        return snr
    
    

    @classmethod
    def load(cls, filename):
    
        if filename[-2:]=='h5':
            ftmap = Spectrogram.read(filename)
            return ftmap
        
        try:
            obj = np.load(filename)
        except OSError as error:
            print(error)
            return
        ftmap = FTmap(obj['data'], times=obj['times'], frequencies=obj['freqs'])
        
        return ftmap
    
    
    @classmethod
    def build(cls, tsd, t_start, t_end, dt, df, fmin, fmax, statistic='SNR', psd_method='mmedian', psd_win=20):
        """Build a ft-map from a time series and parameters.
    
        Parameters
        ----------
        tsd : gwpy.timeseries.TimeSeries
            Strain time-series from which to build the ft-map.
        start : float
            GPS start time.
        stop : float
            GPS end time.
        dt : float
            Time resolution of the ft-map.
        df : float
            frequency resolution of the ft-map.
        p : dict
            Dictionary of parameters.
    
        Notes
        -----
        'dt' is the length of the time segments over which the FFT is computed. Because of the 50 %
        overlap, 'ftmap' has in fact a time resolution of dt/2.
        """
        
        print('Build ft-map with resolution dt = ' + str(dt) + ' s and df = ' + str(df) + ' Hz...')
        
        # Compute spectrogram (FFT) with hann windowing and 50% overlap
        ftmap = FTmap(tsd.fftgram(dt, overlap=dt/2)[:])
    
        # Estimate PSD
        
        if statistic == 'SNR':
            sigma = ftmap.psd(psd_method, psd_win)
            sigma[sigma==0] = 1 # Avoid divide by zero (happens only in the buffer)
            
            ftmap[:] = ftmap[:] / np.sqrt(2 * sigma**2)
    
        ftmap = ftmap.crop(t_start, t_end)
        ftmap = ftmap.crop_frequencies(fmin, fmax)
    
        return ftmap
    
    @classmethod
    def concatenate(cls, ftmaps):
        """Concatenates FTmaps of different resolutions into a single "supermap".
    
        Parameters
        ----------
        ft_maps : Array of gwpy.spectrogram.Spectrogram
            Array of gwpy Spectrogram objects representing ft-maps for each resolution.
    
        Returns
        -------
        supermap : gwpt.spectrogram.Spectrogram
            Spectrogram object containing the concatenated ft-map.
    
        Notes
        -----
        This function calls pystampas.supermap.merge_ftmaps() which is written in Cython.
        """
        if len(ftmaps) == 1:
            return ftmaps[0]
    
        res = ftmaps[0].value
        dt = min([ftmap.dt.value for ftmap in ftmaps])
        df = min([ftmap.df.value for ftmap in ftmaps])
    
        for i in range(1, len(ftmaps)):
            # Call cython function
            res = merge_ftmaps(res, ftmaps[i])
    
        supermap = FTmap(res, t0=ftmaps[0].t0, f0=ftmaps[0].f0, dt=dt, df=df)
        return supermap
    
#tsd = TimeSeries(np.random.normal(size=512*4096), t0=1185580818, sample_rate=4096)
#
#dt = [0.5, 1.0, 2.0, 4.0]
#df = [2.0, 1.0, 0.5, 0.25]
#
#t_start = 1185580830
#t_end = t_start + 200
#
#ft_maps = np.zeros(4, dtype=FTmap)
#with ProcessPoolExecutor() as executor: #Parallel processing
#    res = executor.map(FTmap.build, repeat(tsd), repeat(t_start), repeat(t_end), dt, df, repeat(30), repeat(2000), repeat('SNR'), repeat('mmedian'), repeat(20))
#for i, ftmap in enumerate(res):
#    ft_maps[i] = ftmap

def preproc_for_one_window(ifo, start, stop, params, inj=None):
    """Build and save ft-maps for one window and multiple resolutions.

    Parameters
    ----------
    ifo : str
        Name of the detector.
    start : float
        GPS start time of the window.
    stop : float
        GPS end time of the window.
    params : dict
        Dictionnary containing preprocessing parameters.
    injs : pystampas.injections.Injection, optional
        Injection object.

    Returns
    -------
    ft_maps : [gwpy.spectrogram.Spectrogram]
        Array of gwpy Spectrogram objects representing ft-maps for each resolution.

    """

    print('Preprocessing for window ' + ifo + ' [' + str(int(start)) +' '+ str(int(stop)) + ']...\n')

    dt = params['DELTA_T']
    df = params['DELTA_F']
    fmin = params['FMIN']
    fmax = params['FMAX']
    buffer = params['TIME_BUFFER'] * np.max(dt)
    n_res = len(dt)
    params['ifo'] = ifo

    # Get time series
    tsd = get_tsd(ifo, start - buffer, stop + buffer, params, inj)
    
    # Build and save ft-maps of autopower SNR (FFT/sqrt(2*PSD**2))
    ft_maps = np.zeros(n_res, dtype=Spectrogram)
    method = params['PSD_ESTIMATION']['METHOD']
    window = params['PSD_ESTIMATION']['WINDOW']
    with ProcessPoolExecutor() as executor: #Parallel processing
        res = executor.map(FTmap.build, repeat(tsd), repeat(start), repeat(stop), dt, df, \
                           repeat(fmin), repeat(fmax), repeat('SNR'), repeat(method), repeat(window))
    
    
    if params['SAVE_FTMAPS'] == True:
        for i, ftmap in enumerate(res):
            ft_maps[i] = ftmap
            save_dir = params['PREPROC_DIR'] + '/' + ifo + '/' + 'RES-' + str(dt[i]) + 's-' + \
            str(df[i]) + 'Hz'
            os.makedirs(save_dir, exist_ok=True)
            filename = save_dir + '/PREPROC-' + '{:10.0f}'.format(start) + '-' + \
            '{:10.0f}'.format(stop) + '.h5'
            if not os.path.exists(filename):
                try:
                    ft_maps[i].write(filename, path='ABSOLUTE')
                except Exception as e:
                    print('Error occured when trying to save FTmap on the disk :')
                    print(e)
                    print('FTmap not saved.')
                    
    else:
        for i, ftmap in enumerate(res):
            ft_maps[i] = ftmap
            
    # Search for instrumental lines
    # Save the mean value of each frequency bin for each resolution for further outlier detection.
    if params.get('FIND_LINES', False) == True:
        print('Analyze ft-map for instrumental lines...')
         
        for i, ftmap in enumerate(ft_maps):
            freqs = ftmap.frequencies.value
            median = np.median(ftmap.abs().value, axis=0) # average over time
            mean = np.mean(ftmap.abs().value, axis=0)
            save_dir = params['PREPROC_DIR'] + '/psd/' + ifo + '/' + 'RES-' + str(dt[i]) + 's-' + \
            str(df[i]) + 'Hz'
            os.makedirs(save_dir, exist_ok=True)
            filename = save_dir + '/PSD-' + '{:10.0f}'.format(start) + '-' + \
                '{:10.0f}'.format(stop) + '.npy'
            if not os.path.exists(filename):
                np.save(filename, np.column_stack((freqs, median, mean)))

    return ft_maps


def load_preproc(det, start, stop, params, idx):
    """Load preproc files.

    Parameters
    ----------
    det : str
        Name of the detector.
    start : float
        Start GPS time.
    stop : float
        End GPS time.
    params : dict
        Parameters dictionnary.

    Returns
    -------
    ft_maps : [FTmap]
        List of FTmap objects containing ft-maps of several resolutions.
    """

    print('Loading preproc for ' + det + ' [' + str(start) + ' ' + str(stop) +']')

    n_res = len(params['DELTA_T'])
    ft_maps = np.zeros(n_res, dtype=Spectrogram)

    # Load ft-map for each resolution
    if params['PREPROC_DIR'] == 'custom':
        print(start, stop)
        filename = 'preproc/' + det + '/RES-1.0s-1.0Hz/PREPROC-' + format(start, '.0f') + '-' + format(stop, '.0f') + '.h5'
        ft_maps[0] = Spectrogram.read(filename)
    if params['PREPROC_DIR'] == 'onthefly':
        preproc_params = read_params('preproc')
        ft_maps = preproc_for_one_window(det, start, stop, preproc_params)
    elif params['PREPROC_DIR'] != 'custom':
        for i in range(n_res):
            ftmap = load_ftmap(params['PREPROC_DIR'], det, start, stop, params['DELTA_T'][i], params['DELTA_F'][i], idx)
            ft_maps[i] = ftmap

    # Notch frequencies if requested
    if params['DO_FREQUENCY_NOTCH'] == True:
        for i, ft_map in enumerate(ft_maps):
            freqnotch_file = 'frequencies/' + det + '_RES-' + str(params['DELTA_T'][i]) + 's-' + \
            str(params['DELTA_F'][i]) + 'Hz.txt'
            suspicious_freqs = np.loadtxt(freqnotch_file, ndmin=2)
            if len(suspicious_freqs) > 0:
                ft_map.notch_frequencies(suspicious_freqs[:, 0])
            
    return ft_maps



def load_ftmap(preproc_dir, det, start, stop, delta_t, delta_f, idx):
    """
    Loads a gwpy Spectrogram object (single-resolution ft-map)
    """

    good_files = np.empty(0)
    folder = preproc_dir + '/' + det + '/' + 'RES-' + str(delta_t) + 's-' + str(delta_f) + 'Hz'

    files= sorted(glob.glob(folder + '/PREPROC*'))
    
    for f in files:
        t_1, t_2 = re.findall('[0-9]{9}', f)
        if float(t_1) < stop and float(t_2) > start:
            good_files = np.append(good_files,f)

    # Remove double  files
    good_files = np.unique(good_files)
    if len(good_files) == 0:
        print('Error : could not find files')

    ft_map = FTmap.load(good_files[0])


    print('Loading ft-map from file ' + good_files[0])
    for f in good_files[1:]:
        print('Loading ft-map from file ' + f + '...')
        ftmap = ft_map.load(f)
        ft_map = ft_map.append(ftmap, inplace=False)

    ft_map = ft_map.crop(start=start, end=stop)
    if ft_map.xspan[0] == start and ft_map.xspan[1] == stop:
        print('Ftmap read correctly.')
    else:
        print('Warning : ftmap start and end do not correspond to requested start and end :')
        print(ft_map.xspan[0], start)
        print(ft_map.xspan[1], stop)

    return ft_map



