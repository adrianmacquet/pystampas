#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Small utilitaries for data visualization, unit conversions, etc
"""

import os

import numpy as np
#from matplotlib import warnings
#warnings.filterwarnings('ignore')

from pystampas.ftmap import  FTmap
from pystampas.preproc import preproc_for_one_window
from pystampas.params import read_yaml, read_inj_params
from pystampas.detectors import Detector
from pystampas.injections import Injection
from pystampas.algorithms.burstegard import burstegard

default_params = os.environ['STAMPASDIR'] + '/params/utils.yml'

##-- FT-MAPS --##

def make_ftmap(t_start, t_end, ifo, delta_t, params_file=default_params):
    """Build a single-detector mono-resolution ft-map.
    
    Parameters
    ----------
    t_start : float
        GPS  start time
    t_end : float
        GPS end time
    ifo : str
        Detector name
    delta_t : float
        Time resolution of ft-map pixels
    params_file : str, optional
        Parameter file
    
    Return
    ------
    ftmap : gwpy.spectrogram.Spectrogram
        Spectrogram object containing the ft-map.
    """

    params = read_yaml(params_file)
    params['DELTA_T'] = [delta_t]

    if params['DO_INJ'] == True:
        inj_params = params['INJ']
        inj_params['START'] = t_start + 10.0
        inj = Injection(inj_params)
    else:
        inj = None

    ftmaps = preproc_for_one_window(ifo, t_start, t_end, params, inj=inj)

    return ftmaps[0]

def make_multires_ftmap(t_start, t_end, ifo, params_file=default_params):
    """Build a single-detector multi-resolution ft-map.
    Parameters
    ----------
    t_start : float
        GPS start time
    t_end : float
        GPS end time
    ifo : str
        Detector name
    params_file : str
        Parameter file
    """

    params = read_yaml(params_file)

    if params['DO_INJ'] == True:
        params['INJ']['START'] = t_start + 30.0
        inj = Injection(params['INJ'])
    else:
        inj = None
    ftmaps = preproc_for_one_window(ifo, t_start, t_end, params, inj)
    ftmap = build_supermap(ftmaps)

    return ftmap

def make_ftmaps(t_start, t_end, det, params_file=default_params):
    '''Builds a single-detector multi-resolution ft-map.
    Parameters
    ----------
    t_start : 'float'
        GPS time
    t_end : 'float'
        GPS time
    det : 'str'
        Detector
    params_file : 'str'
        Parameter file
    '''

    params = read_yaml(params_file)

    if params['DO_INJ'] == True:
        params['INJ']['START'] = t_start + 30.0
        inj = Injection(params['INJ'])
    else:
        inj = None
    ftmaps = preproc_for_one_window(det, t_start, t_end, params, inj)

    return ftmaps

def make_coherent_ftmap(t_start, t_end, det1, det2, ra=0.0, dec=0.0, params_file=default_params):
    """Build a coherent multi-resolution ft-map.
    Parameters
    ----------
    t_start : 'float'
        GPS time
    t_end : 'float'
        GPS time
    det1 : 'str'
        Detector 1
    det2 : 'str'
        Detector2
    ra : 'float'
        Right ascension [Hrs]
    dec : 'float'
        declination (deg)
    params_file : 'str'
        Parameter file
    """

    params = read_yaml(params_file)

    if params['DO_INJ'] == True:
        params['INJ']['START'] = t_start + 30.0
        inj = Injection(params['INJ'])
    else:
        inj = None


    ftmaps1 = preproc_for_one_window(det1, t_start, t_end, params, inj=inj)
    ftmap1 = build_supermap(ftmaps1)

    ftmaps2 = preproc_for_one_window(det2, t_start, t_end, params, inj=inj)
    ftmap2 = build_supermap(ftmaps2)

    coherent_ftmap = compute_coherence(ftmap1, ftmap2, Detector(det1), Detector(det2), ra, dec, params, return_ftmap=True)

    return coherent_ftmap

def plot_ftmap(ftmap, vmax=5, save=None):
    if ftmap.dtype==complex:
        fig = ftmap.abs().plot(vmin=0, vmax=vmax)
    else:
        fig = ftmap.plot(vmin=-vmax, vmax=vmax)
    if save != None:
        fig.savefig(save)

def do_injection(wvf, alpha, plot=False, do_cluster=False, params=None):
    """Visualize quickly an injection in a standard parameters ft-map.
    Parameters
    ----------
    wvf : str
        Waveform name
    alpha : float
        Amplitude factor
    plot : bool, optional
        Plot the resulting ft-map
        
    Returns
    -------
    ftmap : gwpy.spectrogram.Spectrogram
        Time-frequency map of noise data plus injection.
    """
    
    t_start = 1185580818
    t_end = 1185581318
    ifo='H1'
    
    if params == None:
        params_file=default_params
        params = read_yaml(params_file)
    params['PSD_ESTIMATION']['METHOD'] = 'mmedian'
    params['WINDOW'] = 20
    params['DO_INJ'] = True
    params['FMIN'] = 50
    params['INJ']['WVF'] = wvf
    params['INJ']['ALPHA'] = alpha
    params['INJ']['START'] = t_start + 30.0
    inj = Injection(params['INJ'])
    ftmaps = preproc_for_one_window(ifo, t_start, t_end, params, inj)
    if do_cluster == True:
        cl = burstegard(ftmaps, 2, 2, 80)
        ftmap = cl[0].reconstruct_ftmap().abs()
    else:
        ftmap = FTmap.concatenate(ftmaps)

    if plot==True:
        ftmap.abs().plot()

    ftmap[ftmap.abs().value>100] = 0
    return ftmap


##-- WAVEFORM PROPERTIES --##

def compute_hrss(h, fs):
    """Compute the hrss of a signal.

    Parameters
    ----------
    h : [float]
        Array containing hp and hx time series
    fs : float
        sample rate [Hz]
        
    Returns
    -------
    hrss : float
        hrss of the signal [Hz^(1/2)]
    """

    hp = h[:,0]
    hx = h[:,1]

    hh = (hp**2 + hx**2)
    hrss = np.sqrt(np.sum(hh) * 1/fs)

    return hrss

def compute_waveform_hrss(waveform):
    """Compute the hrss of a given waveform.
    
    Parameters
    ----------
    waveform : str
        Waveform name

    Returns
    -------
    hrss : float
       hrss of the waveform [Hz^(1/2)]
    """

    wvf_params = read_inj_params(waveform)
    fname = os.environ['STAMPASDIR'] + '/waveforms/' + wvf_params['DATA']
    try:
        h = np.loadtxt(fname)
    except Exception as e:
        print('Error : impossible to read file ' + fname + ' : ')
        print(e)
        return 0
    
    fs = wvf_params.get('FS', 4096)
    hrss = compute_hrss(h, fs)
    return hrss


def compute_energy(h, fs, distance):
    """Compute the GW energy of a signal.

    Parameters
    ----------
    h : [float]
        Array containing hp and hx time series
    fs : float
        sample rate
    distance : float
        Distance from the source [Mpc]
    
    Return
    ------
    energy : float
        GW energy in solar masses
    """
    r = distance * 1e6 * 3.08e16 # Convert Mpc to meters

    hp = h[:,0]
    hx = h[:,1]

    dhp = np.diff(hp)*4096
    dhx = np.diff(hx)*4096

    h_dot = np.trapz((9/16)*dhp**2 + (1/2)*dhx**2, dx=1/fs)
    #return hp, dhp

    c = 299792458
    G = 6.67e-11

    flux = r**2 * (c**3 / (16 * np.pi * G)) * h_dot

    energy = flux * 4 * np.pi

    M_sun = 1.988e30

    return energy / (M_sun * c**2)

def compute_waveform_energy(waveform, distance):
    """Compute the gravitational energy emitted by a waveform at a given distance.
    
    Parameters
    ----------
    waveform : str
        Waveform name
    distance : float
        Distance [Mpc]
        
    Returns
    -------
    energy : float
        Gravitational energy [Solar masses]
    """

    wvf_params = read_inj_params(waveform)
    fname = os.environ['STAMPASDIR'] + '/waveforms/' + wvf_params['DATA']
    try:
        h = np.loadtxt(fname)
    except Exception as e:
        print('Error : impossible to read file ' + fname + ' : ')
        print(e)
        return 0
    
    fs = wvf_params.get('FS', 4096)
    energy = compute_energy(h, fs, distance)

    return energy 



#def build_coherent_ftmap(t_start, t_end, ifo1, ifo2, ra, dec, preproc_params, bkg_params):
#
#    ftmaps1 = preproc_for_one_window(ifo1, t_start, t_end, preproc_params)
#    ftmap1 = build_supermap(ftmaps1)
#
#    ftmaps2 = preproc_for_one_window(ifo2, t_start, t_end, preproc_params)
#    ftmap2 = build_supermap(ftmaps2)
#
#    coherent_ftmap = compute_coherence(ftmap1, ftmap2, Detector(ifo1), Detector(ifo2), ra, dec,\
#                                       bkg_params,return_ftmap=True)

#    return coherent_ftmap

#def load_preproc2(preproc_dir):
#
#    resolutions = os.listdir(preproc_dir)
#    n = len(resolutions)
#    ftmaps = np.zeros(n, dtype=Spectrogram)
#    for i, res in enumerate(resolutions):
#        ftmaps_files = glob.glob(preproc_dir + '/' + res + '/*.npz')
#        ftmaps[i] = load_spectrogram(ftmaps_files[0])
#
#    ftmap_final = build_supermap(ftmaps)
#    return ftmap_final
