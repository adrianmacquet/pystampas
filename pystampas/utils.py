#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Aug  6 15:43:08 2020

@author: amacquet
"""

import os

from pystampas.preproc import preproc_for_one_window, build_supermap
from pystampas.params import read_yaml
from pystampas.stage2 import compute_coherence
from pystampas.detectors import Detector

default_params = os.environ['STAMPASDIR'] + '/params/utils.yml'
def make_ftmap(t_start, t_end, det, delta_t, params_file=default_params):
    '''Builds a single-detector mono-resolution ft-map.
    Parameters
    ----------
    t_start : 'float'
        GPS time
    t_end : 'float'
        GPS time
    det : 'str'
        Detector
    delta_t : 'float'
        Time resolution
    params_file : 'str'
        Parameter file
    '''

    params = read_yaml(params_file)
    params['DELTA_T'] = [delta_t]
    inj_params = params['INJ']
    inj_params['START'] = t_start + 30.0

    ftmaps = preproc_for_one_window(det, t_start, t_end, params, inj_params=inj_params)

    return ftmaps[0]

def make_multires_ftmap(t_start, t_end, det, params_file=default_params):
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
    inj_params = params['INJ']
    inj_params['START'] = t_start + 30.0

    ftmaps = preproc_for_one_window(det, t_start, t_end, params)#, inj_params=params['INJ'])
    ftmap = build_supermap(ftmaps)

    return ftmap

def make_coherent_ftmap(t_start, t_end, det1, det2, ra=0.0, dec=0.0, params_file=default_params):
    '''Builds a coherent multi-resolution ft-map.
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
    '''

    params = read_yaml(params_file)
    inj_params = params['INJ']
    inj_params['START'] = t_start + 30.0


    ftmaps1 = preproc_for_one_window(det1, t_start, t_end, params, inj_params)
    ftmap1 = build_supermap(ftmaps1)

    ftmaps2 = preproc_for_one_window(det2, t_start, t_end, params, inj_params)
    ftmap2 = build_supermap(ftmaps2)

    coherent_ftmap = compute_coherence(ftmap1, ftmap2, Detector(det1), Detector(det2), ra, dec, return_ftmap=True)

    return coherent_ftmap

def build_coherent_ftmap(t_start, t_end, ifo1, ifo2, ra, dec, preproc_params, bkg_params):

    ftmaps1 = preproc_for_one_window(ifo1, t_start, t_end, preproc_params)
    ftmap1 = build_supermap(ftmaps1)

    ftmaps2 = preproc_for_one_window(ifo2, t_start, t_end, preproc_params)
    ftmap2 = build_supermap(ftmaps2)

    coherent_ftmap = compute_coherence(ftmap1, ftmap2, Detector(ifo1), Detector(ifo2), ra, dec,\
                                       bkg_params,return_ftmap=True)

    return coherent_ftmap

import glob
from pystampas.loader import load_spectrogram
from gwpy.spectrogram import Spectrogram
def load_preproc2(preproc_dir):

    resolutions = os.listdir(preproc_dir)
    n = len(resolutions)
    ftmaps = np.zeros(n, dtype=Spectrogram)
    for i, res in enumerate(resolutions):
        ftmaps_files = glob.glob(preproc_dir + '/' + res + '/*.npz')
        ftmaps[i] = load_spectrogram(ftmaps_files[0])

    ftmap_final = build_supermap(ftmaps)
    return ftmap_final
from pystampas.params import read_inj_params
import numpy as np
def compute_hrss(waveform):

    params = read_inj_params(waveform)
    filename = os.environ['STAMPASDIR'] + '/waveforms/' + params['DATA']
    h = np.loadtxt(filename)
    hp = h[:,0]
    hx = h[:,1]

    hrss = np.sum(np.sqrt(hp**2 + hx**2)) * 1/4096
    hh = (hp**2 + hx**2)
    hrss2 = np.sqrt(np.trapz(hh, dx=1/4096))
    return hrss, hrss2



def compute_energy(waveform, distance, f0):


    r = distance * 3.08e16 # Distance in meters

    params = read_inj_params(waveform)
    filename = os.environ['STAMPASDIR'] + '/waveforms/' + params['DATA']
    h = np.loadtxt(filename)
    hp = h[:,0]
    hx = h[:,1]

    dhp = np.diff(hp)*4096
    dhx = np.diff(hx)*4096



    h_dot = np.trapz((9/16)*dhp**2 + (1/2)*dhx**2, dx=1/4096)
    #return hp, dhp

    c = 299792458
    G = 6.67e-11

    flux = r**2 * (c**3 / (16 * np.pi * G)) * h_dot

    energy = flux * 4 * np.pi

    M_sun = 1.988e30

    energy2 = (c**3 * np.pi**2 / G) * f0**2 * params['HRSS']**2 * r**2

    return energy / (M_sun * c**2), energy2 / (M_sun * c**2)


def compute_hrss2(waveform):

    filename = os.environ['STAMPASDIR'] + '/waveforms/data/'  + waveform + '.txt'
    h = np.loadtxt(filename)
    hp = h[:,0]
    hx = h[:,1]

    hrss = np.sqrt(np.sum(hp**2 + hx**2)) * 1/4096
    hh = (hp**2 + hx**2)
    hrss2 = np.sqrt(np.trapz(hh, dx=1/4096))
    return hrss2








