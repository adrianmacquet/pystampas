#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Contains function to manage and generate ad hoc waveforms
"""

import os

import yaml
import numpy as np

from pystampas.utils import compute_hrss, compute_energy

def generate_half_sine_Gaussian(tau, f0, h0, fs=4096, taper=1.0, dur=None, save=True):
    """
    Generate a half sine Gaussian waveform defined by:
        h_+(t) = h0 cos(2 pi f0 t) exp(-(t / tau)^2)
        h_x(t) = h0 sin(2 pi f0 t) exp(-(t / tau)^2)
        
    Parameters
    ----------
    tau : float
        Characteristic duration.
    f0 : float
        Central frequency.
    h0 : float
        Amplitude.
    fs : int, optional
        Sample rate. The default is 4096.
    dur: float, optional
        Duration. The default is 5 tau.
        
    Returns
    -------
    t : [float]
        Time array.
    hp : [float]
        Plus polarization.
    hx : [float]
        Cross polarization.

    Notes
    -----
    - Based on STAMP function "half_sg_injection" by R. Quitzow-James.
    - Inclination and polarization angles can be specified when creating the
    injection.
    """
    
    if dur == None:
        dur = 5 * tau
    
    print(tau, f0, dur)
    
    t = np.arange(0, dur, 1 / fs)
    # Generate sinusoid
    hp = np.cos(2 * np.pi * f0 * t)
    hx = np.cos(2 * np.pi * f0 * t)

    # Generate exponential enveloppe
    env = h0 * np.exp(-(t / tau)**2)
    hp *= env
    hx *= env

    # Taper first and last second with hann window
    n_pts = fs * 2 * taper
    if n_pts > 0:
        hann = np.hanning(n_pts)
        
        hp[0:int(n_pts/2)] *= hann[0:int(n_pts/2)]
        hx[0:int(n_pts/2)] *= hann[0:int(n_pts/2)]
        
        hp[-int(n_pts/2):] *= hann[-int(n_pts/2):]
        hx[-int(n_pts/2):] *= hann[-int(n_pts/2):]

    # Compute hrss and energy
    h = np.column_stack((hp, hx))
    hrss = compute_hrss(h, fs=fs)
    E_1Mpc = compute_energy(h, fs=fs, distance=1)
    # Save waveform data and dictionary
    if save == True:
        name = 'halfSineGaussian-' + format(tau, '.0f') + 's-' + format(f0, '.0f') + 'Hz'
    
        data_file = os.environ['STAMPASDIR'] + '/waveforms/data/' + name + '.txt'
        dic_file =  os.environ['STAMPASDIR'] + '/waveforms/' + name + '.yml'
        
        np.savetxt(data_file, np.column_stack((hp, hx)))
        print('Data saved in ' + data_file + '.')
        # Save metadata
        
        dic = {'NAME' : name,
               'DISTANCE' : 1,
               'HRSS' : float(hrss),
               'ENERGY' : float(E_1Mpc),
               'FMIN' : f0 - 5,
               'FMAX' : f0 + 5,
               'DURATION' : dur,
               'FAMILY' : 'half sine Gaussian',
               'FS' : fs,
               'DATA' : 'data/' + name + '.txt',
               'TYPE' : 'file',
               'PARAMETERS' : {'f0' : f0, 'tau': tau}
               }
        
        with open(dic_file, 'w') as f:
            yaml.dump(dic, f)
        
        print('Waveform saved with name ' + name + '.')

    return t, hp, hx



def generate_damped_sine(duration, f0, hrss_0, save=False):
    """
    Generate a sinusoidal waveform with exponential decay

    Parameters
    ----------
    duration : float
        Duration of the waveform (5 x decay time).
    f0 : float
        Central frequency.
    hrss_0 : TYPE
        Final hrss.
    save : bool, optional
        Save waveform in pystampas/waveforms. The default is False.

    Returns
    -------
    t : array of float
        Tima array
    hp, hx: arrays of floats
        Values of + and x polarization modes.
    """
    
    name = 'sineDamped-' + format(duration, '.0f') + 's-' + format(f0, '.0f') + 'Hz'
    fs = 4096
    tau = duration / 5
    t = np.arange(0, duration, 1 / fs)
    data_file = os.environ['STAMPASDIR'] + '/waveforms/data/' + name + '.txt'
    dic_file =  os.environ['STAMPASDIR'] + '/waveforms/' + name + '.yml'
    
    print('Generate damped sine signal with following parameters :')
    print('Duration  \t' + str(duration) + ' s')
    print('Frequency \t' + str(f0) + ' Hz')
    print('Hrss \t\t' + str(hrss_0) + '\n')
    
    # Generate sinusoid
    hp = np.cos(2 * np.pi * f0 * t)
    hx = np.cos(2 * np.pi * f0 * t)
    
    # Generate exponential enveloppe
    env = np.exp(-t / tau)
    
    hp *= env
    hx *= env
    
    # Taper first and last second with hann window
    n_pts = fs * 2.0
    hann = np.hanning(n_pts)
    
    hp[0:int(n_pts/2)] *= hann[0:int(n_pts/2)]
    hx[0:int(n_pts/2)] *= hann[0:int(n_pts/2)]
    
    hp[-int(n_pts/2):] *= hann[-int(n_pts/2):]
    hx[-int(n_pts/2):] *= hann[-int(n_pts/2):]
    
    # Normalize hrss
    hrss = compute_hrss(np.column_stack((hp, hx)), fs)
    norm = hrss_0 / hrss
    
    hp *= norm
    hx *= norm
    
    # Save data
    if save == True:
        np.savetxt(data_file, np.column_stack((hp, hx)))
        print('Data saved in ' + data_file + '.')
        # Save metadata
        
        dic = {'NAME' : name,
               'DISTANCE' : 'adhoc',
               'HRSS' : hrss_0,
               'FMIN' : f0 - 5,
               'FMAX' : f0 + 5,
               'DURATION' : duration,
               'FAMILY' : 'damped sine',
               'FS' : fs,
               'DATA' : 'data/' + name + '.txt'
               }
        
        with open(dic_file, 'w') as f:
            yaml.dump(dic, f)
        
        print('Dictionary saved in ' + dic_file + '.')
    
    return t, hp, hx
    






