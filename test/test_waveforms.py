#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Tests for waveforms.py module.
"""

import numpy as np
import matplotlib.pyplot as plt

from pystampas import waveforms

def test_generate_half_sine_Gaussian():
    
    # Half SG parameters
    tau = 50   # Decay time [s]
    f0 = 100   # Frequency [Hz]
    h0 = 1e-20 # Total hrss
    fs = 4096  # Sample frequency [Hz]
    t, hp, hx, dic = waveforms.generate_half_sine_Gaussian(tau, f0, h0, fs=fs, save=False)
    
    #print(dic)
    
    # plt.figure(figsize=(8,6))
    # ax = plt.gca()
    # ax.plot(t, hp, label=r'$h_+$')
    # ax.plot(t, hx, label=r'$h_{\times}$')
    # ax.set_xlabel('Time [s]', fontsize=15)
    # ax.set_ylabel('Strain amplitude', fontsize=15)
    # ax.legend(fontsize=15)
    # ax.tick_params(axis='both', labelsize=14)
    # plt.show()
    
    assert t[1] - t[0] == 1 / fs
    
def test_generate_damped_sine():
    
    # Half SG parameters
    tau = 50   # Decay time [s]
    f0 = 100   # Frequency [Hz]
    h0 = 1e-20 # Total hrss
    fs = 4096  # Sample frequency [Hz]
    t, hp, hx, dic = waveforms.generate_damped_sine(tau, f0, h0, fs=fs, save=False)
    
    print(dic)
    
    plt.figure(figsize=(8,6))
    ax = plt.gca()
    ax.plot(t, hp, label=r'$h_+$')
    ax.plot(t, hx, label=r'$h_{\times}$')
    ax.set_xlabel('Time [s]', fontsize=15)
    ax.set_ylabel('Strain amplitude', fontsize=15)
    ax.legend(fontsize=15)
    ax.tick_params(axis='both', labelsize=14)
    plt.show()
    # Nothing to assert here
    
    assert t[1] - t[0] == 1 / fs

def test_generate_white_noise_burst():
    
    # Half SG parameters
    duration = 50  
    fmin = 100   
    fmax = 1000
    sigma = 1e-20
    fs = 4096  # Sample frequency [Hz]
    t, hp, hx, dic = waveforms.generate_white_noise_burst(duration, fmin, fmax, sigma,fs=fs, save=False)
    
    print(dic)
    
    plt.figure(figsize=(8,6))
    ax = plt.gca()
    ax.plot(t, hp, label=r'$h_+$')
    ax.plot(t, hx, label=r'$h_{\times}$')
    ax.set_xlabel('Time [s]', fontsize=15)
    ax.set_ylabel('Strain amplitude', fontsize=15)
    ax.legend(fontsize=15)
    ax.tick_params(axis='both', labelsize=14)
    plt.show()
    
    assert t[1] - t[0] == 1 / fs
        

def test_compute_hrss():
    
    fs = 4096
    f0 = 100
    A = 1
    T = 10
    
    t = np.arange(0, T, 1 / fs)
    hp = A * np.cos(2 * np.pi * f0 * t)
    hx = A * np.cos(2 * np.pi * f0 * t)
 
    h = np.column_stack((hp, hx))
    hrss = waveforms.compute_hrss(h, fs)
    
    # hrss = sqrt[integral(hp**2 + hx**2 dt)]
    # Expected value: sqrt(T * 1) = sqrt(10)
    expected_hrss = np.sqrt(10)
    assert np.isclose(hrss, expected_hrss, rtol = 1e-4)
    
def test_compute_waveform_hrss():
    
    wvf = 'adiA'
    true_hrss = 9.221e-21 # From pystampas/waveforms/adiA.yml
    
    hrss = waveforms.compute_waveform_hrss(wvf)
    assert np.isclose(hrss, true_hrss, rtol = 1e-4)

def test_compute_energy():
    
    fs = 4096
    f0 = 100
    A = 1
    T = 10
    
    t = np.arange(0, T, 1 / fs)
    hp = A * np.cos(2 * np.pi * f0 * t)
    hx = A * np.cos(2 * np.pi * f0 * t)
 
    h = np.column_stack((hp, hx))
    hrss = waveforms.compute_hrss(h, fs)
    
    # flux = c**3 / (16 pi G) * integral[(9/16) * dhp**2 + (1/2) * dhx**2 dt]
    # Energy = flux * 4 * pi * d**2
    # Expected value for sine signal

    expected_hrss = np.sqrt(10)
    assert np.isclose(hrss, expected_hrss, rtol = 1e-4)
    
def test_compute_waveform_hrss():
    
    wvf = 'adiA'
    true_hrss = 9.221e-21 # From pystampas/waveforms/adiA.yml
    
    hrss = waveforms.compute_waveform_hrss(wvf)
    assert np.isclose(hrss, true_hrss, rtol = 1e-4)
    