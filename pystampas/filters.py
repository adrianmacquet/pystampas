#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Apr  4 08:08:56 2021

@author: amacquet
"""

import numpy as np
import time
from pystampas.detectors import Detector

def compute_unpolarized_filter(t, f, ra, dec, ifo1, ifo2, fixed_t0=None):
    
    t_start = time.time()

    det1 = Detector(ifo1)
    det2 = Detector(ifo2)

    t1 = time.time()

    if fixed_t0 != None:
        Tau = det2.compute_delay(fixed_t0, ra, dec) - det1.compute_delay(fixed_t0,ra,dec)
        F1_p, F1_x = det1.compute_antenna_factor(fixed_t0, ra, dec)
        F2_p, F2_x = det2.compute_antenna_factor(fixed_t0, ra, dec)

    else:
        Tau = det2.compute_delay(t, ra, dec) - det1.compute_delay(t,ra,dec)
        F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
        F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    t2 = time.time()
    Epsilon = (0.5 * (F1_p * F2_p + F1_x * F2_x))
    if isinstance(Epsilon, float) == True:
        Epsilon = np.repeat(Epsilon, len(t))
    Epsilon = np.diag(1/Epsilon)

    if isinstance(Tau, float) == True:
        Tau = np.repeat(Tau, len(t))
    phase = np.outer(Tau , f) #2d array
    t3 = time.time()
    Q = np.exp(-2  * np.pi * phase * 1j)

    t_end = time.time()

    #print('Total time:')
    #print(t_end - t_start)
    #print('Instanciate detectors:')
    #print(t1 - t_start)
    #print('Compute delay and F :')
    #print(t2 - t1)
    #print('Compute Q :')
    #print(t_end - t3)
    #print('Diagonaloze epsilon:')
    #print(t3-t2)
    return Q

def compute_polarized_filter(t, f, ra, dec, iota, psi, ifo1, ifo2, fixed_t0=None):
    """Computes coherent statistics for a trigger and a given sky position and polarization.

    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 - contains the cluster's pixels.
    ft_map2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2.
    det1 : pystampas.detectors.Detector
        Detector 1.
    det2 : pystampas.detectors.Detector
        Detector 2.
    ra : float
        Source's right ascension [hr]
    dec : float
        Source's declination [deg]
    iota : float
        Source's inclination [rad] 
    dec : float
        Polarization angle [rad] 
    return_ftmap : bool, optional
        Wether return the coherent ft-map or just the trigger caracteristics.

    Returns
    -------
    snr_gamma : float
        SNR_Gamma of the trigger
    p_Lambda : float
        p_lambda statistic of the trigger.
    e1_null : float
        Normalized residual energy in detector 1.
    e1_null : float
        Nomalized residual energy in detector 2.
    """

    det1 = Detector(ifo1)
    det2 = Detector(ifo2)

    
    
    # Compute the polarized filter function Q
    ap = 0.5 * (1 + np.cos(iota)**2)
    ax = np.cos(iota)
    
    cpsi = np.cos(2 * psi)
    spsi = np.sin(2 * psi)
    
    # Compute antenna factors and delay
    if fixed_t0 != None:
        Tau = det2.compute_delay(fixed_t0, ra, dec) - det1.compute_delay(fixed_t0,ra,dec)
        F1p, F1x = det1.compute_antenna_factor(fixed_t0, ra, dec)
        F2p, F2x = det2.compute_antenna_factor(fixed_t0, ra, dec)

    else:
        Tau = det2.compute_delay(t, ra, dec) - det1.compute_delay(t,ra,dec)
        F1p, F1x = det1.compute_antenna_factor(t, ra, dec)
        F2p, F2x = det2.compute_antenna_factor(t, ra, dec)

    # Compute filter
    epsilon = F1p * F2p * (ap**2 * cpsi**2 + ax**2 * spsi**2) + \
                 F1x * F2x * (ap**2 * spsi**2 + ax**2 * cpsi**2) + \
                 (F1p * F2x + F1x * F2p) * (ap**2 - ax**2) * (cpsi * spsi) + \
                 (F1x * F2p - F1p * F2x) * ap * ax * 1j
    epsilon = epsilon / (ap**2 + ax**2)
    
    if isinstance(epsilon, float) == True:
        epsilon = np.repeat(epsilon, len(t))
    
    if isinstance(Tau, float) == True:
        Tau = np.repeat(Tau, len(t))

    

    eta = -np.angle(epsilon)
    rho = np.diag(np.abs(epsilon))
    
    phase_delay = np.outer(Tau , f) #2d array
    phase_pol = np.repeat(eta[:, np.newaxis], len(f), axis=1)
    
    Q = np.dot(rho, np.exp(2  * np.pi * phase_delay * 1j + phase_pol * 1j))


    return Q













