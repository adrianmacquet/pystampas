#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:49:36 2019
1;5202;0c
@author: amacquet

Contains functions to perform coherent analysis (cross-correlation between 2 ft-maps with a filter
function).
"""

from concurrent.futures import ProcessPoolExecutor
from itertools import repeat

import numpy as np
from gwpy.spectrogram import Spectrogram

from pystampas.detectors import Detector
from pystampas.preproc import save_spectrogram

null_trigger = {'p_lambda': 0,
           'snr': 0,
           'snr1':0,
           'snr2':0,
           'start':0,
           'stop':0,
           'fmin':0,
           'fmax':0,
           'ra':0,
           'dec':0,
           'det1':'X1',
           'det2':'X2',
           'npix':0,
           'e1_null':0,
           'e2_null':0,
           'snrfrac1' : 0
           }

def stage2_with_minilags(ftmap1, ftmap2, det1, det2, p):
    """Runs stage 2 for one ft-map and one cluster and performs minilags (used for BKG analysis).
    Parameters
    ----------
    ftmap1 : 'Spectrogram'
        ft-map from det1 - contains the cluster
    ftmap2 : 'Spectrogram'
        ft-map from det2
    det1 : 'str'
        detector 1
    det2 : 'str'
        detector 2
    p : 'dict'
        parameters
    Returns
    ----------
    trigger : '[dict]'
        Array of dictionnaries containing triggers informations

    Notes
    ----------
    Mini-lags are performed by shifting ftmap2 circularly.
    """

    print('Running stage 2 for one ft-map and one cluster...')

    # Create Detector objects
    ifo1 = Detector(det1)
    ifo2 = Detector(det2)

    # Cut ft-map from det2 to the cluster dimensions
    fmin = ftmap1.yspan[0]
    fmax = ftmap1.yspan[1]

    new_ftmap2 = ftmap2.crop_frequencies(fmin, fmax)

    lag = int(p['MINILAG_DT'] / ftmap1.dt.value)
    # Do mini-lags
    n_minilags = int(p['MAP_DUR'] / p['MINILAG_DT'])
    triggers = [dict]*n_minilags

    shift = np.arange(0, n_minilags, 1) *  lag

    # print(ftmap1.xspan, new_ftmap2.xspan, ftmap1.yspan, new_ftmap2.yspan)

    # Use parallel processing to perform mini-lags
    with ProcessPoolExecutor() as executor:
        trigger = executor.map(build_coherent_trigger, repeat(ftmap1), repeat(new_ftmap2), repeat(ifo1)\
                               , repeat(ifo2), repeat(p), shift)

    for i, tr in enumerate(trigger):
        triggers[i] = tr

    return triggers

def stage2_without_minilag(ftmap1, ftmap2, det1, det2, p):
    """Runs stage 2 for one ft-map and one cluster.
    Parameters
    ----------
    ftmap1 : 'Spectrogram'
        ft-map from det 1 (contains cluster)
    ftmap2 : 'Spectrogram'
        ft-map from det 2
    det1 : 'str'
        detector 1
    det2 : 'str'
        detector 2
    p : 'dict'
        parameters
    Returns
    ----------
    trigger : 'dict'
        Dictionnary containing trigger informations
    """

    print('Running stage 2 for one ft-map and one cluster.')

    # Create Detector objects
    ifo1 = Detector(det1)
    ifo2 = Detector(det2)

    # Cut ft-map from det1 to the cluster dimensions
    start = ftmap1.xspan[0]
    stop = ftmap1.xspan[1]
    fmin = ftmap1.yspan[0]
    fmax = ftmap1.yspan[1]

    cut_ftmap = ftmap2.crop(start, stop)
    cut_ftmap = cut_ftmap.crop_frequencies(fmin, fmax)

    # Compute coherence
    trigger = build_coherent_trigger(ftmap1, cut_ftmap, ifo1, ifo2, p)

    print('Stage 2 done. Coherent trigger has statistic ' + str(trigger['p_lambda']) + '.')

    return trigger

def build_coherent_trigger(ftmap1, ft_map2, det1, det2, p, shift=None):
    """Computes the coherent SNR and p_lambda statistic for a given cluster.
    Parameters
    ----------
    ftmap1 : 'Spectrogram'
        ft-map from det1 - containing the cluster
    ftmap2 : 'Spectrogram'
        corresponding ft-map from det2
    det1 : 'Detector'
        Detector 1
    det2 : 'Detector'
        Detector 2
    p : 'dict'
        Parameters
    shift : 'int'
        Number of time bins to shift the data (for mini-lags)
    Return
    ----------
    trigger : 'dict'
        Dictionnary containing coherent trigger informations
    """

    if shift != None:
        ftmap2 = np.roll(ft_map2, shift, axis=0)
    else:
        ftmap2 = ft_map2
    ftmap2 = ftmap2.crop(ftmap1.xspan[0], ftmap1.xspan[1])


    Y1 = ftmap1.value # sparse array
    Y2 = ftmap2.value
    Y2[Y1==0] = 0
    npix = len(Y1[Y1 !=0].flatten())
    snr1 = np.sum(np.abs(Y1)**2)
    snr2 = np.sum(np.abs(Y2)**2)

    if snr2 == 0:
        print('Data from det2 has been notched.')
        return null_trigger
    # Compute single-detector SNRfracs
    energy_per_dt1 = np.mean(np.abs(Y1), axis=1)
    snrfrac1 = np.max(energy_per_dt1) / np.sum(energy_per_dt1)

    energy_per_dt2 = np.mean(np.abs(Y2), axis=1)
    snrfrac2 = np.max(energy_per_dt2) / np.sum(energy_per_dt2)

    N_pos = p['N_SKY_POSITION']

    print('Initiate loop on ' + str(N_pos) + ' random sky positions')

    if p['RA'] == 'random':
        ra = np.random.random(N_pos) * 24
    else:
        ra = [p['RA']]

    if p['DEC'] == 'random':
        dec = (180 / np.pi) * (np.arccos(1-2*np.random.random(N_pos)) - np.pi/2)
    else:
        dec = [p['DEC']]

    snr_max = np.NINF
    Lambda = np.NINF
    i=0
    e1_0 = 0
    e2_0 = 0
    RA = np.nan
    DEC = np.nan
    e1_0 = np.nan
    e2_0 = np.nan
    for r, d in zip(ra, dec):
        i+=1

        snr, l, e1_null, e2_null = compute_coherence(ftmap1, ftmap2, det1, det2, r, d)
        if snr > snr_max :
            snr_max = snr
            Lambda = l
            RA = r
            DEC = d
            e1_0 = e1_null
            e2_0 = e2_null

    trigger = {'p_lambda':-np.log10(np.abs(1-Lambda)),
               'snr':snr_max,
               'snr1':snr1,
               'snr2':snr2,
               'start':ftmap1.xspan[0],
               'stop':ftmap1.xspan[1],
               'fmin':ftmap1.yspan[0],
               'fmax':ftmap1.yspan[1],
               'ra':RA,
               'dec':DEC,
               'det1':det1.name,
               'det2':det2.name,
               'npix':npix,
               'e1_null':e1_0,
               'e2_null':e2_0,
               'snrfrac1' : snrfrac1
               }

    return trigger



def compute_coherence(ftmap1, ftmap2, det1, det2, ra, dec, return_ftmap=False):
    """Computes the coherent SNR and p_lambda statistic for a given cluster and sky position.
    Parameters
    ----------
    ftmap1 : 'Spectrogram'
        ft-map reconstructed from the cluster pixels
    ftmap2 : 'Spectrogram'
        ft-map from det2
    det1 : 'Detector'
        Detector 1
    det2 : 'Detector'
        Detector 2
    ra : 'float'
        Right ascension (in hours)
    dec : 'float'
        Declination (in degrees)
    return_ftmap : 'bool', optional
        If true the function returns the coherent ftmap for that trigger instead of its stats.
    """

    Y1 = ftmap1.value
    Y2 = ftmap2.value
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    t = ftmap1.times.value
    f = ftmap1.frequencies.value

    # Compute the filter function Q
    Tau = det1.compute_delay(t, ra, dec) - det2.compute_delay(t,ra,dec)
    F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
    F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    Epsilon = (0.5 * (F1_p * F2_p + F1_x * F2_x))
    Epsilon = np.diag(1/Epsilon)

    phase = np.outer(Tau , f) #2d array
    Q = np.dot(Epsilon, np.exp(-2  * np.pi * phase * 1j))
    Y = np.real(Q*Y1*np.conj(Y2))

    sigma = np.abs(Q)
    sigma[Y==0] = 1 # Avoid dividing by zero
    if return_ftmap == True:
        trigger = Spectrogram( Y / sigma, times = ftmap1.times, frequencies = ftmap1.frequencies)
        return trigger

    P1 = np.abs(Y1)**2
    P2 = np.abs(Y2)**2

    En1 = -(P1 - Y/sigma)
    En2 = -(P2 - Y/sigma)
    snr = np.sum(Y/sigma)
    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)

    Lambda = np.abs(snr) / (snr + remaining_power)

    return snr, Lambda, np.sum(En1) / np.sum(P1), np.sum(En2) / np.sum(P2)


#- All functions after are deprecated -#

def compute_coherence_old(Y1, Y2, det1, det2, ra, dec, return_trigger=False):
    """Computes the coherent SNR and p_lambda statistic for a given cluster and sky position.

    Parameters
    ----------
    ftmap1 : 'Spectrogram'
        ft-map from det1
    ftmap1 : 'Spectrogram'
        ft-map reconstructed from the cluster pixels
    det1 : 'Detector'
        Detector 1
    det2 : 'Detector'
        Detector 2
    ra : 'float'
        Right ascension (in hours)
    dec : 'float'
        Declination (in degrees)

    """

    Y2[Y1==0] = 0
    t = ftmap1.times.value
    f = ftmap1.frequencies.value

    # Compute the filter function Q
    Tau = det1.compute_delay(t, ra, dec) - det2.compute_delay(t,ra,dec)
    F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
    F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    Epsilon = (0.5 * (F1_p * F2_p + F1_x * F2_x))
    Epsilon = np.diag(1/Epsilon)


    phase = np.outer(Tau , f) #2d array
    Q = np.dot(Epsilon, np.exp(-2  * np.pi * phase * 1j))
    Y = np.real(Q*Y1*np.conj(Y2))
    sigma = np.abs(Q)

    P1 = np.abs(Y1)**2

    Y1[np.where(Y2 == 0)] = 0
    P2 = np.abs(Y2)**2

    En1 = P1 - Y
    En2 = P2 - Y
    snr = np.sum(Y/sigma)

    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)

    Lambda = snr / (snr + remaining_power)

    if return_trigger == True:
        trig = Spectrogram(Y,t0 = ftmap1.t0, dt=ftmap1.dt, f0=ftmap1.f0, df=ftmap1.df)
        return trig

    return snr, Lambda


# TESTED OK
def compute_coherence3(ftmap1, ftmap2, det1, det2, ra, dec, return_trigger=False):
    """Computes the coherent SNR and p_lambda statistic for a given cluster and sky position.

    Parameters
    ----------
    ftmap1 : 'Spectrogram'
        ft-map from det1
    ftmap1 : 'Spectrogram'
        ft-map reconstructed from the cluster pixels
    det1 : 'Detector'
        Detector 1
    det2 : 'Detector'
        Detector 2
    ra : 'float'
        Right ascension (in hours)
    dec : 'float'
        Declination (in degrees)

    """

    Y1 = ftmap1.value
    Y2 = ftmap2.value
    Y2[Y1==0] = 0
    t = ftmap1.times.value
    f = ftmap1.frequencies.value

    # Compute the filter function Q
    Tau = det1.compute_delay(t, ra, dec) - det2.compute_delay(t,ra,dec)
    F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
    F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    Epsilon = (0.5 * (F1_p * F2_p + F1_x * F2_x))
    Epsilon = np.diag(1/Epsilon)


    phase = np.outer(Tau , f) #2d array
    Q = np.dot(Epsilon, np.exp(-2  * np.pi * phase * 1j))
    Y = np.real(Q*Y1*np.conj(Y2))
    sigma = np.abs(Q)

    P1 = np.abs(Y1)**2

    Y1[np.where(Y2 == 0)] = 0
    P2 = np.abs(Y2)**2

    En1 = P1 - Y
    En2 = P2 - Y
    snr = np.sum(Y/sigma)

    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)

    Lambda = snr / (snr + remaining_power)

    if return_trigger == True:
        trig = Spectrogram(Y,t0 = ftmap1.t0, dt=ftmap1.dt, f0=ftmap1.f0, df=ftmap1.df)
        return trig

    return snr, Lambda

def compute_coherence2(ftmap1, ftmap2, det1, det2, ra, dec, return_trigger=False):
    """Computes the coherent SNR and p_lambda statistic for a given cluster and sky position.

    Parameters
    ----------
    ftmap1 : 'Spectrogram'
        FT-map reconstructed from the cluster pixels.
    ftmap2 : 'Spectrogram'
        FT-map from the second interferometer.
    det1 : 'Detector'
        Detector from which the cluster was built.
    det2 : 'Detector'
        Detector with which the coherence will be computed.
    ra : 'float'
        Right ascension (in hours).
    dec : 'float'
        Declination (in degrees).

    """
    Y1 = ftmap1.value
    Y2 = ftmap2.value

    t = ftmap1.times.value
    f = ftmap1.frequencies.value

    # Compute the filter function Q
    Tau = det1.compute_delay(t, ra, dec) - det2.compute_delay(t,ra,dec)
    F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
    F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    Epsilon = (0.5 * (F1_p * F2_p + F1_x * F2_x))
    Epsilon = np.diag(1/Epsilon)

    phase = np.outer(Tau , f) #2d array

    Q = np.dot(Epsilon, np.exp(-2  * np.pi * phase * 1j))
    Y = np.real(Q*Y1*np.conj(Y2))
    sigma = np.abs(Q)

    P1 = np.abs(Y1)**2

    Y2[np.where(Y1 == 0)] = 0
    P2 = np.abs(Y2)**2

    En1 = P1 - Y
    En2 = P2 - Y
    snr = np.sum(Y/sigma)

    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)

    Lambda = snr / (snr+remaining_power)

    if return_trigger == True:
        trig = Spectrogram(Y,t0 = ftmap1.t0, dt=ftmap1.dt, f0=ftmap1.f0, df=ftmap1.df)
        return trig
    return snr, Lambda


    # Polarization
#    psi = 0.0
#    iota = 0.0
#
#    a_p = (1 + np.cos(iota)**2) / 2
#    a_x = np.cos(iota)
#
#    term1 = (F1_p * F2_p) * (a_p**2 * np.cos(2*psi)**2 + a_x**2 * np.sin(2*psi)**2)
#    term2 = (F1_p * F2_x + F1_x * F2_p)*(a_p**2 - a_x**2) * np.cos(2*psi)*np.sin(2*psi)
#    term3 = (F1_x*F2_x) * (a_p**2 * np.sin(2*psi)**2 + a_x**2 * np.cos(2*psi)**2)
#    term4 = a_p * a_x *(F1_x * F2_p - F1_p* F2_x)
#
#    eta = np.angle(term1+term2+term3+term4*1j)/(a_p**2 + a_x**2)
#    eps = np.abs(term1+term2+term3+term4*1j)/(a_p**2 + a_x**2)
    #Epsilon = np.diag(1/eps)


