#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions related to stage2 (Cross-correlation step).
"""

import os
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat

import numpy as np
from gwpy.spectrogram import Spectrogram

from pystampas.detectors import Detector
from pystampas.preproc import save_spectrogram
# Comment ok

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
           'snrfrac1' : 0,
           }

def stage2_with_minilags(ftmap1, ftmap2, ifo1, ifo2, p):
    """Run stage 2 for one ft-map and one cluster and performs minilags (used for BKG analysis).
    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 - contains the cluster.
    ftmap2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2.
    ifo1 : str
        Name of detector 1.
    ifo2 : str
        Name of detector 2.
    p : dict
        Dictionary of parameters.

    Return
    ------
    trigger : list of dict
        List of dictionnaries containing triggers caracteristics.

    Notes
    -----
    Mini-lags are performed by shifting 'ftmap2' circularly over its time axis.
    """

    print('Running stage 2 for one ft-map and one cluster...')

    # Create Detector objects
    det1 = Detector(ifo1)
    det2 = Detector(ifo2)
    # Cut ft-map from det2 to the cluster dimensions
    fmin = ftmap1.yspan[0]
    fmax = ftmap1.yspan[1]

    new_ftmap2 = ftmap2.crop_frequencies(fmin, fmax)
    
    # Prepare minilags
    # 1 minilag consists in shifting the time axis of the second ft-map by a small amount of time.

    n_pix = int(p['MINILAG_DT'] / ftmap1.dt.value)    # Number of pixels to shift for one minilag
    n_minilags = int(p['MAP_DUR'] / p['MINILAG_DT'])
    triggers = [dict]*n_minilags

    pix_shift = np.arange(0, n_minilags, 1) *  n_pix
    # 'pix_shift' is the number of pixels by which the time axis is shifted for each mini-lag
    # e.g : 512s map / 16 s minilag / 0.25s delta t
    # -> lag = 64 pixels, n_minilags = 32, shift = [0, 64, 128, ..., (64*31)]


    # Use parallel processing to perform mini-lags
    with ProcessPoolExecutor() as executor:
        trigger = executor.map(build_coherent_trigger, repeat(ftmap1), repeat(new_ftmap2), repeat(det1)\
                               , repeat(det2), repeat(p), pix_shift)

    for i, tr in enumerate(trigger):
        triggers[i] = tr

    return triggers

def stage2_without_minilag(ftmap1, ftmap2, ifo1, ifo2, p):
    """Run stage 2 for one ft-map and one cluster.

    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 - contains the cluster.
    ftmap2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2.
    ifo1 : str
        Name of detector 1.
    ifo2 : str
        Name of detector 2.
    p : dict
        Dictionary of parameters.

    Return
    ------
    trigger : dict
        Dictionary containing the trigger caracteristics.
    """

    print('Running stage 2 for one ft-map and one cluster.')

    # Create Detector objects
    det1 = Detector(ifo1)
    det2 = Detector(ifo2)

    # Cut ft-map from det1 to the cluster dimensions
    start = ftmap1.xspan[0]
    stop = ftmap1.xspan[1]
    fmin = ftmap1.yspan[0]
    fmax = ftmap1.yspan[1]

    cut_ftmap = ftmap2.crop(start, stop)
    cut_ftmap = cut_ftmap.crop_frequencies(fmin, fmax)

    # Compute coherence
    trigger = build_coherent_trigger(ftmap1, cut_ftmap, det1, det2, p)

    print('Stage 2 done. Coherent trigger has statistic ' + format(trigger['p_lambda'], '.2f') + '.')

    return trigger

def build_coherent_trigger(ftmap1, ft_map2, det1, det2, p, shift=0):
    """Computes the coherent SNR and p_lambda statistic for a given cluster.

    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 - contains the cluster.
    ft_map2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2.
    det1 : pystampas.detectors.Detector
        Detector 1.
    det2 : pystampas.detectors.Detector
        Detector 2.
    p : dict
        Dictionary of parameters.
    Return
    ----------
    trigger : 'dict'
        Dictionnary containing coherent trigger informations
    """

    # Shift time axis of ftmap2 by 'shift' to do a mini-lag
    ftmap2 = np.roll(ft_map2, shift, axis=0)
    
    ftmap2.t0 = ftmap1.t0
    ftmap2 = ftmap2.crop(ftmap1.xspan[0], ftmap1.xspan[1])

    Y1 = ftmap1.value # sparse array
    Y2 = ftmap2.value
    Y2[Y1==0] = 0
    npix = len(Y1[Y1 !=0].flatten())
    snr1 = np.sum(np.abs(Y1)**2)
    snr2 = np.sum(np.abs(Y2)**2)

    if snr2 == 0:
        print('Data from det2 has been notched.')
        trigger = null_trigger
        trigger['lag_start'] = ftmap2.xspan[0]
        trigger['minilag'] = int(shift*ftmap1.dt.value)
        trigger['ftmap'] = 'unsaved'
        trigger['ftmap1'] = 'unsaved'
        trigger['ftmap2'] = 'unsaved'

        return trigger

    # Compute single-detector SNRfracs
    energy_per_dt1 = np.sort(np.sum(np.abs(Y1), axis=1) / np.sum(np.abs(Y1)))
    n_bins = int(1 / ftmap1.dt.value)
    snrfrac1 = np.sum(energy_per_dt1[-n_bins:])

    N_pos = p['N_SKY_POSITION']

    # Generate random sky positions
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

        snr, l, e1_null, e2_null = compute_coherence(ftmap1, ftmap2, det1, det2, r, d, p)
        if snr > snr_max :
            snr_max = snr
            Lambda = l
            RA = r
            DEC = d
            e1_0 = e1_null
            e2_0 = e2_null

    trigger = {'p_lambda': -np.log10(np.abs(1 - Lambda)), #-np.log10(np.abs(1-Lambda)),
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
               'snrfrac1' : snrfrac1,
               'start_lag' : ftmap2.xspan[0],
               'minilag' : int(shift*ftmap1.dt.value/p.get('MINILAG_DT', 1)),
               'ftmap' : 'unsaved',
               'ftmap1' : 'unsaved',
               'ftmap2' : 'unsaved'
               }

    if snr_max == np.NINF:
        trigger['p_lambda'] = np.NINF

    # Plot coherent and single-ifo ftmaps if requested
    if p.get('SAVE_COHERENT_FTMAPS', False) == True and trigger['p_lambda'] > p.get('SAVE_THR', 2.9):

        coherent_ftmap = compute_coherence(ftmap1, ftmap2, det1, det2, RA, DEC, p, return_ftmap=True)
        filename = 'trigger_' + det1.name + '_' + str(ftmap1.t0.value) + '_' + det2.name + \
        '_minilag' + str(trigger['minilag']) + '_' + format(trigger['p_lambda'], '.2f')

        filename1 = 'trigger_ifo1_' + det1.name + '_' + str(ftmap1.t0.value) + '_' + det2.name + \
        '_minilag' + str(trigger['minilag']) + '_' + format(trigger['p_lambda'], '.2f')

        filename2 = 'trigger_ifo2_' + det1.name + '_' + str(ftmap1.t0.value) + '_' + det2.name + \
        '_minilag' + str(trigger['minilag']) + '_' + format(trigger['p_lambda'], '.2f')


        savepath = p['FTMAPS_DIR']
        os.makedirs(savepath, exist_ok=True)
        trigger['ftmap'] = savepath + '/' + filename
        trigger['ftmap1'] = savepath + '/' + filename1
        trigger['ftmap2'] = savepath + '/' + filename2

        save_spectrogram(coherent_ftmap, savepath + '/' + filename)
        save_spectrogram(ftmap1, savepath + '/' + filename1)
        save_spectrogram(ftmap2, savepath + '/' + filename2)

    return trigger



def compute_coherence(ftmap1, ftmap2, det1, det2, ra, dec, p, return_ftmap=False):
    """Computes the coherent statistic for a trigger and a given sky position.

    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 - contains the cluster.
    ft_map2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2.
    det1 : pystampas.detectors.Detector
        Detector 1.
    det2 : pystampas.detectors.Detector
        Detector 2.
    ra : float
        Right ascension [Hr].
    dec : float
        Declination [deg].
    return_ftmap : bool, optional
        Wether return the coherent ft-map or just the trigger caracteristics.
    p : dict
        Dictionary of parameters.

    Return
    ------
    snr : float
        SNR_Gamma of the trigger
    Lambda : float
        lambda statistic of the trigger.
    e1_null : float
        Residual energy in detector 1.
    e1_null : float
        Residual energy in detector 2.
    """

    Y1 = ftmap1.value
    Y2 = ftmap2.value
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    t = ftmap1.times.value
    f = ftmap1.frequencies.value

    # Compute the filter function Q
    if p.get('FIXED_ANTENNA_PATTERN', False) == True:
        t0 = p['T0']
        Tau = det2.compute_delay(t0, ra, dec) - det1.compute_delay(t0,ra,dec)
        F1_p, F1_x = det1.compute_antenna_factor(t0, ra, dec)
        F2_p, F2_x = det2.compute_antenna_factor(t0, ra, dec)

    else:
        Tau = det2.compute_delay(t, ra, dec) - det1.compute_delay(t,ra,dec)
        F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
        F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    
    Epsilon = (0.5 * (F1_p * F2_p + F1_x * F2_x))
    if isinstance(Epsilon, float) == True:
        Epsilon = np.repeat(Epsilon, len(t))
    Epsilon = np.diag(1/Epsilon)

    if isinstance(Tau, float) == True:
        Tau = np.repeat(Tau, len(t))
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

    En1 = np.abs(P1 - Y/sigma)
    En2 = np.abs(P2 - Y/sigma)
    snr = np.sum(Y/sigma)
    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)
    #test = (1/np.sqrt(2*np.pi*0.5**2))* np.exp(-(remaining_power / 0.5)**2)
    Lambda = snr / (snr + remaining_power)

    e1_null = np.sum(En1) / np.sum(P1)
    e2_null = np.sum(En2) / np.sum(P2)

    return snr, Lambda, e1_null, e2_null
