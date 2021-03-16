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

null_trigger = {'p_lambda': np.nan,
           'snr': np.nan,
           'snr1':np.nan,
           'snr2':np.nan,
           'start':np.nan,
           'stop':np.nan,
           'fmin':np.nan,
           'fmax':np.nan,
           'tau' :0,
           'det1':None,
           'det2':None,
           'npix':0,
           'e1_null':np.nan,
           'e2_null':np.nan,
           'snrfrac1' : np.nan
           }

def crop_ftmap(ftmap, ftmap_model):
    t = ftmap.times.value
    start = ftmap_model.xspan[0]
    stop = ftmap_model.xspan[1]
    cut_ftmap = np.copy(ftmap)
    if len(t) > 1:
        cut_ftmap = cut_ftmap.crop(start, stop)
    elif len(t) == 1:
        idx = int((t - ftmap_model.t0.value) / ftmap_model.dt.value)
        data = ftmap[idx, :]
        data = data.reshape((1, len(ftmap.frequencies.value)))
        cut_ftmap = Spectrogram(data, times=ftmap_model.times, frequencies=ftmap.frequencies)

def crop_ftmap_frequencies(ftmap, ftmap_model):
    f = ftmap.times.value
    fmin = ftmap_model.yspan[0]
    fmax = ftmap_model.yspan[1]
    cut_ftmap = np.copy(ftmap)
    if len(f) > 1:
        cut_ftmap = cut_ftmap.crop_frequencies(fmin, fmax)
    elif len(f) == 1:
        idx = int((f - ftmap_model.f0.value) / ftmap_model.df.value)
        data = ftmap[:, idx]
        data = data.reshape((len(ftmap.times.value), 1))
        cut_ftmap = Spectrogram(data, times=ftmap.times, frequencies=ftmap_model.frequencies)



def stage2_with_minilags(ftmap1, ftmap2, ifo1, ifo2, p):
    """Run stage 2 (coherent analysis) for one cluster and and do minilags.
    
    Cluster's pixels are cross-correlated with counterparts in the other detector to produce a
    coherent statistic p_lambda.
    
    Minilags consist in shifting the time axis of the second ftmap to simulate more background.
    
    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 which contains the cluster
    ftmap2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2
    ifo1 : str
        Name of detector 1
    ifo2 : str
        Name of detector 2
    p : dict
        Parameters dictionary

    Return
    ------
    trigger : [dict]
        List of dictionnaries containing triggers characteristics.

    Notes
    -----
    Mini-lags are performed by shifting 'ftmap2' circularly over its time axis.
    """

    print('Run stage 2 with minilags...')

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


    # Use parallel processing to perform mini-lags more efficiently
    with ProcessPoolExecutor() as executor:
        trigger = executor.map(build_coherent_trigger, repeat(ftmap1), repeat(new_ftmap2), repeat(det1)\
                               , repeat(det2), repeat(p), pix_shift)

    for i, tr in enumerate(trigger):
        triggers[i] = tr

    return triggers

def stage2_without_minilag(ftmap1, ftmap2, ifo1, ifo2, p):
    """Run stage 2 (coherent analysis) for one cluster.
    
    Same function than 'stage2_with_minilags' but returns only one trigger.
    
    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 which contains the cluster
    ftmap2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2
    ifo1 : str
        Name of detector 1
    ifo2 : str
        Name of detector 2
    p : dict
        Parameters dictionary

    Return
    ------
    trigger : dict
        Dictionnary containing trigger characteristics.
    """

    print('Run stage 2...')

    # Create Detector objects
    det1 = Detector(ifo1)
    det2 = Detector(ifo2)

    # Cut ft-map from det1 to the cluster dimensions

    cut_ftmap = crop_ftmap(ftmap2, ftmap1)
    cut_ftmap = crop_ftmap_frequencies(cut_ftmap, ftmap1)
        
    # Compute coherence
    trigger = build_coherent_trigger(ftmap1, cut_ftmap, det1, det2, p)

    print('Stage 2 done. Coherent trigger has statistic ' + format(trigger['p_lambda'], '.2f') + '.')

    return trigger

def build_coherent_trigger(ftmap1, ft_map2, det1, det2, p, shift=0):
    """Build a coherent trigger from single-detector pixels.

    Compute the pixels' coherent SNR and global detection statistics using a filter
    function 'Q' that takes accounts of antenna patterns, time delay between detectors and
    (optionally) polarization state of the source.
    Two types of search are implemented : 
        all-sky : loop over phase factors (sky positions) to maximize SNR_gamma.
        targeted : fix the values of the filter so they  correspond to a given source. It is also 
        possible to fix the polarization state of the source.

    Parameters
    ----------
    ftmap1 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 1 which contains the cluster
    ft_map2 : gwpy.spectrogram.Spectrogram
        Ft-map from detector 2 - cropped to the frequency range of 'ftmap1'
    det1 : pystampas.detectors.Detector
        Detector 1
    det2 : pystampas.detectors.Detector
        Detector 2
    p : dict
        Parameters dictionnary
    Return
    ----------
    trigger : 'dict'
        Dictionnary containing coherent trigger informations
    """

    # Shift time axis of ftmap2 by 'shift' to do a mini-lag if requested
    ftmap2 = np.roll(ft_map2, shift, axis=0)
    
    ftmap2.t0 = ftmap1.t0
    ftmap2 = ftmap2.crop(ftmap1.xspan[0], ftmap1.xspan[1])

    Y1 = ftmap1.value 
    Y2 = ftmap2.value
    if Y2.shape != Y1.shape:
        # Can happen for clusters that spread over only one frequency or time bin
        print('Reshaping ft-map 2 ' + str(Y2.shape) + ' to match ft-map 1 ' + str(Y1.shape))
        Y2 = Y2.reshape(Y1.shape)
    
    # Set value of pixels to 0 when there is no coincident data (pixel notched or outside the cluster)
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    npix = len(Y1[Y1 !=0].flatten())
    snr1 = np.sum(np.abs(Y1)**2)
    snr2 = np.sum(np.abs(Y2)**2)

    if snr2 == 0:
        print('Data from det2 has been completely notched (most probably because of frequency \
notch or gating. A null trigger is generated instead')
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

    # Select search method - all sky or targeted (fixed sky position)

    # Note : 'ALL_SKY_SEARCH' takes precedence over 'FIXED_SKY_POSITION' if both are set to True     
    if p.get('ALL_SKY_SEARCH', False) == True:
        
        # Loop over 'N_tries' values of tau from 0 to 1 / fmax
        # Choose value that maximizes SNR_gamma
        N_tries = p.get('N_TRIES', 100)
        print('Loop over ' + str(N_tries) + ' time delays')
        
        # TODO : set range of delays according to detectors' location (+/- Distance / c)
        taus = np.random.random(N_tries) * 0.02 - 0.01
        
        snr_max = np.NINF
        p_Lambda = np.NINF
        i=0
        e1_0 = 0
        e2_0 = 0
        TAU = np.nan
        e1_0 = np.nan
        e2_0 = np.nan
        for tau in taus:
            i+=1
    
            snr, pl, e1_null, e2_null = compute_coherence_allsky(ftmap1, ftmap2, det1, det2, \
                                                                       tau)
            if snr > snr_max :
                snr_max = snr
                p_Lambda = pl
                TAU = tau
                e1_0 = e1_null
                e2_0 = e2_null

        if snr_max == np.NINF:
            trigger['p_lambda'] = np.NINF

        coherent_ftmap = compute_coherence_allsky(ftmap1, ftmap2, det1, det2, TAU, return_ftmap=True)


    elif p.get('FIXED_SKY_POSITION', False) == True:
        # Test only one sky position
        ra = p['RA']
        dec = p['DEC']
        t0 = p['T0']
        TAU = 0 # Not used in targeted searches
        if p.get('USE_POLARIZED_FILTER', False) == True:
            iota = p['IOTA']
            psi = p['PSI']
            
            snr_max, p_Lambda, e1_0, e2_0 = apply_polarized_filter(ftmap1, ftmap2, det1, det2, t0,\
                                                           ra, dec, iota, psi)
            coherent_ftmap = apply_polarized_filter(ftmap1, ftmap2, det1, det2, t0, \
                                               ra, dec, iota, psi, return_ftmap=True)

        else:
            
            snr_max, p_Lambda, e1_0, e2_0 = apply_unpolarized_filter(ftmap1, ftmap2, det1, det2, t0,\
                                               ra, dec)
            coherent_ftmap = apply_unpolarized_filter(ftmap1, ftmap2, det1, det2, t0, \
                                   ra, dec, return_ftmap=True)


    # Save coherent trigger characteristics        
    trigger = {'p_lambda': p_Lambda,
               'snr':snr_max,
               'snr1':snr1,
               'snr2':snr2,
               'start':ftmap1.xspan[0],
               'stop':ftmap1.xspan[1],
               'fmin':ftmap1.yspan[0],
               'fmax':ftmap1.yspan[1],
               'det1':det1.name,
               'det2':det2.name,
               'tau' : TAU,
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


    # Plot coherent and single-ifo ftmaps if requested
    if p.get('SAVE_COHERENT_FTMAPS', False) == True and trigger['p_lambda'] >= p.get('SAVE_THR', 2.9):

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

def compute_coherence_allsky(ftmap1, ftmap2, det1, det2, tau, return_ftmap=False):
    """Computes the coherent statistics for a trigger and a given time delay 'tau'.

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
    tau : float
        Time delay between detectors. 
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

    Y1 = ftmap1.value
    Y2 = ftmap2.value
    if Y2.shape != Y1.shape:
        # Can happen for clusters that spread over only one frequency or time bin
        # Shape (n,) instead of (n,1)
        print('Reshaping ft-map 2 ' + str(Y2.shape) + ' to match ft-map 1 ' + str(Y1.shape))
        Y2 = Y2.reshape(Y1.shape)
    
    # Set value of pixels to 0 when there is no coincident data (pixel notched or outside the cluster)
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    t = ftmap1.times.value
    f = ftmap1.frequencies.value

    freqs = np.repeat(f[np.newaxis, :], len(t), axis=0)
    phase = freqs * tau
    Q = np.exp(2  * np.pi * phase * 1j)
    snr = np.real(Q * np.conj(Y1) * Y2)

    if return_ftmap == True:
        trigger = Spectrogram(snr, times = ftmap1.times, frequencies = ftmap1.frequencies)
        return trigger

    P1 = np.abs(Y1)**2
    P2 = np.abs(Y2)**2

    En1 = np.abs(P1 - snr)
    En2 = np.abs(P2 - snr)
    snr_gamma = np.sum(snr)
    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)
    Lambda = snr_gamma / (snr_gamma + remaining_power)
    p_Lambda = -np.log10(np.abs(1-Lambda))

    e1_null = np.sum(En1) / np.sum(P1)
    e2_null = np.sum(En2) / np.sum(P2)

    return snr_gamma, p_Lambda, e1_null, e2_null

def apply_polarized_filter(ftmap1, ftmap2, det1, det2, t0, ra, dec, iota, psi, return_ftmap=False):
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
        
    Y1 = ftmap1.value
    Y2 = ftmap2.value
    
    Y1 = ftmap1.value
    Y2 = ftmap2.value
    if Y2.shape != Y1.shape:
        # Can happen for clusters that spread over only one frequency or time bin
        # Shape (n,) instead of (n,1)
        print('Reshaping ft-map 2 ' + str(Y2.shape) + ' to match ft-map 1 ' + str(Y1.shape))
        Y2 = Y2.reshape(Y1.shape)
    
    # Set value of pixels to 0 when there is no coincident data (pixel notched or outside the cluster)
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    
    t = ftmap1.times.value
    f = ftmap1.frequencies.value
    
    # Compute the polarized filter function Q
    ap = 0.5 * (1 + np.cos(iota)**2)
    ax = np.cos(iota)
    
    cpsi = np.cos(2 * psi)
    spsi = np.sin(2 * psi)
    
    F1p, F1x = det1.compute_antenna_factor(t0, ra, dec)
    F2p, F2x = det2.compute_antenna_factor(t0, ra, dec)

    epsilon_IJ = F1p * F2p * (ap**2 * cpsi**2 + ax**2 * spsi**2) + \
                 F1x * F2x * (ap**2 * spsi**2 + ax**2 * cpsi**2) + \
                 (F1p * F2x + F1x * F2p) * (ap**2 - ax**2) * (cpsi * spsi) + \
                 (F1x * F2p - F1p * F2x) * ap * ax * 1j
    #epsilon_IJ = np.repeat(epsilon_IJ, len(t))
    epsilon_IJ = epsilon_IJ / (ap**2 + ax**2)
    epsilon_IJ = np.repeat(epsilon_IJ, len(t))
    epsilon_II = F1p * F1p * (ap**2 * cpsi**2 + ax**2 * spsi**2) + \
             F1x * F1x * (ap**2 * spsi**2 + ax**2 * cpsi**2) + \
             (F1p * F1x + F1x * F1p) * (ap**2 - ax**2) * (cpsi * spsi) + \
             (F1x * F1p - F1p * F1x) * ap * ax * 1j
    epsilon_II = epsilon_II / (ap**2 + ax**2)

    epsilon_JJ = F2p * F2p * (ap**2 * cpsi**2 + ax**2 * spsi**2) + \
         F2x * F2x * (ap**2 * spsi**2 + ax**2 * cpsi**2) + \
         (F2p * F2x + F2x * F2p) * (ap**2 - ax**2) * (cpsi * spsi) + \
         (F2x * F2p - F2p * F2x) * ap * ax * 1j
    epsilon_JJ = epsilon_JJ / (ap**2 + ax**2)

    
    Tau = det2.compute_delay(t0, ra, dec) - det1.compute_delay(t0, ra,dec)
    Tau = np.repeat(Tau, len(t))
    eta = -np.angle(epsilon_IJ)
    rho = np.diag(np.abs(epsilon_IJ))
    
    phase_delay = np.outer(Tau , f) #2d array
    phase_pol = np.repeat(eta[:, np.newaxis], len(f), axis=1)
    
    Q = np.dot(rho, np.exp(2  * np.pi * phase_delay * 1j + phase_pol * 1j))

    # GW power estimator
    Y = np.real(Q * np.conj(Y1) * Y2)
    sigma = np.abs(Q)
    sigma[Y==0] = 1 # Avoid dividing by zero

    snr = Y / sigma
    if return_ftmap == True:
        trigger = Spectrogram(snr, times = ftmap1.times, frequencies = ftmap1.frequencies)
        return trigger

    P1 = np.abs(Y1)**2
    P2 = np.abs(Y2)**2

    En1 = np.abs(P1 - snr)
    En2 = np.abs(P2 - snr)
    snr_gamma = np.sum(snr)
    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)
    Lambda = snr_gamma / (snr_gamma + remaining_power)
    p_Lambda = -np.log10(np.abs(1-Lambda))

    e1_null = np.sum(En1) / np.sum(P1)
    e2_null = np.sum(En2) / np.sum(P2)

    return snr_gamma, p_Lambda, e1_null, e2_null


def apply_unpolarized_filter(ftmap1, ftmap2, det1, det2, t0, ra, dec, return_ftmap=False):
    """Computes coherent statistics for a trigger and a given sky position, assuming the signal is
    unpolarized.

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
    
    Y1 = ftmap1.value
    Y2 = ftmap2.value
    if Y2.shape != Y1.shape:
        # Can happen for clusters that spread over only one frequency or time bin
        # Shape (n,) instead of (n,1)
        print('Reshaping ft-map 2 ' + str(Y2.shape) + ' to match ft-map 1 ' + str(Y1.shape))
        Y2 = Y2.reshape(Y1.shape)
    
    # Set value of pixels to 0 when there is no coincident data (pixel notched or outside the cluster)
    Y2[Y1==0] = 0
    Y1[Y2==0] = 0
    
    t = ftmap1.times.value
    f = ftmap1.frequencies.value
    
    # Compute the polarized filter function Q
    
    F1p, F1x = det1.compute_antenna_factor(t0, ra, dec)
    F2p, F2x = det2.compute_antenna_factor(t0, ra, dec)

    Epsilon = (0.5 * (F1p * F2p + F1x * F2x))
    Epsilon = np.repeat(Epsilon, len(t))
    Epsilon = np.diag(1 / Epsilon)
    
    Tau = det2.compute_delay(t0, ra, dec) - det1.compute_delay(t0,ra,dec)
    Tau = np.repeat(Tau, len(t))

    phase_delay = np.outer(Tau , f) #2d array
    
    Q = np.dot(Epsilon, np.exp(2  * np.pi * phase_delay))
    # GW power estimator
    Y = np.real(Q * np.conj(Y1) * Y2)
    sigma = np.abs(Q)
    sigma[Y==0] = 1 # Avoid dividing by zero

    snr = Y / sigma
    if return_ftmap == True:
        trigger = Spectrogram(snr, times = ftmap1.times, frequencies = ftmap1.frequencies)
        return trigger

    P1 = np.abs(Y1)**2
    P2 = np.abs(Y2)**2

    En1 = np.abs(P1 - snr)
    En2 = np.abs(P2 - snr)
    snr_gamma = np.sum(snr)
    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)
    Lambda = snr_gamma / (snr_gamma + remaining_power)
    p_Lambda = -np.log10(np.abs(1-Lambda))

    e1_null = np.sum(En1) / np.sum(P1)
    e2_null = np.sum(En2) / np.sum(P2)

    return snr_gamma, p_Lambda, e1_null, e2_null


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
