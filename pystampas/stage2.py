#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:49:36 2019

@author: amacquet
"""
import numpy as np
import os
import sys
import time

from gwpy.spectrogram import Spectrogram

import pystampas.preproc as preproc
from pystampas.cluster import Trigger
from pystampas.loader import load_preproc
from pystampas.detectors import Detector

def crop_mresftmap(ftmaps, fmin, fmax):

    max_res = 2.0

    real_fmin = (fmin // max_res) * max_res
    real_fmax = (fmax // max_res) * max_res + max_res

    for i in range(6):
        ftmaps[i] = ftmaps[i].crop_frequencies(real_fmin, real_fmax)

    return ftmaps


def stage2_bkg(cl, det1, det2, lag_win, p):
    """Stage 1 for one window.
    Function used by BKG jobs (load preproc files from disk).
    """

    ifo1 = Detector(det1)
    ifo2 = Detector(det2)

    triggers = np.empty(0)

    # Load the time-shifted ft-map for det2
    preproc2 = load_preproc(det2, lag_win[0], lag_win[1], p)
    preproc2 = crop_mresftmap(preproc2, cl.fmin, cl.fmax)

    ft_map2 = preproc.concatenate_ftmaps(preproc2)
    clone = Spectrogram(ft_map2, t0=ft_map2.xspan[1], dt=ft_map2.dt, f0=ft_map2.f0, df=ft_map2.df)
    ft_map2 = ft_map2.append(clone)
    ftmap2 = ft_map2.crop_frequencies(cl.fmin, cl.fmax)

    # Reconstruct ft-map from cluster pixels
    ft_map1 = cl.reconstruct_ftmap()

    # Mini-lag
    n_minilag = int(p['MAP_DUR'] / p['MINI_LAG'])

    for i in range(n_minilag):
        start_ftmap2 = ftmap2.t0.value + i * p['MINI_LAG']
        stop_ftmap2 = start_ftmap2 + cl.duration
        ftmap22 = ftmap2.crop(start_ftmap2, stop_ftmap2)

        trigger = build_coherent_trigger(ft_map1, ftmap22, ifo1, ifo2, p)
        triggers = np.append(triggers, trigger)

    return triggers



def stage2_bkg2(clusters, det1, det2, p, window_index, lag, lag_win):
    """Stage 1 for one window.
    Function used by BKG jobs (load preproc files from disk).
    """
    print('Running stage 2 for ' + str(len(clusters)) + ' cluster(s) and lag' + str(lag) + '.')

    ifo1 = Detector(det1)
    ifo2 = Detector(det2)

    triggers = np.empty(0)

    # Load the time-shifted ft-map for det2
    t0 = time.clock()
    preproc2 = load_preproc(det2, lag_win[0], lag_win[1], p)
    t1 = time.clock()
    print('Load det 2 preproc time : ')
    print(t1 - t0)

    ft_map2 = preproc.concatenate_ftmaps(preproc2)
    t0 = time.clock()
    print('TIME : concatenate ftmaps : ')
    print(t0 - t1)
    clone = Spectrogram(ft_map2, t0=ft_map2.xspan[1], dt=ft_map2.dt, f0=ft_map2.f0, df=ft_map2.df)
    ft_map2 = ft_map2.append(clone)
    # Perform coherent analysis for each cluster
    for cl in clusters:
        # Reconstruct ft-map from cluster pixels
        t0 = time.clock()
        ft_map1 = cl.reconstruct_ftmap()
        t1 = time.clock()
        print('TIME : reconstruct ftmap')
        print(t1 - t0)
        # Mini-lag
        n_minilag = int(p['MAP_DUR'] / p['MINI_LAG'])

        for i in range(n_minilag):
            t00 = time.clock()
            start_ftmap2 = ft_map2.t0.value + i * p['MINI_LAG']
            stop_ftmap2 = start_ftmap2 + cl.duration
            ftmap2 = ft_map2.crop(start_ftmap2, stop_ftmap2)
            ftmap2 = ftmap2.crop_frequencies(cl.fmin, cl.fmax)

            trigger = build_coherent_trigger(ft_map1, ftmap2, ifo1, ifo2, p)
            triggers = np.append(triggers, trigger)
            t11 = time.clock()
            print('TIME : miniliag ' + str(i))
            print(t11 - t00)
    # Save triggers
    if p['SAVE_TRIGGER'] == True:

        folder = 'bkg/raw/LAG-' + str(lag)
        os.makedirs(folder, exist_ok=True)
        fname = folder + '/TRIGGERS-' + str(window_index) + '_' + str(lag) + '.txt'

        snrs = list(t.snr for t in triggers)
        lambdas = list(t.Lambda for t in triggers)
        starts = list(t.start for t in triggers)
        stops = list(t.stop for t in triggers)
        fmin = list(t.fmin for t in triggers)
        fmax = list(t.fmax for t in triggers)
        ras = list(t.ra for t in triggers)
        decs = list(t.dec for t in triggers)
        det1 = list(t.det1 for t in triggers)
        det2 = list(t.det2 for t in triggers)
        ilag = list(lag for t in triggers)
        win = list(window_index for t in triggers)
        data = np.array([snrs, lambdas, starts, stops, fmin, fmax, ras, decs, det1, det2, ilag, win])
        data = np.transpose(data)
        np.savetxt(fname, data, fmt='%s')

    return triggers

def stage2_inj(clusters, ft_maps, det1, det2, p):
    """Performs stage2 (coherent analysis) for one window and one detector pair."""

    print('Stage 2 for ' + str(len(clusters)) + ' clusters.')
    ifo1 = Detector(det1)
    ifo2 = Detector(det2)

    triggers = np.empty(0)

    # Perform coherent analysis for each cluster
    for cl in clusters:
        # Reconstruct ft-map for that cluster
        ft_map1 = cl.reconstruct_ftmap()
        ft_map2 = preproc.concatenate_ftmaps(ft_maps)
        ft_map2 = ft_map2.crop(start=cl.start, end=cl.stop)
        ft_map2 = ft_map2.crop_frequencies(low=cl.fmin, high=cl.fmax)

        if not ft_map1.is_compatible(ft_map2):
            print('Error in stage 2 : ft-maps are not compatible')
            sys.exit(1)

        # Build coherent trigger from cluster
        trigger = build_coherent_trigger(ft_map1, ft_map2, ifo1, ifo2, p)
        triggers = np.append(triggers, trigger)

    return triggers

def build_coherent_trigger(ftmap1, ftmap2, det1, det2, p):
    """Computes the coherent SNR and p_lambda statistic for a given cluster.

    Parameters
    ----------
    ftmap1 : 'Spectrogram'
        FT-map reconstructed from the cluster pixels.
    ftmap2 : 'Spectrogram'
        FT-map from the second interferometer.
    det1 : 'Detector'
        Detector from which the cluster was built.
    det2 : 'Detector'
        Detector with which the coherence will be computed
    p : 'dict'
        Parameters

    """

    N_pos = p['N_SKY_POSITION']

    if p['RA'] == 'random':
        ra = np.random.random(N_pos) * 24
    else:
        ra = p['RA']

    if p['DEC'] == 'random':
        dec = (180 / np.pi) * (np.arccos(1-2*np.random.random(N_pos)) - np.pi/2)
    else:
        dec = p['DEC']

    snr_max = np.NINF
    Lambda = np.NINF
    i=0
    for r, d in zip(ra, dec):
        i+=1

        snr, l = compute_coherence(ftmap1, ftmap2, det1, det2, r, d)
        if snr > snr_max :
            snr_max = snr
            Lambda = l
            RA = r
            DEC = d
    if snr_max > np.NINF:
        ft_map = compute_coherence(ftmap1, ftmap2, det1, det2, RA, DEC, return_trigger=True)
        trigger = Trigger(ft_map, snr_max, -np.log10(np.abs(1-Lambda)), RA, DEC, det1.name, det2.name)
        return trigger

    return

# TESTED OK
def compute_coherence(ftmap1, ftmap2, det1, det2, ra, dec, return_trigger=False):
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

    # Polarization
    psi = 0.0
    iota = 0.0

    a_p = (1 + np.cos(iota)**2) / 2
    a_x = np.cos(iota)

    term1 = (F1_p * F2_p) * (a_p**2 * np.cos(2*psi)**2 + a_x**2 * np.sin(2*psi)**2)
    term2 = (F1_p * F2_x + F1_x * F2_p)*(a_p**2 - a_x**2) * np.cos(2*psi)*np.sin(2*psi)
    term3 = (F1_x*F2_x) * (a_p**2 * np.sin(2*psi)**2 + a_x**2 * np.cos(2*psi)**2)
    term4 = a_p * a_x *(F1_x * F2_p - F1_p* F2_x)

    eta = np.angle(term1+term2+term3+term4*1j)/(a_p**2 + a_x**2)
    eps = np.abs(term1+term2+term3+term4*1j)/(a_p**2 + a_x**2)
    #Epsilon = np.diag(1/eps)
    phase = np.outer(Tau , f) #2d array
    phase2 = np.outer(eta, np.ones(len(f)))
    #Epsilon = Epsilon*0+1
    #Q = np.dot(Epsilon, np.exp(-2  * np.pi * phase * 1j + phase2*1j)) #Check result
    Q = np.dot(Epsilon, np.exp(-2  * np.pi * phase * 1j))
    Y = np.real(Q*Y1*np.conj(Y2))
    sigma = np.abs(Q)

    P1 = np.abs(Y1)**2

    Y2[np.where(Y1 == 0)] = 0
    P2 = np.abs(Y2)**2

    En1 = P1 - Y
    En2 = P2 - Y
    snr = np.sum(Y/sigma)
#    #DEBUG
#
#    tau = np.full(len(Tau), Tau[0])
#
#    phase = np.outer(tau , f) #2d array
#    print(tau[0])
#    Q = np.exp(-2  * np.pi * phase * 1j)
#    Y = np.real(Q*Y1*np.conj(Y2))
#    snr = np.sum(Y)


    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)

    Lambda = snr / (snr+remaining_power)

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





