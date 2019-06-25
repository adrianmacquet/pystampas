#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:49:36 2019

@author: amacquet
"""
import numpy as np
import os

import pystampas.preproc as preproc
from pystampas.cluster import Cluster
from pystampas.loader import load_preproc
from pystampas.detectors import Detector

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

    if p['FIXED_SKY_POSITION'] == True:
        ra = np.array([p['RA']])
        dec = np.array([p['DEC']])
    else:
        ra = np.random.random(N_pos) * 24
        dec = (180 / np.pi) * (np.arccos(1-2*np.random.random(N_pos)) - np.pi/2)

    snr_max = 0
    Lambda = np.NINF
    i=0
    for r, d in zip(ra, dec):
        i+=1
        print(i)
        snr, l = compute_coherence(ftmap1, ftmap2, det1, det2, r, d)
        if snr > snr_max :
            snr_max = snr
            Lambda = l

    return snr_max, -np.log(np.abs(1-Lambda))

# TESTED OK
def compute_coherence(ftmap1, ftmap2, det1, det2, ra, dec):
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
    Tau = det1.compute_delay(t, ra, dec) - det2.compute_delay(t,ra,dec) # Check result
    F1_p, F1_x = det1.compute_antenna_factor(t, ra, dec)
    F2_p, F2_x = det2.compute_antenna_factor(t, ra, dec)

    Epsilon = 0.5 * (F1_p * F2_p + F1_x * F2_x)

    Epsilon = np.diag(1/Epsilon)
    phase = np.outer(Tau , f) #2d array

    Q = np.dot(Epsilon, np.exp(2  * np.pi * phase * 1j)) #Check result
    Y = np.real(Q*Y1*np.conj(Y2))
    P1 = np.abs(Y1)

    Y2[np.where(Y1 == 0)] = 0
    P2 = np.abs(Y2)

    En1 = P1 - Y
    En2 = P2 - Y

    snr = np.sum(Y)
    remaining_power = np.sum(En1) / np.sum(P1) + np.sum(En2) / np.sum(P2)
    Lambda = snr/(snr+remaining_power)

    return snr, Lambda


def stage2_for_one_window(clusters, det1, det2, p, offset = 0):
    """Performs stage2 (coherent analysis) for one window and one detector pair."""

    ifo1 = Detector(det1)
    ifo2 = Detector(det2)

    snrs = np.empty(0)
    lambdas = np.empty(0)

    # Perform coherent analysis for each cluster
    for cl in clusters:
        # Reconstruct ft-map for that cluster
        ft_map1 = cl.reconstruct_ftmap()

        # Load the corresponding ft-map from det2 and set fake GPS times if necessary
        print('load preproc')
        preproc2 = load_preproc(det2, cl.start + offset, cl.stop + offset, p)
        ft_map2 = preproc.concatenate_ftmaps(preproc2)
        ft_map2 = ft_map2.crop(start=cl.start + offset, end=cl.stop + offset)
        ft_map2 = ft_map2.crop_frequencies(low=cl.fmin, high=cl.fmax)
        print(cl.start, cl.stop, ft_map1.xspan, ft_map2.xspan)
        # Build coherent trigger from cluster
        snr, l = build_coherent_trigger(ft_map1, ft_map2, ifo1, ifo2, p)
        snrs = np.append(snrs, snr)
        lambdas = np.append(lambdas, l)

    print(snrs, lambdas)











