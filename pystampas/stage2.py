#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 20 11:49:36 2019

@author: amacquet
"""
import numpy as np
import os

from pystampas.cluster import Cluster
from pystampas.loader import load_cluster, load_preproc
from pystampas.detectors import Detector

#class Trigger(Cluster):
#    def __init__(self, snr, p_lambda):
#        self.snr = snr
#        self.p_lambda = p_lambda
#
#    def save(self, fname):
#        hickle.dump(self, fname)
#
#    @classmethod
#    def load(cls, fname):
#        cl = hickle.load(fname)
#        return cl


# TESTED OK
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

    for r, d in zip(ra, dec):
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


def stage2_for_one_window(start, stop, p, det1, det2, offset = 0):
    """Performs stage2 (coherent analysis) for one window and one detector pair.

    Parameters
    ----------
    start : 'float'
        start time
    stop : 'float'
        end time
    offset : 'float'
        offset time between the two detectors
    p : 'dict'
        parameters
    """
    print('Stage 2 for window [' + str(start) + ' ' + str(stop) + ']')

    ifo1 = Detector(det1)
    ifo2 = Detector(det2)

    snrs = np.empty(0)
    lambdas = np.empty(0)
    # Load clusters from det1 - Loop over clusters
    clusters = load_cluster(p['CLUSTER_DIR'], det1, start, stop)



    for cl in clusters:
        # Reconstruct ft-map for that cluster
        ft_map1 = cl.reconstruct_ftmap()

        # Load the corresponding ft-map from det2 and set fake GPS times if necessary
        preproc2 = load_preproc(p['PREPROC_DIR'], det2, cl.start + offset, cl.stop + offset)
        ft_map2 = preproc2.cat_map()
        ft_map2.crop_frequencies(cl.fmin, cl.fmax)

        # Build coherent trigger from cluster
        snr, l = build_coherent_trigger(ft_map1, ft_map2, ifo1, ifo2, p)
        snrs = np.append(snrs, snr)
        lambdas = np.append(lambdas, l)

    # Save triggers
    if p['SAVE_TRIGGER'] == True:
#        for tr in triggers:
#            folder = p['TRIGGER_DIR'] + '/' + det1 + det2 + '/' + det1 + det2 + '-STAGE2-' + '{:6.0f}'.format(start//10000)
#            fname = folder + '/' + det1 + det2 + '-CLUSTER-' + '{:10.0f}'.format(tr.start) + '-' + '{:10.0f}'.format(tr.stop) + '.h5'
#            if not os.path.exists(folder):
#                os.makedirs(folder)

            #tr.save(fname)
        data = np.column_stack((snrs, lambdas))
        folder = p['TRIGGER_DIR'] + '/' + det1 + det2 + '/' + det1 + det2 + '-STAGE2-' + '{:6.0f}'.format(start//10000)
        name = folder + '/' + det1 + det2 + '-TRIGGERS-' + '{:10.0f}'.format(start) + '-' + '{:10.0f}'.format(stop) + '.txt'
        np.savetxt(name, data)











