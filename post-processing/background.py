#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 10 10:57:21 2019

@author: amacquet
"""

import os
import glob

import numpy as np
import matplotlib.pyplot as plt

trigger_type = np.dtype([('snr', np.float64), ('lambda', np.float64),  ('start', np.float64), \
                         ('stop', np.float64),  ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ra', np.float64), ('dec', np.float64), ('det1', np.float64), \
                         ('det2', np.float64)])
trigger_type2 = np.dtype([('snr', np.float64), ('lambda', np.float64),  ('start', np.float64), \
                         ('stop', np.float64),  ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ra', np.float64), ('dec', np.float64)])

def background_estimation(bkg_dir, lifetime=1):

    triggers = np.empty(0, dtype=trigger_type2)
    # Read trigger files
    lags = os.listdir(bkg_dir)
    n_win = 0
    for lag in lags:
        trigger_files = glob.glob(bkg_dir + '/' + lag + '/*.txt')
        for f in trigger_files:
            n_win += 1
            trigger = np.loadtxt(f, dtype=trigger_type2)
            triggers = np.append(triggers, trigger)

    # Remove doubles
    #triggers = remove_double(triggers)
    # Compute FAR
    tr = triggers[triggers['fmin']>50]

    s = np.where(tr['snr']>=0)
    snr = np.sqrt(tr[s]['snr'])
    lifetime = 200*n_win
    bins, far = compute_far(triggers['lambda'], lifetime)

    # Plot FAR
    plot_far(bins, far)
    return triggers

def compute_far(statistic, lifetime):

    bins = np.linspace(np.min(statistic), np.max(statistic), 1000)
    N, stat = np.histogram(statistic,bins)
    N_cum = np.cumsum(N)

    N_cum_inv = np.max(N_cum) - N_cum

    far = N_cum_inv / lifetime
    return bins, far

def plot_far(bins, N):

    bar_width = bins[1] - bins[0]
    x = np.zeros(len(N))
    for i, stat in enumerate(bins[:-1]):
        x[i] = 0.5*(bins[i]+bins[i+1])
    plt.bar(x,N,width = bar_width,color = 'b')
    plt.yscale('log')
    plt.ylabel(r'False Alarm Rate [$s^{-1}$]')
    plt.xlabel(r'$p_{\Lambda}$')
    plt.show()


def remove_double(triggers):
    """Remove triggers that are present several times within list of triggers.
    Two triggers are considered identical if they have the same statistic and start.
    Notes
    ----------
    This function does not remove triggers that have been cut in half between two windows
    """
    l = triggers['lambda']
    start = triggers['start']

    _, uLambda = np.unique(l, return_index = True)
    _, uStart = np.unique(start, return_index = True)

    uTriggers = np.intersect1d(uLambda, uStart)

    return triggers[uTriggers]

