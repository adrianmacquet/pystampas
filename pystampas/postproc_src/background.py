#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 10 10:57:21 2019

@author: amacquet
"""

import os
import glob

import yaml
import numpy as np
import matplotlib.pyplot as plt


bkg_trigger = np.dtype([('snr', np.float64), ('lambda', np.float64),  ('start', np.float64), \
                         ('stop', np.float64),  ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ra', np.float64), ('dec', np.float64), ('det1', 'U2'), \
                         ('det2', 'U2'),('lag', np.int32), ('win', np.int32)])

bdir = '/home/amacquet/post-processing/bkg'



def compute_far(triggers, lifetime=None):
    """Computes the false alarm rate curve for a list of triggers and a lifetime"""


    if lifetime == None:
         lifetime = len(np.unique(triggers['win'])) * 400.0

    statistic = np.sqrt(triggers['snr'])
    statistic[np.where(np.isnan(statistic))] = 0.0
    bins = np.linspace(np.min(statistic), np.max(statistic), 1000)
    N, stat = np.histogram(statistic,bins)
    N_cum = np.cumsum(N)

    N_cum_inv = np.max(N_cum) - N_cum

    far = N_cum_inv / lifetime

    return bins, far

def plot_far(bins, N, fname):

    bar_width = bins[1] - bins[0]
    x = np.zeros(len(N))
    for i, stat in enumerate(bins[:-1]):
        x[i] = 0.5*(bins[i]+bins[i+1])
    plt.bar(x,N,width = bar_width,color = 'b')
    plt.yscale('log')
    plt.ylabel(r'False Alarm Rate [$s^{-1}$]')
    plt.xlabel('Coherent SNR')
    #plt.xlabel(r'$p_{\Lambda}$')
    #plt.savefig(fname)
    #plt.close()


def far(statistic, color, lab):
    statistic[np.where(np.isnan(statistic))] = 0.0
    bins = np.linspace(np.min(statistic), np.max(statistic), 1000)
    N, stat = np.histogram(statistic,bins)
    N_cum = np.cumsum(N)

    N_cum_inv = np.max(N_cum) - N_cum

    N = N_cum_inv

    bar_width = bins[1] - bins[0]
    x = np.zeros(len(N))
    for i, stat in enumerate(bins[:-1]):
        x[i] = 0.5*(bins[i]+bins[i+1])
    plt.bar(x,N,width = bar_width,color = color, label=lab)
    plt.yscale('log')
    plt.ylabel('Number of triggers')
    plt.xlabel(r'$p_{\Lambda}$')
    plt.legend()


