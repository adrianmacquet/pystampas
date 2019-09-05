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

def post_process_bkg(search_dir):

    # Read parameters
    with open(search_dir + '/params/inj.yml', 'r') as f:
        params = yaml.load(f, Loader=yaml.FullLoader)

    with open(search_dir + '/params/postproc.yml', 'r') as f:
        postproc_params = yaml.load(f, Loader=yaml.FullLoader)

    # Post-processing output will be put in the report/inj subfolder
    results_dir = search_dir +'/report/bkg'

    os.makedirs(results_dir, exist_ok=True)
    os.popen('cp ' + search_dir + '/params/inj.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/params/postproc.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/analysis.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/meta.yml '  + results_dir)


    # Read triggers for all kind of vetos
    for veto in postproc_params['VETOS']:
        fname_triggers = search_dir + '/bkg/triggers_' + veto + '.txt'
        triggers = np.loadtxt(fname_triggers, dtype = bkg_trigger)

        # FAR
        lifetime = len(np.unique(triggers['win'])) * params['N_LAG'] * params['MAP_DUR']
        b, f = compute_far(triggers, lifetime)

        fname = results_dir + '/far_' + veto + '.png'
        plot_far(b, f, fname)

        # Loudest triggers


    # Diagnostic plots


def compute_far(triggers, lifetime=None):
    """Computes the false alarm rate curve for a list of triggers and a lifetime"""


    if lifetime == None:
         lifetime = len(np.unique(triggers['win'])) * 400.0

    statistic = triggers['lambda']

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
    plt.xlabel(r'$p_{\Lambda}$')
    plt.savefig(fname)
    plt.close()
