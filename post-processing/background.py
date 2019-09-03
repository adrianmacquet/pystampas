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

trigger_type = np.dtype([('snr', np.float64), ('lambda', np.float64),  ('start', np.float64), \
                         ('stop', np.float64),  ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ra', np.float64), ('dec', np.float64), ('det1', 'U2'), \
                         ('det2', 'U2'),('lag', np.int32), ('win', np.int32)])

bdir = '/home/amacquet/post-processing/bkg'

def post_process_bkg(project_folder, title):

    # Read parameters
    with open(project_folder + '/params/bkg.yml', 'r') as f:
        params = yaml.load(f, Loader=yaml.FullLoader)

    with open(project_folder + '/params/postproc.yml', 'r') as f:
        postproc_params = yaml.load(f, Loader=yaml.FullLoader)

    # Create the results folder in public_html and copy important files in it
    results_folder = postproc_params['FOLDER'] + '/' + title

    os.makedirs(results_folder, exist_ok=True)
    os.popen('cp ' + project_folder + '/params/bkg.yml'  + results_folder)
    os.popen('cp ' + project_folder + '/analysis.yml'  + results_folder)
    os.popen('cp ' + project_folder + '/meta.yml'  + results_folder)

    os.makedirs(results_folder + '/triggers', exist_ok=True)

    # Extract triggers
    triggers = extract_triggers_bkg(project_folder + '/bkg')

    # Remove doubles
    triggers_nodbl = remove_doubles(triggers)

    # Apply vetos


    # FAR
    lifetime = len(np.unique(triggers_nodbl['win'])) * params['N_LAG'] * params['MAP_DUR']
    b, f = compute_far(triggers_nodbl, lifetime)

    fname = results_folder + '/far.png'
    plot_far(b, f, fname)
    # Loudest triggers

    # Diagnostic plots



def extract_triggers_bkg(bkg_dir):

    lags = os.listdir(bkg_dir)
    all_triggers = np.empty(0, dtype=trigger_type)

    # Loop over lags
    for j, lag in enumerate(lags):

        # Loop over injections - Read inj parameters, triggers detected and triggers detected without inj
        trigger_files = glob.glob(bkg_dir + '/' + lag + '/*.txt')
        for f in trigger_files:
            try:
                triggers = np.loadtxt(f, dtype=trigger_type, ndmin=1)
            except OSError:
                print('Error : impossible to read file for')
                continue

            all_triggers = np.append(all_triggers, triggers)
    return all_triggers

def remove_doubles(triggers):
    """Removes triggers that are listed several times within the list of triggers.
    This can happen because of overlaping windows.
    Two triggers are considered identical if they have the same start or end time and the same lag.
    """
    triggers_nodbl = np.empty(0, dtype=trigger_type)

    for lag in np.unique(triggers['lag']):
        trigs = triggers[triggers['lag'] == lag]

        _, uStart = np.unique(trigs['start'], return_index = True)
        _, uStop = np.unique(trigs['stop'], return_index = True)

        uTriggers = np.union1d(uStop, uStart)
        trigs = trigs[uTriggers]

        triggers_nodbl = np.append(triggers_nodbl, trigs)

    return triggers_nodbl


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
