#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 10 10:57:21 2019

@author: amacquet
"""

import os

import numpy as np
import matplotlib.pyplot as plt
plt.style.use('seaborn')

from pystampas.params import read_params

def background_estimation(search_dir):

    params = read_params('postproc')

    # Post-processing output will be put in the report/bkg-stage2 subfolder
    results_dir = search_dir +'/report/bkg-stage2'
    os.makedirs(results_dir, exist_ok=True)
    os.popen('cp ' + search_dir + '/params/bkg.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/params/postproc.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/analysis.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/meta.yml '  + results_dir)

    # Read triggers for all kind of vetos
    for veto in params['VETOS']:
        fname_triggers = search_dir + '/stage2/results/triggers_' + veto + '.npy'
        triggers = np.load(fname_triggers)
        print(len(triggers))
        # Compute and plot false alarm rate
        b, f = compute_far(triggers['p_lambda'], 1)
        fname = results_dir + '/far_' + veto + '_plambda.png'
        plot_far(b, f, fname)

        b, f = compute_far(np.sqrt(triggers['snr']), 1)
        fname = results_dir + '/far_' + veto + '_snr.png'
        plot_far(b, f, fname)

        # Diagnostic plots
        diagnostic_plots(triggers, results_dir)

def compute_far(statistic, lifetime=None):
    """Computes the false alarm rate curve for a list of triggers and a lifetime"""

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
    plt.xlabel(r'$p_{\Lambda}$')
    plt.savefig(fname)
    plt.close()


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

def diagnostic_plots(triggers, folder):

    t = (triggers['start'] + triggers['stop']) / 2
    f = (triggers['fmin'] + triggers['fmax']) / 2
    duration = triggers['stop'] - triggers['start']
    df = triggers['fmax'] - triggers['fmin']

    plt.figure()
    plt.scatter(t, f, marker=',')
    plt.xlabel('GPS time [s]')
    plt.ylabel('Mean frequency [Hz]')
    plt.savefig(folder + '/freq_vs_time.png')
    plt.close()

    plt.figure()
    plt.scatter(f, duration, marker=',')
    plt.ylabel('Duration [s]')
    plt.xlabel('Mean frequency [Hz]')
    plt.savefig(folder + '/dur_vs_freq.png')
    plt.close()












