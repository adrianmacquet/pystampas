#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 10 10:57:21 2019

@author: amacquet
"""

import os

import yaml
import numpy as np
import matplotlib.pyplot as plt
plt.style.use('default')


def estimate_background(results_folder, report_folder, ifos):
    """Post-processing for background analysis.
    Prerequisites :
        - background processing is complete
        - extract_triggers has been run
    """

    # Copy parameter files into the report directory
    os.popen('cp params/bkg.yml '  + report_folder)
    os.popen('cp analysis.yml '  + report_folder)
    os.popen('cp meta.yml '  + report_folder)

    # Read trigger file and lifetime
    fname_triggers = results_folder + '/triggers_' + ifos + '.npy'
    triggers = np.load(fname_triggers)

    with open('dag/BKG/lifetime_H1L1.txt', 'r') as f:
        data = f.read().splitlines()
        physical_time = float(data[0])
        lifetime = float(data[1])

    loudest = np.max(triggers['p_lambda'])
    dur = physical_time / 86400
    print('Physical duration of the analysis : ' + format(dur, '.2f') + ' day(s)')
    print('Lifetime : ' + format(lifetime/86400, '.2f') + ' day(s) (' + format(lifetime / 31536000) + ' common year(s)).')
    print('Loudest trigger has statistic p_lambda of ' + format(loudest, '.2f') + ' and FAR of ' + format(1/lifetime, '.2e') + '.')


    # Compute and plot false alarm rate curves
    b, f = compute_far(triggers['p_lambda'], lifetime)
    fname = report_folder + '/far_' + ifos + '_plambda.png'
    plot_far(b, f, fname)

    b, f = compute_far(np.sqrt(triggers['snr']), lifetime)
    fname = report_folder + '/far_' + ifos + '_snr.png'
    plot_far(b, f, fname)

    # Diagnostic plots
    os.makedirs(report_folder + '/diagnostic', exist_ok=True)
    diagnostic_plots(triggers, report_folder + '/diagnostic')

    # Informations
    info = {'PHYSICAL_LIFETIME' : physical_time,
            'TOTAL_LIFETIME' : lifetime,
            'LOUDEST' : float(loudest),
            'FAR' : 1 / lifetime
            }
    with open(report_folder + '/summary.yml', 'w') as f:
        yaml.dump(info, f)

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
    plt.xlabel('Detection statistic')
    plt.savefig(fname)
    plt.close()


def diagnostic_plots(triggers, folder):

    t = (triggers['start'] + triggers['stop']) / 2
    f = (triggers['fmin'] + triggers['fmax']) / 2
    #duration = triggers['stop'] - triggers['start']
    #df = triggers['fmax'] - triggers['fmin']

    plt.figure()
    plt.scatter(t, f, marker=',')
    plt.xlabel('GPS time [s]')
    plt.ylabel('Mean frequency [Hz]')
    plt.savefig(folder + '/freq_vs_time.png')
    plt.close()

    plt.figure()
    plt.scatter(t, triggers['p_lambda'], marker=',')
    plt.xlabel('GPS time [s]')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.savefig(folder + '/plambda_vs_time.png')
    plt.close()

    plt.figure()
    plt.scatter(t, np.sqrt(triggers['snr']), marker=',')
    plt.xlabel('GPS time [s]')
    plt.ylabel('SNR')
    plt.savefig(folder + '/snr_vs_time.png')
    plt.close()

    plt.figure()
    plt.hist(triggers['p_lambda'], 500)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.savefig(folder + '/hist_plambda.png')
    plt.close()

    plt.figure()
    plt.hist(triggers['snr'], 500)
    plt.xlabel('SNR')
    plt.savefig(folder + '/hist_snr.png')
    plt.close()

    plt.figure()
    plt.hist(triggers['ra'], 500)
    plt.xlabel('Reconstructed RA [Hr]')
    plt.savefig(folder + '/hist_ra.png')
    plt.close()

    plt.figure()
    plt.hist(triggers['dec'], 500)
    plt.xlabel('Reconstructed DEC [deg.]')
    plt.savefig(folder + '/hist_dec.png')
    plt.close()

    _, u = np.unique(triggers['start'], return_index=True)
    clusters = triggers[u]

    plt.figure()
    for cl in clusters:
        plt.plot([cl['start'], cl['stop']], [cl['fmin'], cl['fmax']])
    plt.xlabel('GPS time [s]')
    plt.ylabel('frequency [Hz]')
    plt.title('Original triggers repartition')
    plt.savefig(folder + '/triggermap.png')

    # Autopowers of plambda
    name = folder + '/snr_of_plambda.svg'
    plt.figure()
    plt.scatter(triggers['p_lambda'], np.sqrt(triggers['snr']))
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Autopower 1')
    plt.yscale('log')
    plt.savefig(name)
    plt.close()


    # Autopowers of plambda
    name = folder + '/e1_of_plambda.svg'
    plt.figure()
    plt.scatter(triggers['p_lambda'], np.sqrt(triggers['snr1']))
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Autopower 1')
    plt.yscale('log')
    plt.savefig(name)
    plt.close()

    name = folder + '/e2_of_plambda.svg'
    plt.figure()
    plt.scatter(triggers['p_lambda'], np.sqrt(triggers['snr2']))
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel('Autopower 2')
    plt.yscale('log')
    plt.savefig(name)
    plt.close()

    # Npix of plambda
    name = folder + '/npix_of_plambda.svg'
    plt.figure()
    plt.scatter(triggers['p_lambda'], np.sqrt(triggers['npix']))
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Number of pixels')
    plt.savefig(name)
    plt.close()

    # Null energies of plambda
    name = folder + '/e1null_of_plambda.svg'
    plt.figure()
    plt.scatter(triggers['p_lambda'], np.sqrt(triggers['e1_null']))
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Null energy 1')
    plt.yscale('log')
    plt.savefig(name)
    plt.close()

    name = folder + '/e2null_of_plambda.svg'
    plt.figure()
    plt.scatter(triggers['p_lambda'], np.sqrt(triggers['e2_null']))
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel('Null energy 2')
    plt.yscale('log')
    plt.savefig(name)
    plt.close()





