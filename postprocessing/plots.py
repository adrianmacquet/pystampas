#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Aug  5 14:33:21 2020

@author: amacquet
"""

import os

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def plot_ftmap(ftmap, vmin=0, vmax=2, logscale=False):
    figure, ax = ftmap.plot(vmin=vmin, vmax=vmax)
    #ax = figure.gca()
    #ax.colorbar(label='Whitened PSD')

    return figure

# INJECTIONS plots

def plot_efficiency(x, eff, errors, xlabel, x50, title):
    """Plot an efficiency curve."""
    if xlabel == 'hrss':
        xtitle = r'hrss [$1 / \sqrt{Hz}$]'
    elif xlabel == 'distance':
        xtitle = r'Distance [Mpc]'
    elif xlabel == 'energy':
        xtitle = r'Energy ($M_{\odot}$)'

    # Fit data with a sigmoid curve
    def logistic_curve(x, k , x0):
        return 1 / (1 + np.exp(-k * (x - x0)))
    p0 = [5, np.mean(np.log10(x))]
    popt, pcov = curve_fit(logistic_curve, np.log10(x), eff, p0=p0)

    xx = np.linspace(np.min(np.log10(x)), np.max(np.log10(x)), 100)
    xxx = 10**xx

    y = logistic_curve(xx, popt[0], popt[1])

    plt.figure(figsize=(16,9))
    ax = plt.gca()
    ax.errorbar(x, eff, errors, marker='o', linestyle='', color='slategrey')
    ax.plot(xxx, y, color='grey')
    ax.vlines(x50, 0, 1, label=xlabel + '@50%', color='dimgrey')
    ax.set_xscale('log')
    ax.set_ylabel(r'Efficiency', fontsize=12)
    ax.set_xlabel(xtitle, fontsize=12)
    ax.tick_params(labelsize=10)
    ax.grid(which='both')
    ax.set_ylim(auto=True)

    plt.legend()
    plt.savefig(title)
    plt.close()

def generate_diagnostic_plots_inj(triggers, injs, fname, inj_params):
    """Make diagnositc plots for a given waveform."""


    recovered = np.where(triggers['p_lambda'] > 0)
    all_triggers = np.copy(triggers)
    all_injs = np.copy(injs)
    triggers = triggers[recovered]
    injs = injs[recovered]

    if len(recovered[0]) == 0:
        print('Zero trigger recovered for waveform ' + all_injs['waveform'][0])
        return

    plambda = triggers['p_lambda']
    log_alpha = np.log10(injs['alpha'])

    # p_lambda of alpha
    name = fname + '/plambda_of_alpha.png'
    plt.figure()
    plt.scatter(injs['alpha'], plambda)
    plt.xscale('log')
    plt.xlim((np.min(injs["alpha"]), np.max(injs["alpha"])))
    plt.xlabel(r'Amplitude factor $\alpha$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.savefig(name)
    plt.close()

    # SNR of alpha
    name = fname + '/snr_of_alpha.png'
    plt.figure()
    plt.scatter(injs['alpha'], triggers['snr'])
    plt.xscale('log')
    plt.yscale('log')
    plt.xlabel('Amplitude factor')
    plt.ylabel(r'$SNR_{\Gamma}$')
    plt.xlim((np.min(injs['alpha']), np.max(injs['alpha'])))
    plt.ylim((np.min(triggers['snr']), np.max(triggers['snr'])))
    plt.grid()
    plt.savefig(name)
    plt.close()

    # SNR of plambda
    name = fname + '/snr_of_plambda.png'
    plt.scatter(plambda, triggers['snr'], c=log_alpha)
    plt.colorbar(label='Amplitude factor')
    plt.yscale('log')
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$SNR_{\Gamma}$')
    plt.ylim((np.min(triggers['snr']), np.max(triggers['snr'])))

    plt.grid()
    plt.savefig(name)
    plt.close()

    # Missedfound
    name = fname + '/missedfound.png'
    plt.scatter(injs['start'], injs['hrss'] * injs['F'], c=triggers['p_lambda'])
    plt.colorbar(label=r'$p_{\Lambda}$')
    #plt.yscale('log')
    plt.xlabel('GPS time [s]')
    plt.ylabel('Injected hrss')
    plt.yscale('log')
    plt.ylim((np.min(injs['hrss'] * injs['F']), np.max(injs['hrss'] * injs['F'])))
    plt.grid()
    plt.savefig(name)
    plt.close()

    # Missedfound
    name = fname + '/missedfound2.png'
    found = all_injs[all_injs['found'] == True]
    lost = all_injs[all_injs['found'] == False]

    plt.scatter(lost['start'], lost['hrss'] * lost['F'], color='red', marker='x', label='Missed')
    plt.scatter(found['start'], found['hrss'] * found['F'], color='green', marker='x', label='Found')
    plt.legend()
    plt.xlabel('GPS time [s]')
    plt.ylabel('Injected hrss')
    plt.yscale('log')
    plt.ylim((np.min(all_injs['hrss'] * all_injs['F']), np.max(all_injs['hrss'] * all_injs['F'])))
    plt.grid()
    plt.savefig(name)
    plt.close()

    # MissedFound 3
    name = fname + '/missedfound3.png'
    alphas = np.unique(all_injs['alpha'])
    plt.figure()
    ax = plt.gca()
    
    for i, alpha in enumerate(alphas):
        good_indexes = np.where(all_injs['alpha'] == alpha)
        good_injs = all_injs[good_indexes]
        good_triggers = all_triggers[good_indexes]
        n_inj = len(good_injs)
        n_recovered = len(good_injs[good_injs['found'] == True])
        n_missed = len(good_injs[good_injs['found'] == False])
        n_missed_stage1 = len(good_triggers[good_triggers['p_lambda'] == 0])

        green = n_recovered / n_inj
        orange = n_missed / n_inj
        red = n_missed_stage1 / n_inj

        b1 = ax.bar(i, 1, color='g')
        b2 = ax.bar(i, orange, color='orange')
        b3 = ax.bar(i, red, color='r')

    
    plt.legend([b1, b2, b3], ['Found', 'Below threshold', 'Missed'])
    plt.savefig(name)
    plt.close()

    #-- Wafevorm reconstruction --#

    # duration of p_lambda
    name = fname + '/duration_of_plambda.png'
    true_duration = inj_params['DURATION']
    plt.figure()
    plt.scatter(plambda, triggers['stop'] - triggers['start'], marker='.', c=log_alpha)
    plt.hlines(true_duration, 0, np.max(triggers['p_lambda']), label='Waveform duration')
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel('Duration [s]')
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.savefig(name)
    plt.close()


    # fmin, fmax of p_lambda
    name = fname + '/freq_of_plambda.png'
    true_fmin = inj_params['FMIN']
    true_fmax = inj_params['FMAX']

    true_duration = inj_params['DURATION']
    plt.figure()
    plt.scatter(plambda, triggers['fmin'], label = 'fmin', marker = 'x', c=log_alpha)
    plt.scatter(plambda, triggers['fmax'], label = 'fmax', marker = 'o', c=log_alpha)
    plt.colorbar(label='Amplitude factor')
    plt.hlines(true_fmin, 0, np.max(triggers['p_lambda']), label = 'True fmin', color='red')
    plt.grid()
    plt.hlines(true_fmax, 0, np.max(triggers['p_lambda']), label = 'True fmax')
    plt.legend()
    plt.xlabel(r'$p_{Lambda}$')
    plt.ylabel('Frequecy [Hz]')
    plt.savefig(name)
    plt.close()

    # p_lambda distributions
    alphas = np.unique(injs['alpha'])
    name = fname + '/hist_plambda.png'
    nbins = int(len(triggers)**(1/3))
    plt.figure()
    for alpha in alphas:
        indexes = np.where(injs['alpha'] == alpha)
        good_plambda = plambda[indexes]
        good_plambda = good_plambda[good_plambda>0]
        plt.hist(good_plambda, nbins, histtype='step', label=format(alpha, '.2e'))
    plt.legend()
    plt.xlabel(r'$p_{\Lambda}$')
    plt.savefig(name)
    plt.close()

    # Autopowers of plambda
    name = fname + '/e1_of_plambda.png'
    plt.figure()
    plt.scatter(plambda, triggers['snr1'], marker='.', c=log_alpha)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$E_1$')
    plt.yscale('log')
    plt.colorbar(label='Amplitude factor')
    plt.grid()
    plt.savefig(name)
    plt.close()

    name = fname + '/e2_of_plambda.png'
    plt.figure()
    plt.scatter(plambda, triggers['snr2'], marker='.', c=log_alpha)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel(r'$E_2$')
    plt.yscale('log')
    plt.colorbar(label='Amplitude factor')
    plt.savefig(name)
    plt.close()

    # Npix of plambda
    name = fname + '/npix_of_plambda.png'
    plt.figure()
    plt.scatter(plambda, triggers['npix'], marker='.', c=log_alpha)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Number of pixels')
    plt.colorbar(label='Amplitude factor')
    plt.grid()
    plt.savefig(name)
    plt.close()

    # Residual energies of plambda
    name = fname + '/e1null_of_plambda.png'
    plt.figure()
    plt.scatter(plambda, np.abs(triggers['e1_null']), marker='.', c=log_alpha)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$E_1^0$')
    plt.yscale('log')
    plt.grid()
    ymin = np.min(np.abs(triggers['e1_null']))
    ymax = np.max(np.abs(triggers['e1_null']))
    plt.ylim((ymin, ymax))
    plt.colorbar(label='Amplitude factor')
    plt.savefig(name)
    plt.close()

    name = fname + '/e2null_of_plambda.png'
    plt.figure()
    plt.scatter(plambda, np.abs(triggers['e2_null']), marker='.', c=log_alpha)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel(r'$E_2^0$')
    plt.yscale('log')
    ymin = np.min(np.abs(triggers['e2_null']))
    ymax = np.max(np.abs(triggers['e2_null']))
    plt.ylim((ymin, ymax))
    plt.colorbar(label='Amplitude factor')
    plt.savefig(name)
    plt.close()

    # SNRfrac
    name = fname + '/snrfrac_of_plambda.png'
    plt.figure()
    plt.scatter(plambda, triggers['snrfrac1'], marker='.', c=log_alpha)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel('SNRfrac1')
    plt.colorbar(label='Amplitude factor')
    plt.savefig(name)
    plt.close()

    # Autopower ratio
    frac = triggers['snr1'] / triggers['snr2']
    name = fname + '/eratio_of_plambda.png'
    plt.figure()
    plt.scatter(plambda, frac, marker='.', c=log_alpha)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel(r'$E_1 / E_2$')
    plt.colorbar(label='Amplitude factor')
    plt.savefig(name)
    plt.close()

    name = fname + '/e1_of_e2.png'
    plt.figure()
    plt.scatter(triggers['snr1'], triggers['snr2'], marker='.', c=log_alpha)
    x = np.linspace(np.min(triggers['snr1']), np.max(triggers['snr1']), 100)
    plt.plot(x,x, label=r'$E_1=E_2$')
    plt.xlabel(r'$E_1$')
    plt.xscale('log')
    plt.yscale('log')
    plt.grid()
    plt.ylabel(r'$ E_2$')
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.savefig(name)
    plt.close()



# BKG plots

def generate_diagnostic_plots_bkg_everyCut(all_triggers, labels, diagnostic_dir):
    '''Generates diagnostic plots for background analysis. All cuts are superposed'''

    # Exclude null triggers
    for i in range(len(all_triggers)):
        null = all_triggers[i]['start'] == 0
        all_triggers[i] = all_triggers[i][~null]

    # Trigger distribution in t-f plane
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter((triggers['start'] + triggers['stop']) / 2,  (triggers['fmin'] + triggers['fmax']) / 2, marker='x', s=0.1, label=label)
    plt.xlabel('GPS time [s]')
    plt.ylabel('Mean frequency [Hz]')
    plt.title('Trigger repartition')
    plt.legend()
    plt.savefig(diagnostic_dir + '/freq_vs_time.png')
    plt.close()

    # p_lambda vs time
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter((triggers['start'] + triggers['stop']) / 2, triggers['p_lambda'], marker='x', s=0.1, label=label)
    plt.xlabel('GPS time [s]')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.legend()
    plt.title(r'$p_{\Lambda}$ repartition in time')
    plt.savefig(diagnostic_dir + '/plambda_vs_time.png')
    plt.close()

    # SNR of time
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter((triggers['start'] + triggers['stop']) / 2, triggers['snr'], marker='x', s=0.1, label=label)
    plt.xlabel('GPS time [s]')
    plt.ylabel(r'$SNR_{\Gamma}$')
    plt.legend()
    plt.title(r'$SNR_{\Gamma}$ repartition in time')
    plt.savefig(diagnostic_dir + '/snr_vs_time.png')
    plt.close()

    # p_lambda distribution
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.hist(triggers['p_lambda'], 500, label=label)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.legend()
    plt.title(r'Distribution of $p_{\Lambda}$')
    plt.savefig(diagnostic_dir + '/hist_plambda.png')
    plt.close()

    # SNR distribution
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.hist(triggers['snr'], 500, label=label)
    plt.xlabel(r'$SNR_{\Gamma}$')
    plt.legend()
    plt.title(r'Distribution of $SNR_{\Gamma}$')
    plt.savefig(diagnostic_dir + '/hist_snr.png')
    plt.close()

    # RA distribution
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.hist(triggers['ra'], 500, label=label)
    plt.xlabel('Reconstructed RA [Hr]')
    plt.legend()
    plt.savefig(diagnostic_dir + '/hist_ra.png')
    plt.close()

    # DEC distribution
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.hist(triggers['dec'], 500, label=label)
    plt.xlabel('Reconstructed DEC [deg]')
    plt.legend()
    plt.savefig(diagnostic_dir + '/hist_dec.png')
    plt.close()


    #_, u = np.unique(triggers['start'], return_index=True)
    #clusters = triggers[u]


    # SNR vs plambda
    name = diagnostic_dir + '/snr_of_plambda.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['p_lambda'], triggers['snr'], label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$SNR_{\Gamma}$')
    plt.yscale('log')
    plt.autoscale
    plt.legend()
    plt.savefig(name)
    plt.close()

    # Autopowers of plambda
    name = diagnostic_dir + '/e1_of_plambda.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['p_lambda'], triggers['snr1'], label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$E_1$')
    plt.yscale('log')
    plt.legend()
    plt.savefig(name)
    plt.close()

    name = diagnostic_dir + '/e2_of_plambda.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['p_lambda'], triggers['snr2'], label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$E_2$')
    plt.legend()
    plt.yscale('log')
    plt.savefig(name)
    plt.close()

    # Residual energies of plambda
    name = diagnostic_dir + '/e1null_of_plambda.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['p_lambda'], np.abs(triggers['e1_null']), label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$|E_1^0|$')
    plt.legend()
    plt.yscale('log')
    plt.savefig(name)
    plt.close()

    name = diagnostic_dir + '/e2null_of_plambda.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['p_lambda'], np.abs(triggers['e2_null']), label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$|E_2^0|$')
    plt.yscale('log')
    plt.legend()
    plt.savefig(name)
    plt.close()

    # Autopowers comparison
    name = diagnostic_dir + '/e1_vs_e2.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter(triggers['snr1'], triggers['snr2'], label=label, marker='x', s=0.1)
    plt.xlabel(r'$E_1$')
    plt.ylabel(r'$E_2$')
    plt.xscale('log')
    plt.yscale('log')
    plt.legend()
    plt.savefig(name)
    plt.close()

    # Residual energies distributions
    name = diagnostic_dir + '/dist_e1null.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.hist(np.abs(triggers['e1_null']), 500, label=label)
    plt.xlabel(r'$|E_2^0|$')
    plt.xscale('log')
    plt.legend()
    plt.savefig(name)
    plt.close()

    name = diagnostic_dir + '/dist_e2null.png'
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.hist(np.abs(triggers['e2_null']), 500, label=label)
    plt.xlabel(r'$|E_2^0|$')
    plt.xscale('log')
    plt.legend()
    plt.savefig(name)
    plt.close()

#    #--Focus on loud triggers--#
#    thr = 3.0
#    # Trigger distribution in t-f plane
#    plt.figure()
#    for i in range(len(all_triggers)):
#        triggers = all_triggers[i]
#        louds = triggers[triggers['p_lambda'] >= thr]
#        label = labels[i]
#        plt.scatter((louds['start'] + louds['stop']) / 2, louds['fmin'], marker='x', s=0.1, label=label)
#    plt.xlabel('GPS time [s]')
#    plt.ylabel('fmin [Hz]')
#    plt.savefig(diagnostic_dir + '/louds_fmin_vs_time.png')
#    plt.title('Loud triggers repartition - fmin')
#    plt.legend()
#    plt.close()
#
#    plt.figure()
#    for i in range(len(all_triggers)):
#        triggers = all_triggers[i]
#        louds = triggers[triggers['p_lambda'] >= thr]
#        label = labels[i]
#        plt.scatter((louds['start'] + louds['stop']) / 2, louds['fmax'], marker='x', s=0.1, label=label)
#    plt.xlabel('GPS time [s]')
#    plt.ylabel('fmax [Hz]')
#    plt.savefig(diagnostic_dir + '/louds_fmax_vs_time.png')
#    plt.title('Loud triggers repartition - fmax')
#    plt.legend()
#    plt.close()
#
#    # duration vs df
#    plt.figure()
#    for i in range(len(all_triggers)):
#        triggers = all_triggers[i]
#        louds = triggers[triggers['p_lambda'] >= thr]
#        label = labels[i]
#        plt.scatter(louds['stop'] - louds['start'], louds['fmax'] - louds['fmin'], marker='x', s=0.1, label=label)
#    plt.xlabel('Duration [s]')
#    plt.ylabel('Frequency width [Hz]')
#    plt.savefig(diagnostic_dir + '/louds_df_vs_dur.png')
#    plt.title('Loud triggers df vs duration')
#    plt.legend()
#    plt.close()
#
#    # autopowers
#    plt.figure()
#    for i in range(len(all_triggers)):
#        triggers = all_triggers[i]
#        louds = triggers[triggers['p_lambda'] >= thr]
#        label = labels[i]
#        plt.scatter(louds['snr1'], louds['snr2'], marker='x', s=0.1, label=label)
#    plt.xlabel(r'$E_1$')
#    plt.ylabel(r'$E_2$')
#    plt.xscale('log')
#    plt.yscale('log')
#    plt.savefig(diagnostic_dir + '/louds_e1_vs_e2.png')
#    plt.title('Loud triggers autopowers')
#    plt.legend()
#    plt.close()

def set_axes(x, y):
    plt.xlim((np.min(x), np.max(x)))
    plt.ylim((np.min(x), np.max(x)))

def generate_diagnostic_plots_bkg(triggers, label, diagnostic_dir):
    '''Generates diagnostic plots for a single cut.'''
    # Variables of interest : p_lambda, t_start, duration, fmin, fmax, df, SNR, E1, E2, E1_0, E2_0,
    # ra, dec

    # Exclude null triggers
    null = triggers['start'] == 0
    triggers = triggers[~null]


    diagnostic_dir = diagnostic_dir + '/' + label
    os.makedirs(diagnostic_dir, exist_ok=True)

    # Distributions
    n_bins = 500
    def plot_distribution(variable, name):
        plt.figure()
        plt.hist(variable, bins=n_bins)
        plt.xlabel(name)
        fname = diagnostic_dir + '/distribution_' + name + '.png'
        plt.savefig(fname)
        plt.close()

    plot_distribution(triggers['p_lambda'], 'p_lambda')
    plot_distribution(triggers['snr'], 'SNR_gamma')
    plot_distribution(triggers['snr1'], 'E1')
    plot_distribution(triggers['snr2'], 'E2')
    plot_distribution(triggers['stop'] - triggers['start'], 'Duration')
    plot_distribution(triggers['fmin'], 'fmin')
    plot_distribution(triggers['fmax'], 'fmax')
    plot_distribution(triggers['fmax'] - triggers['fmin'], 'Delta f')
    plot_distribution(triggers['snrfrac1'], 'SNRfrac')
    plot_distribution(triggers['ra'], 'ra')
    plot_distribution(triggers['dec'], 'dec')

    pl = triggers['p_lambda']

    # Scatter plots

    # GPS start - plambda
    plt.figure()
    plt.scatter(triggers['start'],triggers['p_lambda'], marker='x', s=0.1)
    plt.xlabel('GPS Start [s]')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.savefig(diagnostic_dir + '/plambda_start.png')
    plt.close()

    # Freq - plambda
    plt.figure()
    plt.scatter(triggers['fmin'], triggers['p_lambda'], marker='x', s=0.1, label='fmin')
    plt.scatter(triggers['fmax'], triggers['p_lambda'], marker='.', s=0.1, label='fmax')
    plt.xlabel('Frequency [Hz]')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.legend()
    plt.savefig(diagnostic_dir + '/plambda_freq.png')
    plt.close()

    # Duration - plambda
    plt.figure()
    plt.scatter(triggers['stop'] - triggers['start'], triggers['p_lambda'], marker='x', s=0.1)
    plt.xlabel('Duration [s]')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.savefig(diagnostic_dir + '/plambda_duration.png')
    plt.close()

    # df - plambda
    plt.figure()
    plt.scatter(triggers['fmax'] - triggers['fmin'], triggers['p_lambda'], marker='x', s=0.1)
    plt.ylabel(r'$p_{\Lambda}$')
    plt.xlabel(r'$\Delta f$')
    plt.savefig(diagnostic_dir + '/plambda_df.png')
    plt.close()

    # Autopowers - plambda
    plt.figure()
    plt.scatter(triggers['snr1'], triggers['p_lambda'], marker='x', s=0.1)
    plt.xscale('log')
    plt.xlabel(r'$E_1$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.autoscale()
    plt.savefig(diagnostic_dir + '/plambda_e1.png')
    plt.close()

    plt.figure()
    plt.scatter(triggers['snr2'], triggers['p_lambda'], marker='x', s=0.1)
    plt.xscale('log')
    plt.xlabel(r'$E_2$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.autoscale()
    plt.savefig(diagnostic_dir + '/plambda_e2.png')
    plt.close()

    # Residual energies - plambda
    plt.figure()
    plt.scatter(np.abs(triggers['e1_null']), triggers['p_lambda'], marker='x', s=0.1)
    plt.xlabel(r'$E_1^0$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.xscale('log')
    plt.autoscale()
    plt.savefig(diagnostic_dir + '/plambda_e10.png')
    plt.close()

    plt.figure()
    plt.scatter(np.abs(triggers['e2_null']), triggers['p_lambda'], marker='x', s=0.1)
    plt.xlabel(r'$E_2^0$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.xscale('log')
    plt.autoscale()
    plt.savefig(diagnostic_dir + '/plambda_e20.png')
    plt.close()

    # E1 - E2
    plt.figure()
    plt.scatter(triggers['snr1'], triggers['snr2'], marker='x', s=0.1, c=pl)
    plt.colorbar(label=r'$p_{\Lambda}$')
    plt.xlabel(r'$E_1$')
    plt.ylabel(r'$E_2$')
    plt.xscale('log')
    plt.yscale('log')
    plt.autoscale()
    plt.savefig(diagnostic_dir + '/e1_e2.png')
    plt.close()

    # E10 - E20
    plt.figure()
    plt.scatter(np.abs(triggers['e1_null']), np.abs(triggers['e2_null']), marker='x', s=0.1, c=pl)
    plt.colorbar(label=r'$p_{\Lambda}$')
    plt.xlabel(r'$E_1$')
    plt.xlabel(r'$E_2$')
    plt.xscale('log')
    plt.yscale('log')
    plt.autoscale()
    plt.savefig(diagnostic_dir + '/e1_e2_null.png')
    plt.close()


# STAGE 1 plots

def make_stage1_diag_plots(clusters, diagnostic_dir):
    """Generate diagnostic plot for stage 1."""
    
    dur = clusters['t_end'] - clusters['t_start']
    fmean = 0.5 * (clusters['fmin'] + clusters['fmax'])
    df = clusters['fmax'] - clusters['fmin']
    variables = ['energy',
                 't_start',
                 'fmin',
                 'fmax',
                 'snrfrac1',
                 'npix',
                 'tf_ratio',
                 'duration',
                 'frequency_range',
                 'fmean']

    # Plot distributions   
    for var in variables:
        if var == 'duration':
            values = dur
        elif var == 'frequency_range':
            values = df
        elif var == 'fmean':
            values = fmean
        else:
            values = clusters[var]
        name = var
        filename = diagnostic_dir + '/distribution_' + var + '.png'
        plot_distribution_sns(values, name, filename)
    
    # Quantities vs autpower
    varY = clusters['energy']
    nameY = 'Autopower'
    for var in variables:
        if var == 'energy':
            continue
        elif var == 'duration':
            values = dur
        elif var == 'frequency_range':
            values = df
        elif var == 'fmean':
            values = fmean
        else:
            values = clusters[var]
        
            
        filename = diagnostic_dir + '/vs_autopower_' + var + '.png'
        plot_vs(values, varY, var, nameY, filename, ylog=True)


    # Time-frequency
    plt.figure()
    fmean =  (clusters['fmin'] + clusters['fmax']) / 2
    tmean = (clusters['t_start'] + clusters['t_end']) / 2
    plt.scatter(tmean, fmean, marker = 'x', s=0.5, c=np.log10(clusters['energy']))
    plt.colorbar(label=r'$\log E$')
    plt.xlabel('GPS time [s]')
    plt.ylabel('frequency [Hz]')
    plt.title('Clusters repartition in TF plane')
    fname = diagnostic_dir + '/tf_distribution.png'
    plt.savefig(fname)
    plt.close()

    plt.figure()
    plt.scatter(dur, fmean, marker='x', s=0.5)
    plt.yscale('log')
    plt.xlabel('Duration [s]')
    plt.ylabel('Mean frequency [Hz]')
    plt.savefig(diagnostic_dir + '/fmean_vs_dur.png')

    plt.figure()
    plt.scatter(dur, df, marker='x', s=0.5)
    plt.yscale('log')
    plt.xlabel('Duration [s]')
    plt.ylabel('Frequency range [Hz]')
    plt.savefig(diagnostic_dir + '/df_vs_dur.png')

def generate_stage1_plots_DQFlags(good_clusters, bad_clusters, diagnostic_dir):
    
    mf_good = 0.5 * (good_clusters['fmin'] + good_clusters['fmax'])
    mf_bad = 0.5 * (bad_clusters['fmin'] + bad_clusters['fmax'])
    
    df_good = - (good_clusters['fmin'] - good_clusters['fmax'])
    df_bad =  - (bad_clusters['fmin'] - bad_clusters['fmax'])

    # Frequency / Energy
    plt.figure()
    plt.scatter(mf_good, good_clusters['energy'], marker='x', s=1, label='Passed DQFlags')
    plt.scatter(mf_bad, bad_clusters['energy'], marker='x', s=1, label='Failed DQFlags')
    plt.legend()

    plt.yscale('log')
    plt.xlabel('Mean frequency [Hz]')
    plt.ylabel(r'$E$')
    plt.savefig(diagnostic_dir + '/DQ_fvsE.png')
    
    # Time / Energy
    plt.figure()
    plt.scatter(good_clusters['t_start'], good_clusters['energy'], marker='x', s=1, \
                label='Passed DQFlags')
    plt.scatter(bad_clusters['t_start'], bad_clusters['energy'], marker='x', s=1, \
                label='Failed DQFlags')
    plt.legend()

    plt.yscale('log')
    plt.xlabel('GPS time [s]')
    plt.ylabel(r'$E$')
    plt.savefig(diagnostic_dir + '/DQ_TimevsE.png')


    # Time-frequency distribution
    plt.figure()
    plt.scatter(good_clusters['t_start'], mf_good, marker = 'x', s=1, label='Passed DQFlags')
    plt.scatter(bad_clusters['t_start'], mf_bad, marker = 'x', s=1, label='Failed DQflags')
    plt.legend()
    plt.xlabel('GPS time [s]')
    plt.ylabel('frequency [Hz]')
    plt.title('Clusters repartition in TF plane')
    fname = diagnostic_dir + '/DQ_tf_distribution.png'
    plt.savefig(fname)
    plt.close()

    # Distribution in df
    plt.figure()
    plt.scatter(df_good, good_clusters['energy'], marker='x', s=1, label='Passed DQFlags')
    plt.scatter(df_bad, bad_clusters['energy'], marker='x', s=1, label='Failed DQFlags')
    plt.legend()
    plt.yscale('log')
    plt.xlabel('Frequency width [Hz]')
    plt.ylabel(r'$E$')
    plt.savefig(diagnostic_dir + '/DQ_e_vs_df.png')

import seaborn as sns

def make_bkg_diag_plots(all_triggers, label, diagnostic_dir, thr=np.NINF):
    
    triggers =  all_triggers[all_triggers['p_lambda'] >= thr]
    
    # Select interesting variables
    
    dur = triggers['stop'] - triggers['start']
    fmean = 0.5 * (triggers['fmin'] + triggers['fmax'])
    df = triggers['fmax'] - triggers['fmin']
    variables = ['p_lambda',
                 'snr',
                 'fmin',
                 'fmax',
                 'start',
                 'stop',
                 'tau',
                 'snrfrac1',
                 'npix',
                 'e1_null',
                 'e2_null',
                 'snr1',
                 'snr2',
                 'duration',
                 'frequency_range',
                 'fmean']

    #  Plot distributions   
    for var in variables:
        if var == 'duration':
            values = dur
        elif var == 'frequency_range':
            values = df
        elif var == 'fmean':
            values = fmean
        else:
            values = triggers[var]
        name = var
        filename = diagnostic_dir + '/distribution_' + var + '.png'
        plot_distribution_sns(values, name, filename)
    
    # Plot quantities vs plambda
    varY = triggers['p_lambda']
    nameY = r'$p_{\Lambda}$'
    for var in variables:
        if var == 'p_lambda':
            continue
        elif var == 'duration':
            values = dur
        elif var == 'frequency_range':
            values = df
        elif var == 'fmean':
            values = fmean
        else:
            values = triggers[var]
        
        if var in ['snr1', 'snr2', 'e1_null', 'e2_null', 'npix']:
            xlog = True
        else:
            xlog = False
            
        filename = diagnostic_dir + '/vs_plambda_' + var + '.png'
        plot_vs(values, varY, var, nameY, filename, xlog=xlog)

    # Plot ifo1 vs ifo2 quantities
    plt.figure()
    ax = plt.gca()
    plt.scatter(triggers['snr1'], triggers['snr2'], marker='x', s=0.1, c=triggers['p_lambda'])
    plt.colorbar(label=r'$p_{\Lambda}$')
    ax.set_xlabel('snr1', fontsize=15)
    ax.set_ylabel('snr2', fontsize=15)
    ax.tick_params(labelsize=12)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.grid(which='both')
    plt.tight_layout()
    plt.savefig(diagnostic_dir + '/vs_e1_e2.png')
    plt.close()

    plt.figure()
    ax = plt.gca()
    plt.scatter(triggers['e1_null'], triggers['e2_null'], marker='x', s=0.1, c=triggers['p_lambda'])
    plt.colorbar(label=r'$p_{\Lambda}$')
    ax.set_xlabel('e1_null', fontsize=15)
    ax.set_ylabel('e2_null', fontsize=15)
    ax.tick_params(labelsize=12)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.grid(which='both')
    plt.tight_layout()
    plt.savefig(diagnostic_dir + '/vs_e1null_e2null.png')
    plt.close()

def plot_distribution_sns(variable, name, filename):
    plt.figure(figsize=(16,9))
    ax = plt.gca()
    sns.histplot(variable, ax=ax)
    sns.rugplot(variable, ax=ax)
    ax.set_xlabel(name)
    plt.title('Distribution of ' + name)
    plt.savefig(filename)
    plt.close()

def plot_vs(var1, var2, name1, name2, filename, xlog=False, ylog=False):
    
    plt.figure()
    ax = plt.gca()
    ax.scatter(var1, var2, marker='x', s=0.1, color='orange')
    ax.set_ylabel(name2, fontsize=15)
    ax.set_xlabel(name1, fontsize=15)
    ax.tick_params(labelsize=12)
    if xlog == True:
        ax.set_xscale('log')
    if ylog == True:
        ax.set_yscale('log')
    ax.grid(which='both')
    plt.tight_layout()
    plt.savefig(filename)
    plt.close()
 
        
