#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Aug  5 14:33:21 2020

@author: amacquet
"""

import os

import numpy as np
import matplotlib.pyplot as plt


def plot_ftmap(ftmap, vmin=0, vmax=2, logscale=False):
    figure = ftmap.plot(vmin=vmin, vmax=vmax)
    ax = figure.gca()
    ax.colorbar(label='Whitened PSD')

    return figure

# INJECTIONS plots

def plot_efficiency(x, eff, errors, xlabel, x50, title):

    if xlabel == 'hrss':
        xtitle = r'hrss [$1 / \sqrt{Hz}$]'
    elif xlabel == 'distance':
        xtitle = r'Distance [Mpc]'

    plt.figure()

    plt.errorbar(x, eff, errors, marker='o')
    plt.vlines(x50, 0, 1, label=xlabel + '@50%')
    plt.minorticks_on()
    plt.semilogx()
    plt.xlim([np.min(x), np.max(x)])
    plt.ylabel(r'Efficiency')
    plt.xlabel(xtitle)
    plt.legend()
    plt.savefig(title)
    plt.close()


def generate_diagnostic_plots_inj(triggers, injs, fname, inj_params):
    '''Makes diagnostic plots for each waveform.'''

    plambda = triggers['p_lambda']
    not_null = np.where(plambda>0) # Exclude null triggers (i.e unreconstruced injections)

    # p_lambda of alpha
    name = fname + '/plambda_of_alpha.png'
    plt.figure()
    plt.scatter(injs[not_null,0], plambda[not_null], marker='x', s=0.1)
    plt.xscale('log')
    plt.xlim((np.min(injs[:,0]), np.max(injs[:,0])))
    plt.xlabel(r'Amplitude factor $\alpha$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.savefig(name)
    plt.close()

    # SNR of alpha
    name = fname + '/snr_of_alpha.png'
    plt.figure()
    plt.scatter(injs[not_null,0], triggers[not_null]['snr'])
    plt.xscale('log')
    plt.yscale('log')
    plt.xlabel('Amplitude factor')
    plt.ylabel('Coherent SNR')
    plt.xlim((np.min(injs[:,0]), np.max(injs[:,0])))
    plt.grid()
    plt.savefig(name)
    plt.close()

    # SNR of plambda
    name = fname + '/snr_of_plambda.png'
    plt.scatter(plambda[not_null], np.sqrt(triggers[not_null]['snr']), c=injs[not_null[0], 0])
    plt.colorbar(label='Amplitude factor')
    plt.yscale('log')
    plt.ylabel('Coherent SNR')
    plt.grid()
    plt.savefig(name)
    plt.close()


    #-- Wafevorm reconstruction --#

    # duration of p_lambda
    name = fname + '/duration_of_plambda.png'
    true_duration = inj_params['DURATION']
    plt.figure()
    plt.scatter(plambda[not_null], triggers[not_null]['stop'] - triggers[not_null]['start'], marker='.', c=injs[not_null[0],0])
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
    plt.scatter(plambda[not_null], triggers[not_null]['fmin'], label = 'fmin', marker = 'x', c=injs[not_null[0],0])
    plt.scatter(plambda[not_null], triggers[not_null]['fmax'], label = 'fmax', marker = 'o',c=injs[not_null[0],0])
    plt.colorbar(label='Amplitude factor')
    plt.hlines(true_fmin, 0, np.max(triggers['p_lambda']), label = 'True fmin', color='red')
    plt.grid()
    plt.hlines(true_fmax, 0, np.max(triggers['p_lambda']), label = 'True fmax')
    plt.legend()
    plt.xlabel(r'$p_{Lambda}$')
    plt.ylabel('Frequecy [Hz]')
    plt.savefig(name)
    plt.close()

    # p_lambda distribution
    alphas = np.unique(injs[:,0])
    name = fname + '/hist_plambda.png'
    nbins = int(len(triggers)**(1/3))
    plt.figure()
    for alpha in alphas:
        indexes = np.where(injs[:,0] == alpha)
        good_plambda = plambda[indexes]
        good_plambda = good_plambda[good_plambda>0]
        plt.hist(good_plambda, nbins, histtype='step', label=str(alpha))
    plt.legend()
    plt.xlabel(r'$p_{\Lambda}$')
    plt.savefig(name)
    plt.close()

    # Autopowers of plambda
    name = fname + '/e1_of_plambda.png'
    plt.figure()
    plt.scatter(plambda[not_null], triggers[not_null]['snr1'], marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Autopower 1')
    plt.yscale('log')
    plt.colorbar(label='Amplitude factor')
    plt.grid()
    plt.legend()
    plt.savefig(name)
    plt.close()

    name = fname + '/e2_of_plambda.png'
    plt.figure()
    plt.scatter(plambda[not_null], triggers[not_null]['snr2'], marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel('Autopower 2')
    plt.yscale('log')
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.savefig(name)
    plt.close()

    # Npix of plambda
    name = fname + '/npix_of_plambda.png'
    plt.figure()
    plt.scatter(plambda[not_null], triggers[not_null]['npix'], marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Number of pixels')
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.grid()
    plt.savefig(name)
    plt.close()

    # Residual energies of plambda
    name = fname + '/e1null_of_plambda.png'
    plt.figure()
    plt.scatter(plambda[not_null], np.abs(triggers[not_null]['e1_null']), marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$E_1^0$')
    plt.yscale('log')
    plt.grid()
    ymin = np.min(np.abs(triggers[not_null]['e1_null']))
    ymax = np.max(np.abs(triggers[not_null]['e1_null']))
    plt.ylim((ymin, ymax))
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.savefig(name)
    plt.close()

    name = fname + '/e2null_of_plambda.png'
    plt.figure()
    plt.scatter(plambda[not_null], np.abs(triggers[not_null]['e2_null']), marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel(r'$E_1^0$')
    plt.yscale('log')
    ymin = np.min(np.abs(triggers[not_null]['e1_null']))
    ymax = np.max(np.abs(triggers[not_null]['e1_null']))
    plt.ylim((ymin, ymax))
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.savefig(name)
    plt.close()

    # SNRfrac
    name = fname + '/snrfrac_of_plambda.png'
    plt.figure()
    plt.scatter(plambda[not_null], triggers[not_null]['snrfrac1'], marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel('SNRfrac1')
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.savefig(name)
    plt.close()

    # Autopower ratio
    frac = triggers[not_null]['snr1'] / triggers[not_null]['snr2']
    name = fname + '/eratio_of_plambda.png'
    plt.figure()
    plt.scatter(plambda[not_null], frac, marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel(r'$E_1 / E_2$')
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.savefig(name)
    plt.close()

    name = fname + '/e1_of_e2.png'
    plt.figure()
    plt.scatter(triggers[not_null]['snr1'], triggers[not_null]['snr2'], marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$E_1$')
    plt.xscale('log')
    plt.yscale('log')
    plt.grid()
    plt.ylabel(r'$ E_2$')
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.savefig(name)
    plt.close()

    #TFratio#
    duration = triggers[not_null]['stop'] - triggers[not_null]['start']
    df = triggers[not_null]['fmax'] - triggers[not_null]['fmin']

    name = fname + '/TFratio_of_plambda.png'
    plt.figure()
    plt.scatter(triggers[not_null]['p_lambda'], df / duration, marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel('TFratio (df/dt)')
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.savefig(name)
    plt.close()

# BKG plots

def generate_diagnostic_plots_bkg_everyCut(all_triggers, labels, diagnostic_dir):
    '''Generates diagnostic plots for background analysis. All cuts are superposed'''

    # Trigger distribution in t-f plane
    plt.figure()
    for i in range(len(all_triggers)):
        triggers = all_triggers[i]
        label = labels[i]
        plt.scatter((triggers['start'] + triggers['stop']) / 2,  (triggers['fmin'] + triggers['fmax']) / 2, marker='x', s=0.1, label=label)
    plt.xlabel('GPS time [s]')
    plt.ylabel('Mean frequency [Hz]')
    plt.savefig(diagnostic_dir + '/freq_vs_time.png')
    plt.title('Trigger repartition')
    plt.legend()
    plt.close()

    # p_lambda of time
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
        plt.scatter(triggers['p_lambda'], np.sqrt(triggers['snr']), label=label, marker='x', s=0.1)
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel(r'$SNR_{\Gamma}$')
    plt.yscale('log')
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
    plt.ylabel(r'$E_1^0$')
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
    plt.ylabel(r'$E_2^0$')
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
    plt.savefig(diagnostic_dir + '/plambda_e1.png')
    plt.close()

    plt.figure()
    plt.scatter(triggers['snr2'], triggers['p_lambda'], marker='x', s=0.1)
    plt.xscale('log')
    plt.xlabel(r'$E_2$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.savefig(diagnostic_dir + '/plambda_e2.png')
    plt.close()

    # Residual energies - plambda
    plt.figure()
    plt.scatter(np.abs(triggers['e1_null']), triggers['p_lambda'], marker='x', s=0.1)
    plt.xlabel(r'$E_1^0$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.xscale('log')
    plt.savefig(diagnostic_dir + '/plambda_e10.png')
    plt.close()

    plt.figure()
    plt.scatter(np.abs(triggers['e2_null']), triggers['p_lambda'], marker='x', s=0.1)
    plt.xlabel(r'$E_2^0$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.xscale('log')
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
    plt.legend()
    plt.savefig(diagnostic_dir + '/e1_e2.png')
    plt.close()

    # E10 - E20
    plt.figure()
    plt.scatter(np.abs(triggers['e1_null']), np.abs(triggers['e2_null']), marker='x', s=0.1, c=pl)
    plt.colorbar(label=r'$p_{\Lambda}$')
    plt.legend()
    plt.xlabel(r'$E_1$')
    plt.xlabel(r'$E_2$')
    plt.xscale('log')
    plt.yscale('log')
    plt.savefig(diagnostic_dir + '/e1_e2_null.png')
    plt.close()


# STAGE 1 plots

def generate_stage1_plots(clusters, diagnostic_dir):
    '''Generates diagnostic plots for stage1 post-processing.'''
    # Distribution in frequency (for frequency notch tuning)
    plt.figure()
    plt.scatter(clusters['fmin'], clusters['energy'], marker='x', s=0.5, label='fmin')
    plt.scatter(clusters['fmin'], clusters['energy'], marker='x', s=0.5, label='fmax')
    plt.yscale('log')
    plt.legend()
    plt.xlabel('Frequency [Hz]')
    plt.ylabel(r'$E$')
    plt.savefig(diagnostic_dir + '/e_vs_f.png')

    # Time-frequency distribution
    plt.figure()
    fmean =  (clusters['fmin'] + clusters['fmax']) / 2
    tmean = (clusters['t_start'] + clusters['t_end']) / 2
    plt.scatter(tmean, fmean, marker = 'x', s=0.5, c=np.log(clusters['energy']))
    plt.colorbar(label=r'$\log E$')
    plt.xlabel('GPS time [s]')
    plt.ylabel('frequency [Hz]')
    plt.title('Clusters repartition in TF plane')
    fname = diagnostic_dir + '/tf_distribution.png'
    plt.savefig(fname)
    plt.close()

    # Distribution in duration
    dur = clusters['t_end'] - clusters['t_start']
    plt.figure()
    plt.scatter(dur, clusters['energy'], marker='x', s=0.5)
    plt.yscale('log')
    plt.xlabel('Duration [s]')
    plt.ylabel(r'$E$')
    plt.savefig(diagnostic_dir + '/e_vs_dur.png')

    # Distribution in time
    plt.figure()
    plt.scatter(tmean, clusters['energy'], marker='x', s=0.5)
    plt.yscale('log')
    plt.xlabel('GPS time [s]')
    plt.ylabel(r'$E$')
    plt.savefig(diagnostic_dir + '/e_vs_time.png')

    # Distribution in df
    df = clusters['fmax'] - clusters['fmin']
    plt.figure()
    plt.scatter(df, clusters['energy'], marker='x', s=0.5)
    plt.yscale('log')
    plt.xlabel('Frequency width [Hz]')
    plt.ylabel(r'$E$')
    plt.savefig(diagnostic_dir + '/e_vs_df.png')





















