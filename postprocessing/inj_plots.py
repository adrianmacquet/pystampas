#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Functions to generate diagnostic plots for INJ postprocessing.
"""

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.optimize import curve_fit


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
    try:
        popt, pcov = curve_fit(logistic_curve, np.log10(x), eff, p0=p0)
    except:
        popt = p0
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

def make_diagnostic_plots_inj(triggers, injs, fname, inj_params, statistic):
    """Generate all kind of plots to visualize injections recovery."""

    # Exclude null triggers (dummy entries used in the case where no trigger is associated to an injection)
    recovered = triggers['start1'] > 0
    all_triggers = triggers.copy()
    all_injs = injs.copy()
    triggers = triggers[recovered]
    injs = injs[recovered]

    if len(triggers) == 0:
        print('Zero trigger recovered for waveform ' + all_injs['waveform'][0])
        return

    plambda = triggers['p_lambda']
    Llambda = triggers['L_lambda']
    log_alpha = np.log10(injs['alpha'])

    ## - Detection statistics vs amplitude factor - ##
    
    name = fname + '/plambda_vs_alpha.png'
    plt.figure()
    plt.scatter(injs['alpha'], plambda)
    plt.xscale('log')
    plt.xlim((np.min(injs["alpha"]), np.max(injs["alpha"])))
    plt.xlabel(r'Amplitude factor $\alpha$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.savefig(name)
    plt.close()

    name = fname + '/Llambda_vs_alpha.png'
    plt.figure()
    plt.scatter(injs['alpha'], Llambda)
    plt.xscale('log')
    plt.xlim((np.min(injs["alpha"]), np.max(injs["alpha"])))
    plt.xlabel(r'Amplitude factor $\alpha$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.yscale('log')
    plt.grid()
    plt.savefig(name)
    plt.close()

    name = fname + '/snr_of_alpha.png'
    plt.figure()
    plt.scatter(injs['alpha'], triggers['snr_gamma'])
    plt.xscale('log')
    #plt.yscale('log')
    plt.xlabel('Amplitude factor')
    plt.ylabel(r'$SNR_{\Gamma}$')
    plt.xlim((np.min(injs['alpha']), np.max(injs['alpha'])))
    plt.ylim((np.min(triggers['snr_gamma']), np.max(triggers['snr_gamma'])))
    plt.xscale('log')
    plt.grid()
    plt.savefig(name)
    plt.close()

    ## - MISSED/FOUND plots - ##
    
    name = fname + '/missedfound3.png'
    alphas = np.unique(all_injs['alpha'])
    alphas = np.sort(alphas)
    plt.figure()
    ax = plt.gca()
    
    for i, alpha in enumerate(alphas):
        index = np.where(all_injs['alpha'] == alpha)
        good_injs = all_injs[index]
        good_triggers = all_triggers[index]
        n_inj = len(good_injs)
        #n_recovered = len(good_injs[good_injs['found'] == True])
        n_missed = len(good_injs[good_injs['found'] == False])
        n_missed_stage1 = len(good_triggers[good_triggers['start1']==0])

        #green = n_recovered / n_inj
        orange = n_missed / n_inj
        red = n_missed_stage1 / n_inj

        b1 = ax.bar(i, 1, color='g')
        b2 = ax.bar(i, orange, color='orange')
        b3 = ax.bar(i, red, color='r')

    
    plt.legend([b1, b2, b3], ['Found', 'Below threshold', 'Missed'])
    plt.savefig(name)
    plt.close()

    name = fname + '/missedfound2.png'
    plt.figure()
    ax = plt.gca()
    
    for i, alpha in enumerate(alphas):
        index = np.where(all_injs['alpha'] == alpha)
        good_injs = all_injs[index]
        good_triggers = all_triggers[index]
        n_inj = len(good_injs)

        found = np.where(good_injs['found']==True)
        missed = np.where(good_injs['found']==False)

        a = np.repeat(alpha, n_inj)
    
        f = ax.scatter(a[found], good_triggers[found]['p_lambda'], marker='x', color='g')
        m = ax.scatter(a[missed], good_triggers[missed]['p_lambda'], marker='x', color='r')
    ax.set_xlabel('Amplitude factor')
    ax.set_xscale('log')
    ax.set_ylabel('p_lambda')
    plt.legend([f, m, b3], ['Found', 'Missed'])
    plt.savefig(name)
    plt.close()


    #-- Wafevorm reconstruction --#

    # duration of p_lambda
    name = fname + '/duration_of_plambda.png'
    true_duration = inj_params['DURATION']
    plt.figure()
    plt.scatter(plambda, triggers['duration'], marker='.', c=log_alpha)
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
        index = np.where(all_injs['alpha']==float(alpha))
        good_triggers = all_triggers[index]
        good_plambda = good_triggers['p_lambda']
        plt.hist(good_plambda, nbins, histtype='step', label=format(alpha, '.2e'))
    plt.legend()
    plt.xlabel(r'$p_{\Lambda}$')
    plt.savefig(name)
    plt.close()

    # Autopowers of plambda
    snrs = np.column_stack((triggers['snr1'], triggers['snr2']))
    for i in range(2):
        name = fname + '/e' + str(i) + '_of_plambda.png'
        plt.figure()
        plt.scatter(plambda, snrs[:,i], marker='.', c=log_alpha)
        plt.xlabel(r'$p_{\Lambda}$')
        plt.ylabel(r'$E_1$')
        plt.yscale('log')
        plt.colorbar(label='Amplitude factor')
        plt.grid()
        plt.savefig(name)
        plt.close()

