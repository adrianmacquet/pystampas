#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov  8 09:26:52 2019

@author: amacquet
"""

import os

import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
plt.style.use('seaborn')

from pystampas.params import read_params, read_inj_params
from pystampas.jobs import trigger_type

# Post-processing efficiency estimation

def efficiency_estimation(search_dir):

    os.chdir(search_dir)
    params = read_params('postproc')

    # Post-processing output will be put in the report/inj subfolder
    results_dir = search_dir +'/report/INJ'
    os.makedirs(results_dir, exist_ok=True)
    os.popen('cp ' + search_dir + '/params/inj.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/params/postproc.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/analysis.yml '  + results_dir)
    os.popen('cp ' + search_dir + '/meta.yml '  + results_dir)

    for wvf in os.listdir(search_dir + '/inj/raw'):
        os.makedirs(results_dir + '/' + wvf, exist_ok=True)
        inj_params = read_inj_params(wvf)

        # Read triggers and injs for all kinds of vetos (performed in extract_triggers)
        for veto in params['VETOS']:
            fname_triggers = search_dir + '/inj/results/triggers_' + veto + '_' + wvf + '.txt'
            fname_injs = search_dir + '/inj/results/injs_' + veto + '_' + wvf + '.txt'
            triggers = np.loadtxt(fname_triggers, dtype=trigger_type, ndmin=1)
            injs = np.loadtxt(fname_injs)

            # Compute and plot efficiency for different vetos and p_lambda thresholds
            n_plots = len(params['THRESHOLDS'])
            fig, ax = plt.subplots(nrows=n_plots, ncols=2, sharey=True)

            for i, thr in enumerate(params['THRESHOLDS']):
                alphas, efficiency, errors = compute_efficiency(triggers, injs, threshold=thr)
                title = 'Threshold = ' + str(thr)
                plot_efficiency(ax[i,:],alphas, efficiency, errors, title, inj_params)
                data = np.vstack((alphas, efficiency, errors))
                np.savetxt(results_dir + '/' + wvf + '/eff_' + veto + '_' + str(thr) + '.txt', data)

            plt.tight_layout()
            fig.savefig(results_dir + '/' + wvf + '/efficiency_' + veto +'.png')

            fname = results_dir + '/' + wvf + '/' + veto
            generate_diagnostic_plots(triggers, injs, fname, inj_params)

    # Missed / found

    # Diagnostic plots

def generate_diagnostic_plots(triggers, injs, fname, inj_params):

    # p_lambda of alpha
    name = fname + '_plambda_of_alpha.png'
    plt.figure()
    plt.scatter(injs[:,0], triggers['p_lambda'])
    plt.xscale('log')
    plt.xlim((np.min(injs[:,0]), np.max(injs[:,0])))
    plt.xlabel(r'Amplitude factor $\alpha$')
    plt.ylabel(r'$p_{Lambda}$')
    plt.savefig(name)
    plt.close()

    # duration of p_lambda
    name = fname + '_duration_of_plambda.png'
    true_duration = inj_params['DURATION']
    plt.figure()
    plt.scatter(triggers['p_lambda'], triggers['stop'] - triggers['start'], marker='.')
    plt.hlines(true_duration, 0, np.max(triggers['p_lambda']))
    plt.xlabel(r'$p_{Lambda}$')
    plt.ylabel('Duration [s]')
    plt.savefig(name)
    plt.close()
    # fmin, fmax of p_lambda
    name = fname + '_freq_of_plambda.png'
    true_fmin = inj_params['FMIN']
    true_fmax = inj_params['FMAX']

    true_duration = inj_params['DURATION']
    plt.figure()
    plt.scatter(triggers['p_lambda'], triggers['fmin'], label = 'fmin', marker = '.')
    plt.scatter(triggers['p_lambda'], triggers['fmax'], label = 'fmax', marker = '.')

    plt.hlines(true_fmin, 0, np.max(triggers['p_lambda']), label = 'True fmin')
    plt.hlines(true_fmax, 0, np.max(triggers['p_lambda']), label = 'True fmax')
    plt.legend()
    plt.xlabel(r'$p_{Lambda}$')
    plt.ylabel('Duration [s]')
    plt.savefig(name)
    plt.close()


def compute_efficiency(triggers, injs, threshold=0.1):

    alphas = np.unique(injs[:,0])
    efficiency = np.zeros(len(alphas))
    errors = np.zeros(len(alphas))

    # Loop over alpha factors
    for j, alpha in enumerate(alphas):

        i_triggers = np.where(injs[:,0] == alpha)
        good_triggers = triggers[i_triggers]
        n_recovered = len(good_triggers[good_triggers['p_lambda'] >= threshold])
        efficiency[j] = n_recovered / len(good_triggers)
        errors[j] = np.sqrt(efficiency[j] * (1 - efficiency[j]) / len(good_triggers))

    order = np.argsort(alphas)
    alphas = np.sort(alphas)
    efficiency = efficiency[order]

    return alphas, efficiency, errors


def plot_efficiency(ax, alphas, eff, errors, title, params):

    hrss_0 = params['HRSS']
    hrss = hrss_0*np.sqrt(alphas)
    hrss_50 = compute_hrss50(hrss, eff, errors)
    print(hrss_50)
    distance_0 = params['DISTANCE']
    distance = distance_0 / np.sqrt(alphas)

    ax[0].errorbar(hrss, eff, errors, marker='o')
    ax[0].vlines(hrss_50,0,1)
    ax[0].minorticks_on()
    ax[0].semilogx()
    ax[0].set_xlim([np.min(hrss), np.max(hrss)])
    ax[0].set_ylabel(r'Efficiency')
    ax[0].set_xlabel(r'hrss [$1 / \sqrt{Hz}$]')
    ax[0].set_title(title + '_hrss')

    ax[1].errorbar(distance, eff, errors, marker='x')
    ax[1].legend()
    ax[1].minorticks_on()
    ax[1].semilogx()
    ax[1].set_xlim([np.min(distance), np.max(distance)])
    ax[1].set_ylabel(r'Efficiency')
    ax[1].set_xlabel(r'Distance [Mpc]')
    ax[1].set_title(title + '_distance')


def compute_hrss50(hrss, eff, err):

    def logistic_curve(x, k , x0):
        return 1 / (1 + np.exp(-k * (x - x0)))
    print(np.mean(eff))
    popt, pcov = curve_fit(logistic_curve, np.log10(hrss), eff, p0=[5, np.mean(np.log10(hrss))])
    print(popt)
    hrss_50 = 10**popt[1]
    return hrss_50


def notch(ftmap, thr, rho):

    N_sup = np.count_nonzero(ftmap.abs()[:].value>=thr, axis=0)
    N_tot = ftmap.shape[0]
    rho_d = N_sup/N_tot
    do_notch = (rho_d>=thr)

    return rho_d

