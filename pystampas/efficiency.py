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

custom_type = np.dtype([('waveform', 'U20'), ('hrss50', float), ('dist50', float)])

def efficiency_estimation(injs_dir, thr):


    # Post-processing output will be put in the report/injections subfolder
    results_dir = './report/injections'
    os.makedirs(results_dir, exist_ok=True)
    os.popen('cp ./params/inj.yml '  + results_dir)
    os.popen('cp ./analysis.yml '  + results_dir)
    os.popen('cp ./meta.yml '  + results_dir)

    waveforms = os.listdir(injs_dir + '/raw')
    hrss_50 = np.zeros(len(waveforms))
    dist_50 = np.zeros(len(waveforms))

    summary = np.zeros(0,dtype=custom_type)

    for i, wvf in enumerate(waveforms):
        print('Waveform : ' + wvf)
        os.makedirs(results_dir + '/' + wvf, exist_ok=True)
        inj_params = read_inj_params(wvf)

        # Read triggers and injections
        fname_triggers = injs_dir + '/results/triggers_H1L1_' + wvf + '.txt'
        fname_injs = injs_dir + '/results/injs_H1L1_' + wvf + '.txt'
        triggers = np.loadtxt(fname_triggers, dtype=trigger_type, ndmin=1)
        injs = np.loadtxt(fname_injs)

        # Compute and plot efficiency
        alphas, efficiency, errors = compute_efficiency(triggers, injs, threshold=thr)

        hrss = inj_params['HRSS'] * np.sqrt(alphas)
        distance = inj_params['DISTANCE'] / np.sqrt(alphas)

        hrss50 = compute_hrss50(hrss, efficiency, errors)
        temp = (hrss50 / inj_params['HRSS'])
        dist50  = inj_params['DISTANCE'] / temp

        hrss_50[i] = hrss50
        dist_50[i] = dist50

        res = np.array([(wvf, hrss50, dist50)], dtype=custom_type)
        summary = np.append(summary, res)

        print('hrss @50% : ' + format(hrss50, '.3e'))
        print('distance @50% : ' + format(dist50, '.3f'))

        plot_efficiency(hrss, efficiency, errors, 'hrss', hrss50, results_dir + '/' + wvf + '/efficiency_hrss_' + str(thr) + '.png')
        plot_efficiency(distance, efficiency, errors, 'distance', dist50, results_dir + '/' + wvf + '/efficiency_dist_' + str(thr) + '.png')

        data = np.vstack((alphas, efficiency, errors))
        np.savetxt(results_dir + '/' + wvf + '/eff_' + str(thr) + '.txt', data)

        # Generate diagnostic plots
        folder = results_dir + '/' + wvf + '/diagnostic'
        os.makedirs(folder, exist_ok=True)
        generate_diagnostic_plots(triggers, injs, folder, inj_params)

    np.savetxt(results_dir + '/summary.txt', summary, fmt='%s')

    # Generate html pages

    print('Post-processing done.')


def generate_diagnostic_plots(triggers, injs, fname, inj_params):

    # p_lambda of alpha
    name = fname + '/plambda_of_alpha.png'
    plt.figure()
    plt.scatter(injs[:,0], triggers['p_lambda'])
    plt.xscale('log')
    plt.xlim((np.min(injs[:,0]), np.max(injs[:,0])))
    plt.xlabel(r'Amplitude factor $\alpha$')
    plt.ylabel(r'$p_{Lambda}$')
    plt.savefig(name)
    plt.close()

    # duration of p_lambda
    name = fname + '/duration_of_plambda.png'
    true_duration = inj_params['DURATION']
    plt.figure()
    plt.scatter(triggers['p_lambda'], triggers['stop'] - triggers['start'], marker='.')
    plt.hlines(true_duration, 0, np.max(triggers['p_lambda']))
    plt.xlabel(r'$p_{Lambda}$')
    plt.ylabel('Duration [s]')
    plt.savefig(name)
    plt.close()
    # fmin, fmax of p_lambda
    name = fname + '/freq_of_plambda.png'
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


def compute_hrss50(hrss, eff, err):

    def logistic_curve(x, k , x0):
        return 1 / (1 + np.exp(-k * (x - x0)))
    #print(np.mean(eff))
    try:
        popt, pcov = curve_fit(logistic_curve, np.log10(hrss), eff, p0=[5, np.mean(np.log10(hrss))])
    except RuntimeError:
        print('Fitting for hrss @50% did not converge')
        popt = (0,0)
    #print(popt)
    hrss_50 = 10**popt[1]
    return hrss_50



