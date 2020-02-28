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
plt.style.use('default')

from pystampas.params import read_params, read_inj_params
from pystampas.jobs import trigger_type

# Post-processing efficiency estimation

custom_type = np.dtype([('waveform', str), ('hrss50', float), ('dist50', float)])

def estimate_efficiency(results_folder, report_folder, ifos, thr):

    # Post-processing output will be put in the report/injections subfolder

    os.popen('cp params/inj.yml '  + report_folder)
    os.popen('cp analysis.yml '  + report_folder)
    os.popen('cp meta.yml '  + report_folder)

    waveforms = os.listdir(results_folder + '/' + ifos)
    hrss_50 = np.zeros(len(waveforms))
    dist_50 = np.zeros(len(waveforms))

    summary = np.zeros(0,dtype=custom_type)

    for i, wvf in enumerate(waveforms):
        print('Waveform : ' + wvf)
        os.makedirs(report_folder + '/' + wvf, exist_ok=True)
        inj_params = read_inj_params(wvf)

        # Read triggers and injections
        fname_triggers = results_folder + '/results/triggers_' + ifos + '_' + wvf + '.txt'
        fname_injs = results_folder + '/results/injs_' + ifos + '_' + wvf + '.txt'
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

        plot_efficiency(hrss, efficiency, errors, 'hrss', hrss50, report_folder + '/' + wvf + '/efficiency_hrss_' + str(thr) + '.png')
        plot_efficiency(distance, efficiency, errors, 'distance', dist50, report_folder + '/' + wvf + '/efficiency_dist_' + str(thr) + '.png')

        data = np.vstack((alphas, efficiency, errors))
        np.savetxt(report_folder + '/' + wvf + '/eff_' + str(thr) + '.txt', data)

        # Generate diagnostic plots
        folder = report_folder + '/' + wvf + '/diagnostic'
        os.makedirs(folder, exist_ok=True)
        generate_diagnostic_plots(triggers, injs, folder, inj_params)

    np.savetxt(report_folder + '/summary.txt', summary, fmt='%s')

    # Generate html pages

    print('Post-processing done.')


def generate_diagnostic_plots(triggers, injs, fname, inj_params):

    plambda = triggers['p_lambda']
    not_null = np.where(plambda>0)
    # p_lambda of alpha
    name = fname + '/plambda_of_alpha.svg'
    plt.figure()
    plt.scatter(injs[not_null,0], plambda[not_null])
    plt.xscale('log')
    plt.xlim((np.min(injs[:,0]), np.max(injs[:,0])))
    plt.xlabel(r'Amplitude factor $\alpha$')
    plt.ylabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.savefig(name)
    plt.close()

    # SNR of alpha
    name = fname + '/snr_of_alpha.svg'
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
    # duration of p_lambda
    name = fname + '/duration_of_plambda.svg'
    true_duration = inj_params['DURATION']
    plt.figure()
    plt.scatter(plambda[not_null], triggers[not_null]['stop'] - triggers[not_null]['start'], marker='.', c=injs[not_null[0],0])
    plt.hlines(true_duration, 0, np.max(triggers['p_lambda']), label='Waveform duration')
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Duration [s]')
    plt.colorbar(label='Amplitude factor')
    plt.legend()
    plt.savefig(name)
    plt.close()

    # SNR of plambda
    name = fname + '/snr_of_plambda.svg'
    plt.scatter(plambda[not_null], np.sqrt(triggers[not_null]['snr']), c=injs[not_null[0], 0])
    plt.colorbar(label='Amplitude factor')
    plt.yscale('log')
    plt.ylabel('Coherent SNR')
    plt.grid()
    plt.savefig(name)
    plt.close()

    # fmin, fmax of p_lambda
    name = fname + '/freq_of_plambda.svg'
    true_fmin = inj_params['FMIN']
    true_fmax = inj_params['FMAX']

    true_duration = inj_params['DURATION']
    plt.figure()
    plt.scatter(plambda[not_null], triggers[not_null]['fmin'], label = 'fmin', marker = 'x', c=injs[not_null[0],0])
    plt.scatter(plambda[not_null], triggers[not_null]['fmax'], label = 'fmax', marker = 'o',c=injs[not_null[0],0])
    plt.colorbar(label='Amplitude factor')
    plt.hlines(true_fmin, 0, np.max(triggers['p_lambda']), label = 'True fmin', color='red')
    plt.hlines(true_fmax, 0, np.max(triggers['p_lambda']), label = 'True fmax')
    plt.legend()
    plt.xlabel(r'$p_{Lambda}$')
    plt.ylabel('Frequecy [Hz]')
    plt.savefig(name)
    plt.close()

    # p_lambda distribution
    alphas = np.unique(injs[:,0])
    name = fname + '/hist_plambda.svg'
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
    name = fname + '/e1_of_plambda.svg'
    plt.figure()
    plt.scatter(plambda[not_null], np.sqrt(triggers[not_null]['snr1']), marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Autopower 1')
    plt.yscale('log')
    plt.colorbar(label='Amplitude factor')
    plt.savefig(name)
    plt.close()

    name = fname + '/e2_of_plambda.svg'
    plt.figure()
    plt.scatter(plambda[not_null], np.sqrt(triggers[not_null]['snr2']), marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel('Autopower 2')
    plt.yscale('log')

    plt.colorbar(label='Amplitude factor')
    plt.savefig(name)
    plt.close()

    # Npix of plambda
    name = fname + '/npix_of_plambda.svg'
    plt.figure()
    plt.scatter(plambda[not_null], triggers[not_null]['npix'], marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Number of pixels')
    plt.colorbar(label='Amplitude factor')
    plt.savefig(name)
    plt.close()

    # Null energies of plambda
    name = fname + '/e1null_of_plambda.svg'
    plt.figure()
    plt.scatter(plambda[not_null], np.sqrt(triggers[not_null]['e1_null']), marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.ylabel('Null energy 1')
    plt.yscale('log')
    plt.colorbar(label='Amplitude factor')
    plt.savefig(name)
    plt.close()

    name = fname + '/e2null_of_plambda.svg'
    plt.figure()
    plt.scatter(plambda[not_null], np.sqrt(triggers[not_null]['e2_null']), marker='.', c=injs[not_null[0],0])
    plt.xlabel(r'$p_{\Lambda}$')
    plt.grid()
    plt.ylabel('Null energy 2')
    plt.yscale('log')

    plt.colorbar(label='Amplitude factor')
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
    print(np.mean(eff))
    try:
        popt, pcov = curve_fit(logistic_curve, np.log10(hrss), eff, p0=[5, np.mean(np.log10(hrss))])
        print(popt)
        hrss_50 = 10**popt[1]
    except:
        hrss_50 = -1
    return hrss_50



