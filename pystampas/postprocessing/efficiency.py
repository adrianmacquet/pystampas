#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 10 11:29:50 2019

@author: amacquet
"""

import os
import warnings


import yaml
import numpy as np
import matplotlib.pyplot as plt
plt.style.use('seaborn')

warnings.filterwarnings("ignore")

trigger_type = np.dtype([('snr', np.float64), ('lambda', np.float64),  ('start', np.float64), \
                         ('stop', np.float64),  ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ra', np.float64), ('dec', np.float64), ('det1', str), \
                         ('det2', str)])

inj_type  = np.dtype([('alpha', np.float64),  ('start', np.float64), \
                         ('stop', np.float64),  ('fmin', np.float64),  ('fmax', np.float64), \
                         ('ra', np.float64), ('dec', np.float64), ('iota', np.float64), \
                         ('psi', np.float64)])


wdir = '/home/amacquet/PyStampas/dev/one_day/inj_195/adiA'
null_trigger = np.zeros(1, dtype=trigger_type)



#from pystampas.params import read_inj_params2

def post_process_inj(project_folder, title):

    # Read parameters
    with open(project_folder + '/params/inj.yml', 'r') as f:
        params = yaml.load(f, Loader=yaml.FullLoader)

    with open(project_folder + '/params/postproc.yml', 'r') as f:
        postproc_params = yaml.load(f, Loader=yaml.FullLoader)

    # Create the results folder in public_html and copy important files in it
    results_folder = postproc_params['FOLDER'] + '/' + title

    os.makedirs(results_folder, exist_ok=True)
    os.popen('cp ' + project_folder + '/params/inj.yml'  + results_folder)
    os.popen('cp ' + project_folder + '/analysis.yml'  + results_folder)
    os.popen('cp ' + project_folder + '/meta.yml'  + results_folder)

    for wvf in os.listdir(project_folder + '/inj'):
        os.makedirs(results_folder + '/' + wvf, exist_ok=True)
        with open(os.environ['STAMPASDIR'] + '/waveforms/' + wvf +'.yml', 'r') as f:
            inj_params = yaml.load(f, Loader=yaml.FullLoader)

        # Extract triggers
        triggers, injs = extract_triggers_inj(project_folder + '/inj/' + wvf, params['INJ']['N_INJ'])
        # Apply veto


        # Efficiency
        for thr in postproc_params['THRESHOLDS']:
            print(thr)
            alphas, efficiency = compute_efficiency(triggers, injs, threshold = thr)
            plot_efficiency(alphas, efficiency, params['INJ']['N_INJ'], results_folder + '/' + wvf, inj_params, thr)

        # Missed / found

        # Diagnostic plots



def extract_triggers_inj(wvf_dir, n_inj):

    alphas = os.listdir(wvf_dir)

    good_triggers = np.empty(0, dtype=trigger_type)
    injections = np.empty(9)

    # Loop over alpha factors
    for j, alpha in enumerate(alphas):
        if alpha == 'noWvf':
            continue

        # Loop over injections - Read inj parameters, triggers detected and triggers detected without inj
        for i in range(n_inj):
            trigger_file = wvf_dir + '/' + alpha + '/triggers_' + str(i) + '.txt'
            bkg_trigger_file = wvf_dir + '/' + 'noWvf' + '/triggers_' + str(i) + '.txt'
            inj_file = wvf_dir + '/' + alpha + '/inj_' + str(i) + '.txt'

            try:
                triggers = np.loadtxt(trigger_file, dtype=trigger_type, ndmin=1)
                bkg_triggers = np.loadtxt(bkg_trigger_file, dtype=trigger_type, ndmin=1)
                inj = np.loadtxt(inj_file)
            except OSError:
                print('Error : impossible to read file for')
                print(inj_file)
                continue

            good_trigger = associate_injection(inj, triggers, bkg_triggers)
            good_triggers = np.append(good_triggers, good_trigger)
            injections = np.vstack((injections, inj))
    injections = np.delete(injections, 0, axis=0)
    return good_triggers, injections

def compute_efficiency(triggers, injs, threshold=0.1):

    alphas = np.unique(injs[:,0])
    efficiency = np.zeros(len(alphas))

    # Loop over alpha factors
    for j, alpha in enumerate(alphas):

        i_triggers = np.where(injs[:,0] == alpha)
        good_triggers = triggers[i_triggers]
        n_recovered = len(good_triggers[good_triggers['lambda'] >= threshold])
        efficiency[j] = n_recovered / len(good_triggers)

    order = np.argsort(alphas)
    alphas = np.sort(alphas)
    efficiency = efficiency[order]

    return alphas, efficiency

def associate_injection(inj, triggers, bkg_triggers):
    """Tries to associate a trigger to an injection.
    Parameters
    ----------
    inj : injection parameters
    triggers : list of triggers
    bkg_triggers : list of triggers detected without injection

    Returns
    ----------
    good_trigger : the trigger which matches the injection with the highest statistic (if there is
    none, it is a dummy null trigger).
    """
    inj_start = inj[1]
    inj_stop = inj[2]
    inj_fmin = inj[3]
    inj_fmax = inj[4]


    # Step 1 : Select triggers that overlap the injection in time and frequency range
    overlap = np.where((triggers['start'] < inj_stop)&(triggers['stop'] > inj_start)&(triggers['fmin'] < inj_fmax)&(triggers['fmax'] > inj_fmin))
    overlap_bkg = np.where((bkg_triggers['start'] < inj_stop)&(bkg_triggers['stop'] > inj_start)&(bkg_triggers['fmin'] < inj_fmax)&(bkg_triggers['fmax'] > inj_fmin))

    if len(overlap[0]) == 0:
        return null_trigger

    triggers = triggers[overlap]
    bkg_triggers = bkg_triggers[overlap_bkg]

    # Step 2 : remove triggers that are also found without injection
    wrong_triggers_id = np.empty(0)
    for i, t1 in enumerate(triggers):
        for t2 in bkg_triggers:
            if compare_triggers(t1,t2) == True:
                wrong_triggers_id = np.append(wrong_triggers_id, i)
    triggers = np.delete(triggers, wrong_triggers_id)
    if len(triggers) == 0:
        return null_trigger
    elif len(triggers) == 1:
        return triggers[0]
    else:
        i = np.argmax(triggers['lambda'])
        return triggers[i]

def compare_triggers(t1, t2):

    if not np.isclose(t1['start'], t2['start'], rtol=1):
        return False
    if not np.isclose(t1['fmin'], t2['fmin'], rtol=1):
        return False
    return True


def plot_efficiency(alphas, eff, n, folder, params, thr):


    order = np.argsort(alphas)
    alphas = np.sort(alphas)
    eff = eff[order]

    errors = np.sqrt(eff * (1 - eff) / n)

    hrss_0 = params['HRSS']
    hrss = hrss_0*np.sqrt(alphas)
    distance_0 = params['DISTANCE']
    distance = distance_0 / np.sqrt(alphas)

    plt.errorbar(hrss, eff, errors, marker='o')
    plt.legend()
    plt.minorticks_on()
    plt.xscale('log')
    plt.xlim([np.min(hrss), np.max(hrss)])
    plt.ylabel(r'Efficiency')
    plt.xlabel(r'hrss [$1 / \sqrt{Hz}$]')
    plt.savefig(folder +'/efficiency_hrss_thr=' + str(thr) + '+.png')
    plt.close()

    plt.errorbar(distance, eff, errors, marker='x')
    plt.legend()
    plt.minorticks_on()
    plt.xscale('log')
    plt.xlim([np.min(distance), np.max(distance)])
    plt.ylabel(r'Efficiency')
    plt.xlabel(r'Distance [Mpc]')
    plt.savefig(folder +'/efficiency_distance_thr=' + str(thr) + '+.png')
    plt.close()





