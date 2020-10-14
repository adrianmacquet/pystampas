#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov  8 09:26:52 2019

@author: amacquet
Post-processing for background dag.
"""

import os
import sys
from itertools import permutations

import yaml
import numpy as np
import matplotlib.pyplot as plt

from pystampas.loader import load_spectrogram

from generate_html import make_bkg_html
from extract_trigger import merge_triggers, apply_single_cut, apply_multiple_cuts
from plots import generate_diagnostic_plots_bkg_everyCut, generate_diagnostic_plots_bkg, plot_ftmap


def run_background_postprocessing(ifos, html_dir):
    '''Performs post-processing for a background dag (STAGE 2).'''

    print('Post-processing for stage 2 - BKG...\n')

    os.makedirs(html_dir, exist_ok=True)
    # Select results directory
    stage2_dir = input('Select background stage 2 directory (default : stage2/) :')
    if stage2_dir == '':
        stage2_dir = 'stage2'
    if not os.path.exists(stage2_dir):
        print('Error : ' + stage2_dir + ' not found.')
        sys.exit(1)

    # Check for inverse ifo order (L1H1 / H1L1)
    inverted_order = ifos[2:] + ifos[:2]
    if not (os.path.exists(stage2_dir + '/' + ifos) and os.path.exists(stage2_dir + '/' + inverted_order)):
        print('Error : path to stage2 triggers not found.')
        sys.exit(1)

    # Extract  and merge triggers
    skip = input('Skip extract triggers (y/n) ? ')  # Skip extract triggers if already done to save time
    if not(skip == 'y' or skip == 'yes' or skip == True):

        extract_background_triggers(stage2_dir, ifos[2:], ifos[:2])

    # Apply vetos
    with open('postprocessing/vetos.yml', 'r') as  f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    print('Apply vetos...')
    for cut in vetos.keys():
        if cut == 'noCut':
            continue
        apply_veto(stage2_dir, ifos, vetos, cut)

    apply_veto(stage2_dir, ifos, vetos, 'allCut')
    print('\n')

    # Analyze background
    report_dir = 'report/' + stage2_dir
    os.makedirs(report_dir, exist_ok=True)

    print('Analyze background...')
    analyze_background(stage2_dir + '/results', report_dir, ifos, vetos)


    # Generate html pages

    make_bkg_html(html_dir, ifos)

def extract_background_triggers(stage2_dir, det1, det2):
    """Merge triggers generated at stage 2 and apply vetos.
    Output is one file containing the list of all triggers for each detector pair and each veto.
    Example of output :
        stage2/results/triggers_H1L1_noCut.npy
        stage2/results/triggers_L1H1_noCut.npy
        stage2/results/triggers_H1L1_symmetrized_noCut.npy
        ...
    """

    os.makedirs(stage2_dir + '/results', exist_ok=True)
    #all_triggers = np.empty(0, dtype=trigger_type)
    all_triggers = []
    for d1, d2 in permutations([det1, det2]):
        print('Extract and merge triggers from ' + stage2_dir + '/' + d1 + d2 + '...\n')

        #single_pair_triggers = np.empty(0, dtype=trigger_type)

        triggers_dir = stage2_dir + '/' + d1 + d2 + '/summary'
        windows = os.listdir(triggers_dir)
        print(str(len(windows)) + ' windows to read.')
        if len(windows) >= 100:
            print('This could take a while...')

        for i, w in enumerate(windows):
            if i % 50 == 0:
                print(str(i) + '/' + str(len(windows)))

            # Merge all triggers coming from this window (i.e all lags * minilags)
            triggers = merge_triggers(triggers_dir + '/' + w)
            for t in triggers:
                all_triggers.append(t)
            #single_pair_triggers = np.append(all_triggers, triggers)

        #np.save(stage2_dir + '/results/triggers_' + d1 + d2 + '_noCut', single_pair_triggers)
    all_triggers = np.array(all_triggers)
    print(str(len(all_triggers)) + ' triggers extracted.\n')

    # Remove low significance triggers to gain time
    plambda_thr = input('Select threshold on p_lambda to analyze triggers (default none) : ')
    try:
        plambda_thr = float(plambda_thr)
    except:
        plambda_thr = np.NINF

    all_triggers = all_triggers[all_triggers['p_lambda'] >= plambda_thr]

    fname = stage2_dir + '/results/triggers_' + det1 + det2 + '_symmetrized_noCut'
    np.save(fname, all_triggers)

    # Security in case detector order is inverted
    np.save(stage2_dir + '/results/triggers_' + det2 + det1 + '_symmetrized_noCut', all_triggers)

def apply_veto(stage2_dir, ifos, vetos, cut):
    '''Wrapper for veto function'''

    print(cut)
    triggers = np.load(stage2_dir + '/results/triggers_' + ifos + '_symmetrized_noCut.npy')
    if cut == 'noCut':
        return
    if cut != 'allCut':
        triggers = apply_single_cut(triggers, vetos, cut)

    if cut == 'allCut':
        all_cuts = list(vetos.keys())
        triggers = apply_multiple_cuts(triggers, vetos, all_cuts)

    np.save(stage2_dir + '/results/triggers_' + ifos + '_symmetrized_' + cut , triggers)

def analyze_background(results_dir, report_dir, ifos, vetos):
    '''Performs analysis of background triggers. Outputs FAR curves and all kind of diagnostic
    plots.
    '''

    print('Analyze background triggers from ' + results_dir + '...\n')

    # Copy parameter files into the report directory
    os.popen('cp params/bkg.yml '  + report_dir)
    os.popen('cp params/preproc.yml '  + report_dir)
    os.popen('cp postprocessing/vetos.yml '  + report_dir)
    os.popen('cp analysis.yml '  + report_dir)
    os.popen('cp meta.yml '  + report_dir)

    # Make subdirectories
    os.makedirs(report_dir + '/FARs', exist_ok=True)
    os.makedirs(report_dir + '/diagnostic', exist_ok=True)
    os.makedirs(report_dir + '/loudest', exist_ok=True)

    # Read lifetime
    with open('dag/BKG/lifetime_' + ifos + '.txt', 'r') as f:
        data = f.read().splitlines()
        physical_time = float(data[0])
        lifetime = float(data[1])
        dur = physical_time / 86400

    print('Physical duration of the analysis : ' + format(dur, '.2f') + ' day(s)')
    print('Lifetime : ' + format(lifetime/86400, '.2f') + ' day(s) (' + format(lifetime / 31536000)\
          + ' common year(s)).\n')

    results_stage2 = {'Total lifetime': lifetime,
                      'Physical lifetime': physical_time,
                      'FAR reached': format(1/lifetime, '.2e') + 's^-1'
                     }

    # Analyze BKG for each cut (+ noCut and allCut)

    triggers_noCut = np.load(results_dir + '/triggers_' + ifos + '_symmetrized_noCut.npy')

    if np.any(np.isnan(triggers_noCut['p_lambda'])):
        print('Warning : some triggers have nan statistic.')

    n_all_triggers = len(triggers_noCut)
    results_stage2['Number of triggers before vetos :'] = n_all_triggers

    for cut in vetos.keys():
        print(cut + ' :')
        fname_triggers = results_dir + '/triggers_' + ifos + '_symmetrized_' + cut +'.npy'
        triggers = np.load(fname_triggers)
        print(str(len(triggers)) + ' triggers reconstructed.')

        loudest = np.nanmax(triggers['p_lambda'])
        print('Loudest trigger afer ' + cut + ' has p_lambda of ' + format(loudest, '.2f'))
        results_stage2['Loudest after ' + cut] = format(loudest, '.2f')
        results_stage2['Triggers removed by ' + cut] = n_all_triggers - len(triggers)

        print('Generating false alarm rate curve...')
        b, f = compute_far(triggers['p_lambda'], lifetime)
        fname = report_dir + '/FARs/far_' + ifos + '_' + cut + '.png'
        plot_far(b, f, fname, label=cut)

        print('Generating diagnostic plots...')
        generate_diagnostic_plots_bkg(triggers, cut, report_dir + '/diagnostic')

    # All cuts
    print('All cuts :')
    fname_triggers = results_dir + '/triggers_' + ifos + '_symmetrized_allCut.npy'
    triggers_allCut = np.load(fname_triggers)
    print(str(len(triggers_allCut)) + ' triggers reconstructed.')

    loudest = np.nanmax(triggers_allCut['p_lambda'])
    print('Loudest trigger after all cuts has p_lambda of ' + format(loudest, '.2f'))
    results_stage2['Loudest after all cuts'] = format(loudest, '.2f')
    results_stage2['Remaining after all cuts'] = len(triggers_allCut)

    # Compute and save FAR curve
    b, f = compute_far(triggers_allCut['p_lambda'], lifetime)
    far = np.column_stack((b[1:], f))
    np.save(report_dir + '/far_allCut', far)
    fname = report_dir + '/FARs/far_' + ifos + '_allCut.png'
    plot_far(b, f, fname, label='allCut')

    # Analyze loudest triggers
    os.makedirs(report_dir + '/loudest', exist_ok=True)
    loudest_triggers = get_loudest_triggers(triggers_allCut, 10)
    plot_loudest_triggers(loudest_triggers, report_dir)


    generate_diagnostic_plots_bkg(triggers_allCut, 'allCut', report_dir + '/diagnostic')
    np.save(report_dir + '/loudest/loudest_triggers_allCut', loudest_triggers)
    # Save results summary
    with open(report_dir + '/results_stage2.yml', 'w') as f:
        yaml.dump(results_stage2, f, sort_keys=False)

    # Make comparative diagnostic between noCut and allCut

    all_triggers=[triggers_noCut, triggers_allCut]
    labels=['Vetoed', 'Remaining']

    print('Generating comparative plots between noCut and allCut...')

    generate_diagnostic_plots_bkg_everyCut(all_triggers, labels, report_dir + '/diagnostic')

def compute_far(statistic, lifetime=1):
    '''Computes the false alarm rate curve for a list of triggers and a lifetime'''

    statistic[np.where(np.isnan(statistic))] = 0.0
    bins = np.linspace(np.min(statistic), np.max(statistic), 1000)
    N, stat = np.histogram(statistic,bins)
    N_cum = np.cumsum(N)

    N_cum_inv = np.max(N_cum) - N_cum

    far = N_cum_inv / lifetime

    return bins, far

def plot_far(bins, N, fname, label=''):
    '''Plots a FAR curve.'''

    bar_width = bins[1] - bins[0]
    x = np.zeros(len(N))
    for i, stat in enumerate(bins[:-1]):
        x[i] = 0.5*(bins[i]+bins[i+1])
    plt.bar(x,N,width = bar_width,color = 'b', label=label)
    plt.yscale('log')
    plt.ylabel(r'False Alarm Rate [$s^{-1}$]')
    plt.xlabel('$p_{\Lambda}$')
    plt.legend()
    plt.savefig(fname)
    plt.close()

def get_loudest_triggers(triggers, n):
    """Return the n loudest triggers from a list of triggers.

    Parameters
    ----------
    triggers : numpy structured array
        Array containing triggers properties
    n : int
        Number of loudest triggers to return

    Returns
    -------
    loudest_triggers : numpy structured arrray
        Array containing the 'n' loudest triggers
    """

    # Select loudest triggers and sort them in decreasing order
    if len(triggers) > n:
        idx = (-triggers['p_lambda']).argsort()[:n]
        loudest_triggers = triggers[idx]
    else:
        idx = (-triggers['p_lambda']).argsort()
        loudest_triggers = triggers

    idx2 = np.argsort(-loudest_triggers['p_lambda'])
    loudest_triggers = loudest_triggers[idx2]

    return loudest_triggers


def plot_loudest_triggers(triggers, report_dir):

    for i, trigger in enumerate(triggers):

        filename = trigger['ftmap'] + '.npz'

        try:
            ftmap = load_spectrogram(filename)
        except Exception as e:
            print(e)
            print(filename)
            continue
        vmax = np.max(ftmap.value)
        vmin = np.min(ftmap.value)
        fig = plot_ftmap(ftmap, vmin=vmin, vmax=vmax)
        fig.save(report_dir + '/loudest/trigger_' + str(i) + '.png')
        plt.close()
