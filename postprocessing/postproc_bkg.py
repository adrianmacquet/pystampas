#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing functions for background analysis.
"""

import os
import sys
from itertools import permutations

import yaml
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
from pystampas.ftmap import FTmap
from generate_html import make_bkg_html
from extract_trigger import merge_triggers, apply_single_cut, apply_multiple_cuts
from plots import generate_diagnostic_plots_bkg, plot_ftmap, make_bkg_diag_plots

def run_background_postprocessing(ifos, html_dir):
    """Run post-processing sequence for background analysis.

    Post-processing for background consists in :
        - Merge triggers into a single file.
        - Apply post-processing vetos.
        - Compute and plot false-alarm rates for each veto.
        - Make diagnostic plots for each veto.
        - Plot ft-maps of loudest triggers.
        - Generate html pages.

    Parameters
    ----------
    ifos : str
        Pair of detectors to consider [H1L1 / V1H1...]
    html_dir : str
        Path to html directory.
    """

    print('\nStart Post-processing for background analysis...\n')

    stage2_dir = 'stage2'
    if not os.path.exists(stage2_dir):
        print('Error : ' + stage2_dir + ' not found.')
        print('Results of BKG dag should be located in stage2/triggers. Please rename your \
              directories accordingly if necessary.')
        sys.exit(1)

    # Merge triggers
    print('STEP 1 - Merge triggers\n')
    print('Merging all triggers can take some time. You can skip this step if it has already \
been done : ')
    skip = input('skip extract triggers (y/n) ? ')  
    if not(skip == 'y' or skip == 'yes' or skip == True):

        merge_background_triggers(stage2_dir, ifos)
    else:
        print('\n')
    # Apply post-processing vetos
    print('STEP 2 - Apply vetos\n')
    with open('postprocessing/vetos.yml', 'r') as  f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    for cut in vetos.keys():
        if cut == 'noCut':
            continue
        apply_veto(stage2_dir, ifos, vetos, cut)

    apply_veto(stage2_dir, ifos, vetos, 'allCut')

    # Analyze background triggers
    report_dir = 'report/' + stage2_dir
    os.makedirs(report_dir, exist_ok=True)

    print('STEP 3 - Analyze triggers\n')
    analyze_background(stage2_dir + '/results', report_dir, ifos, vetos)

    # Generate html pages
    print('STEP 4 - Generate html report pages\n')
    make_bkg_html(html_dir, ifos)

def merge_background_triggers(stage2_dir, ifos):
    """Merge background triggers from a given detector pair and save them.

    Example of output :
        stage2/results/triggers_H1L1_symmetrized_noCut.npy
        ...

    Parameters
    ----------
    stage2_dir : str
        Path to stage 2 results.
    ifos : str
        Pair of detectors to consider [H1L1/V1H1...]    
    """
    
    os.makedirs(stage2_dir + '/results', exist_ok=True)
    all_triggers = []

    # Merge triggers from each detector permutation
    for d1, d2 in permutations((ifos[2:], ifos[:2])):
        print('\nExtract and merge triggers from ' + stage2_dir + '/triggers/' + d1 + d2 + '...')

        triggers_dir = stage2_dir + '/triggers/' + d1 + d2 
        lags = os.listdir(triggers_dir)
        print(str(len(lags)) + ' lags to read.')

        # Loop over windows - Merge all triggers
        for i, l in enumerate(lags):
            print('Lag ' + str(i) + '/' + str(len(lags)), end='\r')

            triggers = merge_triggers(triggers_dir + '/' + l)
            for t in triggers:
                all_triggers.append(t)

    all_triggers = np.array(all_triggers)
        
    print('\n' + str(len(all_triggers)) + ' triggers extracted.')

#    # Remove low significance triggers to save time and memory
#    plambda_thr = input('Select threshold on p_lambda to analyze triggers (default none) : ')
#    try:
#        plambda_thr = float(plambda_thr)
#    except:
#        plambda_thr = np.NINF
#
#    all_triggers = all_triggers[all_triggers['p_lambda'] >= plambda_thr]

    fname = stage2_dir + '/results/triggers_' + ifos + '_symmetrized_noCut'
    np.save(fname, all_triggers)
    print('Triggers saved in ' + fname + '.')
    
    # Security in case detector order is inverted
    ifos_inverted = ifos[:2] +  ifos[2:]
    np.save(stage2_dir + '/results/triggers_' + ifos_inverted + '_symmetrized_noCut', all_triggers)

def apply_veto(stage2_dir, ifos, vetos, cut):
    """
    Apply a post-processing veto and save triggers that pass the cut.

    Parameters
    ----------
    stage2_dir : str
        Path to stage2 results.
    ifos : str
        Pair of detectors.
    vetos : dict
        Dictionary containing veto definitions and thresholds.
    cut : str
        Name of specific veto to perform
    """

    print(cut + ' : ')
    triggers = np.load(stage2_dir + '/results/triggers_' + ifos + '_symmetrized_noCut.npy')
    ifo1 = ifos[:2]
    ifo2 = ifos[2:]
    
    if cut == 'noCut':
        return
    if cut != 'allCut':
        triggers = apply_single_cut(triggers, vetos, cut, ifo1, ifo2)

    if cut == 'allCut':
        all_cuts = list(vetos.keys())
        triggers = apply_multiple_cuts(triggers, vetos, all_cuts, ifo1, ifo2)

    fname = stage2_dir + '/results/triggers_' + ifos + '_symmetrized_' + cut
    np.save(fname , triggers)
    print('Triggers that PASS ' + cut + ' saved in ' + fname + '.\n')
    
def analyze_background(results_dir, report_dir, ifos, vetos):
    """Analyze background triggers.

    Estimate false-alarm rate distribution and make diagnostic plot for each veto. Extract and plot
    ft-maps of loudest triggers that passed all vetos.

    Parameters
    ----------
    results_dir : str
        Path to directory containing merged triggers.
    report_dir : str
        Path to report directory (where the results and plots should be saved).
    ifos : str
        Pair of detectors to consider.
    vetos : dict
        Dictionary containing veto definitions and thresholds.
    """

    # Copy parameter files into the report/params directory
    os.popen('cp postprocessing/vetos.yml '  + report_dir + '/params')
    os.popen('cp analysis.yml '  + report_dir + '/params')
    os.popen('cp meta.yml '  + report_dir + '/params')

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

    print('Amount of data analyzed : ' + format(dur, '.2f') + ' day(s)')
    print('Amount of background simulated : ' + format(lifetime/86400, '.2f') + ' day(s) (' \
          + format(lifetime / 31536000, '.2f') + ' year(s)).\n')

    results_stage2 = {'Total lifetime': lifetime,
                      'Physical lifetime': physical_time,
                      'FAR reached': format(1/lifetime, '.2e') + 's^-1'
                     }

    # Analyze background for each veto (+ noCut and allCut)
    triggers_noCut = np.load(results_dir + '/triggers_' + ifos + '_symmetrized_noCut.npy')

    if np.any(np.isnan(triggers_noCut['p_lambda'])):
        print('Warning : some triggers have nan statistic. This should not happen. You should \
              check the logs to see what went wrong.')

    n_all_triggers = len(triggers_noCut)
    results_stage2['Number of triggers before vetos :'] = n_all_triggers
    #for cut in vetos.keys():
    if 0:
        print('Passed ' + cut + ' :')
        fname_triggers = results_dir + '/triggers_' + ifos + '_symmetrized_' + cut +'.npy'
        triggers = np.load(fname_triggers)
        print(str(len(triggers)) + ' triggers reconstructed.')

        loudest = np.nanmax(triggers['p_lambda'])
        print('Loudest trigger : ' + format(loudest, '.2f'))
        results_stage2['Loudest after ' + cut] = format(loudest, '.2f')
        results_stage2['Triggers removed by ' + cut] = n_all_triggers - len(triggers)

        print('Compute false alarm rate...')
        sorted_stat, far = compute_far(triggers['p_lambda'], lifetime)
        fname = report_dir + '/FARs/far_' + ifos + '_' + cut + '.png'
        plot_far(sorted_stat, far, fname, label=cut)
        if cut == 'noCut':
            print('Make diagnostic plots...\n')
            os.makedirs(report_dir + '/diagnostic/' + cut, exist_ok=True)
            make_bkg_diag_plots(triggers, cut, report_dir + '/diagnostic/' + cut)
        else:
            print('\n')
            
    # All vetos
    print('Passed every cuts :')
    fname_triggers = results_dir + '/triggers_' + ifos + '_symmetrized_allCut.npy'
    triggers_allCut = np.load(fname_triggers)
    print(str(len(triggers_allCut)) + ' triggers reconstructed.')
    loudest = np.nanmax(triggers_allCut['p_lambda'])
    print('Loudest trigger : ' + format(loudest, '.2f'))

    print('Compute false alarm rate...')
    sorted_stat, far = compute_far(triggers_allCut['p_lambda'], lifetime)
    far_save = np.column_stack((sorted_stat, far))
    np.save(report_dir + '/far_allCut', far_save)
    fname = report_dir + '/FARs/far_' + ifos + '_allCut.png'
    plot_far(sorted_stat, far, fname, label='allCut')
    results_stage2['Loudest after all cuts'] = format(loudest, '.2f')
    results_stage2['Remaining after all cuts'] = len(triggers_allCut)

    print('Make diagnostic plots...\n')
    os.makedirs(report_dir + '/diagnostic/' + 'allCut', exist_ok=True)
    #make_bkg_diag_plots(triggers_allCut, 'allCut', report_dir + '/diagnostic/allCut')

    # Extract and plot loudest triggers
    print('Extract and plot loudest triggers...')
    os.makedirs(report_dir + '/loudest', exist_ok=True)
    
    #n_loudest = len(ftmaps[ftmaps != 'unsaved'])
    n_loudest = 10
    loudest_triggers = get_loudest_triggers(triggers_allCut, n_loudest)
    plot_loudest_triggers(loudest_triggers, 'ftmap', report_dir)
    plot_loudest_triggers(loudest_triggers, 'ftmap1', report_dir)
    plot_loudest_triggers(loudest_triggers, 'ftmap2', report_dir)

    far_of_plambda = interp1d(far_save[:,0], far_save[:,1], fill_value=0, bounds_error=False)

    loudest_falsealarm = compute_fap(loudest_triggers, far_of_plambda, physical_time)
    np.save(report_dir + '/loudest/falsealarm', loudest_falsealarm)

    np.save(report_dir + '/loudest/loudest_triggers_allCut', loudest_triggers)

    # Save results summary
    with open(report_dir + '/results_stage2.yml', 'w') as f:
        yaml.dump(results_stage2, f, sort_keys=False)

    # Make comparative diagnostic between noCut and allCut

#    all_triggers=[triggers_noCut, triggers_allCut]
#    labels=['Vetoed', 'Remaining']

    #generate_diagnostic_plots_bkg_everyCut(all_triggers, labels, report_dir + '/diagnostic')
    print('\n')
    
def compute_far(statistic, lifetime=1):
    """Compute a false alarm rate histogram from a list of triggers and a lifetime.

    Parameters
    ----------
    statistic : [float]
        Array containing the detection statistic of triggers from which to compute FAR.
    lifetime : float, optional
        Duration of simulated background [s].
    
    Returns
    -------
    bins : [float]
        bins of p_lambda
    far : [float]
        False-alarm rate corresponding to each bin
    """

    statistic[np.where(np.isnan(statistic))] = 0.0
    n = len(statistic)
    sorted_stat = np.sort(statistic)
    cumulative_dist = np.array(range(n))
    inverse_cumulative_dist = np.max(cumulative_dist) - cumulative_dist + 1

    
#    bins = np.linspace(np.min(statistic), np.max(statistic), 1000)
#    N, stat = np.histogram(statistic,bins)
#    N_cum = np.cumsum(N)
#
#    N_cum_inv = np.max(N_cum) - N_cum

    far = inverse_cumulative_dist / lifetime

    return sorted_stat, far

def plot_far(stat, far, fname, label=''):
    """Plot and save a FAR curve."""

    plt.figure()
    ax = plt.gca()
    ax.plot(stat, far, lw=1, ls='-', color='black', label=label)

    ax.fill_between(stat, far, color='grey', alpha=0.5)

    ax.set_yscale('log')
    ax.legend(fontsize=12)
    ax.set_xlabel(r'$p_{\Lambda}$', fontsize=15)
    ax.set_ylabel(r'FAR [$s^{-1}$]', fontsize=15)
    ax.tick_params(labelsize=10)
    ax.set_ylim(auto=True)
    
    plt.savefig(fname)
    plt.close()

def compute_fap(triggers, far_of_plambda, lifetime):
    """Compute the false-alarm probability for each trigger (assuming Poissonian distribution).
    
    Parameters
    ----------
    triggers : numpy structured array
        Array containing triggers properties
    far_of_plambda : function
        Function returning the false-alarm rate for a given p_lambda
    lifetime : float
        Physical duration of the analysis

    Returns
    -------
    false_alarms : numpy array
        Array containing false-alarm rate and false-alarm probability of triggers
    """

    triggers_far = far_of_plambda(triggers['p_lambda'])
    triggers_fap = 1 - np.exp(-triggers_far * lifetime)

    false_alarms = np.column_stack((triggers_far, triggers_fap))

    return false_alarms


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


def plot_loudest_triggers(triggers, ftmap_name, report_dir):
    """Plot ft-maps for a list of triggers.

    Parameters
    ----------
    triggers : [trigger_type]
        Array containing triggers.
    ftmap_name : str
        Type of ftmap to plot [ftmap / ftmap1 / ftmap2].
    """
    
    some_not_found = False
    for i, trigger in enumerate(triggers):
        
        if 'cluster' in trigger[ftmap_name]:
            filename = trigger[ftmap_name]
        else:
            filename = trigger[ftmap_name] + '.npz'
            
        if filename == 'unsaved.npz':
            continue
        try:
            ftmap = FTmap.load(filename)
        except Exception as e:
            print(e)
            some_not_found = True
            continue
        if ftmap_name == 'ftmap': # Coherent ft-map
            vmax = np.max(ftmap.value)
            vmin = np.min(ftmap.value)
            data = ftmap
        else:                     # single-ifo ft-map
            vmax = np.max(ftmap.abs().value)
            vmin = 0
            data = ftmap.abs()
        
        
        fig = plot_ftmap(data, vmin=vmin, vmax=vmax)
        fig.savefig(report_dir + '/loudest/trigger_' + str(i) + '_' + ftmap_name + '.png')
        plt.close()
    
    if some_not_found == True:
        print('Warning : Some triggers have not been plotted because their significance was not high \
enough to be saved (see params/bkg.yml).')
                
        
        
        
