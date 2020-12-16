#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing functions for background analysis.
"""

import os
import sys
import glob

import yaml
import numpy as np
import matplotlib.pyplot as plt


from pystampas.loader import load_spectrogram

from generate_html import make_stage1_html
from extract_trigger import apply_single_cut, apply_multiple_cuts
from plots import  plot_ftmap, make_stage1_diag_plots

cluster_type = np.dtype([('t_start', np.float64), ('t_end', np.float64), ('fmin', np.float64),\
                         ('fmax', np.float64), ('npix', np.int32), ('energy', np.float64),\
                         ('snrfrac1', np.float64), ('tf_ratio', np.float64), ('file', 'U60')])


def run_stage1_postprocessing(ifos, html_dir):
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

    print('\nStart Post-processing for stage1 (single-detector clustering)...\n')

    ifo1 = ifos[:2]
    ifo2 = ifos[2:]

    stage1_dir = 'stage1'
    if not os.path.exists(stage1_dir):
        print('Error : ' + stage1_dir + ' not found.')
        print('Results of STAGE1 dag should be located in stage1/clusters. Please rename your \
              directories accordingly if necessary.')
        sys.exit(1)

    # Merge triggers
    print('STEP 1 - Merge clusters\n')
    print('Merging all clusters can take some time. You can skip this step if it has already \
been done : ')
    
    skip = input('skip merge clusters (y/n) ? ')  
    if not(skip == 'y' or skip == 'yes' or skip == True):
        merge_stage1_clusters(stage1_dir, ifo1)
        merge_stage1_clusters(stage1_dir, ifo2)
    else:
        print('\n')
        
    # Apply post-processing vetos
    print('STEP 2 - Apply vetos\n')
    with open('postprocessing/vetos_stage1.yml', 'r') as  f:
        veto_params = yaml.load(f, Loader=yaml.FullLoader)

    for cut in veto_params.keys():
        if cut == 'noCut':
            continue
        apply_veto(stage1_dir, ifo1, veto_params, cut)
        apply_veto(stage1_dir, ifo2, veto_params, cut)

    apply_veto(stage1_dir, ifo1, veto_params, 'allCut')
    apply_veto(stage1_dir, ifo2, veto_params, 'allCut')

    # Analyze clusters
    report_dir = 'report/' + stage1_dir
    os.makedirs(report_dir, exist_ok=True)
    os.makedirs(report_dir + '/' + ifo1, exist_ok=True)
    os.makedirs(report_dir + '/' + ifo1, exist_ok=True)

    print('STEP 3 - Analyze clusters\n')
    analyze_stage1_clusters(stage1_dir + '/results', report_dir + '/' + ifo1, ifo1, veto_params)
    analyze_stage1_clusters(stage1_dir + '/results', report_dir + '/' + ifo2, ifo2, veto_params)

    # Generate html pages
    print('STEP 4 - Generate html report pages\n')
    make_stage1_html(html_dir, ifos)

def merge_stage1_clusters(stage1_dir, ifo):
    """Merge clusters from a given detector and save their caracteristics.

    Example of output :
        stage1/results/clusters_H1_noCut.npy
        ...

    Parameters
    ----------
    stage1_dir : str
        Path to stage 1 results
    ifo : str
        Detectors name 
    """
    
    print('Read ' + ifo + ' clusters...')
    
    cluster_dir = stage1_dir + '/clusters/' + ifo
    all_clusters = np.empty(0, dtype=cluster_type)
    all_clusters_files = []

    # Loop over all reconstructed clusters
    windows = os.listdir(cluster_dir)
    print(str(len(windows)) + ' windows contain at least one cluster.')
    
    for i, w in enumerate(windows):
        print('Window ' + str(i) + '/' + str(len(windows)), end='\r')

        cluster_files = glob.glob(cluster_dir + '/' + w + '/cluster*')

        for f in cluster_files:
            try:
                cluster = load_spectrogram(f)
                seeds = cluster.abs().value.flatten()
                npix = len(seeds[seeds > 0])
                energy = np.sum(seeds**2)
                frac = np.sum(cluster.abs().value, axis=1) / np.sum(cluster.abs().value)
                frac = np.sort(frac)
                snrfrac = np.sum(frac[-4:])
                tf_ratio = (cluster.yspan[1] - cluster.yspan[0]) / (cluster.xspan[1] - cluster.xspan[0])
                cluster_descr = (cluster.xspan[0], cluster.xspan[1], cluster.yspan[0], \
                             cluster.yspan[1], npix, energy, snrfrac, tf_ratio, f)
                cl = np.array([cluster_descr], dtype=cluster_type)

                all_clusters = np.append(all_clusters, cl)
                all_clusters_files.append(f)
            except Exception as e:
                print('error when reading file ' + f)
                print(e)
                continue
    print(str(len(all_clusters)) + ' clusters extracted.')

    # Save cluster caracteristics in stage1/results
    os.makedirs(stage1_dir + '/results', exist_ok=True)
    fname = stage1_dir + '/results/clusters_' + ifo + '_noCut'
    np.save(fname, all_clusters)

def apply_veto(stage1_dir, ifo, vetos, cut):
    """
    Apply a post-processing veto and save triggers that pass the cut.

    Parameters
    ----------
    stage2_dir : str
        Path to stage2 results.
    ifo1 : str
        Detector name
    vetos : dict
        Dictionary containing veto definitions and thresholds.
    cut : str
        Name of specific veto to perform
    """

    print(cut + ' : ')
    
    # Read raw clusters (noCut)
    clusters = np.load(stage1_dir + '/results/clusters_' + ifo + '_noCut.npy')
    
    if cut == 'noCut':
        return
    if cut != 'allCut':
        clusters = apply_single_cut(clusters, vetos, cut, ifo1=ifo, stage=1)

    if cut == 'allCut':
        all_cuts = list(vetos.keys())
        clusters = apply_multiple_cuts(clusters, vetos, all_cuts, ifo, stage=1)

    fname = stage1_dir + '/results/clusters_' + ifo + '_' + cut
    np.save(fname , clusters)
    print('Clusters that PASS ' + cut + ' saved in ' + fname + '.\n')
    
def analyze_stage1_clusters(results_dir, report_dir, ifo, vetos):
    """Analyze background triggers.

    Estimate false-alarm rate distribution and make diagnostic plot for each veto. Extract and plot
    ft-maps of loudest triggers that passed all vetos.

    Parameters
    ----------
    results_dir : str
        Path to directory containing merged triggers.
    report_dir : str
        Path to report directory (where the results and plots should be saved).
    ifo : str
       Detector name
    vetos : dict
        Dictionary containing veto definitions and thresholds.
    """

    print('Analyze ' + ifo + ' clusters...\n')

    # Copy parameter files into the report/params directory
    os.popen('cp postprocessing/vetos.yml '  + report_dir + '/params')
    os.popen('cp analysis.yml '  + report_dir + '/params')
    os.popen('cp meta.yml '  + report_dir + '/params')

    # Make subdirectories
    os.makedirs(report_dir + '/diagnostic', exist_ok=True)
    os.makedirs(report_dir + '/loudest', exist_ok=True)


    # Analyze background for each veto (+ noCut and allCut)
    clusters_noCut = np.load(results_dir + '/clusters_' + ifo + '_noCut.npy')


    n_all_clusters = len(clusters_noCut)
    results_stage1 ={'Clusters extracted : ': n_all_clusters}
    
    for cut in vetos.keys():
        print('Passed ' + cut + ' :')
        fname_clusters = results_dir + '/clusters_' + ifo + '_' + cut +'.npy'
        clusters = np.load(fname_clusters)
        print(str(len(clusters)) + ' clusters reconstructed.')

        results_stage1['Triggers removed by ' + cut] = n_all_clusters - len(clusters)

        print('Make diagnostic plots...\n')
        os.makedirs(report_dir + '/diagnostic/' + cut, exist_ok=True)
        make_stage1_diag_plots(clusters, report_dir + '/diagnostic/' + cut)
            
    # All vetos
    print('Passed every cuts :')
    fname_clusters = results_dir + '/clusters_' + ifo + '_allCut.npy'
    clusters_allCut = np.load(fname_clusters)
    print(str(len(clusters_allCut)) + ' clusters reconstructed.')

    results_stage1['Remaining after all cuts'] = len(clusters_allCut)

    print('Make diagnostic plots...\n')
    os.makedirs(report_dir + '/diagnostic/' + 'allCut', exist_ok=True)
    make_stage1_diag_plots(clusters_allCut, report_dir + '/diagnostic/allCut')

    # Extract and plot loudest clusters
    print('Extract and plot loudest clusters...')
    os.makedirs(report_dir + '/loudest', exist_ok=True)
    
    #n_loudest = len(ftmaps[ftmaps != 'unsaved'])
    n_loudest = 100
    loudest_clusters = get_loudest_clusters(clusters_allCut, n_loudest)
    plot_loudest_clusters(loudest_clusters, report_dir)

    np.save(report_dir + '/loudest/loudest_clusters_allCut', loudest_clusters)

    # Save results summary
    with open(report_dir + '/results_stage1_' + ifo + '.yml', 'w') as f:
        yaml.dump(results_stage1, f, sort_keys=False)

    print('\n')
    
def get_loudest_clusters(clusters, n):
    """Return the n loudest clusters from a list of clusters.

    Parameters
    ----------
    clusters : numpy structured array
        Array containing clusters properties
    n : int
        Number of loudest clusters to return

    Returns
    -------
    loudest_clusters : numpy structured arrray
        Array containing the 'n' loudest clusters
    """

    # Select loudest triggers and sort them in decreasing order
    if len(clusters) > n:
        idx = (-clusters['energy']).argsort()[:n]
        loudest_clusters = clusters[idx]
    else:
        idx = (-clusters['energy']).argsort()
        loudest_clusters = clusters

    idx2 = np.argsort(-loudest_clusters['energy'])
    loudest_clusters = loudest_clusters[idx2]

    return loudest_clusters


def plot_loudest_clusters(clusters, report_dir):
    """Plot ft-maps for a list of clusters.

    Parameters
    ----------
    clusters : [clusters_type]
        Array containing clusters.
    """
    
    some_not_found = False
    for i, cluster in enumerate(clusters):

        filename = cluster['file']

        try:
            ftmap = load_spectrogram(filename)
        except TypeError:
            some_not_found = True
            continue
        vmax = np.max(ftmap.abs().value)
        vmin = 0
        data = ftmap.abs()
        
        fig = plot_ftmap(data, vmin=vmin, vmax=vmax)
        fig.save(report_dir + '/loudest/cluster_' + str(i) + '.png')
        plt.close()
    
    if some_not_found == True:
        print('Warning : Some clusters have not been plotted because their significance was not high \
enough to be saved (see params/bkg.yml).')
        
        
        

        