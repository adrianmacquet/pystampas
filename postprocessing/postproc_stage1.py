#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov  8 09:26:52 2019

@author: amacquet
"""

import os
import glob
import sys

import yaml
import numpy as np
import matplotlib.pyplot as plt

from gwpy.segments import DataQualityDict, Segment

from pystampas.loader import load_spectrogram

from generate_html import make_stage1_html
from plots import generate_stage1_plots, plot_ftmap, generate_stage1_plots_DQFlags
cluster_type = np.dtype([('t_start', np.float64), ('t_end', np.float64), ('fmin', np.float64),\
                         ('fmax', np.float64), ('npix', np.int32), ('energy', np.float64),\
                         ('snr_frac', np.float64), ('tf_ratio', np.float64), ('file', 'U60')])

def run_stage1_postprocessing(ifos, html_dir):
    """Run post-processing sequence for stage 1.

    Parameters
    ----------
    ifos : str
        Pair of detectors to consider [H1L1 / V1H1...]
    html_dir : str
        Path to html directory.
    """

    print('Post-processing for stage 1...\n')

    # Select stage1 directory
    stage1_dir = input('Select stage 1 directory (default : stage1/) : ')
    if stage1_dir == '':
        stage1_dir = 'stage1'

    if not os.path.exists(stage1_dir + '/clusters'):
        print('Error : ' + stage1_dir + '/clusters' + ' not found.')
        sys.exit(1)

    os.makedirs('report/stage1', exist_ok=True)
    
    # Read veto definitions
    with open('postprocessing/vetos.yml', 'r') as f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    # Propose to skip cluster extraction if it has already been done
    skip_extract = input('Skip extract clusters (y/n) ? ')

    det1 = ifos[0:2]
    det2 = ifos[2:4]
    for det in [det1, det2]:
        os.makedirs('report/stage1/' + det, exist_ok=True)
        if skip_extract != 'y':
            extract_stage1_clusters(stage1_dir, det)
        cluster_descr = stage1_dir + '/results/clusters_' + det + '.npy'

        do_dqflags = input('Apply DQFlags vetos (y/n) ? ')
        if do_dqflags in ['y', 'yes', 'Y', 1, True] :
            flagged_segments = DataQualityDict.read('vetos/DQFlags/flagged_segments_' + det + '.h5')
            apply_dqflags(cluster_descr, flagged_segments, det)
            do_dqflags = True
        else:
            do_dqflags = False
        analyze_stage1_clusters(cluster_descr, 'report/stage1/' + det, det, do_dqflags)
        extract_loudest_clusters(stage1_dir, 'report/stage1/' + det, det)

    make_stage1_html(html_dir, ifos)

def apply_dqflags(clusters_file, dq_dict, ifo):
    """Identify clusters that overlap a DQflag segment. 
    
    Parameters
    ----------
    clusters_file : str
        Path to merged clusters file
    dq_dict : gwpy.segments.DataQualityDict
        Dictionary containing relevant DQflags and their segments.
    ifo : str
        Detector name
    """
    
    # Read clusters file
    clusters = np.load(clusters_file)
    i_flag = []
    i_passed = []
    active_segments = dq_dict.union().active
    
    # Get clusters that intersect DQflags segments
    for i, cl in enumerate(clusters):
        cl_segment = Segment(cl['t_start'], cl['t_end'])
        if active_segments.intersects_segment(cl_segment):
            i_flag.append(i)
        else:
            i_passed.append(i)
    # Write results to file
    good_clusters = clusters[i_passed]
    vetoed_clusters = clusters[i_flag]
    
    print(str(len(vetoed_clusters)) + ' removed because of DQFlags. ' + str(len(good_clusters)) + \
          'remain.')
    
    np.save('stage1/results/clusters_' + ifo + '_passedDQ', good_clusters)
    np.save('stage1/results/clusters_' + ifo + '_DQflagged', vetoed_clusters)

    # Move vetoed clusters
    bad_files = vetoed_clusters['file']
    os.makedirs('stage1/DQvetoed/' + ifo, exist_ok=True)
    #for f in bad_files:
    #    os.popen('mv ' + f + ' stage1/DQvetoed/' + ifo)
    
def extract_stage1_clusters(stage1_dir, det):
    """Extracts clusters generated at stage 1.
    """
    print('Extract clusters from ' + det + '...')
    
    cluster_dir = stage1_dir + '/clusters/' + det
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
    fname = stage1_dir + '/results/clusters_' + det
    np.save(fname, all_clusters)
    np.savetxt(stage1_dir + '/results/cluster_list_' + det + '.txt', np.array(all_clusters_files), fmt='%s')

def analyze_stage1_clusters(cluster_descr, report_dir, det, do_dqflag=False):
    '''Extracts generic information on the cluster distribution and generates diagnostic plots.'''

    print('Analyzing clusters from ' + det + '...\n')
    clusters = np.load(cluster_descr)

    # Collect generic information
    results_stage1 = {}

    results_stage1['Total clusters extracted'] = len(clusters)
    remaining_clusters = np.copy(clusters)


    results_stage1['Remaining after cuts'] = len(remaining_clusters)
    with open(report_dir + '/results_stage1.yml', 'w') as f:
        yaml.dump(results_stage1, f, sort_keys=False)

    #--Diagnostic plots--#

    diagnostic_dir = report_dir + '/diagnostic'
    os.makedirs(diagnostic_dir, exist_ok=True)

    generate_stage1_plots(clusters, diagnostic_dir)

    if do_dqflag == True:
        passed_clusters = np.load('stage1/results/clusters_' + det + '_passedDQ.npy')
        vetoed_clusters = np.load('stage1/results/clusters_' + det + '_DQflagged.npy')
        generate_stage1_plots_DQFlags(passed_clusters, vetoed_clusters, diagnostic_dir)

def extract_loudest_clusters(stage1_dir, report_dir, det):
    '''Extract and plots ft-maps of loudest clusters.'''

    print('Copy ft-maps of loudest ' + det + ' clusters...')

    os.makedirs(report_dir + '/loudest', exist_ok=True)
    clusters = np.load(stage1_dir + '/results/clusters_' + det + '.npy')
    cluster_files = np.genfromtxt(stage1_dir + '/results/cluster_list_' + det + '.txt', dtype=str)

    if len(clusters) > 20:
        idx = (-clusters['energy']).argsort()[:20]
        loudest_clusters = clusters[idx]
    else:
        idx = (-clusters['energy']).argsort()
        loudest_clusters = clusters

    idx2 = np.argsort(-loudest_clusters['energy'])

    loudest_clusters_files = cluster_files[idx][idx2]

    for i, f in enumerate(loudest_clusters_files):
        try:
            ftmap = load_spectrogram(f)
        except:
            continue
        vmax = np.max(ftmap.abs().value)
        fig = plot_ftmap(ftmap.abs(), vmin=0, vmax=vmax)
        fig.save(report_dir + '/loudest/cluster_' + str(i) + '.png')
        plt.close()
    np.save(report_dir + '/loudest/loudest_clusters', loudest_clusters[idx2])
    np.savetxt(report_dir + '/loudest/loudest_files.txt', loudest_clusters_files, fmt='%s')














