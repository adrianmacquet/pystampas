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

from pystampas.loader import load_spectrogram

from generate_html import make_stage1_html
from plots import generate_stage1_plots, plot_ftmap
cluster_type = np.dtype([('t_start', np.float64), ('t_end', np.float64), ('fmin', np.float64),\
                         ('fmax', np.float64), ('npix', np.int32), ('energy', np.float64),\
                         ('snr_frac', np.float64), ('tf_ratio', np.float64), ('file', 'U60')])

def run_stage1_postprocessing(ifos, html_dir):
    """Run post-processing sequence for stage 1.

    Post-processing for stage1 consists in :
        - Merge triggers into a single file.
        - Apply post-processing vetos.
        - Compute and plot false-alarm rate.
        - Make diagnostic plots.
        - Extract informations about loudest triggers.
        - Generate html pages.

    Parameters
    ----------
    ifos : str
        Pair of detectors to consider [H1L1 / V1H1...]
    html_dir : str
        Path to html directory.
    """

    print('Post-processing for stage 2 - BKG...\n')

    # Select stage1 directory
    stage1_dir = input('Select stage 1 directory (default : stage1/) : ')
    if stage1_dir == '':
        stage1_dir = 'stage1'

    if not os.path.exists(stage1_dir + '/raw'):
        print('Error : ' + stage1_dir + '/raw' + ' not found.')
        sys.exit(1)

    os.makedirs('report/stage1', exist_ok=True)

    # Propose to skip cluster extraction if it has already been done
    skip_extract = input('Skip extract clusters (y/n)')


    with open('postprocessing/vetos.yml', 'r') as f:
        vetos = yaml.load(f, Loader=yaml.FullLoader)

    det1 = ifos[0:2]
    det2 = ifos[2:4]
    for det in [det1, det2]:
        os.makedirs('report/stage1/' + det, exist_ok=True)
        if skip_extract != 'y':
            extract_stage1_clusters(stage1_dir, det, vetos)
        cluster_descr = stage1_dir + '/results/clusters_' + det + '.npy'
        analyze_stage1_clusters(cluster_descr, 'report/stage1/' + det, det, vetos)
        extract_loudest_clusters(stage1_dir, 'report/stage1/' + det, det)

    make_stage1_html(html_dir, ifos)


def extract_stage1_clusters(stage1_dir, det, vetos):
    """Extracts clusters generated at stage 1.
    """
    print('Extracting clusters from ' + det + '...')
    os.makedirs(stage1_dir + '/vetoed/' + det, exist_ok=True)

    cluster_dir = stage1_dir + '/raw/' + det
    all_clusters = np.empty(0, dtype=cluster_type)
    all_clusters_files = []

    # Loop over all reconstructed clusters
    windows = os.listdir(cluster_dir)
    print(str(len(windows)) + ' windows contain at least one cluster.')
    if len(windows) > 100:
        print('This may take a while...')

    for i, w in enumerate(windows):
        if i % 50 == 0:
            print(str(i) + '/' + str(len(windows)))

        cluster_files = glob.glob(cluster_dir + '/' + w + '/cluster*')

        for f in cluster_files:
            cluster = load_spectrogram(f)
            seeds = cluster.abs().value.flatten()
            npix = len(seeds[seeds > 0])
            energy = np.sum(seeds**2)
            energy_per_dt = np.mean(cluster.abs().value, axis=1)
            snr_frac = np.max(energy_per_dt) / np.sum(energy_per_dt)
            tf_ratio = (cluster.yspan[1] - cluster.yspan[0]) / (cluster.xspan[1] - cluster.xspan[0])
            cluster_descr = (cluster.xspan[0], cluster.xspan[1], cluster.yspan[0], \
                             cluster.yspan[1], npix, energy, snr_frac, tf_ratio, f)
            cl = np.array([cluster_descr], dtype=cluster_type)

            # Perform vetos if requested
            if 'SNRfrac' in vetos:
                if vetos['SNRfrac']['STAGE'] == 'STAGE1':
                    threshold = vetos['SNR_FRAC']['THR']
                    if snr_frac >= threshold:
                        # Delete cluster
                        if os.path.exists(f):
                            os.popen('rm ' + f)

            all_clusters = np.append(all_clusters, cl)
            all_clusters_files.append(f)

    print(str(len(all_clusters)) + ' clusters extracted.')

    # Save cluster caracteristics in stage1/results
    os.makedirs(stage1_dir + '/results', exist_ok=True)
    fname = stage1_dir + '/results/clusters_' + det
    np.save(fname, all_clusters)
    np.savetxt(stage1_dir + '/results/cluster_list_' + det + '.txt', np.array(all_clusters_files), fmt='%s')

def analyze_stage1_clusters(cluster_descr, report_dir, det, vetos):
    '''Extracts generic information on the cluster distribution and generates diagnostic plots.'''

    print('Analyzing clusters from ' + det + '...\n')
    clusters = np.load(cluster_descr)

    # Collect generic information
    results_stage1 = {}

    results_stage1['Total clusters extracted'] = len(clusters)
    remaining_clusters = np.copy(clusters)

    labels = ['All clusters']
    all_clusters = [clusters]

    if 'SNR_FRAC' in vetos:
        threshold = vetos['SNR_FRAC']['THR']
        n_snrfrac = len(clusters[clusters['snr_frac'] >= threshold])
        print(str(n_snrfrac) + ' clusters have SNRfrac above ' + str(threshold) + '.')
        remaining_clusters = remaining_clusters[remaining_clusters['snr_frac'] < threshold]
        results_stage1['Removed by SNRfrac'] = n_snrfrac
        snrfrac_clusters = clusters[clusters['snr_frac'] >= threshold]
        all_clusters.append(snrfrac_clusters)
        labels.append('Vetoed by SNRfrac')


    results_stage1['Remaining after cuts'] = len(remaining_clusters)
    with open(report_dir + '/results_stage1.yml', 'w') as f:
        yaml.dump(results_stage1, f, sort_keys=False)

    #--Diagnostic plots--#

    diagnostic_dir = report_dir + '/diagnostic'
    os.makedirs(diagnostic_dir, exist_ok=True)

    generate_stage1_plots(clusters, diagnostic_dir)

#    # Autopower distribution
#    plt.figure()
#    for i in range(len(all_clusters)):
#        clusters = all_clusters[i]
#        label = labels[i]
#        plt.hist(np.log10(clusters['energy']), nbins, label=label)
#    plt.xlabel(r'$\log{E}$')
#    plt.legend()
#    plt.title('Autopower distribution')
#    fname = diagnostic_dir + '/hist_energy.png'
#    plt.savefig(fname)
#    plt.close()
#
#    # Number of pixels
#    plt.figure()
#    for i in range(len(all_clusters)):
#        clusters = all_clusters[i]
#        label = labels[i]
#        plt.hist(clusters['npix'], nbins, label=label)
#
#    plt.xlabel('number of pixels')
#    plt.legend()
#    fname = diagnostic_dir + '/hist_npix.png'
#    plt.title('Number of pixels distribution')
#    plt.savefig(fname)
#    plt.close()
#
#    # Duration
#    plt.figure()
#    for i in range(len(all_clusters)):
#        clusters = all_clusters[i]
#        label = labels[i]
#        plt.hist(duration, nbins, label=label)
#    plt.legend()
#    plt.xlabel('Cluster duration [s]')
#    fname = diagnostic_dir + '/hist_duration.png'
#    plt.title('Duration distribution')
#    plt.savefig(fname)
#    plt.close()
#
#    # Frequency range-clusters['p_lambda']
#    plt.figure()
#    for i in range(len(all_clusters)):
#        clusters = all_clusters[i]
#        df = clusters['fmax'] - clusters['fmin']
#        label = labels[i]
#        plt.hist(df, nbins, label=label)
#    plt.legend()
#    plt.xlabel('Cluster frequency range')
#    plt.title('Frequency range')
#    fname = diagnostic_dir + '/hist_df.png'
#    plt.savefig(fname)
#    plt.close()
#
#    # fmin
#    plt.figure()
#    for i in range(len(all_clusters)):
#        clusters = all_clusters[i]
#        label = labels[i]
#        plt.hist(clusters['fmin'], nbins, label=label)
#    plt.legend()
#    plt.xlabel('fmin [Hz]')
#    plt.title('Distribution of fmin')
#    fname = diagnostic_dir + '/hist_fmin'
#    plt.savefig(fname)
#    plt.close()
#
#    # fmin
#    plt.figure()
#    for i in range(len(all_clusters)):
#        clusters = all_clusters[i]
#        label = labels[i]
#        plt.hist(clusters['fmax'], nbins, label=label)
#    plt.legend()
#    plt.xlabel('fmin [Hz]')
#    plt.title('Distribution of fmax')
#    fname = diagnostic_dir + '/hist_fmax.png'
#    plt.savefig(fname)
#    plt.close()
#
#    # Mean frequency vs delta f (identify instrumental lines)
#    plt.figure()
#    for i in range(len(all_clusters)):
#        clusters = all_clusters[i]
#        label = labels[i]
#        fmean = (clusters['fmin'] + clusters['fmax']) / 2
#        df = clusters['fmax'] - clusters['fmin']
#        plt.scatter(df, fmean, marker='x', label=label)
#    plt.legend()
#    plt.xlabel('Frequency width [Hz]')
#    plt.ylabel('Mean frequency [Hz]')
#    fname = diagnostic_dir + '/freq_vs_df.png'
#    plt.savefig(fname)
#    plt.close()
#
#    # Autopower vs delta f
#    plt.figure()
#    for i in range(len(all_clusters)):
#        clusters = all_clusters[i]
#        label = labels[i]
#        df = (clusters['fmax'] - clusters['fmin'])
#        plt.scatter(df, clusters['energy'], label=label, marker='x')
#
#    plt.legend()
#    plt.yscale('log')
#    plt.ylabel(r'$E$')
#    plt.xlabel('Frequency width [Hz]')
#    fname = diagnostic_dir + '/energy_vs_df.png'
#    plt.savefig(fname)
#    plt.close()
#
#    # Time-frequency distribution
#    plt.figure()
#    for i in range(len(all_clusters)):
#        cl = all_clusters[i]
#        label = labels[i]
#        plt.scatter((cl['t_start'] + cl['t_end']) / 2, (cl['fmin'] + cl['fmax']) / 2, marker = 'x', s=0.5, label=label)
#
#    plt.legend()
#    plt.xlabel('GPS time [s]')
#    plt.ylabel('frequency [Hz]')
#    plt.title('Cluster repartition in TF plane')
#    fname = diagnostic_dir + '/tf_distribution.png'
#    plt.savefig(fname)
#    plt.close()
#
#    plt.figure()
#    for i in range(len(all_clusters)):
#        cl = all_clusters[i]
#        label = labels[i]
#        plt.scatter((cl['t_start'] + cl['t_end']) / 2, cl['fmin'], marker = 'x', s=0.5, label=label)
#
#    plt.legend()
#    plt.xlabel('GPS time [s]')
#    plt.ylabel('fmin [Hz]')
#    plt.title('Cluster repartition in TF plane - fmin')
#    fname = diagnostic_dir + '/tf_distribution_fmin.png'
#    plt.savefig(fname)
#    plt.close()
#
#    plt.figure()
#    for i in range(len(all_clusters)):
#        cl = all_clusters[i]
#        label = labels[i]
#        plt.scatter((cl['t_start'] + cl['t_end']) / 2, cl['fmax'], marker = 'x', s=0.5, label=label)
#
#    plt.legend()
#    plt.xlabel('GPS time [s]')
#    plt.ylabel('fmin [Hz]')
#    plt.title('Cluster repartition in TF plane - fmax')
#    fname = diagnostic_dir + '/tf_distribution_fmax.png'
#    plt.savefig(fname)
#    plt.close()
#
#
#    # Energy vs duration
#    plt.figure()
#    for i in range(len(all_clusters)):
#        cl = all_clusters[i]
#        label = labels[i]
#        plt.scatter(cl['energy'], cl['t_end'] - cl['t_start'], marker = 'x', s=0.5, label=label)
#
#    plt.legend()
#    plt.xscale('log')
#    plt.xlabel(r'$E$')
#    plt.ylabel('Duration [s]')
#    plt.title('Autopower vs duration')
#    fname = diagnostic_dir + '/energy_vs_duration.png'
#    plt.savefig(fname)
#    plt.close()
#
#    # Energy vs frequency
#    plt.figure()
#    for i in range(len(all_clusters)):
#        cl = all_clusters[i]
#        label = labels[i]
#        plt.scatter(cl['energy'], (cl['fmax'] + cl['fmin']) / 2, marker = 'x', s=0.5, label=label)
#
#    plt.legend()
#    plt.xscale('log')
#    plt.xlabel(r'$E$')
#    plt.ylabel('Mean frequency [Hz]')
#    plt.title('Autopower vs frequency')
#    fname = diagnostic_dir + '/energy_vs_frequency.png'
#    plt.savefig(fname)
#    plt.close()
#
#
#    # SNRfrac
#    plt.figure()
#    for i in range(len(all_clusters)):
#        clusters = all_clusters[i]
#        label = labels[i]
#        plt.scatter(clusters['t_start'], clusters['snr_frac'], marker ='x',s=0.5, label=label)
#    plt.xlabel('GPS time [s]')
#    plt.ylabel('SNRfrac')
#    plt.legend()
#    plt.title('SNRfrac vs time')
#    fname = diagnostic_dir + '/snrfrac_vs_time.png'
#    plt.savefig(fname)
#    plt.close()
#
#    plt.figure()
#    for i in range(len(all_clusters)):
#        clusters = all_clusters[i]
#        label = labels[i]
#        plt.scatter(clusters['energy'], clusters['snr_frac'], marker ='x',s=0.5, label=label)
#    plt.xscale('log')
#    plt.xlabel('Autopower')
#    plt.ylabel('SNRfrac')
#    plt.xscale('log')
#    plt.title('SNRfrac vs autopower')
#    plt.legend()
#    fname = diagnostic_dir + '/snrfrac_vs_energy.png'
#    plt.savefig(fname)
#    plt.close()







def extract_loudest_clusters(stage1_dir, report_dir, det):
    '''Extract and plots ft-maps of loudest clusters.'''

    print('Generating ft-maps for loudest ' + det + ' clusters...')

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
        ftmap = load_spectrogram(f)
        vmax = np.max(ftmap.abs().value)
        fig = plot_ftmap(ftmap.abs(), vmin=0, vmax=vmax)
        fig.save(report_dir + '/loudest/cluster_' + str(i) + '.png')
        plt.close()
    np.save(report_dir + '/loudest/loudest_clusters', loudest_clusters[idx2])
    np.savetxt(report_dir + '/loudest/loudest_files.txt', loudest_clusters_files, fmt='%s')














