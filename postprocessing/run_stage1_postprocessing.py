#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing script for STAGE1 dag (clustering in single-detector ft-maps).

The following steps are performed:
- Check the output of the DAG
- Merge clusters extracted by each job
- Remove clusters in double (because of windows overlapping)
- Make diagnostic plots
- Save properties of loudest clusters
- Plot ft-maps of loudest clusters
- Generate HTML report pages

Arguments
---------
params_file : str
    Path to parameters file used for the STAGE1 dag (e.g params/bkg.yml).

--skip_merge : None, optional
    Skip the merge clusters step.
    
--skip_merge : None, optional
    Do not make diagnostic plots.
"""
import os
import argparse

import yaml
import numpy as np
import matplotlib.pyplot as plt

from gwpy.segments import Segment

from pystampas.ftmap import FTmap
from pystampas.params import read_params

from generate_html import make_stage1_html
from stage1_plots import make_stage1_diag_plots
from bkg_functions import remove_double_clusters, merge_stage1_clusters
from utils import check_dag_metrics, get_analysis_params

cluster_type = np.dtype([('t_start', np.float64), ('t_end', np.float64), ('fmin', np.float64),\
                         ('fmax', np.float64), ('npix', np.int32), ('energy', np.float64),\
                         ('snrfrac1', np.float64), ('tf_ratio', np.float64), \
                         ('file', 'U60'), ('SNR', np.float64), ('Lambda', np.float64)])

def parse_input():
    """Parse user arguments.
    
    Returns
    -------
    args : argparse.Namespace
        Object that contains arguments.
    """
    parser = argparse.ArgumentParser()
    parser.add_argument('params_file', type=str, help='Path to parameters file\
                        used by stage 1 jobs')
    parser.add_argument('--skip_plots', action='store_true', \
                        help='Skip making diagnostic plots')
    parser.add_argument('--skip_merge', action='store_true', \
                        help='Skip merging triggers')
    parser.add_argument('--SNRfrac', type=float, help='Apply SNRfrac veto')
    parser.add_argument('--DQvetos', type=str, help='Vetoed segments file')
    args=parser.parse_args()

    return args

def remove_coincident_clusters(clusters, segments):
    """
    Remove cluster that overlap with a given list of segments.
    
    Parameters
    ----------
    clusters : numpy structured array
        List of clusters.
    segments : numpy array
        List of segments.

    Returns
    -------
    non_coincident_clusters : numpy structured array
        List of clusters that do not overlap any segment.
    """
    #segments = np.column_stack((segments[:,1], segments[:,2]))
    vetoed_segments = segments
    #print(vetoed_segments)
    non_coincident_clusters = np.empty(0, dtype=clusters.dtype)
    for cl in clusters:
        s = Segment(cl['t_start'], cl['t_end'])
        if vetoed_segments.intersects_segment(s) == False:
            non_coincident_clusters = np.append(non_coincident_clusters, cl)
            
    return non_coincident_clusters


print("\nRun post-processing for STAGE1 dag...\n")

args = parse_input()

# Read parameters and prepare output directories
print('Read parameter file ' + args.params_file)
p = read_params(args.params_file, analysis_type='bkg')

save_dir = p.get('MERGED_CLUSTERS_DIR', 'stage1/results')
report_dir = p.get('STAGE1_REPORT_DIR', 'report/stage1')

os.makedirs(save_dir, exist_ok=True)
os.makedirs(report_dir, exist_ok=True)

print('Output of STAGE1 jobs: ' + p.get('CLUSTERS_DIR', 'stage1/clusters'))
print('Path to merged clusters: ' + save_dir)
print('Report directory: ' + report_dir)

# Check DAG completion
print('\nCheck DAG output files...')
dag_file = p.get('DAG_DIR', 'dag/BKG') + '/' + p.get('DAG_FILE_STAGE1', 'pystampas_stage1.dag')

metrics = check_dag_metrics(dag_file) 

with open(report_dir + '/dag_metric.yml', 'w') as f:
    yaml.dump(metrics, f)

# Copy parameter files into the report directory
os.popen('cp -r params ' + report_dir)

ifos = p['IFOS']
with open('dag/BKG/observing_time.txt', 'r') as f:
    data = f.read().splitlines()
    obs_time = float(data[0])
    n_wins = int(data[1])


# Create and save a summary of the analysis
analysis_params = get_analysis_params(p)

with open(report_dir + '/analysis_params.yml', 'w') as f:
    yaml.dump(analysis_params, f)

# Merge clusters and plot distributions for each detector
for ifo in ifos:
    print('\nRun post-processing for ifo ' + ifo + '...')
    
    # Skip merge clusters if it has already been done
    if args.skip_merge == True:
        filename = save_dir + '/clusters_' + ifo + '_noCut.npy'
        clusters = np.load(filename)
    else:
        print('Merge clusters from detector ' + ifo + '...')    
        clusters = merge_stage1_clusters(p.get('CLUSTERS_DIR', 'stage1/clusters'), ifo)
        print(str(len(clusters)) + ' clusters extracted. \n') 
        print('Remove double...')
        clusters = remove_double_clusters(clusters)
        print(str(len(clusters)) + ' clusters remaining. \n') 
    
        filename = save_dir + '/clusters_' + ifo + '_noCut'
        np.save(filename, clusters)
        print('Clusters saved in ' + filename + '.npy' )

    n_clusters_noCut = len(clusters)

    # Apply vetos if requested (Do not do that at stage 1)
    # vetos = {'NoCut': 'default'}
    # if args.SNRfrac is not None:
    #     print('Apply SNRfrac veto')
    #     thr = float(args.SNRfrac)
    #     snrfrac = clusters['snrfrac1']
    #     clusters = clusters[snrfrac <= thr]
    
    #     vetos['SNRfrac'] = thr
    
    # if args.DQvetos is not None:
    #     print('Apply DQvetos')
    #     segments = SegmentList.read(args.DQvetos)
    #     clusters = remove_coincident_clusters(clusters, segments)
    #     vetos['DQflags'] = args.DQvetos

    filename = save_dir + '/clusters_' + ifo + '_allCut'
    print('Save final clusters list in ' + filename + '.npy')
    np.save(filename, clusters)

    # Save summary of results
    results = {'Number of clusters extracted' : n_clusters_noCut,
               'Observing time (s)' : obs_time,
               'Total number of windows' : n_wins}
    
    with open(report_dir + '/results_stage1_' + ifo + '.yml', 'w') as f:
        yaml.dump(results, f, sort_keys=False)

    if args.skip_plots == False:

        print('Generate diagnostic plots...')
        diag_dir = report_dir + '/' + ifo + '/diagnostic'
        os.makedirs(diag_dir, exist_ok=True)
        make_stage1_diag_plots(clusters, diag_dir)
        
        print('Plot ft-map of loudest clusters...')
        foldername = report_dir + '/' + ifo + '/loudest'
        os.makedirs(foldername, exist_ok=True)
        i_sort = np.argsort(clusters['energy'])
        clusters_sorted = clusters[i_sort]
        n_loudest = int(min(20, len(clusters)))
        loudest_clusters = clusters_sorted[-n_loudest:]
        loudest_clusters = np.flip(loudest_clusters)
        np.save(foldername + '/loudest_clusters_allCut.npy', loudest_clusters)
        for i in range(n_loudest):
            print(str(i), end='\r')
            f = loudest_clusters[i]['file']
            ftmap = FTmap.load(f)
            filename = foldername + '/cluster_' + str(i) + '.png'
            fig, ax = ftmap.abs().plot()
            plt.savefig(filename)
            plt.close()
        print('Generate html pages...')
        html_dir = p['HTML_DIR'] + '/stage1'
        make_stage1_html(html_dir, report_dir, ifo)
        print('HTML pages in ' + html_dir + '.')        
        
print('Done running post-processing for STAGE 1.')
