#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This script is intended to be used at the end of the STAGE 1 dag (clustering step) for background
and zero-lag analyzes. 
It merges clusters extracted during stage 1 and remove clusters in double due to windows overlap.
It generates several plots of clusters' characteristics in a html page and creates a file
'path'/results/clusters_'ifo'_noCut.npy containing the list of all clusters that is needed by
the STAGE 2 dag.
"""

import os
import sys
import argparse

import yaml
import numpy as np

from pystampas.ftmap import FTmap

from generate_html import make_stage1_html
from plots import make_stage1_diag_plots
from functions import remove_double_clusters, merge_stage1_clusters
#from vetos import remove_glitches

cluster_type = np.dtype([('t_start', np.float64), ('t_end', np.float64), ('fmin', np.float64),\
                         ('fmax', np.float64), ('npix', np.int32), ('energy', np.float64),\
                         ('snrfrac1', np.float64), ('tf_ratio', np.float64), ('file', 'U60')])

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str, help='Path to clusters directory')
    parser.add_argument('ifos', nargs='+', type=str, help='List of detectors')
    parser.add_argument('--vetos', nargs='+', type=str, help='Vetos to be used after stage 1')
    args=parser.parse_args()

    return args

args = parse_input()

if not os.path.exists(args.path):
    print('Path does not exist.')
    sys.exit(1)

save_dir = args.path + '/results'
os.makedirs(save_dir, exist_ok=True)

# Centralize all informations about the project into one file

with open('analysis.yml', 'r') as f:
    analysis = yaml.load(f, Loader=yaml.FullLoader)
with open('meta.yml', 'r') as f:
    meta = yaml.load(f, Loader=yaml.FullLoader)

analysis['DETECTORS'] = args.ifos
analysis['USER'] = meta['USER']
analysis['PIPELINE VERSION'] = meta['PIPELINE VERSION']
analysis['PROJECT DIRECTORY'] = os.getcwd()
report_dir = 'report/stage1'
os.makedirs(report_dir, exist_ok=True)
with open(report_dir + '/dag_infos.yml', 'w') as f:
    yaml.dump(analysis, f, sort_keys=False)

for ifo in args.ifos:
    print('Merge clusters from detector ' + ifo + '...')    
    clusters = merge_stage1_clusters(args.path, ifo)
    
    print('Remove double...')
    clusters = remove_double_clusters(clusters)
    
    # Not implemented yet
    if args.vetos:
        print('Remove glitches')
        #clusters = remove_glitches(clusters)
    
    results = {'Number of clusters' : len(clusters)}
    with open(report_dir + '/results_stage1_' + ifo + '.yml', 'w') as f:
        yaml.dump(results, f, sort_keys=False)
    
    filename = save_dir + '/clusters_' + ifo + '_noCut'
    np.save(filename, clusters)

    print('Make diagnostic plots...')
    save_dir = 'report/stage1/' + ifo + '/diagnostic'
    os.makedirs(save_dir, exist_ok=True)
    make_stage1_diag_plots(clusters, save_dir)
    
    print('Plot loudest clusters...')
    foldername = report_dir + '/' + ifo + '/loudest'
    os.makedirs(foldername, exist_ok=True)
    i_sort = np.argsort(clusters['energy'])
    clusters_sorted = clusters[i_sort]
    n_loudest = int(max(20, len(clusters)))
    loudest_clusters = clusters_sorted[-n_loudest:]
    loudest_clusters = np.flip(loudest_clusters)
    np.save(foldername + '/loudest_clusters_allCut.npy', loudest_clusters)
    for i in range(n_loudest):
        f = loudest_clusters[i]['file']
        ftmap = FTmap.load(f)
        filename = foldername + '/cluster_' + str(i) + '.png'
        fig = ftmap.abs().plot()
        fig.savefig(filename)
    print('Make html page...')
    html_dir = analysis['HTML_DIR']
    make_stage1_html(html_dir, report_dir, args.ifos, ifo)
print('Job done.')        

        
