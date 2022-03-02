#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Merge clusters extracted from single-detector time-frequency maps (stage 1) into a list of clusters
to be processed at stage 2 and generate html pages with several diagnostic plots and distributions.
"""

import os
import sys
import argparse

import yaml
import numpy as np
import matplotlib.pyplot as plt

from gwpy.segments import SegmentList, Segment
from pystampas.ftmap import FTmap

from generate_html import make_stage1_html
from plots import make_stage1_diag_plots
from functions import remove_double_clusters, merge_stage1_clusters

cluster_type = np.dtype([('t_start', np.float64), ('t_end', np.float64), ('fmin', np.float64),\
                         ('fmax', np.float64), ('npix', np.int32), ('energy', np.float64),\
                         ('snrfrac1', np.float64), ('tf_ratio', np.float64), ('file', 'U60')])

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str, help='Path to clusters directory')
    parser.add_argument('ifo', type=str, help='Detector name')
    parser.add_argument('--skip_merge', action='store_true', help='Skip merging triggers')
    parser.add_argument('--SNRfrac', type=float, help='Apply SNRfrac veto')
    parser.add_argument('--DQvetos', type=str, help='Vetoed segments file')
    args=parser.parse_args()

    return args

def remove_coincident_clusters(clusters, segments):
    
    #segments = np.column_stack((segments[:,1], segments[:,2]))
    vetoed_segments = segments
    #print(vetoed_segments)
    non_coincident_clusters = np.empty(0, dtype=clusters.dtype)
    for cl in clusters:
        s = Segment(cl['t_start'], cl['t_end'])
        if vetoed_segments.intersects_segment(s) == False:
            non_coincident_clusters = np.append(non_coincident_clusters, cl)
            
    return non_coincident_clusters


args = parse_input()

if not os.path.exists(args.path):
    print('Path does not exist.')
    sys.exit(1)

save_dir = args.path + '/results'
os.makedirs(save_dir, exist_ok=True)

# Centralize all informations about the project into one single yaml file

with open('analysis.yml', 'r') as f:
    analysis = yaml.load(f, Loader=yaml.FullLoader)
with open('meta.yml', 'r') as f:
    meta = yaml.load(f, Loader=yaml.FullLoader)

with open('dag/BKG/observing_time.txt', 'r') as f:
    data = f.read().splitlines()
    obs_time = float(data[0])
    n_wins = int(data[1])

        
analysis['Detector'] = args.ifo
analysis['User'] = meta['USER']
analysis['Pipeline version'] = meta['PIPELINE VERSION']
analysis['Project directory'] = os.getcwd()

html_dir = analysis['HTML_DIR']

report_dir = 'report/stage1'
os.makedirs(report_dir, exist_ok=True)

with open(report_dir + '/dag_infos.yml', 'w') as f:
    yaml.dump(analysis, f, sort_keys=False)

# Copy parameter files into the report directory
os.popen('cp -r params report/')

ifo = args.ifo

# Skip merge clusters if it has already been done
if args.skip_merge == True:
    filename = save_dir + '/clusters_' + ifo + '_noCut.npy'
    clusters = np.load(filename)
else:
    print('Merge clusters from detector ' + ifo + '...')    
    clusters = merge_stage1_clusters(args.path, ifo)
    print(str(len(clusters)) + ' clusters extracted. \n') 
    print('Remove double...')
    clusters = remove_double_clusters(clusters)
    print(str(len(clusters)) + ' clusters remaining. \n') 

    filename = save_dir + '/clusters_' + ifo + '_noCut'
    np.save(filename, clusters)
    print('Clusters saved in ' + filename )

# Apply vetos if requested

if args.SNRfrac is not None:
    print('Apply SNRfrac veto')
    thr = float(args.SNRfrac)
    snrfrac = clusters['snrfrac1']
    clusters = clusters[snrfrac <= thr]

if args.DQvetos is not None:
    print('Apply DQvetos')
    segments = SegmentList.read(args.DQvetos)
    clusters = remove_coincident_clusters(clusters, segments)

filename = save_dir + '/clusters_' + ifo + '_allCut'
np.save(filename, clusters)

results = {'Number of clusters' : len(clusters),
           'Observing time (days)' : obs_time,
           'Total number of windows' : n_wins}
with open(report_dir + '/results_stage1_' + ifo + '.yml', 'w') as f:
    yaml.dump(results, f, sort_keys=False)


print('Generate diagnostic plots...')
diag_dir = 'report/stage1/' + ifo + '/diagnostic'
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
make_stage1_html(html_dir, report_dir, ifo)
print('Job done. Report pages in ' + html_dir + '.')        

        
