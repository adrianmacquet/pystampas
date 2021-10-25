#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Read Data Quality Flags from a veto definer file and visualize their effect on clusters.
"""

import os
import yaml
import argparse
import numpy as np
import matplotlib.pyplot as plt
from gwpy.segments import DataQualityDict, Segment
from pystampas.ftmap import FTmap
from generate_html import make_dq_html
# Args: ifo - clusters - veto file



def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('ifo', type=str, help='Detector')
    parser.add_argument('clusterFile', type=str, help='Path to clusters file')
    parser.add_argument('vetoDefinerFile', type=str, help='Path to veto definer file')
    args=parser.parse_args()

    return args
args = parse_input()

DQ = DataQualityDict.read(args.vetoDefinerFile)
ifo = args.ifo
clusters = np.load(args.clusterFile)

print('Analyze the effect of Data Quality Flags on clusters for detector ' + ifo + '...')
t_obs = 106*86400
rate = len(clusters)/t_obs
def get_coincident_clusters(clusters, DQflag):
    
    segments = DQflag.active
    coincident_clusters = np.empty(0, dtype=clusters.dtype)
    
    for cl in clusters:
        s = Segment(cl['t_start'], cl['t_end'])
        if segments.intersects_segment(s) == True:
            coincident_clusters = np.append(coincident_clusters, cl)
            
    return coincident_clusters

def analyze_DQ(DQflag, report_dir):

    print('DQ flag:' + DQflag.name)
    coincident_clusters = get_coincident_clusters(clusters, DQflag)
    n_coincident = len(coincident_clusters)
    print('Number of coincident clusters: ' + str(n_coincident))
    print('Expected accidental coincidences: ' +  str(rate * float(DQflag.livetime)))
    print('Deadtime: ' + str(float(DQflag.livetime)))
    if n_coincident == 0:
        print('No cluster coincident to this flag. \n')
        return 
    
    all_flags.append(DQflag.name)
    flag_dir = report_dir + '/' + flag
    os.makedirs(flag_dir, exist_ok=True)

    # Make plot of coincident clusters vs autopower
    plt.figure(figsize=(10,6))
    ax = plt.gca()
    
    ax.scatter(clusters['t_start'], clusters['energy'], s=1, marker='o', c='green', \
               label='All clusters')
    ax.scatter(coincident_clusters['t_start'], coincident_clusters['energy'], s=10, marker='x', \
               c='r', label='Coincident clusters')

    ax.set_yscale('log')
    ax.legend(fontsize=15)
    ax.set_xlabel('GPS start time [s]', fontsize=15)
    ax.set_ylabel('Autopower', fontsize=15)
    ax.set_title(DQflag.name, fontsize=20)
    
    filename = flag_dir + '/clusters_distribution_' + DQflag.name + '.png'
    plt.savefig(filename)
    plt.close()
    # Save summary of DQflag
    results = {'Name': DQflag.name,
               'Coincident clusters': n_coincident,
               'Deadtime': float(DQflag.livetime),
               'Expected accidental coincidences': rate * float(DQflag.livetime),
               }

    filename2 = flag_dir + '/summary_' + DQflag.name + '.yml'
    with open(filename2, 'w') as f:
        yaml.dump(results, f)
    
    # Save loudest coincident clusters
    energy = coincident_clusters['energy']
    sort = np.flip(np.argsort(energy))
    coincident_clusters = coincident_clusters[sort]
    
    n_loudest = min(20, n_coincident)
    
    loudest = coincident_clusters[:n_loudest]
    filename3 = flag_dir + '/loudest_' + DQflag.name + '.npy'
    np.save(filename3, loudest)
    
    
    loudest_dir = flag_dir + '/loudest'
    os.makedirs(loudest_dir, exist_ok=True)
    for i in range(n_loudest):
        f = loudest[i]['file']
        try:
            ftmap = FTmap.load(f)
            filename = loudest_dir + '/cluster_' + str(i) + '.png'
            fig, ax = ftmap.abs().plot()
            plt.savefig(filename)
            plt.close()
        except:
            continue
    print('\n')
    
# MAIN SCRIPT
    
# Create report directory to save informations
report_dir = 'report/DQ/' + ifo
os.makedirs(report_dir, exist_ok=True)
    
all_flags = []
    
for flag in DQ:
    DQflag = DQ[flag]
    
    if DQflag.ifo == ifo and DQflag.category == 2:
        #print('weee')
       analyze_DQ(DQflag, report_dir)
       
# Generate html pages
      
with open('analysis.yml', 'r') as f:
    analysis = yaml.load(f, Loader=yaml.FullLoader)
    
html_dir = analysis['HTML_DIR'] 
make_dq_html(html_dir, ifo)
    
       
       
       
       
       
       
       
       
       
       
       
