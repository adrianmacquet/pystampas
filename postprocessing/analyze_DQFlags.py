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
from pystampas.params import read_params
from generate_html import make_dq_html
# Args: ifo - clusters - veto file



def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('paramsFile', type=str, help='Path to parameter file \
used to generate clusters')
    parser.add_argument('vetoDefinerFile', type=str, help='Path to veto definer file')
    parser.add_argument('--reportDir', type=str, default='report/DQ/',\
                        help='Path to report directory (optional)')

    args=parser.parse_args()

    return args
args = parse_input()
p = read_params(args.paramsFile, check=False)
ifos = p['IFOS']
DQ = DataQualityDict.read(args.vetoDefinerFile)

print('Analyze coincidence between Data Quality Flags and clusters...\n')

def get_coincident_clusters(clusters, DQflag):
    """Return the list of clusters that overlap this DQflag"""
    
    segments = DQflag.active
    coincident_clusters = np.empty(0, dtype=clusters.dtype)
    
    for cl in clusters:
        s = Segment(cl['t_start'], cl['t_end'])
        if segments.intersects_segment(s) == True:
            coincident_clusters = np.append(coincident_clusters, cl)
            
    return coincident_clusters

def analyze_DQ(clusters, DQflag, report_dir):
    """Analyze coincidence between a specific DQflag and a list of clusters.
    
    Parameters
    ----------
    clusters : numpy structured array
        Array of clusters.
    DQflag : gwpy DataQualityFlag
        DQflag to analyze.
    report_dir : str
        Path to output directory for results and plots.

    Returns
    -------
    None.

    """
    print('DQ flag:' + DQflag.name)
    coincident_clusters = get_coincident_clusters(clusters, DQflag)
    n_coincident = len(coincident_clusters)
    
    deadtime = float(DQflag.livetime)
    rate = n_coincident / deadtime
    print('Number of coincident clusters: ' + str(n_coincident))
    print('Deadtime of DQ flag: ' + str(deadtime))
    print('Rate: ' + format(rate * 3600, '.1f') + ' cluster / hr')
    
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
               'Rate of clusters': rate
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

for ifo in ifos:
    print('Detector ' + ifo)
    clusters = np.load(p['CLUSTER_LIST'][ifo])
# Create report directory to save informations
    report_dir = args.reportDir + '/' + ifo
    html_dir = p['HTML_DIR'] + '/DQflags'
    os.makedirs(report_dir, exist_ok=True)
    os.makedirs(html_dir, exist_ok=True)
    all_flags = []
        
    for flag in DQ:
        DQflag = DQ[flag]
        
        if DQflag.ifo == ifo and DQflag.category == 2:
           analyze_DQ(clusters, DQflag, report_dir)
           
    # Generate html pages
          
    make_dq_html(html_dir, ifo)
    
       
       
       
       
       
       
       
       
       
       
       
