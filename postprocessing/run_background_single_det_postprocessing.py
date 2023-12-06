#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing script for background estimation in single-detector 
configuration.

The following steps are performed:
- Read the list of clusters extracted
- Apply vetos if requested
- Compute and plot false-alarm rate curve
- Generate HTML report pages

Arguments
---------
params_file : str
    Path to parameters file used for the STAGE2 dag (e.g params/bkg.yml).

T_offsource : float
    Duration of the off-source window [s].
    
--remove_freq : [float], optional
    Remove triggers with mean frequency around one of the values given 
    (e.g --notch 500 501 502). 
    
--SNRfrac : float, optional
    Remove triggers with SNRfrac higher than threshold (e.g --SNRfrac 0.5).

"""

import os
import argparse

import yaml
import numpy as np
import matplotlib.pyplot as plt
from loguru import logger
from tqdm import tqdm

from gwpy.segments import Segment

from pystampas.ftmap import FTmap
from pystampas.params import read_params

from generate_html import make_background_single_det_html
from stage1_plots import make_stage1_diag_plots
from bkg_functions import compute_far
from utils import check_dag_metrics, get_analysis_params, copy_parameter_files
from vetos import remove_frequency, apply_SNRfrac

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
                        
    parser.add_argument('T_offsource', type=float, help='Background livetime')

    parser.add_argument('--remove_freq', nargs='+', type=float, help=\
                        'Remove triggers at specific frequencies')
    parser.add_argument('--SNRfrac', type=float, help='Apply SNRfrac veto')

    args=parser.parse_args()

    return args

args = parse_input()

logger.info('Run background postprocessing for single-detector search...\n')

# Read parameters and prepare output directories
p = read_params(args.params_file, analysis_type='bkg', check=False)
report_dir = p.get('STAGE1_REPORT_DIR', 'report/stage1') + '/single_det_bkg'
os.makedirs(report_dir, exist_ok=True)

# Read clusters list
ifo = p['IFOS'][0]
save_dir = p.get('MERGED_CLUSTERS_DIR', 'stage1/results') 
clusters_list = save_dir + '/clusters_' + ifo + '_noCut.npy'
clusters = np.load(clusters_list)

logger.info('Read clusters from: ' + clusters_list + '.')
logger.info(str(len(clusters)) + ' found.')

# Apply vetos
clusters_allCut = clusters.copy()
vetos = {}

if args.remove_freq is not None:
    logger.info('Remove triggers located at the following frequencies:')
    for f in args.remove_freq:
        logger.info(str(f) + ' Hz')
        clusters_allCut = remove_frequency(clusters_allCut, f, df=10)

    logger.info(str(len(clusters_allCut)) + ' triggers remaining.')
    vetos['frequencies'] = args.remove_freq

if args.SNRfrac is not None:
    clusters_allCut = apply_SNRfrac(clusters_allCut, args.SNRfrac)
    
    filename = save_dir + '/triggers_SNRfrac'
    vetos['SNRfrac'] = args.SNRfrac
    
filename = save_dir + '/clusters_' + ifo + 'allCut'
np.save(filename, clusters_allCut)

# Compute and plot FAR curve
logger.info('Compute FAR...')
os.makedirs(report_dir + '/FAR', exist_ok=True)
Lambda, far = compute_far(clusters_allCut['SNR'], args.T_offsource)

plt.figure(figsize=(8,6))
ax = plt.gca()
ax.plot(Lambda, far, lw=1)
ax.set_yscale('log')
ax.set_ylabel(r'False-alarm rate ($\rm{s}^{-1}$)')

ax.set_xlabel(r'$\Lambda$')

ax.set_title('False-alarm rate')
os.makedirs(report_dir + '/FAR', exist_ok=True)
filename = report_dir + '/FAR/far.png'
plt.savefig(filename)

# Save values of FAR
data = np.column_stack((Lambda, far))
filename = report_dir + '/FAR/far.txt'  
np.savetxt(filename, data)

# Make diagnostic plots
logger.info('Generate diagnostic plots...')
diag_dir = report_dir + '/diagnostic'
os.makedirs(diag_dir, exist_ok=True)
make_stage1_diag_plots(clusters_allCut, diag_dir)

# Get ftmap of loudest clusters
logger.info('Plot ft-map of loudest clusters...')
foldername = report_dir + '/loudest'
os.makedirs(foldername, exist_ok=True)
i_sort = np.argsort(clusters_allCut['SNR'])
clusters_sorted = clusters_allCut[i_sort]

n_loudest = len(clusters_allCut)
loudest_clusters = clusters_sorted[-n_loudest:]
loudest_clusters = np.flip(loudest_clusters)
np.save(foldername + '/loudest_clusters_allCut.npy', loudest_clusters)
for i in tqdm(range(n_loudest)):
    f = loudest_clusters[i]['file']
    ftmap = FTmap.load(f)
    filename = foldername + '/cluster_' + str(i) + '.png'
    fig, ax = ftmap.abs().plot()
    plt.savefig(filename)
    plt.close()
    
logger.info('Generate html pages...')
html_dir = p['HTML_DIR'] + '/background_single_det'
make_background_single_det_html(html_dir, 'report/stage1', ifo)
logger.success('HTML pages in ' + html_dir + '.')        
