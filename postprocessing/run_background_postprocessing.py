#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Feb 14 16:19:12 2022

@author: amacquet
"""

import os
import sys
import argparse
import glob
import numpy as np
import pprint
import yaml
from pystampas.params import read_params

from vetos import remove_frequency, apply_SNRfrac, apply_Rveto, apply_DQveto, apply_CutLowFreq
from bkg_functions import merge_triggers
from utils import check_dag_metrics, get_analysis_params, check_stage2_output
from pystampas.params import read_yaml

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('params_file', type=str, help='Path to parameters file\
                        used by stage 1 jobs')

    parser.add_argument('--threshold', type=float, metavar='<thr>', \
                        help='Extract only triggers above this threshold')
    parser.add_argument('--skip_merge', action='store_true', help='Skip merging triggers')
    # Define vetos here
    parser.add_argument('--notch', nargs='+', type=float, help='Remove triggers at specific frequencies')
    parser.add_argument('--SNRfrac', type=float, help='Apply SNRfrac veto')
    parser.add_argument('--Rveto', type=float, help='Apply Rveto')
    parser.add_argument('--DQflags', nargs='+', type=str, help='Apply DQveto for the given detectors')
    parser.add_argument('--CutLowFreq', type=float, help='Remove low frequency triggers')

    args=parser.parse_args()

    return args

args = parse_input()

print('\nRun postprocessing for BKG dag\n')

# Read parameters and prepare output directories
print('Read parameter file ' + args.params_file)
p = read_params(args.params_file, analysis_type='bkg')

save_dir = p.get('MERGED_TRIGGERS_DIR', 'stage2/results')
report_dir = p.get('STAGE2_REPORT_DIR', 'report/bkg')

os.makedirs(save_dir, exist_ok=True)
os.makedirs(report_dir, exist_ok=True)

print('Output of STAGE2 jobs: ' + p['TRIGGERS_DIR'])
print('Path to merged clusters: ' + save_dir)
print('Report directory: ' + report_dir)

if 'COHERENT_FTMAPS' in p:
    ftmaps_dir = p['COHERENT_FTMAPS']['SAVE_DIR']
    print('FT-maps of loudest triggers in ' + ftmaps_dir)

else:
    print('Could not find ft-maps of loudest triggers. They will not be \
displayed.')

# Check DAG completion
print('\n Check DAG output files...')
dag_file = p['DAG_DIR'] + '/' + p['DAG_FILE_STAGE1']

metrics = check_dag_metrics(dag_file) 

with open(report_dir + '/dag_metric.yml', 'w') as f:
    yaml.dump(metrics, f)

# Create and save a summary of the analysis
analysis_params = get_analysis_params(p)

with open(report_dir + '/analysis_params.yml', 'w') as f:
    yaml.dump(analysis_params, f)

# Copy parameter files into the report directory
os.popen('cp -r params ' + report_dir)

# Check output of background DAG and get lifetime
print('\nCheck output of STAGE2 dag..')

t_obs, t_bkg, n_slides = check_stage2_output(p)


    
# Merge all triggers extracted and save them in a single file
triggers_file = save_dir + '/triggers_noCut'
ifos = p['IFOS']
n_ifos = len(ifos)
if args.skip_merge == True:
    print('\n Read merged triggers file ' + triggers_file)
    triggers = np.load(triggers_file + '.npy')
else:
    print('\n Merge background triggers from ' + p['OUTPUT_DIR_STAGE2'] + \
          '/triggers')    
    triggers = merge_triggers(args.path + '/triggers', n_dets=n_ifos,\
                              thr=args.threshold)

np.save(triggers_file, triggers)

# Summarize basic results
fap = 1 - np.exp(-t_obs / t_bkg)
results = {'Observing time': t_obs,
           'Time-slides': n_slides,
           'Background lifetime': t_bkg,
           'FAR r': 1 / t_bkg}

statistic = p['DETECTION_STATISTIC']
loudest = np.max(triggers[statistic])
results['Detection statistic'] = statistic
results['Statistic of loudest trigger before cuts'] = loudest

## -- VETOS --##
print('\nApply post-processing vetos...')

triggers_allCut = triggers.copy()
vetos = {'NoCut': 'default'}

# Notch triggers at specific frequency
# (Not recommended to use, prefer re-run analysis with freq notch)
if args.notch is not None:
    print('Remove triggers located at the following frequencies')
    triggers_notch = triggers.copy()
    for f in args.notch:
        print(str(f) + ' Hz')
        triggers_notch = remove_frequency(triggers_notch, f)
        triggers_allCut = remove_frequency(triggers_allCut, f)

    print(str(len(triggers)) + ' triggers remaining.')
    filename = save_dir + '/triggers_notch'
    np.save(filename, triggers_notch)
    vetos['Frequency notch'] = args.notch

# Apply DQ flags
if args.DQflags is not None:
    print('Remove triggers that correspond to DQ flags')
    triggers_DQ = triggers.copy()

    for ifo in args.DQflags:
        filename = 'DQflags/vetoed_segments_' + ifo + '.txt'
        triggers_DG = apply_DQveto(triggers_DQ, ifo, filename)
        triggers_allCut= apply_DQveto(triggers_allCut, ifo, filename)

    np.save(save_dir + '/triggers_DQveto', triggers)
    vetos['DQflags'] = args.DQflags

# SNRfrac
if args.SNRfrac is not None:
    triggers_SNRfrac = apply_SNRfrac(triggers, args.SNRfrac)
    triggers_allCut = apply_SNRfrac(triggers_allCut, args.SNRfrac)
    
    filename = save_dir + '/triggers_SNRfrac'
    np.save(filename, triggers_SNRfrac)
    vetos['SNRfrac'] = args.SNRfrac
    
if args.Rveto is not None:
    triggers_Rveto = apply_Rveto(triggers, args.Rveto)
    triggers_allCut = apply_Rveto(triggers_allCut, args.Rveto)

    filename = save_dir + '/triggers_Rveto'
    np.save(filename, triggers_Rveto) # Triggers that have passed the specific veto
    vetos['RVeto'] = args.RVeto
    
if args.CutLowFreq is not None:
    triggers_CutLowFreq = apply_CutLowFreq(triggers, args.CutLowFreq)
    triggers_allCut = apply_CutLowFreq(triggers_allCut, args.CutLowFreq)

    filename = save_dir + '/triggers_Rveto'
    np.save(filename, triggers_Rveto) # Triggers that have passed the specific veto
    vetos['CutLowFrequencies'] = args.CutLowFreq
    
# Define other custom vetos here using the same pattern #



loudest = np.max(triggers_allCut[statistic])
results['Statistic of loudest trigger after all cuts'] = loudest

filename = report_dir + '/results_stage2.yml'
with open(filename, 'w') as f:
    yaml.dump(results, f)

# Save triggers that pass all vetos in triggers_allCut.npy
filename = save_dir + '/triggers_allCut'
np.save(filename, triggers_allCut)

# Save list of vetos used
with open(report_dir + '/vetos.yml', 'r') as f:
    yaml.dump(vetos, f)

# End of "extract triggers" part #
# Start analysis of triggers #
    #########################################################




    

