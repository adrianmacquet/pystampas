#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  6 10:15:03 2021

@author: amacquet

Merge background or zero-lag triggers and apply vetos if requested.
Output : 'path' / results / triggers_'ifos'_'veto'.pickle
    e.g 'stage2/results/triggers_H1L1_SNRfrac.pickle
    
Arguments
---------
path : str
    path to triggers directory (e.g 'stage2/')
ifos : str
    List of detectors (e.g 'H1L1V1')
vetos: [str], optional
    Vetos to be used(e.g '--vetos SNRfrac Rveto')
"""

import os
import sys
import argparse
import glob
import numpy as np
from vetos import remove_frequency, apply_SNRfrac, apply_Rveto, apply_DQveto, apply_CutLowFreq
from functions import merge_triggers

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str, help='Path to trigger directory (e.g stage2/)')
    parser.add_argument('ifos', type=str, help='List of detectors (e.g H1L1V1)')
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

# Check that output directory exists
if not os.path.exists(args.path):
    print('Path does not exist ' + args.path + '.')
    sys.exit(1)


save_dir = args.path + '/results'
os.makedirs(save_dir, exist_ok=True)
filename = save_dir + '/triggers_' + args.ifos + '_noCut'

print('Run extract triggers on the following directory: ' + args.path + '\n')

# Merge triggers from every Condor job output
if args.skip_merge == True:
    triggers = np.load(filename + '.npy')
else:
    print('Merge background triggers from detectors ' + args.ifos + '...')    
    triggers = merge_triggers(args.path + '/triggers', thr=args.threshold)

print(str(len(triggers)) + ' triggers extracted.')

# Check that all time-slides have been performed correctly
print('Check that all results are present')
n_clusters_total = 0
n_triggers_total = 0

stat_files = glob.glob(args.path + 'triggers/stats*.txt')
for filename in stat_files:
    with open(filename, 'r') as f:
        comment1 = f.readline()
        n_cluster = int(f.readline())
        comment2 = f.readline()
        n_trigger = int(f.readline())
    
    n_clusters_total += n_cluster
    n_triggers_total += n_trigger
    
print('Number of clusters processed: ' + str(n_clusters_total))
print('Number of triggers built: ' + str(n_triggers_total))

n_timeslides = n_triggers_total / n_clusters_total
check = n_triggers_total % n_clusters_total

print('Number of time-slides infered from these output: ' + str(n_timeslides))

if check != 0:
    print('Warning: some triggers are missing of some clusters have not been\
processed correctly')

# Check coincidence between triggers

start1 = triggers['start1']
start2 = triggers['start2']
lag = start2 - start1


print('Background/Zero-lag checks \n')
if np.all(lag==0):
    print('All triggers have the same starting time in both detectors.\
          This is the expected behaviour for zero-lag.')

min_lag = np.min(np.abs(lag))
print('Minimal time shift between detectors: ' + format(min_lag, '.0f') + 's.')

times = np.column_stack((start1, start2, triggers['duration']))
_, c = np.unique(times, axis=0, return_counts=True)

if np.all(c==1):
    print('All triggers have a different starting time: no double counting')
else:
    print('Warning: some triggers have the same starting time and duration. There might be\
some double counting')

np.save(filename, triggers)





## -- VETOS --##
print('\nApply post-processing vetos...')

# Notch triggers at specific frequency
if args.notch is not None:
    print('Remove triggers located at the following frequencies')
    for f in args.notch:
        print(str(f) + ' Hz')
        triggers = remove_frequency(triggers, f)

    print(str(len(triggers)) + ' triggers remaining.')
    

# Apply DQ flags
if args.DQflags is not None:
    print('Remove triggers that correspond to DQ flags')

    for ifo in args.DQflags:
        filename = 'DQflags/vetoed_segments_' + ifo + '.txt'
        triggers = apply_DQveto(triggers, ifo, filename)

    np.save(save_dir + '/triggers_' + args.ifos + '_DQveto', triggers)

triggers_allCut = triggers.copy()

if args.SNRfrac is not None:
    triggers_SNRfrac = apply_SNRfrac(triggers, args.SNRfrac)
    triggers_allCut = apply_SNRfrac(triggers_allCut, args.SNRfrac)
    
    filename = save_dir + '/triggers_' + args.ifos + '_SNRfrac'
    np.save(filename, triggers_SNRfrac)
if args.Rveto is not None:
    triggers_Rveto = apply_Rveto(triggers, args.Rveto)
    triggers_allCut = apply_Rveto(triggers_allCut, args.Rveto)

    filename = save_dir + '/triggers_' + args.ifos + '_Rveto'
    np.save(filename, triggers_Rveto) # Triggers that have passed the specific veto
    
if args.CutLowFreq is not None:
    triggers_CutLowFreq = apply_CutLowFreq(triggers, args.CutLowFreq)
    triggers_allCut = apply_CutLowFreq(triggers_allCut, args.CutLowFreq)

    filename = save_dir + '/triggers_' + args.ifos + '_Rveto'
    np.save(filename, triggers_Rveto) # Triggers that have passed the specific veto

# Define other custom vetos here using the same pattern #





#########################################################
    
filename = save_dir + '/triggers_' + args.ifos + '_allCut'
np.save(filename, triggers_allCut)

print(str(len(triggers_allCut)) + ' triggers remaining after all post-processing vetos.')

print('\nTriggers merged. Run background_estimation.py or openbox.py to compute FAR and generate html report \
pages.') 
exit(0)
