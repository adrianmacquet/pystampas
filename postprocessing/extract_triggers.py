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
import pandas as pd
import numpy as np

from vetos import apply_veto, remove_frequency
from functions import merge_triggers

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str, help='Path to trigger directory (e.g stage2/)')
    parser.add_argument('ifos', type=str, help='List of detectors (e.g H1L1V1)')
    parser.add_argument('--vetos', nargs='+', type=str, help='Apply veto(s)')
    parser.add_argument('--loudest', type=int, metavar='<N>', help='Extract only N loudest triggers')
    parser.add_argument('--threshold', type=float, metavar='<thr>', \
                        help='Extract only triggers above this threshold')
    parser.add_argument('--skip_merge', action='store_true', help='Skip merging triggers')
    parser.add_argument('--notch', nargs='+', type=float, help='Remove triggers at specific frequencies')

    args=parser.parse_args()

    return args

args = parse_input()

if not os.path.exists(args.path):
    print('Path does not exist ' + args.path + '.')
    sys.exit(1)

save_dir = args.path + '/results'
os.makedirs(save_dir, exist_ok=True)
filename = save_dir + '/triggers_' + args.ifos + '_noCut.pickle'

if args.skip_merge == True:
    triggers = pd.read_pickle(filename)
else:
    print('Merge background triggers from detectors ' + args.ifos + '...')    
    triggers = merge_triggers(args.path + '/triggers', thr=args.threshold)

print(str(len(triggers)) + ' triggers in total.')

# Remove null triggers
starts = triggers['start'].values
i_good_triggers = np.where(starts > 0)
i_bad_triggers = np.where(starts==0)
print(str(len(i_bad_triggers[0])) + ' null triggers removed.')
triggers = triggers.iloc[i_good_triggers]
# Save triggers basic characteristics for further hand-made analysis (DataFrames can be heavy...)
try:
    data = np.column_stack((triggers['p_lambda'].values, triggers['snr_gamma'].values, \
                            triggers['snrfrac'].values, triggers['fmin'].values))
    np.save(save_dir + '/triggers_info', data)
except Exception as e:
    print(e)
    print('WARNING : could not save trigger informations in .npy file.')

if args.loudest:
    triggers.sort_values('p_lambda', inplace=True, ascending=False)
    N = int(min(args.loudest, len(triggers)))
    print('Select ' + str(N) + ' loudest triggers')
    triggers = triggers[0:N]

# Save uncutted list of triggers
pd.to_pickle(triggers, filename)

# Notch triggers at specific frequency
# Implemented because of a coincident trigger at f = 420 Hz (60 Hz harmonic)

if args.notch is not None:
    for f in args.notch:
        print('Notch frequency ' + str(f) + ' Hz')
        triggers = remove_frequency(triggers, f)
if args.vetos is not None:
    print('Apply post-processing vetos...')
    triggers_allCut = triggers.copy()
    for veto in args.vetos:
        
        thr = input('Select threshold for ' + veto + ' : ')
        #thr = float(thr)
        triggers_veto = apply_veto(triggers, veto, thr)
        triggers_allCut = apply_veto(triggers_allCut, veto, thr)

        filename = save_dir + '/triggers_' + args.ifos + '_' + veto + '.pickle'
        pd.to_pickle(triggers_veto, filename)
    
    filename = save_dir + '/triggers_' + args.ifos + '_allCut.pickle'
    pd.to_pickle(triggers_allCut, filename)
    print(str(len(triggers_allCut)) + ' triggers remaining after post-processing vetos.')

else:
    filename = save_dir + '/triggers_' + args.ifos + '_allCut.pickle'
    pd.to_pickle(triggers, filename)


print('Triggers merged correctly.') 
print('Loudest trigger : ' + format(np.max(triggers['p_lambda'].values), '.2f'))
exit(0)
