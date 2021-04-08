#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr  6 10:15:03 2021

@author: amacquet

Merge background or zero-lag triggers and apply vetos if requested.
Output : 'path' / results / triggers_'ifos'_'veto'.pickle

Arguments
---------
path : str
    path to triggers directory (e.g 'stage2/')
ifos : str
    List of detectors (e.g 'H1L1V1')
vetos: [str], optional
    List of vetos (e.g '--vetos SNRfrac Rveto')
    
"""

import os
import sys
import argparse
import pandas as pd

from vetos import apply_veto
from functions import merge_triggers


def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str)
    parser.add_argument('ifos', type=str)
    parser.add_argument('--vetos', nargs='+', type=str)
    args=parser.parse_args()

    return args

args = parse_input()

if not os.path.exists(args.path):
    print('Path does not exist.')
    sys.exit(1)

print('Merge background triggers from detectors ' + args.ifos + '...')    
triggers = merge_triggers(args.path + '/' + args.ifos)

save_dir = args.path + '/results'
os.makedirs(save_dir, exist_ok=True)
filename = save_dir + '/triggers_' + args.ifos + '_noCut.pickle'

pd.to_pickle(triggers, filename)

if args.vetos is not None:
    print('Apply post-processing vetos...')
    triggers_allCut = triggers.copy()
    for veto in args.vetos:
        
        thr = input('Select threshold for ' + veto + ' : ')
        thr = float(thr)
        triggers_veto = apply_veto(triggers, veto, thr)
        triggers_allCut = apply_veto(triggers_allCut, veto, thr)

        filename = save_dir + '/triggers_' + args.ifos + '_' + veto + '.pickle'
        pd.to_pickle(triggers_veto, filename)
    
    filename = save_dir + '/triggers_' + args.ifos + '_allCut.pickle'
    pd.to_pickle(triggers_allCut, filename)

else:
    filename = save_dir + '/triggers_' + args.ifos + '_allCut.pickle'
    pd.to_pickle(triggers, filename)
 
print('Extract triggers done.')
