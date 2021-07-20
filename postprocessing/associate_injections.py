#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Extract triggers from an INJ dag and match them with the corresponding injection.

@author: amacquet
"""

import os
import yaml
import argparse

import pandas as pd

from pystampas.params import read_inj_params
from vetos import apply_veto, remove_frequency
from functions import merge_triggers, associate_injection

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str)
    parser.add_argument('ifos', type=str)
    parser.add_argument('--vetos', nargs='+', type=str)
    parser.add_argument('--notch', nargs='+', type=float, help='Remove triggers at specific frequencies')

    args=parser.parse_args()

    return args

args = parse_input()

inj_dir = args.path
ifos = args.ifos
waveforms = os.listdir(inj_dir + '/' + ifos)


print('Associate injections with triggers...')

if args.vetos:
    print('Select thresholds for the specified post-processing vetos : ')
    vetos_thr = []
    for veto in args.vetos:
        thr = input(veto + ' : ')
        vetos_thr.append(float(thr))

inj_infos = {'VETOS': {},
             'THRESHOLD' : 0}
if args.vetos:
    for i in range(len(args.vetos)):
        inj_infos['VETOS'][args.vetos[i]] = vetos_thr[i]

report_dir = 'report/inj'
os.makedirs(report_dir, exist_ok=True)
with open(report_dir + '/inj_infos.yml', 'w') as f:
    yaml.dump(inj_infos, f)
    
for wvf in waveforms:
    
    wvf_dir = inj_dir + '/' + ifos + '/' + wvf
    wvf_params = read_inj_params(wvf)
    print('Waveform : ' + wvf, end='\r')
    wvf_dir = inj_dir + '/' + ifos + '/' + wvf
    alphas = os.listdir(wvf_dir)
    injections = pd.read_pickle(inj_dir + '/results/injections_' + ifos + '_' + wvf + '.pickle')
    good_triggers = pd.DataFrame()
    n_alphas = len(alphas)
    # Loop over amplitude factors
    for j, alpha in enumerate(alphas):

        good_injections = injections.loc[injections.alpha==float(alpha)]
        triggers_dir = wvf_dir + '/' + alpha
        triggers = merge_triggers(triggers_dir) 
        
    if args.notch is not None:
        for f in args.notch:
            print('Notch frequency ' + str(f) + ' Hz')
            triggers = remove_frequency(triggers, f)

        if args.vetos:
            for i, veto in enumerate(args.vetos):
                triggers = apply_veto(triggers, veto, vetos_thr[i])
        
        # Associate triggers with injections
        for i, inj in good_injections.iterrows():
            inj.duration = wvf_params['DURATION']
            inj.fmin = wvf_params['FMIN']
            inj.fmax = wvf_params['FMAX']

            good_trigger = associate_injection(triggers, inj)
            good_triggers = good_triggers.append(good_trigger)

    filename = inj_dir + '/results/triggers_' + ifos + '_' + wvf + '_allCut.pickle'
    good_triggers.to_pickle(filename)

print('\nJob done.')
