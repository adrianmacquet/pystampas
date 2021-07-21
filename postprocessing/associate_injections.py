#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Extract triggers from an INJ dag and match them with the corresponding injection.

@author: amacquet
"""

import os
import argparse

import yaml
import numpy as np
import pandas as pd

from pystampas.params import read_inj_params
from pystampas.trigger import trigger_2det_type, trigger_3det_type
from vetos import remove_frequency, apply_Rveto, apply_SNRfrac, apply_DQveto
from functions import merge_triggers, associate_injection

def parse_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=str, help='Path to raw results (e.g inj/)')
    parser.add_argument('ifos', type=str, help='Detector network (e.g H1L1V1)')
    
    # Define vetos here
    parser.add_argument('--notch', nargs='+', type=float, help='Remove triggers at specific frequencies')
    parser.add_argument('--SNRfrac', nargs=1, type=float, help='Apply SNRfrac veto (Arg : threshold)')
    parser.add_argument('--Rveto', nargs=1, type=float, help='Apply Rveto (Arg: threshold)')
    parser.add_argument('--DQFlags', nargs='+', type=str, help='Apply DQveto for the given\
detectors (Arg: detector names')

    args=parser.parse_args()

    return args

args = parse_input()

inj_dir = args.path
ifos = args.ifos
waveforms = os.listdir(inj_dir + '/' + ifos)

# Get number of detectors in the network
if len(args.ifos) == 4:
    trigger_dtype = trigger_2det_type
if len(args.ifos) == 6:
    trigger_dtype = trigger_3det_type

print('Associate injections with triggers for each waveform...')

inj_informations = {'VETOS' : []}

for wvf in waveforms:
    print('Waveform : ' + wvf)

    wvf_dir = inj_dir + '/' + ifos + '/' + wvf
    wvf_params = read_inj_params(wvf)
    alphas = os.listdir(wvf_dir)
    injections = pd.read_pickle(inj_dir + '/results/injections_' + ifos + '_' + wvf + '.pickle')
    
    good_triggers_noCut =  np.empty(0, dtype=trigger_dtype)
    good_triggers_allCut =  np.empty(0, dtype=trigger_dtype)

    n_alphas = len(alphas)
    
    # Loop over amplitude factors and merge triggers
    for j, alpha in enumerate(alphas):
        print('Amplitude ' + str(alpha), end='\r')
        good_injections = injections.loc[injections.alpha==float(alpha)]
        triggers_dir = wvf_dir + '/' + alpha
        triggers_noCut = merge_triggers(triggers_dir) 
        triggers_allCut = triggers_noCut.copy()
        
        # Apply all kinds of vetos if requested
        if args.notch is not None:
            for f in args.notch:
                triggers_allCut = remove_frequency(triggers_allCut, f)

            inj_informations['VETOS'].append('Frequencies')
            inj_informations['FREQUENCIES'] = args.notch

        if args.DQflags is not None:
        
            for ifo in args.DQflags:
                filename = 'DQflags/vetoed_segments_' + ifo + '.txt'
                triggers_allCut = apply_DQveto(triggers_allCut, ifo, filename)
    
            inj_informations['VETOS'].append('DQFlags')

        if args.SNRfrac is not None:
            triggers_allCut = apply_SNRfrac(triggers_allCut, args.SNRfrac)
            inj_informations['VETOS'].append('SNRfrac')
            inj_informations['SNRfrac'] = args.SNRfrac

        if args.Rveto is not None:
            triggers_allCut = apply_Rveto(triggers_allCut, args.SNRfrac)
            inj_informations['VETOS'].append('Rveto')
            inj_informations['Rveto'] = args.Rveto

        # Associate triggers with injections
        for i, inj in good_injections.iterrows():
            inj.duration = wvf_params['DURATION']
            inj.fmin = wvf_params['FMIN']
            inj.fmax = wvf_params['FMAX']

            good_trigger_allCut = associate_injection(triggers_allCut, inj)
            good_triggers_allCut = good_triggers_allCut.append(good_trigger_allCut)
            good_trigger_noCut = associate_injection(triggers_noCut, inj)
            good_triggers_noCut = good_triggers_allCut.append(good_trigger_noCut)

    np.save(inj_dir + '/results/triggers_' + ifos + '_' + wvf + '_allCut', triggers_allCut)
    np.save(inj_dir + '/results/triggers_' + ifos + '_' + wvf + '_noCut', triggers_noCut)

os.makedirs('report/inj', exist_ok=True)
with open('report/inj/inj_infos.yml', 'w') as f:
    yaml.dump(inj_informations, f, sort_keys=False)

print('\n Triggers associated with injections. Run postprocessing/efficiency_estimation.py to \
compute detection efficiency and generate html report pages.')
